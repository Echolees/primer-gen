#!/usr/bin/env python3
"""Append native primers to a copy of a completed SnapGene DNA construct."""
import argparse
import hashlib
import io
import re
import struct
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from html import escape
from pathlib import Path
from xml.sax.saxutils import quoteattr

from Bio import SeqIO
from Bio.Seq import reverse_complement
from Bio.SeqUtils.MeltingTemp import Tm_NN


def require(ok, message):
    if not ok:
        raise ValueError(message)


def packets(raw):
    """Keep the full original header and payload of every packet."""
    i = 0
    while i < len(raw):
        require(i + 5 <= len(raw), "Truncated SnapGene packet header")
        kind, size = struct.unpack_from(">BI", raw, i)
        end = i + 5 + size
        require(end <= len(raw), f"Truncated packet {kind:#x}")
        yield raw[i:end]
        i = end


def inspect_dna(raw):
    chunks = list(packets(raw))
    require(
        chunks
        and chunks[0][0] == 9
        and len(chunks[0]) == 19
        and chunks[0][5:15] == b"SnapGene\x00\x01",
        "Expected a SnapGene DNA document",
    )
    dna = [c[5:] for c in chunks if c[0] == 0]
    require(len(dna) == 1 and len(dna[0]) > 1, "Expected one DNA sequence")
    require(sum(c[0] == 5 for c in chunks) <= 1, "Multiple primer packets")
    text = dna[0][1:].decode("ascii")
    require(re.fullmatch("[A-Za-z]+", text), "Unsupported DNA characters")
    return chunks, text, bool(dna[0][0] & 1)


def read_orders(path):
    """Two-column TSV. Optional explicit target interval for repeated sites."""
    result = {}
    for line_no, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        row = [s.strip() for s in line.split("\t")]
        if not result and [s.lower() for s in row[:2]] == ["name", "sequence"]:
            continue
        require(len(row) in (2, 5, 6), f"TSV line {line_no}: expected 2, 5 or 6 columns")
        name, oligo = row[:2]
        require(name and name.casefold() not in result, f"Empty or repeated primer name: {name}")
        require(re.fullmatch("[ACGTacgt]+", oligo), f"{name}: expected a full ACGT oligo")
        locus = None
        if len(row) >= 5:
            require(row[4] in ("+", "-"), f"{name}: expected + or -")
            locus = (int(row[2]) - 1, int(row[3]) - 1, row[4])
        result[name.casefold()] = (name, oligo.upper(), locus, row[5] if len(row) == 6 else "")
    require(result, "No primers in TSV")
    return list(result.values())


@dataclass(frozen=True)
class Primer:
    name: str
    sequence: str
    start: int
    end: int
    strand: str
    note: str

    @property
    def location(self):
        return f"{self.start}-{self.end}"

    def label(self):
        return f"{self.name}\t{self.start+1}..{self.end+1} ({self.strand})\t{self.sequence}"


def locate(seq, circular, name, oligo, locus, note):
    """Use full 5'->3' matches on either strand, including across a circular origin."""
    n, k = len(seq), len(oligo)
    require(k <= n, f"{name}: primer longer than target")
    scan = seq + (seq[: k - 1] if circular else "")
    if locus is None:
        hits = []
        for strand, q in [("+", oligo), ("-", reverse_complement(oligo))]:
            for hit in re.finditer(f"(?={q})", scan.upper()):
                hits.append((hit.start(), (hit.start() + k - 1) % n, strand))
                require(
                    len(hits) < 2, f"{name}: multiple sites, specify start, end and strand in TSV"
                )
        require(hits, f"{name}: no full match. Check final product, tails and orientation")
        locus = hits[0]
    a, b, strand = locus
    require(
        0 <= a < n and 0 <= b < n and b == (a + k - 1) % n and a + k <= len(scan),
        f"{name}: invalid or inconsistent coordinates",
    )
    exact = scan[a : a + k]
    if strand == "-":
        exact = reverse_complement(exact)
    require(exact.upper() == oligo, f"{name}: full sequence mismatch at requested coordinates")
    return Primer(name, exact, a, b, strand, note)


EMPTY = (
    b'<?xml version="1.0"?><Primers nextValidID="0">'
    b'<HybridizationParams minContinuousMatchLen="10" allowMismatch="1" '
    b'minMeltingTemperature="40" showAdditionalFivePrimeMatches="1" '
    b'minimumFivePrimeAnnealing="15"/></Primers>'
)


def xml_root(payload):
    require(not re.search(rb"<!DOCTYPE|<!ENTITY", payload, re.I), "Unsupported primer XML")
    root = ET.fromstring(payload)
    require(root.tag == "Primers", "Unknown primer packet layout")
    return root


def node(p, ident):
    # Cached full-product Tm in degrees C, separate from the first-PCR core estimate.
    tm = round(Tm_NN(p.sequence.upper(), Na=50, dnac1=250, dnac2=0))
    strand = int(p.strand == "-")
    desc = quoteattr("<html><body><p>" + escape(p.note, quote=False) + "</p></body></html>")
    site = (
        f'location="{p.location}" boundStrand="{strand}" annealedBases="{p.sequence}" '
        f'meltingTemperature="{tm}"><Component hybridizedRange="{p.location}" '
        f'bases="{p.sequence}"/></BindingSite>'
    )
    return (
        f'<Primer recentID="{ident}" name={quoteattr(p.name)} sequence="{p.sequence}" '
        f'description={desc}><BindingSite {site}<BindingSite simplified="1" {site}</Primer>'
    )


def matches(el, p):
    return (
        el.get("name") == p.name
        and el.get("sequence", "").upper() == p.sequence.upper()
        and any(
            b.get("location") == p.location
            and b.get("boundStrand", "0") == str(int(p.strand == "-"))
            for b in el.findall("BindingSite")
        )
    )


def extend_xml(original, requested):
    root = xml_root(original)
    existing = root.findall("Primer")
    added = []
    for p in requested:
        same = [e for e in existing if e.get("name", "").casefold() == p.name.casefold()]
        if same:
            require(len(same) == 1 and matches(same[0], p), f"{p.name}: existing name conflict")
        else:
            added.append(p)
    if not added:
        return original, added
    ids = [int(e.get("recentID")) for e in existing if e.get("recentID") is not None]
    ids += [int(i) for i in root.get("recycledIDs", "").split(",") if i.strip()]
    require(len(set(ids)) == len(ids), "Conflicting primer IDs in original")
    first = max(max(ids, default=-1) + 1, int(root.get("nextValidID", "0")))
    extra = "".join(node(p, first + j) for j, p in enumerate(added)).encode("utf-8")
    # Patch the opening tag and insert before the closing tag. Never reserialize legacy nodes.
    m = re.search(rb"<Primers(?=[\s/>])[^>]*>", original)
    require(m is not None, "Unsupported primer root syntax")
    opening = m.group()
    attr = b'nextValidID="%d"' % (first + len(added))
    if "nextValidID" in root.attrib:
        opening, count = re.subn(rb"""\bnextValidID\s*=\s*["']\d+["']""", attr, opening)
        require(count == 1, "Unsupported nextValidID")
    else:
        opening = opening.replace(b"<Primers", b"<Primers " + attr, 1)
    if opening.endswith(b"/>"):
        patched = (
            original[: m.start()]
            + opening[:-2]
            + b">"
            + extra
            + b"</Primers>"
            + original[m.end() :]
        )
    else:
        i = original.rfind(b"</Primers>")
        require(i >= m.end(), "Missing closing Primers tag")
        patched = original[: m.start()] + opening + original[m.end() : i] + extra + original[i:]
    parsed = xml_root(patched)
    require(len(parsed.findall("Primer")) == len(existing) + len(added), "Primer count mismatch")
    return patched, added


def plan(raw, orders):
    chunks, seq, circular = inspect_dna(raw)
    requested = [locate(seq, circular, *r) for r in orders]
    index = next((j for j, c in enumerate(chunks) if c[0] == 5), len(chunks))
    orig = chunks[index][5:] if index < len(chunks) else EMPTY
    patched, added = extend_xml(orig, requested)
    packet = struct.pack(">BI", 5, len(patched)) + patched
    chunks[index : index + 1] = [packet]
    return b"".join(chunks), requested, added


def verify(raw, output, orders):
    expected, requested, added = plan(raw, orders)
    before, seq, circular = inspect_dna(raw)
    after, newseq, topology = inspect_dna(output)
    require(seq == newseq and circular == topology, "Sequence case or topology changed")
    require(
        [c for c in before if c[0] != 5] == [c for c in after if c[0] != 5],
        "Non-primer packets changed",
    )
    require(output == expected, "Output differs from the original plus the requested primers")
    xml = xml_root(next(c[5:] for c in after if c[0] == 5))
    rec = SeqIO.read(io.BytesIO(output), "snapgene")
    src = SeqIO.read(io.BytesIO(raw), "snapgene")
    require(
        rec.seq == src.seq and rec.annotations["topology"] == src.annotations["topology"],
        "Independent readback differs from input",
    )
    require(
        len(rec.features) == len(src.features) + len(added),
        "Primer not visible on readback. Check native hybridization settings and input",
    )
    for p in requested:
        nodes = [e for e in xml.findall("Primer") if matches(e, p)]
        require(len(nodes) == 1, f"{p.name}: primer XML check failed")
        if p in added:
            require(nodes[0].get("sequence") == p.sequence, f"{p.name}: wrong case")
            sites = nodes[0].findall("BindingSite")
            require(
                len(sites) == 2
                and all(
                    b.get("location") == p.location
                    and b.get("annealedBases") == p.sequence
                    and b.find("Component").get("bases") == p.sequence
                    and b.find("Component").get("hybridizedRange") == p.location
                    for b in sites
                ),
                f"{p.name}: malformed native binding site",
            )
        found = False
        for f in rec.features:
            if f.type != "primer_bind" or p.name not in f.qualifiers.get("label", []):
                continue
            parts = f.location.parts
            if (int(parts[0].start), int(parts[-1].end) - 1, f.location.strand) != (
                p.start,
                p.end,
                1 if p.strand == "+" else -1,
            ):
                continue
            # Reassemble increasing-coordinate segments before reverse-complementing a wrap.
            strand_seq = "".join(newseq[int(part.start) : int(part.end)] for part in parts)
            if p.strand == "-":
                strand_seq = reverse_complement(strand_seq)
            found |= strand_seq == p.sequence
        require(found, f"{p.name}: independent primer position, orientation or case mismatch")
    return requested, added


def run(action, source, output, table):
    require(source.suffix.lower() == output.suffix.lower() == ".dna", "Use .dna input and output")
    require(source.resolve() != output.resolve(), "Choose a separate destination")
    raw = source.read_bytes()
    orders = read_orders(table)
    if action == "add":
        built, _, _ = plan(raw, orders)
        verify(raw, built, orders)
        require(source.read_bytes() == raw, "Source changed during processing")
        with output.open("xb") as fh:
            fh.write(built)
    checked = output.read_bytes()
    requested, added = verify(raw, checked, orders)
    require(source.read_bytes() == raw, "Source changed during verification")
    for primer in requested:
        print(primer.label())
    print(
        f"PASS: {len(added)} added, {len(requested)-len(added)} already present. "
        "All non-primer packets unchanged. Native UI not tested."
    )
    print("Output SHA256", hashlib.sha256(checked).hexdigest())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=["add", "check"])
    ap.add_argument("--in", dest="source", type=Path, required=True, help="original target .dna")
    ap.add_argument("--out", dest="output", type=Path, required=True, help="new annotated .dna")
    ap.add_argument("--primers-file", type=Path, required=True, help="UTF-8 name, sequence TSV")
    args = ap.parse_args()
    try:
        run(args.action, args.source, args.output, args.primers_file)
    except (ValueError, OSError, ET.ParseError, struct.error, KeyError) as exc:
        ap.error(str(exc))


if __name__ == "__main__":
    main()
