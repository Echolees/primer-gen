#!/usr/bin/env python
"""GenBank writer / checker for primer-gen.

GenBank has exactly one structured annotation mechanism: the FEATURES block.
Primers are stored there as `primer_bind` features (there is no separate primer
object, and no colour field). This module builds such records, places primers by
their longest 3'-terminal match, and checks a primer table against a record.

CLI
---
python genbank.py build --in seq.fasta --out product.gb --circular \
    --feature "frag1:1-3655:+:CDS" --primer F1=ATGG... --primer F2=CGGG...
python genbank.py check --in product.gb --primers-file primers.tsv
python genbank.py list  --in product.gb --out primers.txt
"""
import argparse
import io
import os
import sys

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio import SeqIO


def _rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_sequence(path):
    """Read a GenBank, FASTA or plain sequence file."""
    data = open(path, "rb").read()
    text = data.decode("utf-8", "replace")
    if text.lstrip().startswith("LOCUS"):
        return str(SeqIO.read(path, "genbank").seq).upper()
    if text.lstrip().startswith(">"):
        text = "".join(x for x in text.upper().splitlines() if not x.startswith(">"))
    return "".join(c for c in text.upper() if c in "ACGTN")


def locate_primer(product, primer, min_match=15):
    for L in range(len(primer), min_match - 1, -1):
        sub = primer[-L:]
        pos = product.find(sub)
        if pos != -1:
            return dict(start=pos + 1, end=pos + L, strand=1, annealed=sub)
        pos = product.find(_rc(sub))
        if pos != -1:
            return dict(start=pos + 1, end=pos + L, strand=-1, annealed=_rc(sub))
    raise ValueError("primer not found in product (>=%d nt): %s" % (min_match, primer))


def _parse_feature(text):
    bits = text.split(":")
    a, b = bits[1].split("-")
    return dict(name=bits[0], start=int(a), end=int(b),
                strand=1 if bits[2] in ("+", "1") else -1,
                type=bits[3] if len(bits) > 3 else "misc_feature")


def write_gb(out, seq, features, primers, circular=True, description="", comment=""):
    rec = SeqRecord(Seq(seq), id=os.path.splitext(os.path.basename(out))[0],
                    name=os.path.splitext(os.path.basename(out))[0],
                    description=description or "primer-gen construct")
    rec.annotations.update({"molecule_type": "DNA",
                            "topology": "circular" if circular else "linear",
                            "data_file_division": "SYN"})
    for f in features:
        rec.features.append(SeqFeature(
            SimpleLocation(f["start"] - 1, f["end"], strand=f.get("strand")),
            type=f.get("type", "misc_feature"), qualifiers={"label": [f["name"]]}))
    for p in primers:
        rec.features.append(SeqFeature(
            SimpleLocation(p["start"] - 1, p["end"], strand=p["strand"]),
            type="primer_bind",
            qualifiers={"label": [p["name"]], "note": [p.get("role", "")]}))
    if comment:
        rec.annotations["comment"] = comment
    SeqIO.write(rec, out, "genbank")
    return out


def list_primers(gb_path):
    rec = SeqIO.read(gb_path, "genbank")
    out = []
    for f in rec.features:
        if f.type != "primer_bind":
            continue
        out.append(dict(name=f.qualifiers.get("label", ["?"])[0],
                        start=int(f.location.start) + 1, end=int(f.location.end),
                        strand=f.location.strand or 1,
                        note="; ".join(f.qualifiers.get("note", []))))
    return out


def primer_text(gb_path):
    rec = SeqIO.read(gb_path, "genbank")
    seq = str(rec.seq).upper()
    lines = ["# %s" % os.path.basename(gb_path),
             "# %d bp, %s" % (len(seq), rec.annotations.get("topology")),
             "# name / strand / 1-based range / length / sequence"]
    for p in sorted(list_primers(gb_path), key=lambda x: x["start"]):
        s = seq[p["start"] - 1:p["end"]]
        lines.append("%-6s %s %6d-%-6d %2d nt  %s" %
                     (p["name"], "+" if p["strand"] > 0 else "-", p["start"], p["end"],
                      len(s), s if p["strand"] > 0 else _rc(s)))
    return "\n".join(lines) + "\n"


def read_primer_table(path):
    rows = []
    for line in io.open(path, encoding="utf-8"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        bits = line.split("\t") if "\t" in line else line.split()
        if len(bits) < 2:
            continue
        if all(c in "ACGTN" for c in bits[1].upper()):
            rows.append((bits[0], bits[1].upper()))
    return rows


def check(gb_path, table_path):
    prod = read_sequence(gb_path)
    got = {p["name"]: p for p in list_primers(gb_path)}
    ok = True
    for name, seq in read_primer_table(table_path):
        if name not in got:
            print("MISSING  %-6s" % name); ok = False; continue
        p = got[name]
        found = prod[p["start"] - 1:p["end"]]
        if p["strand"] < 0:
            found = _rc(found)
        if found != seq:
            print("DIFF     %-6s file=%s table=%s" % (name, found, seq)); ok = False; continue
        print("OK       %-6s %d-%d (%s) %d nt" %
              (name, p["start"], p["end"], "+" if p["strand"] > 0 else "-", len(seq)))
    extra = set(got) - {n for n, _ in read_primer_table(table_path)}
    if extra:
        # legacy primer_bind features (e.g. M13 from the source plasmid) are kept; not an error
        print("NOTE     also present in the record: %s" % ", ".join(sorted(extra)))
    print("RESULT:", "PASS" if ok else "FAIL")
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--in", dest="inp", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--feature", action="append", default=[], help="NAME:START-END:STRAND[:TYPE]")
    b.add_argument("--primer", action="append", default=[], help="NAME=SEQUENCE")
    b.add_argument("--primers-file", default=None)
    b.add_argument("--linear", action="store_true")
    b.add_argument("--description", default="")
    b.add_argument("--comment", default="")
    c = sub.add_parser("check")
    c.add_argument("--in", dest="inp", required=True)
    c.add_argument("--primers-file", required=True)
    d = sub.add_parser("list")
    d.add_argument("--in", dest="inp", required=True)
    d.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.cmd == "build":
        seq = read_sequence(a.inp)
        feats = [_parse_feature(x) for x in a.feature]
        primers = []
        for name, p in (read_primer_table(a.primers_file) if a.primers_file else []) + \
                       [tuple(x.split("=", 1)) for x in a.primer]:
            loc = locate_primer(seq, p)
            primers.append(dict(name=name, sequence=p, **loc))
        write_gb(a.out, seq, feats, primers, circular=not a.linear,
                 description=a.description, comment=a.comment)
        for p in primers:
            print("%-6s %6d-%-6d %s %2d nt" % (p["name"], p["start"], p["end"],
                                               "+" if p["strand"] > 0 else "-", len(p["sequence"])))
        print("wrote", a.out)
        return 0
    if a.cmd == "check":
        return 0 if check(a.inp, a.primers_file) else 1
    txt = primer_text(a.inp)
    if a.out:
        io.open(a.out, "w", encoding="utf-8").write(txt); print("wrote", a.out)
    else:
        print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
