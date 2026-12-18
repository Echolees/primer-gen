"""Primer design engine shared by the primer-design skill.

Coordinates in this module are 1-based inclusive unless a name says otherwise.
Everything that touches the network is isolated in fetch_region/ensure_genome so
the design and verification code can run on cached files.
"""
from __future__ import annotations

import gzip
import io
import json
import os
import re
import sys
import time

from Bio.Seq import Seq

UCSC_API = "https://api.genome.ucsc.edu"
UCSC_DL = "https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/bigZips/{genome}.fa.gz"
UA = {"User-Agent": "primer-design-skill/1.0"}


# --------------------------------------------------------------------------
# sequence acquisition
# --------------------------------------------------------------------------
def fetch_region(genome, chrom, start1, end1, timeout=90):
    """Return the plus-strand sequence for a 1-based inclusive region."""
    import requests
    genome = resolve_genome(genome)
    url = ("%s/getData/sequence?genome=%s;chrom=%s;start=%d;end=%d"
           % (UCSC_API, genome, chrom, start1 - 1, end1))
    r = requests.get(url, headers=UA, timeout=timeout)
    r.raise_for_status()
    return r.json()["dna"].upper()


SKILL_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPECIES_JSON = os.path.join(SKILL_ROOT, "assets", "species.json")

_ALIASES = {"fly": "dm6", "drosophila": "dm6", "fruitfly": "dm6",
            "mouse": "mm39", "mice": "mm39", "grcm39": "mm39",
            "grcm38": "mm10", "mm10": "mm10", "human": "hg38", "grcm38.p6": "mm10"}


def load_species():
    """Return the preconfigured species registry (assets/species.json)."""
    with io.open(SPECIES_JSON, encoding="utf-8") as fh:
        return json.load(fh)


def resolve_genome(name):
    """Map a friendly species name / assembly to the UCSC genome id."""
    key = (name or "").strip().lower()
    reg = load_species()
    if key in reg:
        return reg[key]["ucsc"]
    for v in reg.values():
        if key in (v["ucsc"].lower(), v["ensembl"].lower()):
            return v["ucsc"]
        for alt in v.get("alt_assemblies", []):
            if key and key in alt.lower():
                return alt.split("=")[0].strip().split("/")[0].strip()
    return _ALIASES.get(key, name)


def genome_cache_dirs():
    """Where cached genomes are looked up. Nothing ships inside the skill."""
    dirs = []
    if os.environ.get("PRIMER_CACHE"):
        dirs.append(os.environ["PRIMER_CACHE"])
    dirs.append(os.path.join(os.path.expanduser("~"), ".cache", "primer-gen"))
    dirs.append(os.path.join(os.getcwd(), ".primer-cache"))
    return dirs


def cached_genome(genome):
    for d in genome_cache_dirs():
        fa = os.path.join(d, genome + ".fa")
        if os.path.exists(fa) and os.path.getsize(fa) > 1_000_000:
            return fa
    return None


def default_cache_dir():
    env = os.environ.get("PRIMER_CACHE")
    if env:
        return env
    user_cache = os.path.join(os.path.expanduser("~"), ".cache", "primer-gen")
    try:
        os.makedirs(user_cache, exist_ok=True)
        probe = os.path.join(user_cache, ".writable")
        io.open(probe, "w").close()
        os.remove(probe)
        return user_cache
    except OSError:
        return os.path.join(os.getcwd(), ".primer-cache")


def ensure_genome(genome, cache=None, timeout=1800):
    """Return the path of the decompressed fasta, downloading it once if needed."""
    import requests
    genome = resolve_genome(genome)
    hit = cached_genome(genome)
    if hit:
        return hit
    cache = cache or default_cache_dir()
    os.makedirs(cache, exist_ok=True)
    gz = os.path.join(cache, genome + ".fa.gz")
    fa = os.path.join(cache, genome + ".fa")
    if not (os.path.exists(fa) and os.path.getsize(fa) > 1_000_000):
        if not (os.path.exists(gz) and os.path.getsize(gz) > 1_000_000):
            url = UCSC_DL.format(genome=genome)
            with requests.get(url, headers=UA, timeout=timeout, stream=True) as r:
                r.raise_for_status()
                with io.open(gz, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
        with gzip.open(gz, "rb") as fi, io.open(fa, "wb") as fo:
            fo.write(fi.read())
    return fa


def read_fasta(path):
    """Return {chrom: UPPERCASE sequence}."""
    out, name, buf = {}, None, []
    with io.open(path, encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return out


# --------------------------------------------------------------------------
# transcripts
# --------------------------------------------------------------------------
def build_transcript(genome, chrom, exons, strand):
    """Splice exons (1-based inclusive, any order) and return (tx, t2g).

    t2g[i] is the genomic coordinate of transcript base i (1-based).
    """
    ex = sorted(exons)
    seq = genome[chrom]
    order = ex if strand == "+" else list(reversed(ex))
    parts, t2g = [], []
    for a, b in order:
        chunk = seq[a - 1:b]
        if strand == "-":
            chunk = str(Seq(chunk).reverse_complement())
        parts.append(chunk)
        t2g.extend(range(a, b + 1) if strand == "+" else range(b, a - 1, -1))
    tx = "".join(parts)
    assert len(tx) == len(t2g)
    return tx, t2g


def junctions(exons, strand):
    """0-based transcript indices where the next exon starts."""
    ex = sorted(exons)
    lens = [b - a + 1 for a, b in (ex if strand == "+" else list(reversed(ex)))]
    return [sum(lens[:i]) for i in range(1, len(lens))]


# --------------------------------------------------------------------------
# thermodynamics
# --------------------------------------------------------------------------
def _p3():
    import primer3
    return primer3


def tm(seq):
    return round(_p3().calc_tm(seq), 2)


def hairpin(seq):
    return round(_p3().calc_hairpin(seq).tm, 2)


def homodimer(seq):
    return round(_p3().calc_homodimer(seq).tm, 2)


def heterodimer(a, b):
    return round(_p3().calc_heterodimer(a, b).tm, 2)


def gc(seq):
    return round(100.0 * sum(c in "GC" for c in seq) / len(seq), 1)


def _max_poly(seq):
    return max(len(m) for m in re.findall(r"A+|T+|G+|C+", seq))


def _primer_ok(p, tm_range, gc_range, hp_max, hd_max, poly_max, end_gc_min):
    g = gc(p)
    if not (gc_range[0] <= g <= gc_range[1]):
        return None
    if _max_poly(p) > poly_max:
        return None
    t = tm(p)
    if not (tm_range[0] <= t <= tm_range[1]):
        return None
    if hairpin(p) > hp_max or homodimer(p) > hd_max:
        return None
    if p[-5:].count("G") + p[-5:].count("C") < end_gc_min:
        return None
    return {"seq": p, "tm": t, "gc": g, "hp": hairpin(p), "hd": homodimer(p)}


# --------------------------------------------------------------------------
# design: RT-qPCR across an exon junction
# --------------------------------------------------------------------------
def design_qpcr(tx, junction, size=(140, 160), tm_range=(58.5, 61.5),
                gc_range=(38, 62), min_side=7, lengths=(18, 19, 20, 21, 22, 23),
                top=6):
    """Design pairs where ONE primer straddles `junction` (0-based index).

    Returns a ranked list of dicts.  The straddling primer cannot anneal to
    genomic DNA, which is the whole point (no gDNA amplification).
    """
    best = []
    Lmax = max(lengths)
    for L in lengths:
        for s in range(junction - L + min_side, junction - min_side + 1):
            if s < 0 or s + L > len(tx):
                continue
            span = tx[s:s + L]
            d = _primer_ok(span, tm_range, gc_range, 42, 35, 4, 2)
            if not d:
                continue
            for L2 in lengths:
                # span primer as FORWARD
                for q0 in range(s + size[0] - L2, s + size[1] - L2 + 1):
                    if q0 <= s or q0 + L2 > len(tx):
                        continue
                    q = _primer_ok(_rc(tx[q0:q0 + L2]), tm_range, gc_range, 42, 35, 4, 2)
                    if not q:
                        continue
                    size_bp = q0 + L2 - s
                    if not (size[0] <= size_bp <= size[1]):
                        continue
                    xd = heterodimer(span, q["seq"])
                    if xd > 35:
                        continue
                    best.append(dict(span="F", F=span, R=q["seq"], size=size_bp,
                                     tmF=d["tm"], tmR=q["tm"], gcF=d["gc"], gcR=q["gc"],
                                     hp=max(d["hp"], q["hp"]), hd=max(d["hd"], q["hd"]),
                                     xd=xd, junction=junction,
                                     pos=[s + 1, q0 + L2]))
                # span primer as REVERSE
                for q0 in range(s - size[1], s - size[0] + 1):
                    if q0 < 0:
                        continue
                    q = _primer_ok(tx[q0:q0 + L2], tm_range, gc_range, 42, 35, 4, 2)
                    if not q:
                        continue
                    size_bp = s + L - q0
                    if not (size[0] <= size_bp <= size[1]):
                        continue
                    xd = heterodimer(q["seq"], _rc(span))
                    if xd > 35:
                        continue
                    best.append(dict(span="R", F=q["seq"], R=_rc(span), size=size_bp,
                                     tmF=q["tm"], tmR=d["tm"], gcF=q["gc"], gcR=d["gc"],
                                     hp=max(d["hp"], q["hp"]), hd=max(d["hd"], q["hd"]),
                                     xd=xd, junction=junction,
                                     pos=[q0 + 1, s + L]))
    seen, out = set(), []
    for x in sorted(best, key=lambda y: (abs(y["tmF"] - 60) + abs(y["tmR"] - 60)
                                         + abs(y["tmF"] - y["tmR"]) + 0.05 * max(0, y["xd"]))):
        k = (x["F"], x["R"])
        if k in seen:
            continue
        seen.add(k)
        out.append(x)
    return out[:top]


def _rc(s):
    return str(Seq(s).reverse_complement())


# --------------------------------------------------------------------------
# design: plain / long-range PCR
# --------------------------------------------------------------------------
def design_pcr(template, size=(150, 300), tm_range=(58.5, 61.5), gc_range=(40, 60),
               exclude=None, offsets=(0, 0), lengths=(19, 20, 21, 22, 23, 24), top=6,
               salt_corrections=1):
    """primer3 wrapper.  `offsets` = allowed (5' deviation of F at the left end,
    deviation of R at the right end); exclude = [(start0, length), ...]."""
    primer3 = _p3()
    ga = {"SEQUENCE_ID": "design", "SEQUENCE_TEMPLATE": template}
    if exclude:
        ga["SEQUENCE_EXCLUDED_REGION"] = exclude
    sa = {
        "PRIMER_OPT_SIZE": lengths[len(lengths) // 2],
        "PRIMER_MIN_SIZE": min(lengths), "PRIMER_MAX_SIZE": max(lengths),
        "PRIMER_OPT_TM": 0.5 * (tm_range[0] + tm_range[1]),
        "PRIMER_MIN_TM": tm_range[0], "PRIMER_MAX_TM": tm_range[1],
        "PRIMER_MIN_GC": gc_range[0], "PRIMER_MAX_GC": gc_range[1],
        "PRIMER_MAX_POLY_X": 4, "PRIMER_GC_CLAMP": 1,
        "PRIMER_PRODUCT_SIZE_RANGE": [[size[0], size[1]]],
        "PRIMER_NUM_RETURN": 50, "PRIMER_SALT_CORRECTIONS": salt_corrections,
        "PRIMER_MAX_SELF_ANY_TH": 42.0, "PRIMER_MAX_SELF_END_TH": 38.0,
        "PRIMER_MAX_HAIRPIN_TH": 42.0, "PRIMER_PAIR_MAX_COMPL_ANY_TH": 42.0,
        "PRIMER_PAIR_MAX_COMPL_END_TH": 38.0,
    }
    r = primer3.bindings.design_primers(ga, sa)
    out = []
    for i in range(r["PRIMER_PAIR_NUM_RETURNED"]):
        fl, fs = r["PRIMER_LEFT_%d" % i]
        rl, rs = r["PRIMER_RIGHT_%d" % i]
        out.append(dict(F=r["PRIMER_LEFT_%d_SEQUENCE" % i], R=r["PRIMER_RIGHT_%d_SEQUENCE" % i],
                        f5=fl + 1, f3=fl + fs, r5=rl - rs + 2, r3=rl + 1,
                        size=rl - fl + 1,
                        tmF=round(r["PRIMER_LEFT_%d_TM" % i], 2),
                        tmR=round(r["PRIMER_RIGHT_%d_TM" % i], 2),
                        gcF=round(r["PRIMER_LEFT_%d_GC_PERCENT" % i], 1),
                        gcR=round(r["PRIMER_RIGHT_%d_GC_PERCENT" % i], 1),
                        pen=round(r["PRIMER_PAIR_%d_PENALTY" % i], 3)))
    return out[:top]


# --------------------------------------------------------------------------
# restriction scan for variant genotyping
# --------------------------------------------------------------------------
def scan_enzymes(wt, alt, flank=12):
    """Compare cut patterns of all Biopython enzymes between wt and alt.

    `flank` is used only to report how close a differing site is to the variant.
    Returns [{enzyme, site, wt_cuts, alt_cuts, kind, near}].
    """
    from Bio.Restriction import RestrictionBatch, AllEnzymes
    batch = RestrictionBatch(sorted(AllEnzymes, key=lambda e: e.__name__))
    w = batch.search(Seq(wt), linear=True)
    a = batch.search(Seq(alt), linear=True)
    rows = []
    for enz in batch:
        site = str(enz.site)
        if len(site) < 4:          # 1-2 bp cutters are useless as diagnostics
            continue
        cw, ca = sorted(w.get(enz, [])), sorted(a.get(enz, []))
        if cw == ca:
            continue
        near = min([abs(p - len(wt) // 2) for p in cw + ca] + [10 ** 6])
        if near > 20:              # only sites at the variant matter
            continue
        kind = "gain" if len(ca) > len(cw) else "loss" if len(ca) < len(cw) else "shift"
        rows.append(dict(enzyme=str(enz), site=site, wt_cuts=cw, alt_cuts=ca,
                         kind=kind, near=near))
    rows.sort(key=lambda r: (r["near"], r["enzyme"]))
    return rows


def digest(enz, seq):
    """Fragment sizes (bp) of a circular-free digest."""
    frags = enz.catalyze(Seq(seq))
    return sorted((len(str(f)) for f in frags), reverse=True)


# --------------------------------------------------------------------------
# genome-wide verification
# --------------------------------------------------------------------------
def find_all(haystack, needle):
    hits, i = [], haystack.find(needle)
    while i != -1:
        hits.append(i + 1)
        i = haystack.find(needle, i + 1)
    return hits


def exact_hits(genome, primer):
    out = []
    for chrom, seq in genome.items():
        for p in find_all(seq, primer):
            out.append((chrom, p))
    return out


def one_mismatch_hits(genome, primer):
    hits = []
    for i in range(len(primer)):
        for b in "ACGT":
            if b == primer[i]:
                continue
            q = primer[:i] + b + primer[i + 1:]
            for chrom, seq in genome.items():
                if q in seq:
                    hits.append((chrom, q))
    return hits


def anchor_hits(genome, primer, k):
    """Exact matches of the 3'-terminal k-mer on either strand."""
    sub = primer[-k:]
    return exact_hits(genome, sub) + exact_hits(genome, _rc(sub))


def verify(genome, primers, anchors=(12, 15, 18)):
    """Genome-wide report for a dict {name: sequence}."""
    rep = {}
    for name, p in primers.items():
        rep[name] = {
            "len": len(p), "tm": tm(p), "gc": gc(p),
            "exact": exact_hits(genome, p),
            "exact_rc": exact_hits(genome, _rc(p)),
            "mm1": one_mismatch_hits(genome, p),
            "anchors": {str(k): len(anchor_hits(genome, p, k)) for k in anchors if k <= len(p)},
        }
    return rep


# --------------------------------------------------------------------------
# reporting
# --------------------------------------------------------------------------
def fmt_hits(hits, limit=4):
    if not hits:
        return "0"
    s = "; ".join("%s:%d" % h for h in hits[:limit])
    return str(len(hits)) + " [" + s + (" ..." if len(hits) > limit else "") + "]"


def print_report(rep, stream=sys.stdout):
    for name, d in rep.items():
        print("%-14s %2d nt  Tm %.1f  GC %.1f%%  exact %s  mm1 %s  anchors %s"
              % (name, d["len"], d["tm"], d["gc"], fmt_hits(d["exact"]),
                 fmt_hits(d["mm1"]), d["anchors"]), file=stream)


# --------------------------------------------------------------------------
# Gibson assembly
# --------------------------------------------------------------------------
# recognition site, bases before the top-strand cut
ENZYMES = {
    "EcoRI": ("GAATTC", 1), "XbaI": ("TCTAGA", 1), "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1), "SalI": ("GTCGAC", 1), "XhoI": ("CTCGAG", 1),
    "SpeI": ("ACTAGT", 1), "NheI": ("GCTAGC", 1), "AgeI": ("ACCGGT", 1),
    "MluI": ("ACGCGT", 1), "KpnI": ("GGTACC", 5), "SacI": ("GAGCTC", 5),
    "PstI": ("CTGCAG", 5), "NotI": ("GCGGCCGC", 2), "SmaI": ("CCCGGG", 3),
    "EcoRV": ("GATATC", 3), "HpaI": ("GTTAAC", 3), "ScaI": ("AGTACT", 3),
}


def read_sequence_file(path):
    """Uppercase calculation copy only. Preserve the input file for native annotation."""
    with open(path, "rb") as stream:
        data = stream.read()
    if str(path).lower().endswith(".dna") or data.startswith(b"\x09\x00\x00\x00\x0eSnapGene"):
        from Bio import SeqIO
        record = SeqIO.read(io.BytesIO(data), "snapgene")
        if not record.seq:
            raise ValueError(f"no DNA sequence in {path}")
        return str(record.seq).upper()
    text = data.decode("utf-8", "replace")
    if text.lstrip().startswith("LOCUS"):
        from Bio import SeqIO
        seq = str(SeqIO.read(path, "genbank").seq).upper()
        if not seq:
            raise ValueError("no sequence in " + path)
        return seq
    if text.lstrip().startswith(">"):
        text = "".join(line for line in text.splitlines() if not line.startswith(">"))
    seq = "".join(ch for ch in text.upper() if ch in "ACGTN")
    if not seq:
        raise ValueError("no sequence in " + path)
    return seq


def enzyme_cut_index(seq, enzyme):
    """0-based index of the first base AFTER the top-strand cut (single-site enzymes)."""
    if enzyme not in ENZYMES:
        raise KeyError("unknown enzyme %s (known: %s)" % (enzyme, ", ".join(sorted(ENZYMES))))
    site, off = ENZYMES[enzyme]
    pos = [m.start() for m in re.finditer("(?=%s)" % site, seq)]
    if len(pos) != 1:
        raise ValueError("%s has %d sites (need exactly 1)" % (enzyme, len(pos)))
    return pos[0] + off


def choose_arm(vec, cut_index, side, arm_min=20, arm_max=40, tm_target=58.0,
               gc_range=(35.0, 65.0)):
    """Size one homology arm by its own Tm/GC - arms need not be equal."""
    last = None
    for L in range(arm_min, arm_max + 1):
        arm = vec[cut_index - L:cut_index] if side == "left" else vec[cut_index:cut_index + L]
        if len(arm) < L:
            break
        t, g = tm(arm), gc(arm)
        last = dict(seq=arm, L=L, tm=t, gc=g, side=side, ok=False)
        if t >= tm_target and gc_range[0] <= g <= gc_range[1]:
            last["ok"] = True
            return last
    if last is None:
        raise ValueError("cannot build the %s arm" % side)
    last["warn"] = "arm hit arm_max without reaching Tm %.1f" % tm_target
    return last


def choose_anneal(ins, from_start=True, lo=20, hi=26, target=60.5):
    best = None
    for L in range(lo, hi + 1):
        p = ins[:L] if from_start else _rc(ins[-L:])
        t, g = tm(p), gc(p)
        cand = dict(seq=p, L=L, tm=t, gc=g,
                    hp=hairpin(p), hd=homodimer(p))
        if best is None or abs(t - target) < abs(best["tm"] - target):
            best = cand
    return best


def gibson_design(vec, ins, cut1, cut2, arm_min=20, arm_max=40, arm_tm=58.0,
                  arm_gc=(35.0, 65.0), anneal_lo=20, anneal_hi=26):
    """Design a 2-fragment Gibson pair.  cut1/cut2 are enzyme names or 0-based cut indices."""
    if isinstance(cut1, str):
        cut1 = enzyme_cut_index(vec, cut1)
    if isinstance(cut2, str):
        cut2 = enzyme_cut_index(vec, cut2)
    if cut1 > cut2:                     # rotate so the insert sits between the cuts
        vec = vec[cut1:] + vec[:cut1]
        cut2 = cut2 - cut1
        cut1 = 0
    left = choose_arm(vec, cut1, "left", arm_min, arm_max, arm_tm, arm_gc)
    right = choose_arm(vec, cut2, "right", arm_min, arm_max, arm_tm, arm_gc)
    fa = choose_anneal(ins, True, anneal_lo, anneal_hi)
    ra = choose_anneal(ins, False, anneal_lo, anneal_hi)
    F = left["seq"] + fa["seq"]
    R = _rc(right["seq"]) + ra["seq"]
    amp = left["seq"] + ins + right["seq"]
    return dict(F=F, R=R, left=left, right=right, fa=fa, ra=ra, amp=amp,
                junctions=dict(left=vec[cut1 - 30:cut1] + ins[:30],
                               right=ins[-30:] + vec[cut2:cut2 + 30]),
                product=len(amp), assembly=len(vec) - (cut2 - cut1) + len(ins))
