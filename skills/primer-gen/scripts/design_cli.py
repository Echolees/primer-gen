#!/usr/bin/env python
"""CLI for the primer-design skill.

Examples
--------
fetch a region:
  python design_cli.py fetch --genome dm6 --chrom chr2L --start 6477082 --end 6482675 --out region.fa

build a transcript and show junctions:
  python design_cli.py tx --genome dm6 --chrom chr2L --strand - --exons 6477182-6477897,6477971-6479062,6480034-6480101,6480324-6480575

RT-qPCR across a junction (140-160 bp):
  python design_cli.py qpcr --genome dm6 --chrom chr2L --strand - \
      --exons ... --junction auto --size 140-160

long-range genomic PCR:
  python design_cli.py pcr --genome dm6 --chrom chr2L --window 6477082-6482675 --size 3000-3130

RFLP scan for a delins:
  python design_cli.py enzymes --genome dm6 --chrom chr2L --lesion 4994651-4994655 --alt CTGG --radius 120

genome-wide verification:
  python design_cli.py verify --genome dm6 --primers qF=GCCAAGGATGTTGCCAAGC,qR=CCATCACAGACAGAGCTCCG
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import primertools as pt


def parse_range(text):
    a, b = text.replace("..", "-").split("-")
    return int(a), int(b)


def parse_exons(text):
    return [parse_range(x) for x in text.split(",") if x.strip()]


def load_genome(args):
    path = args.genome_file or pt.ensure_genome(args.genome, cache=args.cache)
    return pt.read_fasta(path)


def region(genome, chrom, a, b):
    return genome[chrom][a - 1:b]


def main(argv=None):
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--genome", default="dm6")
    common.add_argument("--cache", default=None)
    common.add_argument("--genome-file", default=None)
    common.add_argument("--json", default=None, help="write machine-readable output here")
    ap = argparse.ArgumentParser(description="primer design / verification toolkit")
    sub = ap.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch", parents=[common], help="download a plus-strand region")
    f.add_argument("--chrom", required=True)
    f.add_argument("--start", type=int, required=True)
    f.add_argument("--end", type=int, required=True)
    f.add_argument("--out", required=True)

    t = sub.add_parser("tx", parents=[common], help="build a spliced transcript")
    t.add_argument("--chrom", required=True)
    t.add_argument("--strand", choices=["+", "-"], required=True)
    t.add_argument("--exons", required=True)
    t.add_argument("--out", default=None)

    q = sub.add_parser("qpcr", parents=[common], help="design RT-qPCR primers across an exon junction")
    q.add_argument("--chrom", required=True)
    q.add_argument("--strand", choices=["+", "-"], required=True)
    q.add_argument("--exons", required=True)
    q.add_argument("--junction", default="auto", help="0-based transcript index or 'auto'")
    q.add_argument("--size", default="140-160")
    q.add_argument("--top", type=int, default=6)

    p = sub.add_parser("pcr", parents=[common], help="design a plain / long-range PCR pair")
    p.add_argument("--chrom", required=True)
    p.add_argument("--window", required=True, help="the product must lie inside this 1-based interval")
    p.add_argument("--size", default="150-400")
    p.add_argument("--tm", default="58.5-61.5")
    p.add_argument("--gc", default="40-60")
    p.add_argument("--top", type=int, default=6)

    e = sub.add_parser("enzymes", parents=[common], help="scan restriction enzymes that distinguish two alleles")
    e.add_argument("--chrom", required=True)
    e.add_argument("--lesion", required=True, help="1-based inclusive interval that changes")
    e.add_argument("--alt", required=True, help="replacement sequence ('' for a pure deletion)")
    e.add_argument("--radius", type=int, default=120)
    e.add_argument("--mismatch", default="", help="comma list of i:base substitutions applied to the mutant sequence")

    gb = sub.add_parser("gibson", parents=[common], help="2-fragment Gibson primers with per-arm Tm/GC sizing")
    gb.add_argument("--vector", required=True, help="vector SnapGene .dna / GenBank / FASTA / plain sequence")
    gb.add_argument("--insert", required=True, help="insert SnapGene .dna / GenBank / FASTA / plain sequence")
    gb.add_argument("--cut1", required=True, help="upstream enzyme name or 0-based cut index")
    gb.add_argument("--cut2", required=True, help="downstream enzyme name or 0-based cut index")
    gb.add_argument("--arm-min", type=int, default=20)
    gb.add_argument("--arm-max", type=int, default=40)
    gb.add_argument("--arm-tm", type=float, default=59.0)
    gb.add_argument("--arm-gc", default="35-65")

    gs = sub.add_parser("genomes", parents=[common], help="list or install preconfigured species genomes")
    gs.add_argument("--list", action="store_true", help="show the registry and cache status")
    gs.add_argument("--install", default="", help="comma list, e.g. dmel,mmus")

    g = sub.add_parser("sanger", parents=[common], help="flanking amplicon for Sanger sequencing (unknown lesion)")
    g.add_argument("--chrom", required=True)
    g.add_argument("--center", type=int, required=True, help="1-based coordinate of the lesion / region of interest")
    g.add_argument("--size", default="400-700")
    g.add_argument("--max-dist", type=int, default=500, help="max distance from --center to either primer")

    v = sub.add_parser("verify", parents=[common], help="genome-wide exact / 1-mismatch / 3'-anchor scan")
    v.add_argument("--primers", required=True, help="name=SEQ,name2=SEQ2")
    v.add_argument("--anchors", default="12,15,18")

    a = ap.parse_args(argv)

    if a.cmd == "gibson":
        vec = pt.read_sequence_file(a.vector)
        ins = pt.read_sequence_file(a.insert)
        cut1 = pt.enzyme_cut_index(vec, a.cut1) if not a.cut1.isdigit() else int(a.cut1)
        cut2 = pt.enzyme_cut_index(vec, a.cut2) if not a.cut2.isdigit() else int(a.cut2)
        r = pt.gibson_design(vec, ins, cut1, cut2, arm_min=a.arm_min, arm_max=a.arm_max,
                             arm_tm=a.arm_tm, arm_gc=parse_range(a.arm_gc))
        print("vector %d bp | insert %d bp | product %d bp | assembly %d bp" %
              (len(vec), len(ins), r["product"], r["assembly"]))
        for side in ("left", "right"):
            arm = r[side]
            print("  %-5s arm %2d bp  Tm %5.1f  GC %4.1f%%  %s %s" %
                  (side, arm["L"], arm["tm"], arm["gc"], arm["seq"],
                   ("[WARN] " + arm["warn"]) if "warn" in arm else ""))
        print("  anneal F %2d nt Tm %.1f GC %.0f%% | R %2d nt Tm %.1f GC %.0f%%" %
              (r["fa"]["L"], r["fa"]["tm"], r["fa"]["gc"], r["ra"]["L"], r["ra"]["tm"], r["ra"]["gc"]))
        print("\nF: %s%s" % (r["left"]["seq"].lower(), r["fa"]["seq"]))
        print("R: %s%s" % (pt._rc(r["right"]["seq"]).lower(), r["ra"]["seq"]))
        print("\nleft junction : %s" % r["junctions"]["left"])
        print("right junction: %s" % r["junctions"]["right"])
        if a.json:
            json.dump(r, open(a.json, "w"), indent=1)
        return

    if a.cmd == "genomes":
        reg = pt.load_species()
        if a.install:
            for name in [x.strip() for x in a.install.split(",") if x.strip()]:
                gid = pt.resolve_genome(name)
                print("installing %s ..." % gid, flush=True)
                path = pt.ensure_genome(gid)
                print("  -> %s  (%.0f MB)" % (path, os.path.getsize(path) / 1e6), flush=True)
            return
        print("%-6s %-26s %-20s %-7s %-8s %s" %
              ("key", "organism", "assembly", "ucsc", "taxid", "cached"))
        for k, v in reg.items():
            hit = pt.cached_genome(v["ucsc"])
            print("%-6s %-26s %-20s %-7s %-8s %s" %
                  (k, v["organism"], v["assembly"], v["ucsc"], v["taxid"],
                   hit if hit else "no (%.0f MB download)" % v["download_mb"]))
        print("\ninstall: design_cli.py genomes --install dmel,mmus")
        return

    if a.cmd == "fetch":
        seq = pt.fetch_region(a.genome, a.chrom, a.start, a.end)
        with open(a.out, "w") as fh:
            fh.write(">%s:%d-%d\n" % (a.chrom, a.start, a.end))
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
        print("wrote %s (%d bp)" % (a.out, len(seq)))
        return

    if a.cmd == "tx":
        genome = load_genome(a)
        tx, t2g = pt.build_transcript(genome, a.chrom, parse_exons(a.exons), a.strand)
        js = pt.junctions(parse_exons(a.exons), a.strand)
        print("transcript %d bp, junctions (0-based): %s" % (len(tx), js))
        if a.out:
            with open(a.out, "w") as fh:
                fh.write(">tx\n")
                for i in range(0, len(tx), 60):
                    fh.write(tx[i:i + 60] + "\n")
        if a.json:
            json.dump({"len": len(tx), "junctions": js, "seq": tx}, open(a.json, "w"))
        return

    if a.cmd == "qpcr":
        genome = load_genome(a)
        exons = parse_exons(a.exons)
        tx, t2g = pt.build_transcript(genome, a.chrom, exons, a.strand)
        js = pt.junctions(exons, a.strand)
        targets = js if a.junction == "auto" else [int(a.junction)]
        size = parse_range(a.size)
        rows = []
        for j in targets:
            rows += pt.design_qpcr(tx, j, size=size, top=a.top)
        for r in rows:
            r["amplicon"] = tx[r["pos"][0] - 1:r["pos"][1]]
        print("%-4s %-24s %-24s %5s  %-11s %-9s %s" %
              ("span", "F", "R", "size", "Tm", "GC", "dimer"))
        for r in rows:
            print("%-4s %-24s %-24s %5d  %5.1f/%-5.1f %4.0f/%-4.0f xd=%.1f hp=%.1f" %
                  (r["span"], r["F"], r["R"], r["size"], r["tmF"], r["tmR"],
                   r["gcF"], r["gcR"], r["xd"], r["hp"]))
        if a.json:
            json.dump(rows, open(a.json, "w"), indent=1)
        return

    if a.cmd == "pcr":
        genome = load_genome(a)
        lo, hi = parse_range(a.window)
        tmpl = region(genome, a.chrom, lo, hi)
        rows = pt.design_pcr(tmpl, size=parse_range(a.size), tm_range=parse_range(a.tm),
                             gc_range=parse_range(a.gc), top=a.top)
        for r in rows:
            r["F_pos"] = (r["f5"] + lo - 1, r["f3"] + lo - 1)
            r["R_pos"] = (r["r5"] + lo - 1, r["r3"] + lo - 1)
        print("%-24s %-24s %5s %-11s %-9s" % ("F", "R", "size", "Tm", "GC"))
        for r in rows:
            print("%-24s %-24s %5d %5.1f/%-5.1f %4.0f/%-4.0f  F %d-%d  R %d-%d" %
                  (r["F"], r["R"], r["size"], r["tmF"], r["tmR"], r["gcF"], r["gcR"],
                   r["F_pos"][0], r["F_pos"][1], r["R_pos"][0], r["R_pos"][1]))
        if a.json:
            json.dump(rows, open(a.json, "w"), indent=1)
        return

    if a.cmd == "enzymes":
        genome = load_genome(a)
        le, lr = parse_range(a.lesion)
        wt = region(genome, a.chrom, max(1, le - a.radius), lr + a.radius)
        off = le - max(1, le - a.radius)
        alt = wt[:off] + a.alt + wt[off + (lr - le + 1):]
        if a.mismatch:
            alt = list(alt)
            for item in a.mismatch.split(","):
                i, b = item.split(":")
                alt[off + int(i)] = b
            alt = "".join(alt)
        rows = pt.scan_enzymes(wt, alt)
        print("%-12s %-10s %-16s %-16s %s" % ("enzyme", "site", "WT cuts", "ALT cuts", "kind"))
        mid = a.radius + (lr - le) // 2
        for r in rows[:40]:
            wc = [c for c in r["wt_cuts"] if abs(c - mid) < 40]
            ac = [c for c in r["alt_cuts"] if abs(c - mid) < 40]
            print("%-12s %-10s %-14s %-14s %s" % (r["enzyme"], r["site"], wc, ac, r["kind"]))
        if a.json:
            json.dump({"wt": wt, "alt": alt, "rows": rows}, open(a.json, "w"), indent=1)
        return

    if a.cmd == "sanger":
        genome = load_genome(a)
        c = a.center
        pad = a.max_dist + 400
        lo, hi = max(1, c - pad), c + pad
        tmpl = region(genome, a.chrom, lo, hi)
        rows = pt.design_pcr(tmpl, size=parse_range(a.size), tm_range=(58, 62),
                             gc_range=(40, 60), top=20)
        keep = []
        for r in rows:
            f3 = lo + r["f3"] - 1
            r5 = lo + r["r5"] - 1
            if abs(f3 - c) <= a.max_dist and abs(r5 - c) <= a.max_dist:
                r["f3g"], r["r5g"] = f3, r5
                keep.append(r)
        print("%-24s %-24s %5s %-11s F3 %-10s R5" % ("F", "R", "size", "Tm", ""))
        for r in keep[:6]:
            print("%-24s %-24s %5d %5.1f/%-5.1f %s:%d %s:%d" %
                  (r["F"], r["R"], r["size"], r["tmF"], r["tmR"],
                   a.chrom, r["f3g"], a.chrom, r["r5g"]))
        if not keep:
            print("no pair within --max-dist; increase it or widen --size")
        if a.json:
            json.dump(keep, open(a.json, "w"), indent=1)
        return

    if a.cmd == "verify":
        genome = load_genome(a)
        primers = {}
        for item in a.primers.split(","):
            if not item.strip():
                continue
            name, seq = item.split("=", 1)
            primers[name] = seq.strip().upper()
        rep = pt.verify(genome, primers, anchors=[int(x) for x in a.anchors.split(",")])
        pt.print_report(rep)
        if a.json:
            json.dump(rep, open(a.json, "w"), indent=1)
        return


if __name__ == "__main__":
    main()
