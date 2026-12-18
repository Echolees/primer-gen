# Gibson assembly (2 fragments)

## The rule: size each arm on its own, not by symmetry

Homology arms do **not** have to be the same length. NEB's Gibson product page states the method
works with "DNA with **varied overlaps (15-80 bp)**". Equal arms are a design-tool default
(many design tools fill one number into every junction), not a requirement.

Size each arm by its own thermodynamics:

1. start at `arm_min` (default 20 bp; below ~15-20 bp annealing is unreliable);
2. extend that arm one base at a time until **its** Tm >= `arm_tm` (default 59 C (~60, the practical floor is 55)) **and**
   its GC is inside `arm_gc` (default 35-65 %);
3. stop at `arm_max` (default 40 bp) and warn if the target was not reached - that arm is AT-rich
   and may need a different junction or a longer overlap;
4. allow the two arms to end up different lengths; report both.

Above ~40 bp there is no efficiency gain, and AT-rich sequence accumulates (a 40 bp arm can drop to
35 % GC), so longer is not better by default.

## Command

```
design_cli.py gibson --vector vector.dna --insert insert.fasta --cut1 EcoRI --cut2 XbaI \
    [--arm-min 20] [--arm-max 40] [--arm-tm 59] [--arm-gc 35-65] [--json out.json]
```

- accepts SnapGene DNA, GenBank, FASTA or plain sequence inputs;
- `--cut1/--cut2` are enzyme names (single-site) or 0-based cut indices;
- the insert is placed on the vector's top strand between the two cuts (cut1 upstream);
- prints the two arms with Tm/GC, the annealing parts, the final primers (arms lowercase), the
  product size, the assembly size and both junction sequences.

## Final plasmid

Check the actual cut boundaries and any restored bases on the reconstructed product.
Use the supplied final construct as the source for [native primer annotation](snapgene.md).
Keep a digested backbone or individual donor separate from that final map. The Gibson
command uses uppercase working strings for calculation. Retain the untouched source
file for the annotation step, including when the calculation started from another format.

## Annealing part
20-26 nt at the insert ends, Tm ~60 C, 3' end with a GC anchor; keep it free of homopolymers and of
self/cross dimers (checked by the script).

## Checks before ordering
- each arm occurs once in the vector; each annealing part once in the insert;
- the junctions read cleanly (no stop codon introduced by the vector side if the insert is a CDS);
- the insert's internal restriction sites survive assembly - say so, because they change the
  screening digest (e.g. an internal EcoRI site survives when the vector's EcoRI site is destroyed).

## Reaction (2 fragments)
- 2x HiFi/Gibson master mix 10 uL, vector 50 ng, insert at a 2:1 molar ratio, water to 20 uL;
- 50 C for 20-60 min, then 2 uL into 50 uL competent cells.

## DpnI is conditional, not mandatory
- template = gBlock / purified PCR product -> no DpnI;
- template = plasmid with a **different** selection marker -> no DpnI (carryover cannot grow);
- template = plasmid with the **same** marker -> DpnI (or at least gel-purify the PCR product):
  ~1 ng of supercoiled template carried into the transformation gives 10^3-10^4 background colonies.
  DpnI only cuts dam-methylated DNA, so it does nothing to a PCR product or a dam- template.



## Multi-fragment assemblies: balance every junction

Each overlap is sized by its own Tm, and the target is that **all junctions land in 58-62 C**:

| junction | typical length | why |
|---|---|---|
| vector arm (restriction-cut side) | 25 bp GC-balanced, 35-40 bp if AT-rich | counted from the cut |
| designed linker / tag | 15-18 bp | GC-rich, short is enough |
| fragment-fragment (SOE) | 20 bp | shared terminal sequence |

Worked example (5.6 kb vector + 3 inserts, four junctions): 25 / 17 / 20 / 35 bp gave
61.8 / 61.4 / 60.0 / 61.6 C. A GC-72% linker at 25 bp gave 72.6 C - too strong; 17 bp fixed it.

## Codon-optimized linkers: re-check for repeats

When a linker/tag may be codon-optimized (same protein):

1. enumerate codons with the host's usage table (e.g. D. melanogaster: Gly GGC>GGT>GGA>GGG,
   Ser AGC>TCG~TCC>TCT>AGT>TCA);
2. drop candidates with a repeated 6-mer, adjacent identical codons, homopolymers >= 6, or a new
   restriction site;
3. keep GC in the 55-78 % band and the downstream overlap Tm near 60;
4. assert the translation is unchanged and report exactly which bases differ from the source.

An all-preferred-codon GS linker reaches 93 % GC and forces a 15 bp overlap at Tm 68 - prefer the
mixed-codon variant (76-77 % GC, unique 6-mers) instead.
