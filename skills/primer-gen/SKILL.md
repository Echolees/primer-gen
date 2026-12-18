---
name: primer-gen
description: Design and verify PCR, RT-qPCR, genotyping, transgene, SOE and Gibson primers. Use for primer specificity, insertion-site strategies, assay schematics and adding primers to a SnapGene .dna copy while preserving original base case, colors, features and existing primers.
---

# primer-gen

For plasmid annotation, follow [SnapGene primer output](references/snapgene.md).
Use the original target `.dna` as the starting point. Deliver a verified
`<stem>_primers.dna` copy and the primer TSV. Do not generate `.gb` maps or intermediates
as part of this workflow. Adding an existing primer list requires the target and the list.

For genomic assays, resolve the transcript or variant, check primer coordinates against the
template and verify specificity against the named genome. Keep these checks separate from
file-format verification.

## Installation and first use

After installing `primer-gen`, run `python scripts/check_figure_gen.py` from the
installed skill directory. If installation only copied the files, run it on first
use. The bootstrap commands below already include this check.

If the check prints a notice, tell the user in their language that `primer-gen`
uses [figure-gen](https://github.com/Echolees/figure-gen) to draw assay diagrams.
Include the repository URL and the install path `skills/figure-gen`. Continue
with non-plotting tasks. If the check is silent, skip the dependency reminder.

For diagram export, install Matplotlib and NumPy in the plotting interpreter
and keep the current `figure-gen` skill alongside this skill. The renderer checks
`FIGURE_GEN_ASSETS` first, then the legacy `FIGURE_GEN_DIR` override. With neither
set it looks for a sibling installation or uses `CODEX_HOME` (default `~/.codex`).
Diagram JSON is UTF-8 with an optional BOM.

```bash
python scripts/bootstrap.py            # report missing packages
python scripts/bootstrap.py --install  # pip-install primer3-py / biopython / requests
```

Nothing heavy ships with this skill: packages are checked (and installed) on first use, and a whole
genome is downloaded only when a specificity scan actually needs it.

## Settle these before designing

1. **Species + assembly** (e.g. *D. melanogaster* dm6, human GRCh38, mouse GRCm39). Never assume.
2. **Target**: gene/transcript ID, or the variant with its coordinates and the alternate sequence.
3. **Assay type**: qPCR, genotyping, long-range genomic amplification, or insertion-site mapping.
4. **Amplicon constraint** (qPCR often 80-200 bp; the user may fix it, e.g. 140-160 bp) and
   **template** (cDNA vs gDNA).

**Genotyping is input-driven.** The mutation type is usually unknown when the request arrives, so
the assay is derived from what the user can supply, not from a fixed list of mutation classes:
allele/transgene ID, coordinates + alternate sequence, construct map, sequencing result, or only a
phenotype. Collect those inputs before choosing a chemistry. If no molecular information exists,
default to a flanking PCR + Sanger (`design_cli.py sanger`) rather than guessing a type. Never
design against a lesion you have not established.

## Workflow

```
python scripts/design_cli.py genomes  --list                # preconfigured species + cache status
python scripts/design_cli.py genomes  --install dmel,mmus   # fetch whole genomes once
python scripts/design_cli.py tx       --genome <asm> --chrom <chr> --strand <+/- > --exons a-b,c-d,...
python scripts/design_cli.py qpcr     ... --junction <i|auto> --size 140-160
python scripts/design_cli.py pcr      ... --window <start-end> --size 3000-3130
python scripts/design_cli.py sanger   ... --center <pos> --size 400-700
python scripts/design_cli.py gibson   --vector vector.dna --insert insert.fasta --cut1 EcoRI --cut2 XbaI
python scripts/snapgene_primers.py add   --in target.dna --out target_primers.dna --primers-file primers.tsv
python scripts/snapgene_primers.py check --in target.dna --out target_primers.dna --primers-file primers.tsv
python scripts/design_cli.py enzymes  ... --lesion <a-b> --alt <SEQ> --radius 120
python scripts/design_cli.py verify   --primers qF=...,qR=...
python scripts/assay_figure.py --spec spec.json --out figures/<name>
```

Run genome specificity checks with the genome cached locally (`--genome-file`, or let the script download
`bigZips/<asm>.fa.gz` once). Verification must be local - see the queue caveat in
`references/sources.md`.

**Species registry** (`assets/species.json`): `dmel` = *D. melanogaster* dm6/BDGP6 and `mmus` =
*M. musculus* mm39/GRCm39 - metadata only, no genome ships with the skill. Aliases resolve
automatically (`fly`, `drosophila`, `mouse`, `GRCm39`, `mm10`...). Genomes are downloaded on demand
by `genomes --install` into `$PRIMER_CACHE`, else `~/.cache/primer-gen`, else `./.primer-cache`.
Region design needs no full genome - only the specificity scan does.

## Non-negotiables

1. **Assert, don't trust.** After design, check `template.startswith(F)` and
   `template.endswith(revcomp(R))`; if either fails the coordinates are wrong.
2. **Genome-wide check every primer**: exact matches, 1-mismatch matches, and 3'-terminal
   12/15/18-mer anchoring. Report counts and coordinates.
3. **Junction-spanning primers must have 0 genomic hits** (exact and 1-mismatch). That is the
   proof that gDNA cannot amplify; state it explicitly.
4. **Check both strands / both transcripts** when the gene is on the minus strand or has isoforms.
5. **Say what was not checked** - population SNPs, wet-lab validation, balancer-specific sequence.
6. **Figures go through the figure-gen style**: `scripts/assay_figure.py` (mm canvas, 0.5 pt strokes,
   Arial 8/10 pt, palette from `figure_gen_palette`). Never hand-roll a styled figure.

## Mode guides

| task | read |
|---|---|
| genotyping: collect inputs, unknown-lesion fallback, RFLP / dCAPS / AS-PCR | [references/workflows.md](references/workflows.md) |
| transgene with unknown insertion site, iPCR site mapping | [references/workflows.md](references/workflows.md) |
| Gibson assembly: per-arm Tm/GC sizing (equal arms are not required) | [references/gibson.md](references/gibson.md) |
| SnapGene primer annotation, preservation of case and colors, full-product placement and readback | [references/snapgene.md](references/snapgene.md) |
| long-range genomic amplicon, split fragments | [references/workflows.md](references/workflows.md) |
| RT-qPCR: junction spanning, size window, efficiency criteria | [references/workflows.md](references/workflows.md) |
| acceptance criteria and reporting checklist | [references/verification.md](references/verification.md) |
| endpoints, rate limits, CAPTCHA/queue traps | [references/sources.md](references/sources.md) |

## Pitfalls that actually bite

- **NAS and locked files.** Make a local, byte-verified copy when accessible. If the source
  remains unreadable, explain the access problem. Never reconstruct a file from a screenshot.
- **A 1-2 bp net change cannot be sized on a gel.** For delins/indels, scan all enzymes for a
  site gain/loss first (`enzymes`); the inserted bases plus one adjacent reference base often
  create a site (e.g. `CTGG` insertion after a `C` gives `CCTGG` = CCWGG/CCNGG).
- **Poly-A/T at the requested boundary** makes primer3 return nothing; either shift a few bp or
  relax `PRIMER_MAX_POLY_X`, and say which compromise you took.
- **primer3 returning zero pairs** usually means over-tight Tm/GC or an excluded region that eats
  the target; fall back to the brute-force scan in `primertools.design_qpcr` and report the
  relaxed constraint.
- **`PRIMER_RIGHT` is not the 5' end**; let the script's coordinates stand and assert against the
  template instead of re-deriving indices by hand.
- **The primer table comes first.** Use a verified TSV with each complete 5' to 3' oligo.
  Match every ordered base on the final construct, including tails. Preserve original case
  on both strands. Record tail lengths and first-PCR cores separately from case.
- **Balance every junction of a multi-fragment assembly.** Size each overlap by its own Tm so all
  junctions land in 58-62 C (a GC-rich linker may need 15-18 bp, an AT-rich vector arm 35-40 bp).
- **If a region may be codon-optimized** (linker, tag, or a CDS the user allows to change): keep the
  protein identical, then re-check the new DNA for repeats - no repeated 6-mer, no tandem identical
  codons, no new restriction sites - and report which bases changed.
- **The rebuilt sequence must equal the source exactly.** Never drop bases at a restriction cut:
  carry the cut-site remnants on the Gibson-arm primer tails, then assert product equals source
  before delivery. A 9 bp deletion is a failed build, not a design choice.
- **Deliver native primers on the assembled product.** For SOE, Gibson and ligation, use the
  supplied final construct `.dna` after sequence reconstruction agrees. Only change the primer
  packet. Verify every other packet byte for byte, including base case, colors and features.
  A missing target or a failed check must never trigger an automatic format conversion.
- **Gibson homology arms are sized per arm** by Tm/GC (start 20 bp, extend until Tm >= 60 C and GC
  35-65 %, cap 40 bp). Never force both ends to the same length; report each arm's Tm.
- **Deletion coordinates on a minus-strand gene**: "upstream" is the larger coordinate. Build the
  transcript and verify with a start codon / known exon before trusting any offset.

## Output

For native annotation, deliver the checked `.dna` copy and the authoritative TSV. State how many
primers were added and how many already existed, and disclose any unverified assumptions.
Apply the following design outputs when designing an assay.

Deliver: primer table (name, sequence, length, Tm, GC, template position, genomic position, role),
the amplicon (sequence + size), the verification table, and the figure. State limitations and the
wet-lab validation steps the user still owes (melt curve, standard curve, NTC, -RT, gDNA control).
