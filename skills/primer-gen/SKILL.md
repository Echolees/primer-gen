---
name: primer-gen
description: Design and in-silico verify PCR, RT-qPCR, mutation-genotyping and transgene-detection primers with primer3 for a user-named species and genome build, then render the assay schematic in the figure-gen house style. Use when the user asks for primers, asks how to genotype an allele/transgene, asks for an insertion-site strategy, or asks to check primer specificity.
---

# primer-gen

Primer design is coordinate work first and sequence work second. Every primer set in this skill is
derived from a resolved transcript/variant model, asserted against the template, and verified
against the whole genome before it is reported.

## First use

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
python scripts/design_cli.py gibson   ... --vector vGenBank record --insert iGenBank record --cut1 EcoRI --cut2 XbaI
python scripts/genbank.py build      --in product.fasta --out product.gb --circular --feature "CDS:1-1563:+:CDS" --primers-file primers.tsv
python scripts/genbank.py check      --in product.gb --primers-file primers.tsv
python scripts/genbank.py list       --in product.gb --out primers.txt
python scripts/design_cli.py enzymes  ... --lesion <a-b> --alt <SEQ> --radius 120
python scripts/design_cli.py verify   --primers qF=...,qR=...
python scripts/assay_figure.py --spec spec.json --out figures/<name>
```

Always run with the genome cached locally (`--genome-file`, or let the script download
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
| GenBank output: features are the only annotation type; primers are primer_bind features; assemblies annotate the final product | [references/genbank.md](references/genbank.md) |
| long-range genomic amplicon, split fragments | [references/workflows.md](references/workflows.md) |
| RT-qPCR: junction spanning, size window, efficiency criteria | [references/workflows.md](references/workflows.md) |
| acceptance criteria and reporting checklist | [references/verification.md](references/verification.md) |
| endpoints, rate limits, CAPTCHA/queue traps | [references/sources.md](references/sources.md) |

## Pitfalls that actually bite

- **A file held open by another process, or copied from a NAS with foreign ACLs, cannot be read**
  (`Access is denied` even for `ReadAllBytes`). Ask the user to copy it into the workspace; never
  reconstruct a sequence from a screenshot or memory.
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
- **The primer table comes first.** Compute the sequences, write them to a text/TSV table
  (`name<TAB>sequence`), and treat that table as the authoritative record. Build the GenBank record from it
  (`genbank.py build --primers-file`) and verify the file against it (`genbank.py check`).
  Never derive the table from the GenBank record - the table is what the user checks the map against.
- **Balance every junction of a multi-fragment assembly.** Size each overlap by its own Tm so all
  junctions land in 58-62 C (a GC-rich linker may need 15-18 bp, an AT-rich vector arm 35-40 bp).
- **If a region may be codon-optimized** (linker, tag, or a CDS the user allows to change): keep the
  protein identical, then re-check the new DNA for repeats - no repeated 6-mer, no tandem identical
  codons, no new restriction sites - and report which bases changed.
- **The rebuilt sequence must equal the source exactly.** Never drop bases at a restriction cut:
  carry the cut-site remnants on the Gibson-arm primer tails, then assert product equals source
  before delivery. A 9 bp deletion is a failed build, not a design choice.
- **Deliver GenBank (.gb) - it is the only output format.** A GenBank record has exactly one
  structured annotation mechanism, the FEATURES block (primers are `primer_bind` features); there is
  no separate primer object and no colour field. Keep the original sequence frame (origin and
  numbering) when rebuilding a plasmid, so feature coordinates stay comparable to the source.
- **Deliver primers on the assembled product.** For SOE / Gibson / ligation, the GenBank record handed over
  is the final construct with every primer recorded as a `primer_bind` FEATURE, not just the input fragments.
- **Gibson homology arms are sized per arm** by Tm/GC (start 20 bp, extend until Tm >= 60 C and GC
  35-65 %, cap 40 bp). Never force both ends to the same length; report each arm's Tm.
- **Deletion coordinates on a minus-strand gene**: "upstream" is the larger coordinate. Build the
  transcript and verify with a start codon / known exon before trusting any offset.

## Output

Deliver: primer table (name, sequence, length, Tm, GC, template position, genomic position, role),
the amplicon (sequence + size), the verification table, and the figure. State limitations and the
wet-lab validation steps the user still owes (melt curve, standard curve, NTC, -RT, gDNA control).
