# primer-gen

A Codex skill for reproducible PCR, RT-qPCR, mutation-genotyping, transgene-detection, and Gibson assembly primer design.

`primer-gen` combines `primer3` thermodynamic design with local sequence checks and whole-genome specificity scans. It is designed for coordinate-aware work: every primer is checked against the intended template and, when requested, against a downloaded reference genome.

## Features

- RT-qPCR primers with exon-junction selection and an amplicon-size window.
- Standard and long-range genomic PCR.
- Input-driven mutation genotyping, including flanking Sanger, RFLP, dCAPS, and allele-specific PCR workflows.
- Transgene detection and insertion-site mapping strategies.
- Gibson assembly primer and homology-arm design with per-arm Tm/GC sizing.
- GenBank output with primers stored as `primer_bind` FEATURES.
- Figure-gen-compatible assay schematics.

## Requirements

- Python 3.9 or newer.
- Core packages: `primer3-py`, `biopython`, and `requests`.
- Optional figure rendering: `matplotlib` plus the separate `figure-gen` skill.

Install dependencies:

```bash
python -m pip install -r requirements.txt
```

or let the skill check and install the core packages:

```bash
python scripts/bootstrap.py
python scripts/bootstrap.py --install
```

## Install as a Codex skill

Place this repository at:

```text
~/.codex/skills/primer-gen
```

On Windows, copy the repository there. On macOS/Linux, a symlink also works.

The optional figure renderer looks for the `figure-gen` assets under `~/.codex/skills/figure-gen/assets`. Set `FIGURE_GEN_DIR` if that skill is installed elsewhere.

## Quick start

List the preconfigured species and cache status:

```bash
python scripts/design_cli.py genomes --list
```

Download a reference genome only when a specificity scan needs it:

```bash
python scripts/design_cli.py genomes --install dmel,mmus
```

Design an RT-qPCR pair across an exon junction:

```bash
python scripts/design_cli.py qpcr \
  --genome dm6 --chrom chr2L --strand - \
  --exons <exon1>,<exon2>,<exon3> \
  --junction auto --size 140-160
```

Design a genomic amplicon:

```bash
python scripts/design_cli.py pcr \
  --genome dm6 --chrom chr2L \
  --window <start-end> --size 140-160
```

Build and verify a GenBank record from an authoritative primer table:

```bash
python scripts/genbank.py build --in product.fasta --out product.gb \
  --circular --primers-file primers.tsv
python scripts/genbank.py check --in product.gb --primers-file primers.tsv
```

## Genome cache

No whole-genome files are included in this repository. Genomes are downloaded on demand and cached in:

1. `$PRIMER_CACHE`, if set;
2. `~/.cache/primer-gen`, otherwise;
3. `./.primer-cache`, as a final fallback.

## Repository layout

```text
SKILL.md                 Codex skill instructions
assets/species.json      Species and assembly registry
references/              Workflow, verification, Gibson, GenBank, and source notes
scripts/                 Primer design, verification, GenBank, and figure helpers
requirements.txt         Core and optional Python packages
```

## Scope and limitations

- Designs are in silico. Wet-lab validation, melt curves, negative controls, and genotyping controls remain required.
- Population variants and strain-specific polymorphisms may not be represented by a single reference assembly.
- Inspect and validate every primer table and GenBank feature before ordering or cloning.
- No reference genomes or private datasets are bundled.