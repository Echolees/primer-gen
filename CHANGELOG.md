# Changelog

## 2026-12-18

- Added an installation check that links to the figure-gen repository only when
  its diagram tools are missing or incomplete.
- Replaced the GenBank output workflow with native primer annotation on a SnapGene DNA copy.
- Preserved original letter case, strand and feature colors, and existing primer entries.
- Added full-length primer placement, explicit coordinates for repeated sites,
  circular origin support and byte-level verification with independent readback.
- Added SnapGene DNA input to Gibson calculations and regression tests using synthetic records.

## 2026-10-21

- Translated the repository README into English.
- Corrected the clone-and-copy installation instructions.
- Documented dependencies, genome-cache precedence, core validation
  requirements, deliverables, and wet-lab limitations in English.
- Confirmed that the repository skill matches the installed `primer-gen`
  skill and retained the existing runtime behavior.

## 2026-10-19 — Initial public repository

- Added the `primer-gen` Codex skill under `skills/primer-gen/`.
- Added primer3-based RT-qPCR, genomic PCR, Sanger, mutation-genotyping, and Gibson workflows.
- Added local exact / 1-mismatch / 3'-anchor specificity checks against on-demand reference genomes.
- Added GenBank construction and validation with primers stored as `primer_bind` FEATURES.
- Added figure-gen-compatible assay schematics.
- Added species registry metadata for Drosophila melanogaster dm6 and Mus musculus mm39.
- Added dependency bootstrap, repository documentation, and MIT licensing.
