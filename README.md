# primer-gen

A Codex skill for PCR, RT-qPCR, genotyping, transgene detection, overlap
extension and Gibson primer design, with native SnapGene primer annotation.

Primer3 provides the thermodynamic scoring, but its output is never accepted
without coordinate checks. Every primer set must:

1. derive from a resolved transcript, variant, or construct model;
2. assert against the exact user-provided template;
3. pass the required genome-wide specificity scan when a local reference is
   available.

All results are in silico and do not replace wet-lab validation.

## Features

- RT-qPCR primers spanning exon-exon junctions, with cDNA/gDNA discrimination.
- Routine and long-range genomic PCR.
- Input-driven genotyping: flanking PCR + Sanger, RFLP, dCAPS, and AS-PCR.
- Transgene detection and inverse-PCR strategies for unknown insertion sites.
- Gibson assembly with per-arm Tm/GC sizing rather than forced equal arm
  lengths.
- Native primer entries on a copy of a completed SnapGene DNA construct.
  The original base case, strand colors, features and existing primers are preserved.
- Assay schematics rendered through the `figure-gen` house style.

## Installation

### Option 1: Codex skill installer

```text
$skill-installer -> install from another repo
repo: Echolees/primer-gen
path: skills/primer-gen
```

The skill is installed at `$CODEX_HOME/skills/primer-gen` (normally
`~/.codex/skills/primer-gen`).

### Option 2: Clone and copy

```powershell
git clone https://github.com/Echolees/primer-gen.git `
  "$env:TEMP\primer-gen"
New-Item -ItemType Directory -Force `
  "$env:USERPROFILE\.codex\skills\primer-gen" | Out-Null
Copy-Item "$env:TEMP\primer-gen\skills\primer-gen\*" `
  "$env:USERPROFILE\.codex\skills\primer-gen" -Recurse -Force
```

The installed directory must be named **`primer-gen`**.

### Option 3: Download the ZIP

Download the repository, then copy `skills/primer-gen` to
`~/.codex/skills/primer-gen`.

## Dependencies

- Python 3.9+
- Core: `primer3-py`, `biopython`, `requests`
- Optional figures: `matplotlib` and the `figure-gen` skill

Install core dependencies:

```powershell
cd skills/primer-gen
python -m pip install -r requirements.txt
```

The skill can also check and install its Python dependencies:

```powershell
python scripts/bootstrap.py
python scripts/bootstrap.py --install
```

`scripts/assay_figure.py` searches for `figure-gen` assets in
`~/.codex/skills/figure-gen/assets` by default. Override the location with:

```powershell
$env:FIGURE_GEN_DIR = 'C:\path\to\figure-gen\assets'
```

## Repository layout

```text
primer-gen/
|-- README.md
|-- CHANGELOG.md
|-- LICENSE
`-- skills/
    `-- primer-gen/
        |-- SKILL.md
        |-- requirements.txt
        |-- agents/
        |-- assets/species.json
        |-- references/
        `-- scripts/
```

The references cover input-driven genotyping, RT-qPCR, long-range PCR,
transgene mapping, Gibson assembly, SnapGene annotation, verification, and genome
data sources. The scripts provide design, specificity scanning, primer annotation,
and assay-schematic rendering.

## Quick start

List configured species and genome-cache status:

```powershell
cd skills/primer-gen
python scripts/design_cli.py genomes --list
```

Download reference genomes on demand:

```powershell
python scripts/design_cli.py genomes --install dmel,mmus
```

Design an exon-junction RT-qPCR assay:

```powershell
python scripts/design_cli.py qpcr `
  --genome dm6 --chrom chr2L --strand - `
  --exons <exon1>,<exon2>,<exon3> `
  --junction auto --size 140-160
```

Design a genomic PCR assay:

```powershell
python scripts/design_cli.py pcr `
  --genome dm6 --chrom chr2L `
  --window <start-end> --size 140-160
```

### Add primers to a SnapGene copy

Start with a completed target `.dna` and a UTF-8 TSV with one primer name
and full 5' to 3' sequence per row. Use a new output path. Run both commands
from `skills/primer-gen` with the same original and table.

```powershell
python scripts/snapgene_primers.py add --in target.dna `
  --out target_primers.dna --primers-file primers.tsv
python scripts/snapgene_primers.py check --in target.dna `
  --out target_primers.dna --primers-file primers.tsv
```

Run the check before resaving the output in another application. The helper
compares all non-primer packets byte for byte and reads the new binding sites
back with Biopython. It checks full oligos on both strands, including circular
origin crossings. For repeated sites, specify the full interval and strand as
described in the [SnapGene guide](skills/primer-gen/references/snapgene.md).
GenBank remains available as a sequence input for Gibson calculations.

## Genome cache

The repository does not include whole-genome FASTA files. Genome caches are
resolved in this order:

1. `$PRIMER_CACHE`
2. `~/.cache/primer-gen`
3. `./.primer-cache`

Region design works without a whole genome. A genome-wide specificity scan
does not.

## Core requirements

- The primer table (`name<TAB>sequence`) is authoritative.
- Verify every new primer against that table and its position on the final construct.
- Report exact matches, 1-mismatch matches, and 3'-terminal 12/15/18-mer
  anchoring for every primer.
- Junction-spanning qPCR primers must have zero genomic exact hits and zero
  1-mismatch hits.
- Gibson homology arms are sized independently by Tm/GC; they are not forced
  to equal lengths.
- A rebuilt construct must match the source sequence exactly. Never remove
  restriction-site remnants silently.
- Store native primers on the assembled target copy. Leave the source file untouched.

## Deliverables

For plasmid annotation, deliver the verified `_primers.dna` copy and the order TSV.
Preservation requires the original target in SnapGene DNA format.

Report:

- primer table: name, sequence, length, Tm, GC, template position, genomic
  position, and role;
- amplicon sequence and size;
- specificity and verification tables;
- assay figure when requested;
- limitations and the remaining wet-lab validation steps.

## Scope and limitations

- All design and specificity checks are in silico.
- Wet-lab validation still requires melt-curve analysis, a standard curve,
  NTC, -RT, gDNA controls, and a known-genotype control where applicable.
- A single reference genome does not represent all strains or population
  variants.
- Genomes, private data, and project outputs are not distributed with the
  repository.

## License

MIT. See [LICENSE](LICENSE).
