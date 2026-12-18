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

### Install with Codex

Paste this request into Codex, including the check after installation.

```text
Use $skill-installer to install skills/primer-gen from Echolees/primer-gen.
Then run python scripts/check_figure_gen.py from the installed skill directory.
If it prints a notice, show me the explanation and repository URL.
If it prints nothing, skip the dependency reminder.
```

### Install from a clone or ZIP

```sh
git clone https://github.com/Echolees/primer-gen.git
cd primer-gen
python install.py
```

For a ZIP, extract it and run `python install.py` from the repository root.
The installer copies the skill to `$CODEX_HOME/skills/primer-gen` (normally
`~/.codex/skills/primer-gen`) and checks for diagram support. It leaves existing
installations untouched.

### Diagram support

`primer-gen` uses [figure-gen](https://github.com/Echolees/figure-gen) for assay
diagrams. The check is silent when the required files are available. Otherwise
it prints the repository URL and the skill path `skills/figure-gen`. You can use
the other features without installing this skill.

The standard Codex installer and manual file copies do not run setup scripts
automatically. If you skipped the check, run `python scripts/check_figure_gen.py`
from the installed `primer-gen` directory or let Codex check on first use.

## Dependencies

- Python 3.9+
- Core: `primer3-py`, `biopython`, `requests`
- Diagrams require `matplotlib`, `numpy` and the `figure-gen` skill

To install the Python requirements from the repository root, run

```powershell
cd skills/primer-gen
python -m pip install -r requirements.txt
```

Both bootstrap commands check diagram support. The `--install` flag installs
only missing core Python packages. Run these commands from the skill directory.

```powershell
python scripts/bootstrap.py
python scripts/bootstrap.py --install
```

The check and renderer look for `figure-gen` alongside `primer-gen`, under
`$CODEX_HOME/skills` or in a nearby checkout. To override discovery, set
`FIGURE_GEN_ASSETS` or the legacy `FIGURE_GEN_DIR` to the skill or assets directory.

```powershell
$env:FIGURE_GEN_ASSETS = 'C:\path\to\figure-gen\assets'
```

## Repository layout

```text
primer-gen/
|-- README.md
|-- CHANGELOG.md
|-- LICENSE
|-- install.py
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
