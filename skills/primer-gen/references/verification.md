# Verification and reporting

## Checks that must pass before a primer set is reported

| check | expected |
|---|---|
| primer matches the template | `template.startswith(F)`, `template.endswith(revcomp(R))` |
| exact genome hits | 1 for a normal primer; **0 for a junction-spanning primer** |
| 1-mismatch genome hits | 0, or explain the hit and why it cannot prime |
| 3'-terminal 15-mer / 18-mer | 1 hit (the target) for a normal primer |
| primer pair orientation | F upstream of R, product = expected size |
| dimer/hairpin | hairpin Tm < annealing temperature by >= 15 C; no 3'-end cross-dimer |
| amplicon size | inside the user's window |
| gDNA discrimination (qPCR) | junction primer has 0 genomic hits |

## Reading the numbers
- `exact 0` for a spanning primer is the success condition, not an error.
- `mm1 0` means no other locus differs by a single base - the strongest statement available.
- 12-mer anchor counts are noisy (expect dozens); 15-mer and 18-mer are the meaningful ones.
- A single 15-mer off-target with an 18-mer mismatch is acceptable if the other primer has no
  genomic near-match at all (no product can form).

## Reporting template
1. Target identity: gene/allele ID, coordinates, transcripts, strand, lesion (with the exact
   reference and alternate sequence).
2. Design rationale: why this assay type (size / RFLP / junction / transgene-internal).
3. Primer table: name, 5'->3', length, Tm, GC, template position, genomic position, role.
4. Expected products: sizes per genotype or per template (cDNA vs gDNA).
5. Verification table: exact / mm1 / anchors for every primer, with coordinates.
6. Protocol: cycling, Mg2+/polymerase, digest or melt-curve conditions.
7. Limitations: SNPs not checked, wet-lab validation outstanding, assumptions about the strain.
8. Figure: figure-gen-style schematic (`scripts/assay_figure.py`).

## Wet-lab validation that the user still owes
- qPCR: standard curve efficiency 90-110 % (slope -3.1 to -3.6, R2 > 0.99), single melt peak, NTC,
  -RT control, gDNA control (must be negative for junction-spanning designs).
- Genotyping: no-template control, WT control, known heterozygous control; check digest completion.
- Long-range: single band at the expected size, 0.8 % gel, 1 kb ladder.
