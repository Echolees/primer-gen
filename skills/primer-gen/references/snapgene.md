# Add primers to a SnapGene DNA copy

## Inputs

Use the unchanged SnapGene file for the **final intended product**. A final map already
contains the complete oligos including SOE overlaps, restored restriction-site bases and
Gibson arms. Verify the reconstructed product against the target before annotation.
For annotation alone, proceed directly from the supplied target and order list.

The original file is the source of truth for base case, strand colors, feature colors,
numbering, topology, old primers and other metadata. Keep it read-only. With a NAS input,
verify a local working copy by SHA-256 before using it. Work only on the designated file.

Write the independent order list in UTF-8 TSV. Use one primer per line, with full 5' to 3'
ACGT sequence, including any tails. The header is optional. Separate fields with literal tabs.

```text
name	sequence
```

Two columns suffice for a unique match on either strand. For repeated sites supply five
columns, or add an optional sixth column with a plain-text note.

```text
name	sequence	start	end	strand	note
```

- Coordinates describe the **entire oligo footprint**, 1-based inclusive on the forward
  reference. Both strands use the same ordering. Use `+` or `-`. Start greater than end
  indicates a circular origin crossing. Determine strand from sequence or explicit coordinates.
- The note can describe the first-PCR core interval, its predicted Tm, and tail length.
  The full-product binding Tm stored on the primer is a separate estimated display value
  (Biopython Tm_NN with 50 mM Na and 250 nM oligo, dnac2=0). Native software may recalculate it.
- The order table may be uppercase. In the map the helper takes letters directly from the
  source, reverse-complementing with case preserved for reverse primers. Lowercase retains
  its original meaning. Never recode tails by case in the plasmid.
- Multiple sites require authoritative coordinates. No full match means reassess the input
  construct or primer design. Never shorten a tailed oligo to force a match or change the
  plasmid sequence to make an oligo fit.

## Run

Use Python with Biopython. Run from the skill root with absolute paths for work outside it.

```bash
python scripts/snapgene_primers.py add --in target.dna --out target_primers.dna --primers-file primers.tsv
python scripts/snapgene_primers.py check --in target.dna --out target_primers.dna --primers-file primers.tsv
```

Use a fresh output path. Both commands take the same original, output and TSV, including any
notes. The checker reproduces the exact expected edit. Use it before opening and resaving
the file elsewhere. The writer will not replace an existing file. A matching primer with
the same name, sequence and binding position is reused. A conflicting name stops the batch.

## Preservation checks

1. Validate the DNA packet and keep all non-primer packets in their original byte order.
   The only edit is in `0x05` (Primers), which is appended if absent. Retain old primers,
   ID bookkeeping and hybridization settings. The writer adds native Primer and BindingSite
   entries with zero-based inclusive ranges and ordinary and simplified representations.
2. Confirm the DNA (`0x00`), strand colors (`0x14` when present), feature annotations
   (`0x0A` when present), history and all other non-primer packets are byte-identical.
   Read the saved copy independently with Biopython. Check strand, exact coordinates,
   case-preserving extraction, visibility and the order list. Only deliver a passing file.
3. Report the annotated copy and order table. Keep original names and pre-existing primers
   out of the new order list unless requested. State whether the desktop application was
   actually checked. Packet checks alone establish storage integrity, not UI appearance.

For an optional colored primer table, use the original TopStrand and BottomStrand ColorRange
entries (zero-based inclusive). Reverse the display order of the bottom-strand colors for
reverse primers. Validate the plain text against the TSV ignoring case. Distinguish any
separate tail/core highlighting from the original coloring.

If only FASTA, plain text, a donor map or GenBank input exists, provide the requested
calculations and order table that can be verified. Explain what original target is missing
for preservation. Never rename another format to `.dna` or automatically substitute a
GenBank deliverable. For unrecognized binary layouts or incompatible primer settings, keep
the input intact, report the precise limitation and withhold the unverified map.
