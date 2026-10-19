# Mode workflows

## A. Mutation genotyping (input-driven)

Genotyping requests arrive with the mutation type unknown. The assay is a *function of the
information the user can supply*, so establish the lesion first and never assume a type. Treat the
table below as a mapping, not as a menu.

### A1. Collect the inputs (ask, do not guess)
Ask in this order and stop as soon as the answer is sufficient:
1. Species + assembly (required).
2. Allele / transgene / stock ID (FBal, FBtp, FBst, or the construct name). Resolve its record if
   one exists - the record usually states the lesion and the affected transcripts.
3. The molecular lesion: reference sequence + alternate sequence, or exact coordinates + the
   change. If the user is unsure, ask for the sequencing result, plasmid map, or the original
   publication before designing anything.
4. Template and purpose: colony maintenance, homozygosity, isoform discrimination, copy number,
   balancer tracking.
5. Whether >= 300 bp of flanking sequence on each side is known.

### A2. Unknown lesion: universal fallback
When the lesion type or its sequence is not known, do not invent one:
- design a **flanking PCR + Sanger** pair (`design_cli.py sanger`): product 400-700 bp, primers
  300-500 bp from the region of interest, then read the lesion from the trace;
- if the region is too large to amplify, ask for the construct map or long-read data first;
- for a transgene with an unknown insertion site use the transgene-internal + iPCR route (A7).

### A3. Decision matrix (keyed on the information actually available)
| information available | assay |
|---|---|
| coordinates + alternate sequence, net delta >= 3 bp | size-based PCR (two bands) |
| coordinates + alternate sequence, net delta 1-2 bp, delins, SNP | RFLP -> dCAPS -> AS-PCR (A4-A6) |
| only a gene/region, lesion unknown | flanking PCR + Sanger (A2) |
| transgene, insertion site unknown | transgene-internal PCR + iPCR (A7) |
| nothing but a phenotype | request the allele record / stock first; do not design |

### A4. RFLP (`design_cli.py enzymes`)
1. Window = lesion +/- 120 bp: `wt` = reference, `alt` = reference with the lesion applied
   (`--alt SEQ`; `--mismatch i:base` for substitutions).
2. Keep enzymes whose cut pattern differs **and** whose diagnostic site sits within ~20 bp of the
   lesion (a site created by the inserted bases plus one adjacent reference base is ideal).
3. Check the chosen amplicon: the WT amplicon must contain no other site of that enzyme, or state
   the resulting multi-band pattern explicitly.
4. Prefer enzymes from a major supplier and 37 C incubation; report the digest table for
   WT / het / mutant.

### A5. dCAPS
Use `enzymes --mismatch i:base` to test whether one or two mismatches inside the primer create a
site in one allele. Report the mismatch, the enzyme, the expected fragments, and that the primer
now carries a deliberate mismatch.

### A6. Allele-specific PCR
- One allele-specific primer per reaction, its 3' terminal 3-5 bases allele-specific.
- Pair each with a common primer; equal product sizes are fine in separate tubes.
- Prefer 60-62 C annealing; flag it as less robust than RFLP.

### A7. Transgene with unknown insertion site
1. Choose a transgene-unique sequence, not the vector backbone and not the fusion ends.
2. Verify 0 exact and 0 one-mismatch hits in the host genome for every primer.
3. Add an endogenous reference pair to separate "negative" from "PCR failed".
4. State the limits: presence/absence only, no zygosity, cannot tell two insertions apart.
5. If the site is needed: iPCR with two outward primers (one out of each end of the transgene),
   Sau3AI or HaeIII digest, self-ligation at 1-2 ng/uL, nested PCR, sequence and BLAST.

## B. Long-range genomic amplification (rescue / donor fragments)
- Primer length 22-30 nt, Tm 62-68 C, GC 45-60 %, product up to ~6 kb with a proofreading
  polymerase (Q5 / PrimeSXTAR GXL / Phusion / KOD).
- Define the fragment endpoints from the transcript union (all isoforms), not from one transcript.
- Check the amplicon for: homopolymer runs >= 6 (report them), duplicated 30-mers, GC content.
- Above ~5 kb offer a two-fragment split with 150-250 bp overlap for Gibson/HiFi; put the split
  primers in introns so splice isoforms cannot interfere.
- Report neighbouring genes: an "upstream 2 kb" request may run into the next gene; say so.

## C. RT-qPCR
- Amplicon: use the user-specified window (default 80-200 bp; some qPCR workflows require 140-160 bp).
- **One primer must straddle an exon-exon junction** with >= 7 nt on each side. Then gDNA has no
  contiguous binding site (verify: 0 exact, 0 one-mismatch).
- Avoid the first and last ~55-60 bp of a CDS (fusion tags) and UTRs with alternative
  polyadenylation if the gene has multiple 3' ends.
- Confirm the pair sits in a region shared by all annotated transcripts, or state which isoform is
  measured.
- Design the reference gene the same way (e.g. RpL32), same size window, also junction-spanning.
- Deliver the qPCR acceptance criteria (see verification.md).
