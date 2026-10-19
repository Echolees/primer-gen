# Data sources, endpoints and traps (verified 2026-10)

## FlyBase (Drosophila)
- `flybase.org` sits behind an AWS WAF challenge: direct `requests` returns 202 with a challenge
  page. Fetch report pages through the reader:
  `https://r.jina.ai/https://flybase.org/reports/<ID>.html` (works for FBal/FBgn/FBtp/FBst).
- Allele records: "Nature of the Allele" -> "Mutations Mapped to the Genome" gives the lesion type,
  coordinates and inserted sequence; "Variant Molecular Consequences" lists affected transcripts.
- Construct records: check "Associated Sequence Data" (often empty) and "Stocks" (the stock
  genotype tells you which chromosome the insertion is on).

## Ensembl (Metazoa / vertebrates)
- `https://rest.ensembl.org/lookup/id/<ID>?expand=1;content-type=application/json`
  -> gene/transcript/exon/translation coordinates (1-based, inclusive, assembly name included).
- `https://rest.ensembl.org/overlap/region/<species>/<chr>:<a>-<b>?feature=gene;content-type=application/json`
  -> genes, exons, or `variation` overlapping a region.
- The Drosophila `variation` endpoint returns empty even in SNP-dense control regions: do not
  conclude "no SNPs"; state that population variation was not assessed.

## UCSC (sequence)
- `https://api.genome.ucsc.edu/getData/sequence?genome=<asm>;chrom=<chr>;start=<0-based>;end=<0-based half-open>`
- Chromosome names carry the `chr` prefix (`chr2L`), while FlyBase uses `2L`.
- Whole genome: `https://hgdownload.soe.ucsc.edu/goldenPath/<asm>/bigZips/<asm>.fa.gz` (dm6 ~45 MB).
  The `goldenPath/<asm>/chromosomes/` path returns 404 for dm6 - use bigZips.
- **The UCSC web CGIs (`hgPcr`, `hgBlat`) are CAPTCHA-protected** (Cloudflare Turnstile). Do not
  build a workflow on them; use the local genome scan instead.

## NCBI BLAST URL API
- Works, but jobs can sit in `WAITING` for 20+ minutes; do not block a design on it.
- Submit: POST `https://blast.ncbi.nlm.nih.gov/Blast.cgi` with `CMD=Put`, `PROGRAM=blastn`,
  `DATABASE=core_nt`, `ENTREZ_QUERY=txid<taxid>[ORGN]`, `WORD_SIZE=7`, `FILTER=L`; poll with
  `CMD=Get&RID=...&FORMAT_OBJECT=SearchInfo`, then fetch `FORMAT_TYPE=Text&ALIGNMENTS=200`.
- Preferred replacement: download the genome once and run `design_cli.py verify` (exact +
  1-mismatch + 3'-anchor), which is faster, deterministic and covers unplaced scaffolds.

## Coordinates and conventions
- UCSC = 0-based half-open; FlyBase/Ensembl = 1-based inclusive. Convert once, at the boundary.
- Minus-strand gene: transcript = reverse complement of exons taken in descending genomic order;
  "upstream" means larger coordinates. Verify the model by translating the spliced CDS and checking
  the start codon before using offsets.
