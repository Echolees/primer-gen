# GenBank output

## Is `feature` the only annotation form?

Yes. A GenBank record has one **structured** annotation block - `FEATURES` - and nothing else that
tools interpret as an object on the sequence. Everything else is document metadata.

| part of the record | what it is | can it carry annotations? |
|---|---|---|
| `LOCUS` | name, length, molecule type, **topology (circular/linear)**, date | only the topology flag |
| `DEFINITION` / `ACCESSION` / `VERSION` / `KEYWORDS` | record identity | no |
| `SOURCE` / `ORGANISM` | taxonomy | no |
| `REFERENCE` | citations | no |
| `COMMENT` | free text | no (not tied to coordinates) |
| **`FEATURES`** | **location + key + qualifiers** | **yes - the only structured annotation** |
| `ORIGIN` | the sequence | no |

So a primer, an ORF, a promoter, a loxP site - all of them are features. There is **no separate primer object** in GenBank and **no colour field**.

## How each thing is encoded

| object | GenBank encoding |
|---|---|
| primer | `primer_bind  100..120` + `/label="F1"` + `/note="Tm 60.4"` |
| coding region | `CDS  1..1563` + `/codon_start=1` + `/transl_table=1` (optional `/gene`, `/product`) |
| promoter / terminator | `promoter` / `terminator` (or `misc_feature` + `/note`) |
| restriction site | `protein_bind`? no - use `misc_feature` + `/note="HindIII"` (or `misc_binding`) |
| minus strand | `complement(100..120)` |
| spliced / origin-spanning | `join(12497..12519,1..35)` |

Qualifiers worth using: `/label` (short name shown by most tools), `/note` (free text),
`/gene`, `/product`, `/codon_start`, `/transl_table`, `/function`, `/db_xref`.

## What does not survive a GenBank round-trip

- feature **colours** and arrow styles (third-party editors may store them in private qualifiers such as
  `/ApEinfo_fwdcolor`; not portable, ignore them)
- the separate "Primers" panel (primers come back as `primer_bind` features)
- primer Tm values unless you put them in `/note`

## Writing one

```bash
python scripts/genbank.py build --in product.fasta --out product.gb --circular \
    --feature "frag1:1-3655:+:CDS" --feature "linker:3656-3685:+" \
    --primers-file primers.tsv
python scripts/genbank.py check --in product.gb --primers-file primers.tsv
python scripts/genbank.py list  --in product.gb --out primers.txt
```

`build` places every primer by its longest 3'-terminal exact match, so tailed primers land on their
annealing site; `check` re-reads the record and compares it with the table (`RESULT: PASS/FAIL`).
