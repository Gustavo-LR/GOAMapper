# GOAMapper

**An integrated pipeline for homology-based Gene Ontology and protein functional annotation.**

GOAMapper annotates protein or nucleotide sequences using homologous proteins from the [UniProt Knowledgebase (UniProtKB)](https://www.uniprot.org/). It integrates reference database construction, DIAMOND sequence alignment, Gene Ontology (GO) and protein-name mapping, ontology updating, removal of redundant ancestral GO terms, and hierarchy-based functional classification in a single Python program with an embedded R component.

The pipeline supports end-to-end annotation from FASTA files, reuse of existing BLAST results, local or online UniProtKB annotation retrieval, and independent normalization of previously generated GO annotation tables.

GOAMapper relies on [UniProt](https://www.uniprot.org/) to retrieve GO annotations and protein names from homologous sequences, and on [GO.db](https://bioconductor.org/packages/release/data/annotation/html/GO.db.html) and the [Gene Ontology Resource](https://geneontology.org/) to normalize annotations and perform hierarchy-based functional classification. As these resources are regularly updated, GOAMapper incorporates mechanisms for database version control and ontology updating, enabling researchers to generate annotations based on the latest available biological knowledge.


## Contents

- [Features](#features)
- [Workflow](#workflow)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Execution modes](#execution-modes)
- [Input formats](#input-formats)
- [Annotation methodology](#annotation-methodology)
- [Reference database management](#reference-database-management)
- [Online retrieval and recovery](#online-retrieval-and-recovery)
- [GO normalization and hierarchy classification](#go-normalization-and-hierarchy-classification)
- [Output files and formats](#output-files-and-formats)
- [Command-line reference](#command-line-reference)
- [Performance and validation](#performance-and-validation)
- [Reproducibility and limitations](#reproducibility-and-limitations)
- [Troubleshooting](#troubleshooting)
- [References and resources](#references-and-resources)

## Features

| Component | Capabilities |
| --- | --- |
| Reference preparation | Automatic UniProtKB DAT downloads by taxonomic division; reviewed and/or unreviewed entries; user-supplied DAT files; reusable DIAMOND databases and annotation tables |
| Sequence alignment | DIAMOND `blastp` and `blastx`, automatic FASTA type detection, customizable alignment cutoffs, and support for existing BLAST TSV/XML1 results |
| Functional mapping | GO term aggregation across retained homologs, Swiss-Prot-prioritized hit selection, and separate best-hit protein names for Swiss-Prot and TrEMBL |
| Annotation retrieval | Local reference tables, asynchronous UniProtKB API retrieval, or a combination of both; automated recovery of missing accessions |
| GO normalization | Canonicalization of alternative and obsolete identifiers, updated term names and namespaces, per-sequence deduplication, and GO.db-based ancestor filtering |
| Functional classification | Separate biological process (BP), molecular function (MF), and cellular component (CC) hierarchies, with unique sequence counts and GO-specific sequence-ID lists |
| Reproducibility | Reference release metadata, download integrity checks when available, ontology provenance, audit tables, and detailed run logs |
| Scalability | Parallel DAT parsing, disk-backed SQLite hit indexing, hashed GO ancestor lookup in R, and compact hierarchy membership storage |

## Workflow

### From sequences or existing alignments to functional annotation


```mermaid
flowchart TD
    A[Automatic UniProtKB DAT download] --> C[Parse DAT records]
    B[User-supplied DAT files] --> C
    C --> D[GO-annotated protein FASTA]
    C --> E[GO and protein-name reference TSVs]
    D --> F[Build DIAMOND database]
    G[Existing compatible DIAMOND reference set] --> H[DIAMOND blastp or blastx]
    F --> H
    I[Protein or nucleotide FASTA] --> H
    H --> J[Original and cutoff-filtered alignment TSVs]
    J --> L[Validate, deduplicate and rank hits]
    K[Existing BLAST TSV or XML1] --> L
    L --> M[Local and/or online annotation retrieval]
    E --> M
    G --> M
    N[UniProtKB REST API] --> M
    M --> O[Raw query GO annotations]
    M --> P[Best-hit protein-name table]
    O --> Q[GO ontology updating]
    R[Existing query GO annotation table] --> Q
    Q --> S[GO.db ancestor filtering]
    S --> T[Specific GO annotations: complete, BP, MF, CC]
    S --> U[GO.db hierarchy classification]
    U --> V[Hierarchy counts and sequence-ID lists]
```

The alignment and reference stages can be bypassed when suitable BLAST results are already available. Standalone normalization starts directly from a GO annotation table. The full hierarchy branch applies to a single complete GOAMapper-format table; independent tables produce individual updated files instead.

## Installation

### Requirements

- A Linux/Conda environment is recommended. The DAT workflow uses POSIX file locking (`fcntl`); native Windows support has not been established.
- Conda (for example, [Miniconda](https://docs.conda.io/projects/miniconda/en/latest/)).
- Python **3.11**, the version targeted by the dependency installer.
- R with Bioconductor `GO.db` and its dependencies, including `AnnotationDbi`, for GO normalization and hierarchy classification.
- DIAMOND for reference database construction and sequence alignment; GNU Wget for automatic UniProt DAT downloads.
- Internet access for automated downloads, installation, release checks, online annotation, and retrieval of the current GO ontology. Local mapping avoids UniProtKB annotation API calls but does not make the entire default workflow network-independent.
- Sufficient CPU, RAM, disk space and filesystem capacity for the selected reference and query dataset. Large UniProtKB divisions and full hierarchy outputs can require substantial resources.

### Install in a dedicated Conda environment

Download `GOAMapper_v1.py` from this repository and open a terminal in its directory. All examples use the release script filename `GOAMapper_v1.py`.

```bash
conda create -n GOAMapper python=3.11 -y
conda activate GOAMapper
python3 GOAMapper_v1.py --install
```

The integrated installer uses `conda-forge` and `bioconda` with strict channel priority. It installs or repairs Python dependencies (`biopython`, `numpy`, `pandas`, `scipy`, `statsmodels`, `xlsxwriter`, `requests`, `aiohttp`, `tqdm`), DIAMOND, Wget, R and GO.db, with additional build dependencies when necessary. It checks the official Bioconductor GO.db release and can attempt an installation from within R if the required version is not available through Conda.

> [!IMPORTANT]
> Use a dedicated, non-base Conda environment. If the installed R version is incompatible with the target GO.db release, the installer may offer to reset and reinstall the environment after explicit confirmation. This can remove additional packages that you installed yourself. Package manifests are saved, but arbitrary additional packages are not automatically restored. Review the prompt before accepting. Do not use a shared analysis environment for this operation.

Verify the installation:

```bash
python3 --version
python3 GOAMapper_v1.py --help
diamond version
Rscript -e 'library(GO.db); print(packageVersion("GO.db"))'
```

To check or update the dependencies later, activate the same environment and run `python3 GOAMapper_v1.py --install` again. Normal annotation runs check the installed GO.db version and warn when an update is available, but do not install R packages automatically.

## Quick start

Annotate a proteome with the UniProtKB plant taxonomic division using 24 threads:

```bash
python3 GOAMapper_v1.py --taxon_dat plants --in proteome.fasta.gz -t 24
```

On the first run, GOAMapper downloads Swiss-Prot and TrEMBL DAT files, extracts the reference annotations and GO-annotated protein sequences, builds a DIAMOND database, searches the input proteome, filters the alignments, and generates the final annotation and hierarchy files. On subsequent runs it can reuse the compatible local reference set, subject to release checks.

The reusable database and alignment files are written to the working directory by default. Downstream results are placed in a numbered directory such as `plants_1/`.

If you already have UniProt BLAST hits and want to retrieve annotations online:

```bash
python3 GOAMapper_v1.py -bu proteome_uniprot.tsv
```

This second command does not perform a new alignment or apply the automatic DAT-mode alignment cutoff. Use an appropriately filtered input or explicitly provide `--diamond_cutoff` for compatible TSV results.

## Execution modes

### 1. Automated DAT-to-annotation workflow

The `--taxon_dat` option selects a UniProtKB taxonomic division:

`archaea`, `bacteria`, `fungi`, `human`, `invertebrates`, `mammals`, `plants`, `rodents`, `vertebrates`, `viruses`, `uniprot`.

`uniprot` selects complete UniProtKB rather than a taxonomic subdivision. The choice specifies the **reference database**, not the taxonomic identity of the queries.

By default both reviewed Swiss-Prot and unreviewed TrEMBL records are used. If you want to use only TrEMBL or Swiss-Prot, select with `--dat_source`:

```bash
python3 GOAMapper_v1.py --taxon_dat rodents --in proteome.fasta -t 24
python3 GOAMapper_v1.py --taxon_dat plants --dat_source swissprot --in proteome.fasta -t 24
python3 GOAMapper_v1.py --taxon_dat plants --dat_source trembl --in proteome.fasta -t 24
```

Annotate nucleotide sequences with translated searches:

```bash
python3 GOAMapper_v1.py --taxon_dat plants --in transcripts.fasta.gz --input_type nucleotide -t 24
```

Protein input uses DIAMOND `blastp`; nucleotide input uses `blastx`. FASTA type is automatically detected unless explicitly specified. Choose the reference division and review status according to the diversity and quality of homologs required for the research question; a smaller database can omit informative homologs.

### 2. Construct a database without aligning sequences

Omit `--in` to prepare only the DIAMOND database, GO reference table, protein-name reference table, and release metadata:

```bash
python3 GOAMapper_v1.py --taxon_dat rodents -t 24
```

The pipeline requests confirmation before constructing a new database in this mode (unless a rebuild has already been approved or forced). An existing compatible reference set can be reused without construction. No query annotation or hierarchy classification is performed.

To force a fresh automatic download and rebuild, even if the existing release is current:

```bash
python3 GOAMapper_v1.py --taxon_dat rodents --force_dat_update -t 24
```

### 3. Use local UniProtKB DAT files

Supply reviewed and/or unreviewed DAT files explicitly. Both plain `.dat` and gzip-compressed `.dat.gz` files are supported.

```bash
python3 GOAMapper_v1.py --spdat uniprot_sprot.dat.gz --trdat uniprot_trembl.dat.gz --in proteome.fasta -t 24
python3 GOAMapper_v1.py --spdat uniprot_sprot.dat.gz --in proteome.fasta -t 24
python3 GOAMapper_v1.py --trdat uniprot_trembl.dat.gz --in proteome.fasta -t 24
```

Use `--dat` to infer review status from the first `ID` record. Each DAT file must contain a single review-status category. Repeat `--spdat`, `--trdat`, or `--dat` to provide multiple files.

```bash
python3 GOAMapper_v1.py --dat reviewed.dat.gz --dat unreviewed.dat.gz --in proteome.fasta -t 24
```

Local DAT files are preserved, their release is recorded as unknown, and official download checksum verification is not applied. Local DAT mode builds a new reference set using the supplied files rather than reusing an existing automatic reference. Do not combine automatic taxon selection with local DAT inputs. Both annotation reference tables are generated internally; external `-goa` and `-pta` inputs are not needed or accepted in DAT mode.

### 4. Annotate existing BLAST results

Choose one of the following input arrangements:

| Input | Subject identifiers | Use case |
| --- | --- | --- |
| `-bu` | `sp\|ACCESSION\|...` or `tr\|ACCESSION\|...` | Combined UniProtKB results, or other bases mixed with TrEMBL/Swiss-Prot |
| `-bs` | `sp\|ACCESSION\|...` | Swiss-Prot results |
| `-bt` | `tr\|ACCESSION\|...` | TrEMBL results |
| `-bs` and `-bt` | Tagged or bare UniProt accessions | Separate Swiss-Prot and TrEMBL search results mapped together |

Do not combine `-bu` with `-bs` or `-bt`. Existing BLAST inputs take precedence over DAT construction and do not trigger a reference database refresh.

**Online mapping:** If you want to supply an blast that wasn't built with GOAMapper, this software can search the identifiers straight from UniProt server:

```bash
python3 GOAMapper_v1.py -bu proteome_uniprot_cutoff.tsv
python3 GOAMapper_v1.py -bs swissprot_blast.tsv -bt trembl_blast.tsv
```

**Offline mapping:** supply both compatible local reference annotation tables, preferably generated with GOAMapper.

```bash
python3 GOAMapper_v1.py -bu proteome_rodents_go_cutoff.tsv -goa rodents_go_terms.tsv -pta rodents_protein_names.tsv
```

**Hybrid mapping:** supply just one reference table; the missing annotation stage uses the UniProtKB API.

```bash
python3 GOAMapper_v1.py -bu proteome_uniprot.tsv -goa rodents_go_terms.tsv
```

The converse (local protein names with `-pta`, online GO retrieval) is also supported. Local misses do not automatically trigger online supplementation for a stage explicitly assigned to a local table.

### Apply custom cutoffs to BLAST results

GOAMapper allows users to customize alignment filtering criteria through the `--diamond_cutoff` parameter. Custom cutoffs can be specified either at the beginning of the automated annotation workflow, before database downloading and DIAMOND alignment, or when processing previously generated BLAST results.

**Default cutoffs:**

```text
pident>=35,evalue<=1e-14,qcovhsp>20,scovhsp>20
```

These default criteria are automatically applied when GOAMapper performs DIAMOND alignments. Previously generated BLAST results are filtered only when `--diamond_cutoff` is explicitly provided.

**Specify custom cutoffs in the automated workflow:**

```bash
python3 GOAMapper_v1.py --taxon_dat bacteria --in bacteria_species.faa --diamond_cutoff 'pident>=40,evalue<=1e-20,qcovhsp>=50,scovhsp>=50'
```

GOAMapper validates the cutoff expression before downloading or constructing the reference database and automatically applies the specified criteria to the DIAMOND alignment results.

**Apply custom cutoffs to existing BLAST results:**

```bash
python3 GOAMapper_v1.py -bu proteome_uniprot.tsv --diamond_cutoff 'pident>=40,evalue<=1e-20,qcovhsp>=50,scovhsp>=50'
```

The original alignment file is preserved, and the filtered results are saved in a separate file with the `_cutoff.tsv` suffix.

#### Supported alignment fields

The following numerical BLAST/DIAMOND fields can be used to define custom filtering criteria:

| Field | Description |
|---|---|
| `pident` | Percentage of identical matches |
| `evalue` | Expect value (E-value) |
| `qcovhsp` | Query coverage per high-scoring segment pair (%) |
| `scovhsp` | Subject coverage per high-scoring segment pair (%) |
| `bitscore` | Bit score |
| `length` | Alignment length |
| `mismatch` | Number of mismatches |
| `gapopen` | Number of gap openings |
| `qstart` | Start position of the alignment in the query |
| `qend` | End position of the alignment in the query |
| `sstart` | Start position of the alignment in the subject |
| `send` | End position of the alignment in the subject |
| `qframe` | Query reading frame |
| `qlen` | Query sequence length |
| `slen` | Subject sequence length |
| `score` | Raw alignment score |
| `nident` | Number of identical matches |
| `positive` | Number of positive-scoring matches |
| `gaps` | Total number of gaps |
| `ppos` | Percentage of positive-scoring matches |
| `approx_pident` | Approximate percentage of identical matches |

The last eight fields (`qlen`, `slen`, `score`, `nident`, `positive`, `gaps`, `ppos`, and `approx_pident`) are not included in the default DIAMOND output but are automatically added to the output columns when requested in a custom cutoff during the automated workflow.

#### Supported comparison operators

| Operator | Description |
|---|---|
| `>` | Greater than |
| `>=` | Greater than or equal to |
| `<` | Less than |
| `<=` | Less than or equal to |
| `=` or `==` | Equal to |
| `!=` | Not equal to |

Multiple comparisons must be separated by commas and are interpreted as a conjunction (AND), meaning that an alignment must satisfy all specified criteria to be retained. Integer, decimal and scientific notation values are supported.

Custom cutoffs replace the default filtering criteria rather than supplementing them. Therefore, all desired filtering conditions should be explicitly specified.

When processing existing BLAST results, all requested fields must be present in the input TSV. For nonstandard column layouts, use `--blast-fields` to specify the column names and their order. The first 12 columns must follow the standard BLAST outfmt 6 format.

Custom filtering of existing alignment results requires `-bu` and TSV format. XML results and separate `-bs`/`-bt` inputs are not supported for this operation.

### 5. Normalize previously generated GO annotations

To update an existing complete five-column GOAMapper query table, remove redundant ancestors and generate new hierarchy outputs without BLAST or UniProtKB annotation retrieval:

```bash
python3 GOAMapper_v1.py --update_normalize_go_annotation previous_GO_unfiltered.tsv
```

A single table with the exact header `accession`, `go_terms`, `BP`, `MF`, `CC` generates four final filtered tables, three hierarchy tables, hierarchy membership files, and GO change reports in a new run directory. Older complete-table filename conventions are also recognized. The input is not modified or deleted.

Independent tables containing sequence IDs in column 1 and comma-separated GO IDs in column 2 can also be processed:

```bash
python3 GOAMapper_v1.py --update_normalize_go_annotation biological_process.tsv molecular_function.tsv cellular_component.tsv
```

When multiple tables or a non-complete table are supplied, GOAMapper produces independent `*_updated.tsv` files beside the respective inputs (or in `-o`). These files undergo ontology updating and ancestor filtering, but this mode does not produce the full hierarchy and audit output set. Do not combine standalone normalization with mapping inputs or `--skip_normalization`.

### 6. Control outputs and diagnostic comparison

Keep raw, ontology-updated and final filtered GO tables:

```bash
python3 GOAMapper_v1.py --taxon_dat plants --in proteome.fasta -t 24 --keep_unfiltered
```

Skip the entire GO normalization and hierarchy stage, retaining only raw annotation mapping and best-hit names:

```bash
python3 GOAMapper_v1.py -bu proteome_uniprot.tsv --skip_normalization
```

Choose an explicit output directory for all generated files:

```bash
python3 GOAMapper_v1.py --taxon_dat plants --in proteome.fasta -t 24 -o plant_annotation
```

Force an online-versus-local annotation comparison and write detailed diagnostics:

```bash
python3 GOAMapper_v1.py -bu proteome_rodents_go_cutoff.tsv -goa rodents_go_terms.tsv -pta rodents_protein_names.tsv --diagnostic-go-reference --jobs_server_log
```

This diagnostic mode retrieves GO and protein names online, compares them against both local reference tables, and uses the **online results** for output. It can also be enabled in DAT mode with the automatically generated references. It is intended for testing and investigating discrepancies, not for ordinary online recovery.

## Input formats

### FASTA

Plain or gzip-compressed protein and nucleotide FASTA are accepted. Use unique, stable sequence identifiers so that distinct biological sequences are not conflated during hit aggregation.

```fasta
>protein_001
MKTLLILAVVAAALAVSADK
>protein_002
MALWMRLLPLLALLALWGPDPAAA
```

The detector scans the input in bounded memory. Sequences composed exclusively of IUPAC nucleotide symbols are ambiguous: a `.faa` or `.pep` suffix favors protein interpretation; otherwise nucleotide interpretation is used. Override with `--input_type protein` or `--input_type nucleotide` when needed. Empty records and invalid characters are rejected. Use ungapped sequence FASTA rather than an alignment.

### BLAST/DIAMOND tabular results

Use headerless tab-separated BLAST format 6 with the first 12 columns in standard order. GOAMapper-generated DIAMOND tables have the following 15 default fields:

```text
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp qframe
```

Illustrative rows (not benchmark alignments):

```tsv
protein_001	sp|P12345|EXAMPLE	82.5	100	17	0	1	100	1	100	1e-42	150	100	90	0
protein_001	tr|A0A123B456|EXAMPLE	71.0	100	29	0	1	100	1	100	1e-30	120	100	85	0
```

For annotation without additional cutoff filtering, GOAMapper reads the query ID, subject accession/source and bit score (column 12). The other alignment statistics are used when filtering is requested. Always use the standard first 12 columns; missing or invalid bit scores otherwise fall back to zero during hit parsing. Lines beginning with `#` and blank lines are skipped.

For new alignments with existing compatible databases, a suitable command is:

```bash
diamond blastp -p 24 -d rodents_go.dmnd -q proteome.fasta --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp qframe --max-target-seqs 200 --out proteome_rodents_go.tsv --ultra-sensitive
```

The program infers TSV or XML1 from the filename (names containing `xml` are treated as XML). Use `-f tsv` or `-f xml` to override. Plain files, gzip-compressed files, and tar archives containing exactly one XML file (optionally gzip-compressed within the archive) are supported. XML1 input uses the maximum HSP bit score for each hit and checks UniProt tags in the hit identifier or description. XML2 is not a documented supported format.

For existing TSVs with nonstandard extra columns, provide their order when applying cutoffs. Example for a 14-column table ending in `qlen` and `slen`:

```bash
python3 GOAMapper_v1.py -bu custom_hits.tsv --blast-fields 'qseqid,sseqid,pident,length,mismatch,gapopen,qstart,qend,sstart,send,evalue,bitscore,qlen,slen' --diamond_cutoff 'pident>=35,evalue<=1e-14,qlen>=100'
```

Without `--blast-fields`, existing cutoff input with 12–15 columns is assumed to contain the corresponding prefix of the default field order. Column definitions must be unique, with the standard first 12 columns unchanged.

### UniProtKB GO reference table (`-goa`)

The local GO reference contains five tab-separated columns. The first column identifies the **UniProt accession**, not the query sequence ID.

```tsv
accession	go_terms	BP	MF	CC
P12345	GO:0006952,GO:0003677,GO:0005634	GO:0006952 (defense response)	GO:0003677 (DNA binding)	GO:0005634 (nucleus)
```

`go_terms` contains comma-separated GO identifiers. `BP`, `MF`, and `CC` contain comma-separated `GO:NNNNNNN (term name)` items. Empty aspect cells are permitted. The headerless five-column format is also accepted. The legacy two-column accession/GO reference format is not sufficient for `-goa` (although two-column query annotation tables are accepted in standalone normalization).

### UniProtKB protein-name reference table (`-pta`)

```tsv
protein_name	sp_ids	tr_ids
Example protein	P12345,Q12345	A0A123B456
```

The header is required. Each row groups accessions sharing a protein name into separate comma-separated reviewed (`sp_ids`) and unreviewed (`tr_ids`) lists. Empty values or `None` are allowed for missing accession groups. The examples in this section are schematic and are not assertions about the biological function of real UniProt records.

## Annotation methodology

### 1. UniProtKB reference extraction

DAT parsing extracts the primary accession, GO cross-references (`DR   GO;` records), ontology aspects, protein sequences, and primary full protein names. The `P`, `F`, and `C` aspect codes are converted to BP, MF, and CC respectively.

The GO reference TSV and DIAMOND input FASTA contain GO-annotated entries only. The protein-name reference table includes named entries even when they lack GO annotations. Reference FASTA identifiers retain the `sp|` or `tr|` source tag.

For offline protein names, the parser selects top-level full names from `DE` records in order of preference: recommended name (`RecName`), submitted name (`SubName`), then alternative name (`AltName`). Names describing only component proteins under `Includes` or `Contains` are excluded. Online UniProt protein names may include synonyms or abbreviations not present in this primary-name representation.

DAT parsing uses a bounded process pool, with a default chunk size of 2,000 records and a worker count set by `-t`. Intermediate results are consumed in input order.

### 2. DIAMOND sequence alignment and cutoffs

The automatic workflow builds a protein database with `diamond makedb` and aligns queries with `blastp` or `blastx` using `--ultra-sensitive` and `--max-target-seqs 200`.

The default post-alignment cutoff in DAT mode is:

| Field | Requirement |
| --- | --- |
| Percentage identity (`pident`) | ≥ 35% |
| E-value (`evalue`) | ≤ 1 × 10⁻¹⁴ |
| Query HSP coverage (`qcovhsp`) | > 20% |
| Subject HSP coverage (`scovhsp`) | > 20% |

All four conditions must be met by an alignment row. Exactly 20% coverage does not pass the default coverage cutoffs. The original alignment TSV and the filtered `_cutoff.tsv` are retained. These thresholds are configurable heuristics, not universally validated criteria for functional transfer.

Use `--diamond_cutoff` to replace the entire default expression. Numeric comparisons support `>`, `>=`, `<`, `<=`, `=`, `==`, and `!=`. Supported fields include the numeric default alignment columns and `qlen`, `slen`, `score`, `nident`, `positive`, `gaps`, `ppos`, and `approx_pident` (availability also depends on DIAMOND version). Additional fields needed by the cutoff are requested in automatically generated DIAMOND output. When applicable, a permissive custom E-value cutoff also expands the DIAMOND search ceiling.

### 3. Hit ranking and annotation transfer

SQLite is used to index accepted UniProt hits and distinct reference accessions on disk. For each query:

1. Collapse repeated hits to the same accession, retaining the maximum bit score and earliest input position; assign Swiss-Prot status if either representation is Swiss-Prot.
2. Rank Swiss-Prot hits before TrEMBL hits, then rank within each group by descending bit score, using input order to break ties.
3. Retain at most `--top` distinct accessions (default: 200).
4. Retrieve GO annotations for the selected accessions and form the union of their GO IDs, with duplicates removed per query.
5. Report the best retained hit from each source and its protein name separately.

Swiss-Prot priority applies **before** the bit-score comparison across sources. Thus a reviewed hit may outrank a higher-scoring unreviewed hit. The `--top` parameter controls annotation-stage retention; it does not change DIAMOND's fixed maximum-target setting of 200. A source's best hit must be inside the retained overall window to be reported.

GOAMapper does not vote across homologs or apply a GO-specific confidence score, evidence-code filter, orthology test or domain-architecture validation. Transferred annotations and names represent homology-based functional predictions; they are not automatically experimentally supported for the query sequence.

## Reference database management

### Reference names and reuse

For combined rodent references, GOAMapper creates:

| File | Purpose |
| --- | --- |
| `rodents_go.dmnd` | DIAMOND protein database |
| `rodents_go_terms.tsv` | Accession-to-GO reference annotations |
| `rodents_protein_names.tsv` | Protein-name-to-accession reference table |
| `rodents_go_dmnd_vers.txt` | Reference build and release metadata |
| `rodents_go.fasta` | Extracted GO-annotated protein FASTA (retained with `--keep_files`) |

The reference prefix is the division name for combined references and `<division>_swissprot` or `<division>_trembl` for source-specific references. User-provided DAT inputs use `local_uniprot` with the appropriate source suffix. This prevents automatic reuse across different source selections.

### Release version control

Automatic downloads use the official UniProtKB `reldate.txt` in the [taxonomic divisions](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/taxonomic_divisions/) or [complete](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/) distribution directory. Individual DAT `DT` lines describe entry history and are not used as the release version of the whole database.

The version file records the UniProtKB release, Swiss-Prot/TrEMBL release identifiers and dates when available, the selected taxon and source, build date, reference filenames, DAT filenames, integrity status, and release provenance.

For automatic taxon mode, the selected reference database and both annotation tables must exist and be nonempty to be eligible for reuse:

| Local reference state | Behavior |
| --- | --- |
| Complete and official metadata matches current release | Reuse |
| Complete but outdated or release unknown | Ask whether to rebuild in an interactive run; retain existing files if declined |
| Complete but remote release check fails | Warn and reuse; release freshness remains unknown |
| Complete but different/unknown release in a noninteractive run | Warn and reuse unless a forced update was requested |
| Missing or empty database/annotation table | Rebuild reference set |
| `--force_dat_update` | Download fresh DAT files and rebuild regardless of release |

A missing version file does not by itself make the database and annotation files unusable, but its provenance cannot be verified. Metadata is written after successful reference generation. Reference files are constructed in a staging directory and published with rollback safeguards. A lock prevents simultaneous DAT workflows for the same prefix and directory.

### Download resumption and integrity

Automatic downloads use a release-specific cache under `.GOA_mapper_dat_downloads/`, so interrupted downloads can resume within the same release. The release is checked again after downloading; a detected release change causes the build to abort rather than mix releases.

When `RELEASE.metalink` is accessible and contains matching entries, the program checks available file sizes and supported checksums (MD5, SHA-1, SHA-256 or SHA-512). An actual integrity mismatch aborts the download stage and isolates the invalid file. If verification metadata is missing, unavailable, invalid or has no matching entry, the program warns and proceeds without the corresponding verification. The metalink is parsed in memory, not retained as a file.

Managed DAT downloads and the extracted FASTA are removed after successful use by default; `--keep_files` retains them. User-supplied DAT files are never deleted. Both the original and filtered BLAST TSVs are retained independently of this flag. Use `--keep_files` and archive the associated version file if the original reference sequences must be preserved.

## Online retrieval and recovery

When a local annotation reference is not supplied, GOAMapper retrieves the relevant annotations through UniProtKB's REST API. GO retrieval and best-hit protein-name retrieval are separate stages: the first uses all selected accessions, while the second requests the distinct best-hit accessions only.

The asynchronous ID mapping service is used initially. The recovery procedure is enabled automatically and does not require diagnostic mode.

```mermaid
flowchart TD
    A[Distinct requested accessions] --> B[ID mapping batches: up to 100000]
    B --> C[Submit jobs and poll status]
    C --> D[Retrieve results: stream or pagination]
    D --> E{Any requested IDs missing?}
    E -->|No| F[Finish annotation stage]
    E -->|Yes| G[Collect missing IDs globally]
    G --> H[Shuffle and rebatch: up to 50000]
    H --> I[Recover through ID mapping]
    I --> J{Any IDs still missing?}
    J -->|No| F
    J -->|Yes| K{Three consecutive rounds without progress?}
    K -->|No| G
    K -->|Yes| L[Direct UniProtKB search: up to 100 IDs per request]
    L --> M[Record any unresolved accessions]
    M --> F
```

### Request and retry policy

| Setting | Value in v1 |
| --- | ---: |
| Initial ID mapping batch cap | 100,000 accessions |
| Concurrent ID mapping jobs | 10 |
| Recovery batch cap | 50,000 accessions |
| Maximum consecutive recovery rounds without progress | 3 |
| Active job polling budget (initial and recovery) | 500 s |
| Status polling interval | 5 s |
| Status request timeout | 30 s |
| Submission attempts before obtaining a job ID | 3 |
| Pagination page size | 500 records |
| Direct search batch cap | 100 accessions |
| Concurrent direct search requests | 5 |
| Direct search HTTP attempts per batch | 3 |
| Direct search timeout per attempt | 30 s |

The polling budget measures confirmed active job intervals, excluding network failures; it is **not** a hard wall-clock limit for a batch or for the entire run. Status and result retrieval retry transient failures while preserving known job IDs. The default `--retrieval auto` uses streaming with pagination fallback as needed; `paginated` and `stream` explicitly select the result transport.

Recovery collects missing accessions across batches, shuffles the remaining pool, and progressively splits small pools to avoid repeating the same memberships. Known failed or timed-out job IDs are deferred within the run. The recovery process continues as long as progress is made; there is no fixed total cap of three recovery rounds. After three consecutive rounds without progress, the remaining accessions are queried directly through the UniProtKB search endpoint in small batches using `aiohttp`, rather than through additional ID mapping jobs. There is no maximum size imposed on the total remaining pool for this fallback.

Results are associated with the requested `From` accession, allowing redirected UniProt entries to be mapped back to the alignment identifiers. Recovery fills absent accessions rather than overwriting already recovered records. A successfully returned accession without GO fields is distinct from an accession that was not returned at all. Missing GO annotations do not necessarily indicate a failed request.

### Monitoring and diagnostics

Use `--jobs_server_log` to generate `uniprot_server_jobs.tsv`, containing one row per observed job ID across both annotation stages and their recovery rounds:

```tsv
job_id	last_status	outcome
```

The outcome is `complete`, `timeout`, or `error`. Completion describes the server job, not necessarily successful retrieval of every requested accession. Direct search requests have no mapping job ID and are not listed in this table. The file is written at the end of the run or during handled interruption; the full-run log provides ongoing information. In offline mode, this option produces a header-only file.

Unresolved accessions after the fallback are reported, when present, in `unretrieved_accessions.tsv` with `accession`, `annotation_type`, and `reason` columns. Mapping can finish with unresolved accessions; inspect this file and the full-run log before treating annotations as complete. In detailed diagnostic mode the missing-accession report is placed in the diagnostic directory.

`--diagnostic-go-reference` enables additional files under `diagnostics_*/`, including `run.log`, `batches.tsv`, `request_events.tsv`, `accession_events.tsv`, `recovery_rounds.tsv`, and `summary.tsv`, together with local-reference comparisons. Detailed diagnostics are disabled by default, independently of ordinary retry and recovery behavior.

## GO normalization and hierarchy classification

GOAMapper distinguishes three related outputs: GO terms transferred from homologs, the nonredundant subset of those terms under the selected ancestor relation, and the hierarchy-based grouping of query sequences.

### 1. Update obsolete IDs, alternative IDs and term names

GOAMapper downloads the current [go-basic.obo](https://current.geneontology.org/ontology/go-basic.obo) file and reads active IDs, term names, namespaces, alternative IDs (`alt_id`) and obsolete-term replacements (`replaced_by`). For the full normalization workflow, the ontology data version and SHA-256 hash are recorded in the run log.

For each query, the program:

1. Resolves alternative IDs to canonical IDs and follows obsolete replacement chains.
2. Removes obsolete IDs without a `replaced_by` target. The `consider` field is not used as an automatic replacement; if several `replaced_by` fields exist, the last is used.
3. Updates term names and aspect classification using the active ontology.
4. Deduplicates the resulting IDs within the query.
5. Preserves IDs absent from the current ontology, retaining existing names and aspect information where possible.

The complete workflow produces dataset-specific audits for ID replacements/deletions and name-only changes. The reusable UniProt reference TSVs are not modified.

### 2. Remove redundant ancestral annotations

Let `S(q)` be the set of updated GO terms for query `q`, and `A(t)` be the ancestor set of term `t` according to the installed GO.db package. The filtered set is:

```text
S_specific(q) = S(q) minus the union of A(t) for every t in S(q)
```

An assigned GO term is removed if it is an ancestor of another assigned GO term for the same query. Unrelated terms are retained, even when they occur at different depths in the ontology. This is not a global selection of the deepest terms and does not introduce new GO identifiers into the filtered table.

The embedded R component uses `GOBPANCESTOR`, `GOMFANCESTOR`, and `GOCCANCESTOR` from Bioconductor GO.db. The ancestor maps are loaded once into a hashed R environment; bulk lookups and set operations are then performed per query. The Python stage validates the returned identifiers and row order before publishing results.

### 3. Classify sequences across the GO hierarchy

For each aspect, GOAMapper expands the specific annotation set to include the annotated terms themselves and their same-aspect GO.db ancestors. Each query contributes at most once to a given GO term, regardless of how many descendant terms lead to it. The count of each term is the number of unique query IDs in its resulting membership set.

```mermaid
flowchart LR
    A[Assigned GO terms: A, B, C] --> B[Specific terms: B, C]
    B --> C[Hierarchy closure: A, B, C]
    B -.-> D[Final filtered annotation table]
    C -.-> E[Term counts and membership lists]
```

In this schematic, `A` is an ancestor of `B`, and `C` is unrelated. `A` is removed from the specific table but represented again in the hierarchy classification. The hierarchy is a graph, so one sequence may contribute to several GO terms through different paths.

GO.db supplies ancestor relationships and preferred hierarchy labels; OBO names are used as a fallback. Direct terms absent from GO.db are retained without inferred ancestors if their aspect can be established. IDs with no known aspect can remain in the complete GO ID column without appearing in the three aspect hierarchies.

> [!IMPORTANT]
> GOAMapper uses the ancestor maps supplied by GO.db, including regulatory relationships where present, rather than restricting traversal to `is_a` and `part_of`. A gene product involved in regulation of a process is not necessarily involved in the regulated process itself. Consequently, the hierarchy files are **graph-based functional groupings**, not a guarantee of strict true-path biological annotation propagation. The same caveat applies to the ancestor-removal step. There is no relation-restricted mode in this release. See the [Gene Ontology relationship documentation](https://geneontology.org/docs/ontology-relations/).

The OBO release and GO.db version are independent resources and may not be synchronized. GOAMapper warns about outdated GO.db versions and reports direct terms that cannot be expanded through its maps.

## Output files and formats

### Directory structure

For the command:

```bash
python3 GOAMapper_v1.py --taxon_dat rodents --in proteome.fasta -t 24
```

A successful default run in a new working directory produces a structure similar to:

```text
working_directory/
├── rodents_go.dmnd
├── rodents_go_dmnd_vers.txt
├── rodents_go_terms.tsv
├── rodents_protein_names.tsv
├── proteome_rodents_go.tsv
├── proteome_rodents_go_cutoff.tsv
└── rodents_1/
    ├── proteome_rodents_go_cutoff_GO_filtered.tsv
    ├── proteome_rodents_go_cutoff_BP_filtered.tsv
    ├── proteome_rodents_go_cutoff_MF_filtered.tsv
    ├── proteome_rodents_go_cutoff_CC_filtered.tsv
    ├── proteome_rodents_go_cutoff_BP_GO_hierarchy.tsv
    ├── proteome_rodents_go_cutoff_MF_GO_hierarchy.tsv
    ├── proteome_rodents_go_cutoff_CC_GO_hierarchy.tsv
    ├── uniprot_swissprot_protein_annotation.tsv
    ├── go_filtered.tsv
    ├── go_renamed.tsv
    ├── GOAMapper.log
    └── hierarchy_group_IDs/
        ├── BP/
        │   └── GO_0006952.txt
        ├── MF/
        │   └── GO_0003677.txt
        └── CC/
            └── GO_0005634.txt
```

The membership filenames are examples; their presence depends on which GO terms occur in the dataset. The hidden download/lock directory is omitted for clarity. `--jobs_server_log`, `--diagnostic-go-reference`, and unretrieved accessions can generate additional reports.

The output stem is generally derived from the alignment filename, including `_cutoff` if present. Combined separate Swiss-Prot and TrEMBL BLAST inputs use `blast_combined_uniprot`. Numbered annotation directories use the reference prefix if known, or `GOAMapper_1`, `GOAMapper_2`, etc. An explicit `-o` overrides automatic run directories and places all generated files in that directory. To avoid mixing hierarchy outputs, use a new directory if `hierarchy_group_IDs/` already exists.

### File descriptions

| File pattern | Contents |
| --- | --- |
| `*_GO_filtered.tsv` | Complete final specific GO annotations, all aspects |
| `*_BP_filtered.tsv`, `*_MF_filtered.tsv`, `*_CC_filtered.tsv` | Specific GO IDs for each ontology aspect |
| `*_BP_GO_hierarchy.tsv`, `*_MF_GO_hierarchy.tsv`, `*_CC_GO_hierarchy.tsv` | Unique query counts by GO term after hierarchy expansion |
| `hierarchy_group_IDs/{BP,MF,CC}/GO_XXXXXXX.txt` | Individual query IDs associated with a GO term in the hierarchy |
| `uniprot_swissprot_protein_annotation.tsv` | Separate best retained TrEMBL and Swiss-Prot accession/name pairs |
| `go_filtered.tsv` | Observed obsolete/alternative GO ID replacements and deletions |
| `go_renamed.tsv` | Observed term-name updates without ID changes |
| `GOAMapper.log` | Full analysis log; numbered suffix if needed to preserve an earlier log |
| `*_unfiltered.tsv` | Raw query annotations; retained with `--keep_unfiltered` or `--skip_normalization` |
| `*_updated.tsv` | Ontology-updated query annotations before ancestor filtering; retained with `--keep_unfiltered` |
| `uniprot_server_jobs.tsv` | Optional ID mapping job summary |
| `unretrieved_accessions.tsv` | Final unresolved online accessions, if any |
| `diagnostics_*/` | Optional detailed online/local comparison diagnostics |

By default the raw and ontology-updated query GO tables are not retained after successful full normalization. `--keep_unfiltered` retains all four raw and all four updated tables in addition to the four final filtered tables. `--skip_normalization` skips ontology updating, ancestor filtering, audits and hierarchy classification entirely. The best-hit protein-name table is independent of GO normalization.

### Complete query annotation TSV

```tsv
accession	go_terms	BP	MF	CC
protein_001	GO:0003677,GO:0005634,GO:0006952	GO:0006952 (defense response)	GO:0003677 (DNA binding)	GO:0005634 (nucleus)
```

In a query output, the column named `accession` contains the **query sequence identifier**, not a UniProt accession. The complete table can include query rows with empty GO assignments. Queries without any accepted UniProt alignment are not represented. The format matches the reference GO table structurally, but the identifiers have different meanings.

Use a TSV-aware reader and parse individual named terms using GO identifier boundaries rather than splitting on every comma; GO names themselves may contain commas.

### Aspect-specific query TSVs

For BP:

```tsv
seq_id	go_term_biological_process
protein_001	GO:0006952
```

For MF and CC, the second column is `go_term_molecular_function` and `go_term_cellular_component`, respectively. GO IDs are comma-separated when multiple terms occur. Only sequences with terms in the relevant aspect are included.

### Best-hit protein annotation TSV

```tsv
seqID	UniProtID	UniProtFunction	SwissProtID	SwissProtFunction
protein_001	A0A123B456	Example protein	P12345	Example protein
protein_002	no_hit	no_hit	Q12345	Example protein 2
```

The historical column names `UniProtID` and `UniProtFunction` specifically refer to the **best retained TrEMBL hit**, not the best hit across the entire UniProtKB. `SwissProtID` and `SwissProtFunction` refer to the best retained Swiss-Prot hit. A missing source is denoted by `no_hit`; an accession may be present with `no_hit` in its name column if no protein name was obtained.

These are illustrative rows; all actual IDs and names depend on the reference data and the retained hits.

### Hierarchy TSV and membership files

The v1 hierarchy tables contain the following exact header:

```tsv
GO Term	GO name	Sequence count
GO:0006952	defense response	2
```

The corresponding `hierarchy_group_IDs/BP/GO_0006952.txt` could contain:

```text
protein_001
protein_003
```

Membership files have one query ID per line, no header and no duplicate IDs. `Sequence count` counts unique query sequence IDs, **not necessarily distinct biological genes**: separate isoforms or transcripts may contribute independently. Counts are not mutually exclusive across terms, so their sum is not the number of annotated sequences. The example counts are illustrative.

### GO change audit tables

`go_filtered.tsv` records observed ID changes and their frequencies:

```tsv
original_GO	replacement_GO	assignment_count
```

The first two columns contain GO IDs with term names when available. The replacement is `deleted` when an obsolete term has no replacement. `go_renamed.tsv` records name-only changes separately:

```tsv
GO_ID	original_name	updated_name	assignment_count
```

Both reports describe changes observed in the input dataset before ancestor filtering, rather than the entire ontology or a list of all redundant ancestors removed. A header-only report indicates no changes of that type.

### Runtime and summary statistics

The full analysis log contains the command, reference provenance where available, alignment and mapping progress, detailed subprocess output, online recovery information, and elapsed time. It is created for validated analysis runs, including failed or interrupted runs, rather than for `--help` or initial input validation failures. Installation has its own maintenance log behavior.

The normalization summary distinguishes **distinct GO identifiers** from **sequence–GO assignments** (a unique query/GO pair). It reports replacements, deletions, name corrections, duplicate collapses, ancestor removals by aspect, final annotation counts and sequences losing all annotations. Replacement/name-correction percentages use original counts; ancestor-removal percentages use post-update counts. The net reduction is the difference between initial and final counts, not the total number of modified records. Mean final assignments are computed over sequences with at least one final GO term.

## Command-line reference

Run `python3 GOAMapper_v1.py --help` for the authoritative CLI and the default thread count on your system. The tables below include the primary option spellings and supported aliases.

### Input and reference construction

| Option | Description | Default |
| --- | --- | --- |
| `-bu`, `--blastuni` | Existing tagged UniProt BLAST TSV/XML1 | None |
| `-bs`, `--blastswp` | Existing Swiss-Prot BLAST results | None |
| `-bt`, `--blasttrembl` | Existing TrEMBL BLAST results | None |
| `-f`, `--format` | `tsv` or `xml` | Filename-based detection |
| `--taxon_dat`, `--taxon-dat` | UniProtKB taxonomic division or complete `uniprot` | None |
| `--dat_source`, `--dat-source` | `uniprot`, `swissprot`, or `trembl` in automatic taxon mode | `uniprot` |
| `--force_dat_update`, `--force-dat-update`, `--rebuild_db`, `--rebuild-db` | Fresh automated DAT download and reference rebuild | Off |
| `--spdat` | Local Swiss-Prot DAT; repeatable | None |
| `--trdat` | Local TrEMBL DAT; repeatable | None |
| `--dat` | Local single-source DAT; infer review status; repeatable | None |
| `--in` | Query FASTA, plain or gzip; omit for database-only mode | None |
| `--input_type`, `--input-type` | `auto`, `protein`, or `nucleotide` | `auto` |
| `-t`, `--threads` | DAT extraction workers and DIAMOND threads | Available CPU count/affinity |
| `-c`, `--chunk-size` | DAT records per worker chunk | 2,000 |
| `--diamond_cutoff`, `--diamond-cutoff` | Comma-separated numeric alignment comparisons (AND) | Default four cutoffs in DAT mode; no additional cutoff for existing BLAST |
| `--blast-fields`, `--blast_fields` | Column order for existing `-bu` TSV cutoff filtering | Inferred default layout |
| `--keep_files`, `--keep-files` | Retain managed DAT downloads and extracted FASTA | Off |

### Annotation, normalization and outputs

| Option | Description | Default |
| --- | --- | --- |
| `--top` | Maximum distinct retained accessions per query, Swiss-Prot first | 200 |
| `-goa`, `--go_anno` | Local five-column UniProt GO reference TSV | None |
| `-pta`, `--prot_anno` | Local UniProt protein-name reference TSV | None |
| `--retrieval` | UniProt result transport: `auto`, `paginated`, or `stream` | `auto` |
| `--jobs_server_log`, `--jobs-server-log` | Write server job summary | Off |
| `--diagnostic-go-reference`, `-diagnostic-go-reference` | Force online retrieval, compare with both local references, enable detailed diagnostics | Off |
| `-o`, `--output-dir` | Explicit output directory | Working directory and numbered run folder; standalone independent outputs beside inputs |
| `--keep_unfiltered`, `--keep-unfiltered` | Retain raw and ontology-updated GO query tables | Off |
| `--skip_normalization`, `--no_update`, `--no-update` | Skip ontology updating, ancestor filtering and hierarchy | Off |
| `--update_normalize_go_annotation`, `--update-normalize-go-annotation` | Normalize one or more existing query GO TSVs and exit | None |
| `--install`, `--go_db_update`, `--go-db-update` | Install/update dependencies in active dedicated Conda environment and exit | Off |
| `-h`, `--help` | Display usage information | — |

`--top`, `--threads`, and `--chunk-size` must be positive integers. The thread option controls local extraction and DIAMOND, not the fixed online request concurrency or the R ancestor-filter loop. `--install` and standalone normalization are separate operating modes.

## Performance and validation

The following results are empirical observations from GOAMapper's development and validation runs using a *Mus musculus* vM39 proteome and rodent UniProtKB references. They are not advertised runtime guarantees or a new controlled benchmark of the final public script. The timed offline and online runs used **precomputed BLAST alignments**; automatic DAT downloads, database construction and new DIAMOND searches were not included. The full input FASTA count, complete alignment files and hardware specifications are not available in the benchmark summary.

### Dataset scale and annotation results

| Metric | Observed value |
| --- | ---: |
| Retained BLAST rows | 22,750,370 |
| Swiss-Prot BLAST rows | 703,558 |
| TrEMBL BLAST rows | 22,046,812 |
| Distinct accessions requested for GO mapping | 847,948 |
| Annotated query sequences | 243,630 |
| Original distinct GO IDs | 19,281 |
| Original sequence–GO assignments | 7,469,442 |
| After ontology update: distinct GO IDs | 19,277 |
| After ontology update: assignments | 7,469,396 |
| Redundant ancestral assignments removed | 1,952,693 (26.14% of updated assignments) |
| Final distinct specific GO IDs | 18,643 |
| Final specific assignments | 5,516,703 |
| Sequences losing all GO assignments | 0 |
| Mean assignments per annotated sequence, before → after | 30.66 → 22.64 |

Ontology updating replaced three obsolete IDs (78 assignments), deleted one obsolete ID (32 assignments), updated names for 16 IDs (3,159 assignments), and collapsed 14 duplicate assignments. Replacement and name correction counts are not equivalent to reductions in total assignment count.

### Results by ontology aspect

| Aspect | Annotated queries | Updated assignments | Ancestors removed | Final assignments | Final distinct IDs |
| --- | ---: | ---: | ---: | ---: | ---: |
| BP | 228,257 | 3,953,713 | 951,655 | 3,002,058 | 12,034 |
| MF | 216,692 | 1,407,221 | 305,850 | 1,101,371 | 4,684 |
| CC | 237,367 | 2,108,462 | 695,188 | 1,413,274 | 1,925 |

| Hierarchy aspect | Represented GO terms | Unique sequence–GO associations |
| --- | ---: | ---: |
| BP | 14,971 | 28,777,231 |
| MF | 5,255 | 4,694,366 |
| CC | 2,124 | 7,113,692 |
| Total | 22,350 | 40,585,289 |

The hierarchy association totals exceed the specific annotation totals because of ancestor expansion. Query counts overlap across GO aspects and must not be summed as a total number of sequences.

### Runtime observations

| Stage or run | Observed elapsed time |
| --- | ---: |
| Earlier ancestor-filter implementation (estimated from completed-run timestamps) | ~82 min |
| Optimized offline R ancestor-filter loop | 89.7 s |
| Optimized offline R subprocess, including ancestor export | 106.7 s |
| Optimized offline full GO normalization and hierarchy stage | ~6 min |
| Optimized offline run, starting from BLAST | 1,360.8 s (~22 min 41 s) |
| Online GO retrieval | ~28 min 32 s |
| Online protein-name retrieval | ~4 min 12 s |
| Online R subprocess | ~104 s |
| Online run, starting from BLAST | 3,106.9 s (~51 min 47 s) |

The transition to hashed ancestor lookup reduced the estimated R-stage runtime by approximately 46-fold when comparing the earlier ~82-minute estimate with the optimized 106.7-second subprocess. This comparison is approximate, uses development measurements with different instrumentation, and is not a controlled speed benchmark.

### Online recovery example

In the recorded online validation run, the initial GO retrieval returned 47,948 of 847,948 requested accessions. The first recovery round recovered 511,000 of the remaining 800,000; the second recovered the remaining 289,000. All 77,475 requested best-hit protein-name accessions were eventually retrieved. Across the two stages, 36 mapping jobs were submitted: 27 completed, eight timed out while `RUNNING`, and one ended in error. No direct-search fallback was required in this run.

### Consistency checks

- The four final specific GO tables from the optimized online and offline development runs were reported identical for this dataset, with matching best-hit accessions and coverage. Protein-name strings differed due to local/online formatting.
- Hierarchy counts agreed between these runs; individual online membership files were not included in the comparison archive, so exact membership equivalence was not independently assessed.
- A completed legacy run and optimized development runs produced the same aggregate annotation results. A separate reconstruction of the ontology ancestor relation reproduced the completed legacy specific annotation sets using all relationships. This does not establish equivalence for every GO.db release.
- A logged optimized run used R 4.6.2, GO.db 3.24.0, and OBO release `2026-07-26` (SHA-256 `b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc`). These are historical benchmark versions, not required versions or claims about the latest releases.
- Development tests also covered synthetic integration cases, local HTTP/Wget downloads, reference staging, checksum failures, and progress handling. Some DIAMOND and server operations were simulated; the native R performance measurements were obtained from actual runs on the development server.

The final release workflow was subsequently reported to run successfully. A new complete benchmark log for the exact public script was not supplied; the figures above therefore describe development validation, not an independent performance or biological-accuracy evaluation of v1.

## Reproducibility and limitations

For reproducible research, retain the exact GOAMapper script, command line, query FASTA and its checksum, alignment files, reference database and TSVs, release metadata, and full run log. Record DIAMOND, Python, R and GO.db versions. Archive the original reference DAT files with `--keep_files` where practical, and preserve the corresponding OBO release separately: the temporary OBO used during normalization is not retained by default. Use local tables from the same reference release as the original alignment. The current ontology is downloaded at runtime and there is no CLI option in v1 to pin a historical OBO file; record the logged release and hash to identify it.

Key considerations:

- **Functional inference:** homologous sequences need not have identical molecular functions, biological roles or localization. GOAMapper does not establish orthology, validate function experimentally, or assign evidence-code-based confidence scores. The reference may already contain computationally inferred annotations.
- **Reference selection:** automatically constructed search databases contain only GO-annotated proteins. This can exclude otherwise informative homologs and is not equivalent to searching all UniProtKB protein sequences. Taxonomic and review-status restrictions also change the search space.
- **Thresholds and ranking:** the default cutoffs are permissive heuristics, including coverage just above 20%. Consider more stringent or domain-aware criteria for multidomain proteins and particular research applications. Swiss-Prot priority and the maximum number of retained homologs influence which annotations are transferred.
- **Hierarchy semantics:** the default GO.db maps can include regulatory relationships, and hierarchy-derived associations are not necessarily direct biological annotations. Counts are sequence-ID based and can include multiple isoforms of one gene.
- **Release drift:** current online annotations may differ from historical local references. OBO and GO.db releases can differ from one another. Reuse metadata does not prove that externally supplied BLAST results were generated against that same database.
- **Incomplete coverage:** queries without accepted hits do not appear in annotation output, and selected homologs may lack GO terms or protein names. Unresolved API responses can further reduce coverage. For total proteome coverage, compare the final nonempty query annotations against the original FASTA identifiers.
- **Resources and portability:** disk-backed indexing reduces some memory pressure but does not eliminate RAM or scratch-space requirements. Hierarchy generation may create thousands of files and millions of memberships. Native Windows compatibility, general cross-platform performance and hardware-specific scalability have not been independently established.
- **Scope:** no enrichment p-values, multiple-testing corrections, differential expression results, pathway reconstruction or experimental validation are generated.

## Troubleshooting

| Symptom | Likely cause and action |
| --- | --- |
| Python resolves to a system interpreter, or `aiohttp` cannot be imported | Reactivate the dedicated environment and verify the interpreter. If GOAMapper reports an absolute interpreter path, use that command. Run `--install` to repair dependencies. |
| `GO.db` is missing or outdated | Activate the dedicated environment and run `--install`. Review any environment reset prompt before proceeding. Normal analysis does not install packages. |
| Latest GO.db is not available from Conda | The installer can attempt the official Bioconductor installation inside R. Network errors or R-version incompatibilities may require repair or environment reset. |
| DIAMOND or Wget not found | Run `--install` and check `diamond version` or `wget --version`. |
| No valid UniProt accessions in BLAST | Check subject IDs. Mixed `-bu` requires `sp\|` or `tr\|` tags. Use `-bs`/`-bt` for known single-source bare accessions. Generic non-UniProt identifiers cannot be mapped automatically. |
| Wrong `blastp`/`blastx` selection | Override `--input_type` if a short protein contains only nucleotide-alphabet characters. |
| Cutoff requires unavailable columns | Coverage-based rules need coverage columns. Generate the appropriate output fields or use a cutoff based only on available fields. Verify `--blast-fields`. |
| No alignments remain after cutoff | Inspect the original BLAST file, reference division, FASTA type and thresholds. Adjust only where scientifically justified. |
| Local GO TSV rejected | `-goa` requires the five reference columns including BP, MF and CC. A legacy two-column table is not a replacement for this reference. |
| Download interrupted | Repeat the same automatic command without forcing a fresh update to resume the release-specific download. Ensure there is sufficient disk space. |
| Checksum or size mismatch | The invalid file is isolated and the run stops. Retry the download; do not reuse the isolated file as a trusted reference. |
| Existing reference not refreshed in an HPC batch job | Noninteractive runs reuse a complete reference when release comparison is different/unknown. Use `--force_dat_update` for a deliberate automatic rebuild. |
| UniProt job remains `RUNNING` or API results are incomplete | Inspect the full log. GOAMapper automatically attempts recovery and then direct search if progress stalls. `--jobs_server_log` adds a job summary. Local reference mapping avoids annotation API latency. |
| Some GO IDs are absent from GO.db | Update GO.db via `--install` where possible. Compare the OBO and GO.db release versions. Unknown direct terms may remain without inferred ancestors. |
| `hierarchy_group_IDs` already exists | Use a new output directory or omit `-o` to obtain a new numbered run directory. Do not mix memberships from different runs. |
| Run is slow or storage is exhausted | Check scratch space, available RAM and filesystem inode quota. Reduce extraction threads or chunk size if appropriate, select a smaller scientifically suitable reference, or use precomputed alignments. |

### Verify the active Conda interpreter

```bash
conda deactivate; conda activate GOAMapper; hash -r
which python3
python3 --version
```

### Monitor a running analysis

For a run that has entered its numbered annotation directory:

```bash
tail -f rodents_1/GOAMapper.log
```

Before the final run directory is selected, a `GOAMapper_pending_*.log` may be visible in the working/output directory. The script moves the full-run log into its final location as the workflow proceeds. For HPC submissions, use the log alongside the scheduler's stdout/stderr and request resources that match `-t`.

### Check a UniProt ID mapping job manually

Replace `JOB_ID` with the identifier found in the full log or optional server job summary:

```bash
curl -fsSL 'https://rest.uniprot.org/idmapping/status/JOB_ID'
```

This checks the remote job state; it does not confirm that GOAMapper received all its records. Use the retrieval and unresolved-accession summaries to assess completeness.

## References and resources

GOAMapper integrates the following resources and methods. Cite the relevant underlying tools and databases when reporting analyses, alongside the GOAMapper release used.

1. UniProt Consortium. **UniProt: the Universal Protein Knowledgebase in 2025.** *Nucleic Acids Research* 53(D1), D609–D617 (2025). [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010). See also [UniProtKB](https://www.uniprot.org/) and [UniProt ID Mapping documentation](https://www.uniprot.org/api-documentation/idmapping).
2. Ahmad S. et al. **The UniProt website API: facilitating programmatic access to protein knowledge.** *Nucleic Acids Research* 53(W1), W547–W553 (2025). [doi:10.1093/nar/gkaf394](https://doi.org/10.1093/nar/gkaf394).
3. Buchfink B., Reuter K. and Drost H.-G. **Sensitive protein alignments at tree-of-life scale using DIAMOND.** *Nature Methods* 18, 366–368 (2021). [doi:10.1038/s41592-021-01101-x](https://doi.org/10.1038/s41592-021-01101-x). [DIAMOND project](https://bbuchfink.github.io/diamond/).
4. Gene Ontology Consortium. **The Gene Ontology knowledgebase in 2023.** *Genetics* 224(1), iyad031 (2023). [doi:10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031). See [ontology downloads](https://geneontology.org/docs/download-ontology/) and [GO relationships](https://geneontology.org/docs/ontology-relations/).
5. Bioconductor. **GO.db: A set of annotation maps describing the entire Gene Ontology.** [GO.db package](https://bioconductor.org/packages/GO.db/) · [doi:10.18129/B9.bioc.GO.db](https://doi.org/10.18129/B9.bioc.GO.db). Cite the installed package version used in the analysis.

### GOAMapper citation and license

A formal GOAMapper citation and license have not been specified in this documentation. Consult the repository's release information and license file, when available, for the appropriate citation and terms of use.
