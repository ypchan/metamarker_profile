# metamarker_profile

<p align="center">
  <b>Fast marker-read quantification for metagenomic paired-end clean reads</b><br>
  16S / 18S / ITS candidate-read extraction, reference alignment, taxonomy-aware assignment, and marker RPM/RPKM tables.
</p>

<p align="center">
  <a href="#installation">Installation</a> ·
  <a href="#end-to-end-checklist-start-here">Checklist</a> ·
  <a href="#reference-database">Reference database</a> ·
  <a href="#input-format">Input format</a> ·
  <a href="#run-the-pipeline">Run</a> ·
  <a href="#output-layout">Output</a> ·
  <a href="#r-analysis-templates">R analysis</a> ·
  <a href="#license">License</a>
</p>

---

## What is `metamarker_profile`?

`metamarker_profile` is a Python3-based bioinformatics workflow for estimating marker-derived reads from paired-end metagenomic clean reads. It is designed for ecological comparison of bacterial, archaeal, and fungal marker signals across many samples.

The pipeline:

1. counts clean reads from paired FASTQ files;
2. extracts candidate marker reads with **BBDuk**;
3. aligns extracted reads to marker references with **minimap2**;
4. assigns reads to taxonomy using a combined reference taxonomy table;
5. reports marker abundance as **RPM** and **RPKM-like length-normalized marker abundance**.

Default markers:

```text
16S,ITS
```

Add eukaryotic SSU explicitly when needed:

```bash
--markers 16S,18S,ITS
```

### Marker meaning

| Marker | Primary target | Default reference source | Typical use |
|---|---|---|---|
| `16S` | Bacteria + Archaea SSU rRNA | SILVA SSURef NR99 | prokaryotic community signal |
| `18S` | Eukaryotic SSU rRNA | SILVA SSURef NR99 | broad eukaryotic marker signal |
| `ITS` | Fungal ITS | UNITE public release | fungal community signal |

UNITE reference used by the current builder: [Full UNITE+INSD dataset for Fungi, version 19.02.2025 (DOI 10.15156/BIO/3301227)](https://doi.org/10.15156/BIO/3301227).

---

## Repository layout

Recommended repository structure:

```text
metamarker_profile/
├── pyproject.toml                    # Python package metadata
├── metamarker_profile/
│   ├── cli.py                        # main pipeline
│   ├── alignment.py                  # streaming BAM alignment parser
│   └── __init__.py
├── scripts/
│   ├── build_ref_files.py            # optional reference preparation helper
│   ├── analysis_common.R             # shared R plotting/stat helpers
│   ├── extract_lineage_reads_assemble.py
│   ├── diversity_alpha_beta.R
│   ├── differential_abundance_compositional.R
│   ├── biomarker_discovery_nonparametric.R
│   ├── network_association_analysis.R
│   ├── functional_profile_analysis.R
│   ├── taxa_time_rank_spacetime.R
│   └── disturbance_event_response.R
├── refs/                             # optional local reference FASTA/index/taxonomy files
├── README.md
└── LICENSE
```

---

## End-to-end checklist (start here)

This section is the reproducible path from a fresh clone to a checked abundance table. Run all commands from the repository root unless a command explicitly says otherwise. The detailed sections later in this README explain every parameter and output.

### Step 0 — choose the marker set and output rank

Decide these before building the sample sheet:

| Decision | Recommended starting value | Notes |
|---|---|---|
| marker set | `16S,ITS` | add `18S` with `16S,18S,ITS` when broad eukaryotic SSU signal is needed |
| taxonomy rank | `genus` | more conservative for ecological comparisons; the program default is `genus` |
| output directory | `metamarker_profile_out` | use a new directory for a logically different analysis |

The complete data flow is:

```text
raw SILVA + UNITE FASTA
          |
          v
scripts/build_ref_files.py
          |
          +--> refs/*.shortid.fasta
          +--> refs/*.mmi
          +--> refs/ref_taxonomy.tsv

paired clean FASTQ + data_path.tsv
          |
          v
Step 01 reads_count --> Step 02 extract --> Step 03 align --> Step 04 abundance
          |                   |                  |                 |
     reads_stat.tsv      marker FASTQ           BAM          RPM/RPKM TSV
```

### Step 1 — clone, create the environment, and install

```bash
git clone https://github.com/ypchan/metamarker_profile.git
cd metamarker_profile

mamba create -n metamarker_profile -c conda-forge -c bioconda \
  python polars rich rich-argparse seqkit minimap2 samtools bbmap
mamba activate metamarker_profile

python3 -m pip install -e .
metamarker_profile --help
```

For the optional lineage OLC assembly, also install `minimap2` and `miniasm`. For downstream R analysis, install R and the packages required by the selected script; see [R analysis templates](#r-analysis-templates).

Confirm that the main executables resolve inside the active environment:

```bash
command -v metamarker_profile
command -v bbduk.sh
command -v minimap2
command -v samtools
command -v seqkit
```

`seqkit` is optional in the main workflow. The other four commands are required for a complete run.

### Step 2 — download and build the references once

Place the two raw downloads under `raw_refs/` using exactly these names:

```text
raw_refs/
├── SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
└── UNITE_public_all_19.02.2025.fasta.gz
```

The [Reference database](#reference-database) section contains the SILVA download command and the UNITE instructions. Once both files are present, build processed FASTA files, the combined taxonomy table, and all minimap2 indexes:

```bash
python3 scripts/build_ref_files.py \
  --silva raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  --unite raw_refs/UNITE_public_all_19.02.2025.fasta.gz \
  --outdir refs \
  --threads 1 \
  --index-jobs 1 \
  --index-threads 8
```

The helper converts `U` to `T`, splits SILVA into prokaryotic 16S and eukaryotic 18S references, removes organellar records by default, shortens reference IDs, combines taxonomy, and builds minimap2 indexes. `--index-jobs 1` is the memory-safe setting. If a previous build was interrupted, inspect `refs/logs/` and rerun with `--force` only when overwriting those partial outputs is intended.

Check the resulting reference bundle before profiling samples:

```bash
test -s refs/SILVA_138.2_SSURef_NR99_tax_silva.dna.arc_bac.shortid.fasta
test -s refs/SILVA_138.2_SSURef_NR99_tax_silva.dna.arc_bac.shortid.fasta.mmi
test -s refs/SILVA_138.2_SSURef_NR99_tax_silva.dna.euk.shortid.fasta
test -s refs/UNITE_public_all_19.02.2025.shortid.fasta
test -s refs/ref_taxonomy.tsv

metamarker_profile --check-deps --ref-dir refs --markers 16S,18S,ITS
```

Each successful `test -s` is silent. A non-zero shell exit status means the named file is missing or empty. The dependency check verifies the external programs and the reference files needed by the selected markers.

### Step 3 — prepare and validate `data_path.tsv`

Create a tab-delimited file, not a comma-delimited CSV. It needs one row per sample and at least `sample_id`, `r1_path`, and `r2_path`. Put analysis metadata in the same table so it is carried into the final long table:

```tsv
sample_id	year	month	depth	site	site_type	group	r1_path	r2_path
202311_MF1_00-10	2023	11	00-10	MF1	MF	control	/data/202311_MF1_00-10_R1.fq.gz	/data/202311_MF1_00-10_R2.fq.gz
202311_MF1_10-20	2023	11	10-20	MF1	MF	control	/data/202311_MF1_10-20_R1.fq.gz	/data/202311_MF1_10-20_R2.fq.gz
```

Use absolute FASTQ paths when runs may start from different working directories. Sample IDs must be non-empty, unique, and must not contain `/`; simple letters, numbers, dots, underscores, and hyphens are safest.

Quick checks:

```bash
head -n 3 data_path.tsv

# This must print nothing; any output is a duplicated sample_id.
cut -f1 data_path.tsv | tail -n +2 | sort | uniq -d

# Optional FASTQ structure/count check; repeat for additional samples as needed.
seqkit stats -T \
  /data/202311_MF1_00-10_R1.fq.gz \
  /data/202311_MF1_00-10_R2.fq.gz
```

The pipeline matches manifest columns by name, not by position. Its dry run checks that every listed FASTQ exists and is non-empty; Step 01 then validates/counts FASTQ records.

### Step 4 — preflight with a dry run

Use the same marker, reference, output, and resource options planned for the real run:

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --ref-dir refs \
  --markers 16S,18S,ITS \
  --rank genus \
  --jobs 4 \
  --threads-per-sample 10 \
  --dry-run
```

The dry run checks input FASTQ paths, dependencies, and the selected reference FASTA/index/taxonomy files. It also writes `sample_manifest.tsv`, `run_config.tsv`, and a log under the output directory, but it does not execute Steps 01–04. Review the resolved paths:

```bash
cat metamarker_profile_out/run_config.tsv
head -n 3 metamarker_profile_out/sample_manifest.tsv
```

### Step 5 — run Steps 01–04

Remove only `--dry-run` from the checked command:

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --ref-dir refs \
  --markers 16S,18S,ITS \
  --rank genus \
  --jobs 4 \
  --threads-per-sample 10
```

The steps run in dependency order:

| Step | Reads | Requires | Main output |
|---|---|---|---|
| 01 `reads_count` | original R1/R2 | FASTQ files; optional `seqkit` | `reads_stat.tsv` |
| 02 `extract` | original R1/R2 | marker reference FASTA + BBDuk | `02_marker_reads/` |
| 03 `align` | Step 02 marker FASTQ | minimap2 indexes + samtools | `03_align/<marker>/*.bam` |
| 04 `abundance` | Step 03 BAM | `reads_stat.tsv` + `ref_taxonomy.tsv` | `all.marker_rpm.<rank>.long.tsv` and QC tables |

For a long server run, preserve all task logs with `--keep-task-logs`. Otherwise successful task logs are removed and failed task logs remain under `.tmp/task_logs/`.

### Step 6 — verify completion before downstream analysis

```bash
test -s metamarker_profile_out/reads_stat.tsv
test -s metamarker_profile_out/all.marker_rpm.genus.long.tsv
test -s metamarker_profile_out/all.marker_rpm.genus.assignment_stats.tsv
test -s metamarker_profile_out/all.marker_rpm.assignment_qc.tsv

wc -l metamarker_profile_out/reads_stat.tsv
wc -l metamarker_profile_out/all.marker_rpm.genus.long.tsv
head -n 3 metamarker_profile_out/all.marker_rpm.assignment_qc.tsv

find metamarker_profile_out/03_align -name '*.bam' -type f -exec samtools quickcheck -v {} +
```

`samtools quickcheck -v` prints nothing when all BAM files pass its basic integrity check. Also inspect `reads_stat.tsv` for unexpectedly low read totals and `all.marker_rpm.assignment_qc.tsv` for unexpectedly low alignment/assignment rates or high mate discordance before interpreting biology.

### Step 7 — choose the downstream branch

- For diversity, differential abundance, biomarkers, networks, environmental associations, temporal/spatial analysis, or functional profiles, continue with [R analysis templates](#r-analysis-templates).
- To recover reads for a particular lineage and optionally assemble them, continue with [Extract Reads For Lineage Validation](#extract-reads-for-lineage-validation).
- To rerun only part of the main workflow, use the dependency table in [Run only selected steps](#run-only-selected-steps) and the restart guide below it.

---

## Installation

### 1. Optional: create an environment

Use a dedicated Python environment so Python dependencies do not mix with system packages:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -U pip
```

### 2. Install directly from GitHub

For normal use, install the latest repository version directly with pip:

```bash
python3 -m pip install "git+https://github.com/ypchan/metamarker_profile.git"
```

### 3. Or clone and install locally

```bash
gh repo clone ypchan/metamarker_profile
cd metamarker_profile
python3 -m pip install .
```

or:

```bash
git clone https://github.com/ypchan/metamarker_profile.git
cd metamarker_profile
python3 -m pip install .
```

For development, use editable mode from the cloned repository:

```bash
python3 -m pip install -e .
```

Installed commands:

```bash
which metamarker_profile
metamarker_profile --help
```

The Python package install covers Python dependencies. External tools `bbduk.sh`, `minimap2`, and `samtools`, plus optional `seqkit`, still need to be available in `PATH`.

### 4. Syntax check

```bash
python3 -m compileall metamarker_profile
```

This checks the installed Python package source. If `Rscript` is available, R analysis templates can be parsed separately:

```bash
Rscript -e 'files <- list.files("scripts", pattern="[.]R$", full.names=TRUE); invisible(lapply(files, parse))'
```

---

## Update

For direct GitHub installs, upgrade with:

```bash
python3 -m pip install -U "git+https://github.com/ypchan/metamarker_profile.git"
```

For a cloned regular pip install, update after pulling new code:

```bash
cd metamarker_profile
git pull --ff-only
python3 -m pip install -U .
```

For an editable install, pull the repository and rerun checks:

```bash
git pull --ff-only
python3 -m compileall metamarker_profile
```

The aligner is now minimap2 with `.mmi` indexes. The options are `--minimap2-threads`, `--minimap2-max-threads`, `--minimap2-preset sr`, and `--minimap2-N`; old minibwa options and indexes are incompatible. Existing minibwa BAM checkpoints are not reused for alignment. A run including `align` recomputes abundance even when an old abundance table exists. Use a fresh output directory when changing the reference library: the extraction stage must also use the new FASTA, and existing extraction checkpoints do not fingerprint references.

---

## Dependencies

### Required runtime tools

| Tool | Used in | Purpose |
|---|---:|---|
| `python3` | all steps | workflow driver, scheduling, streaming BAM parsing, table generation |
| `polars` | Step 04 | best-hit abundance aggregation |
| `rich`, `rich-argparse` | CLI | help text, progress display, structured logging |
| `bbduk.sh` | Step 02 | marker candidate-read extraction |
| [`minimap2`](https://github.com/lh3/minimap2) | Step 03 | short-read alignment to marker reference indexes |
| [`samtools`](https://www.htslib.org/doc/samtools-view.html) | Steps 03–04 | stream SAM into compressed BAM and decode BAM records |

`seqkit` is optional. With `--read-count-method auto`, the pipeline uses `seqkit` when available and falls back to native Python FASTQ counting if `seqkit` is unavailable or does not return complete counts for both mates.

### Optional tools

| Tool | Purpose |
|---|---|
| `minimap2` | all-vs-all overlap discovery and read-to-contig validation in the optional lineage assembly workflow |
| `miniasm` | assemble lineage-extracted `merged_segments.fq.gz` from minimap2 all-vs-all overlaps |
| `Rscript` | syntax checks for R analysis templates |
| `mamba` / `conda` | environment management |
| `aria2c` | faster reference download |

### Example conda environment

```bash
mamba create -n metamarker_profile -c conda-forge -c bioconda \
  python polars rich rich-argparse seqkit minimap2 miniasm samtools bbmap \
  r-base r-ggplot2 r-vegan r-igraph

mamba activate metamarker_profile
```

---

## Reference database

`metamarker_profile` expects a compact reference directory containing processed FASTA files, minimap2 indexes, and a combined taxonomy table.

Default reference directory:

```text
./refs
```

Reference directory resolution order:

1. `METAMARKER_PROFILE_REF_DIR`
2. `METAMARKER_PROFILE_REF_CONFIG`, defaulting to `~/.config/metamarker_profile/ref_dir`
3. `./refs` in the current working directory

You can always override it at runtime:

```bash
metamarker_profile --ref-dir /path/to/refs ...
```

To set a persistent default reference directory:

```bash
mkdir -p ~/.config/metamarker_profile
printf '%s\n' /path/to/refs > ~/.config/metamarker_profile/ref_dir
```

### Expected reference files

```text
refs/
├── SILVA_138.2_SSURef_NR99_tax_silva.dna.arc_bac.shortid.fasta
├── SILVA_138.2_SSURef_NR99_tax_silva.dna.arc_bac.shortid.fasta.mmi
├── SILVA_138.2_SSURef_NR99_tax_silva.dna.euk.shortid.fasta
├── SILVA_138.2_SSURef_NR99_tax_silva.dna.euk.shortid.fasta.mmi
├── UNITE_public_all_19.02.2025.shortid.fasta
├── UNITE_public_all_19.02.2025.shortid.fasta.mmi
└── ref_taxonomy.tsv
```

### Download raw SILVA SSURef NR99

Run this from the cloned repository root:

```bash
mkdir -p raw_refs

aria2c \
  -c \
  -x 16 \
  -s 16 \
  -k 1M \
  --file-allocation=none \
  -d raw_refs \
  -o SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  "https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"

aria2c \
  -c \
  -d raw_refs \
  -o SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz.md5 \
  "https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz.md5"

gzip -t raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
(cd raw_refs && md5sum -c SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz.md5)
```

`scripts/build_ref_files.py` converts `U/u` to `T/t` while processing, so a separate conversion is not required. If a standalone DNA copy is wanted for another workflow, create it safely without overwriting the download:

```bash
zcat raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  | awk '
      /^>/ { print; next }
      { gsub(/U/, "T"); gsub(/u/, "t"); print }
    ' \
  | gzip -c > raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.dna.fasta.gz

gzip -t raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.dna.fasta.gz
```

### Download raw UNITE ITS

Open the official [UNITE Resources page](https://unite.ut.ee/repository.php), find **Full "UNITE+INSD" dataset**, and select the **Fungi** release dated 19.02.2025 (DOI `10.15156/BIO/3301227`). Extract the downloaded archive if necessary, keep its FASTA file, gzip it if necessary, and save it as:

```text
raw_refs/UNITE_public_all_19.02.2025.fasta.gz
```

For an uncompressed downloaded FASTA, compress and rename it without deleting the source first:

```bash
gzip -c /path/to/downloaded_UNITE.fasta \
  > raw_refs/UNITE_public_all_19.02.2025.fasta.gz
```

The current `build_ref_files.py` implementation assigns `euk_group=Fungi` to every UNITE record. Do not substitute the all-eukaryotes release (`10.15156/BIO/3301228`) unless the builder and downstream grouping logic are updated accordingly; otherwise non-fungal records would be mislabeled as fungi.

The local name also matters because the default main-pipeline reference path is derived from `UNITE_public_all_19.02.2025`. If a different fungal UNITE release is used, either rename the processed bundle consistently or pass `--ref-its`, `--index-its`, and `--taxonomy` explicitly to the main command. Always record the actual release in the analysis methods.

Verify both downloads before starting the long reference build:

```bash
gzip -t raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
gzip -t raw_refs/UNITE_public_all_19.02.2025.fasta.gz
```

### Build the complete processed reference bundle (recommended)

From the repository root, run:

```bash
python3 scripts/build_ref_files.py \
  --silva raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  --unite raw_refs/UNITE_public_all_19.02.2025.fasta.gz \
  --outdir refs \
  --threads 1 \
  --index-jobs 1 \
  --index-threads 8
```

This single command performs all reference preparation steps:

1. reads plain or gzip-compressed SILVA and UNITE FASTA;
2. normalizes sequences to uppercase DNA;
3. removes SILVA mitochondria/chloroplast/plastid lineages by default;
4. splits SILVA records into arc/bac 16S and eukaryotic 18S FASTA;
5. writes an ITS FASTA from UNITE;
6. replaces long FASTA headers with unique short reference IDs;
7. writes per-database taxonomy tables and `refs/ref_taxonomy.tsv`;
8. filters prokaryotic 16S references by domain-specific length and dereplicates exact full-length sequences within each source/marker;
9. writes member mappings and classification-conflict summaries, synchronizes the FASTA and taxonomy, and builds `.mmi` indexes using the `sr` preset.

Reference processing logs are written under `refs/logs/`. Existing outputs are never overwritten unless `--force` is passed. Useful variations are:

```bash
# Build FASTA and taxonomy only; add indexes later.
python3 scripts/build_ref_files.py \
  --silva raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  --unite raw_refs/UNITE_public_all_19.02.2025.fasta.gz \
  --outdir refs \
  --skip-index

# Show exact progress totals at the cost of one extra FASTA pass.
python3 scripts/build_ref_files.py \
  --silva raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  --unite raw_refs/UNITE_public_all_19.02.2025.fasta.gz \
  --outdir refs \
  --count-records \
  --index-jobs 1 \
  --index-threads 8
```

Do not run the second example over the first output directory unless `--force` is intentionally added; choose one build command.

After the build, check marker counts in the taxonomy table:

```bash
head -n 2 refs/ref_taxonomy.tsv
cut -f2 refs/ref_taxonomy.tsv | tail -n +2 | sort | uniq -c
```

The count summary should contain the markers supplied by the raw inputs: SILVA normally contributes `16S` and `18S`, and UNITE contributes `ITS`.

### Choose SILVA or GTDB R232 independently

SILVA and GTDB R232 are separate SSU reference choices, with independent FASTAs, indexes, taxonomies, and profiling outputs. They are never concatenated. Build one SSU source per reference directory; `--silva` and `--gtdb-ssu` cannot be used together. ITS continues to use the existing UNITE release with either choice.

GTDB inputs are official SSU FASTA files with seven rank-prefixed taxa in each header. Obtain the bacterial and archaeal representative files from the [GTDB R232.0 release](https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/):

```bash
mkdir -p raw_refs
curl -fL https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/bac120_ssu_reps_r232.fna.gz -o raw_refs/bac120_ssu_reps_r232.fna.gz
curl -fL https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/ar53_ssu_reps_r232.fna.gz -o raw_refs/ar53_ssu_reps_r232.fna.gz
```

Check downloads against the release's [MD5SUM.txt](https://data.gtdb.ecogenomic.org/releases/release232/232.0/MD5SUM.txt). The builder records local SHA256 values for reproducibility; a filename containing `r232` alone does not authenticate a release.

#### GTDB-only 16S reference (no SILVA or UNITE required)

After downloading the two GTDB R232 SSU files above, run from the repository root:

```bash
python scripts/build_ref_files.py \
  --gtdb-ssu raw_refs/bac120_ssu_reps_r232.fna.gz \
  --gtdb-ssu raw_refs/ar53_ssu_reps_r232.fna.gz \
  --outdir refs_gtdb232_16s \
  --min-length-archaea 900 \
  --min-length-bacteria 1200 \
  --threads 1 \
  --index-jobs 1 \
  --index-threads 8
```

This builds only a GTDB-derived 16S reference, containing bacterial and archaeal SSU sequences. It applies the inclusive length cutoffs and NR100 processing described below, writes taxonomy and QC tables, and builds the minimap2 index. To use just one GTDB domain, supply only its corresponding `--gtdb-ssu` argument.

Main outputs:

```text
refs_gtdb232_16s/
├── GTDB_r232.16S.shortid.fasta
├── GTDB_r232.16S.shortid.fasta.mmi
├── GTDB_r232.taxonomy.tsv
├── GTDB_r232.sequence_sources.tsv
├── ref_taxonomy.tsv
├── reference_sources.tsv
├── GTDB_r232.16S.shortid.fasta.length_qc.tsv
├── GTDB_r232.16S.shortid.fasta.excluded.tsv
├── GTDB_r232.16S.shortid.fasta.nr100_members.tsv
├── GTDB_r232.16S.shortid.fasta.nr100_groups.tsv
├── GTDB_r232.16S.shortid.fasta.nr100_rank_summary.tsv
└── logs/
```

Profile only 16S against that bundle:

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir profile_gtdb232_16s \
  --ref-dir refs_gtdb232_16s \
  --ref-16s refs_gtdb232_16s/GTDB_r232.16S.shortid.fasta \
  --markers 16S \
  --rank genus \
  --jobs 4 \
  --threads-per-sample 8
```

Both `--markers 16S` and the explicit GTDB `--ref-16s` path matter: the pipeline otherwise defaults to `16S,ITS` and a SILVA 16S filename. The matching `.mmi` and `ref_taxonomy.tsv` are resolved automatically from the paths above. This example requires no ITS or 18S references.

#### Optional bundles including UNITE ITS

For analyses that also include ITS, build the SILVA bundle and the GTDB bundle independently (choose either, or run both for separate analyses):

```bash
python scripts/build_ref_files.py \
  --silva raw_refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \
  --unite raw_refs/UNITE_public_all_19.02.2025.fasta.gz \
  --outdir refs_silva --threads 1 --index-jobs 1 --index-threads 8

python scripts/build_ref_files.py \
  --gtdb-ssu raw_refs/bac120_ssu_reps_r232.fna.gz \
  --gtdb-ssu raw_refs/ar53_ssu_reps_r232.fna.gz \
  --unite raw_refs/UNITE_public_all_19.02.2025.fasta.gz \
  --outdir refs_gtdb232 --threads 1 --index-jobs 1 --index-threads 8

metamarker_profile --input data_path.tsv --outdir profile_silva \
  --ref-dir refs_silva \
  --markers 16S,ITS --rank genus --jobs 4 --threads-per-sample 8

metamarker_profile --input data_path.tsv --outdir profile_gtdb232 \
  --ref-dir refs_gtdb232 \
  --ref-16s refs_gtdb232/GTDB_r232.16S.shortid.fasta \
  --markers 16S,ITS --rank genus --jobs 4 --threads-per-sample 8
```

For GTDB, `--ref-16s` selects only the GTDB FASTA for extraction and its `.mmi` for alignment. The default 16S filename remains SILVA for existing users. The GTDB bundle contains `GTDB_r232.16S.shortid.fasta[.mmi]`, `GTDB_r232.taxonomy.tsv`, `GTDB_r232.sequence_sources.tsv`, and `reference_sources.tsv`. Each bundle's `ref_taxonomy.tsv` covers its selected SSU source and optional UNITE ITS; it does not mix SILVA and GTDB SSU taxonomy. SILVA-derived 18S is available in the SILVA bundle; the GTDB bundle provides 16S only, plus ITS when UNITE is supplied.

GTDB bacterial and archaeal SSU inputs belong to the same GTDB R232 source and are written to its 16S FASTA. IDs receive a `GTDB_R232_` prefix. Header annotations after the taxonomy are excluded from species names. Empty, malformed, or non-prokaryotic GTDB entries fail the build. Archaeal 16S references shorter than 900 bp and bacterial 16S references shorter than 1,200 bp are removed before NR100 dereplication. Exact duplicate sequences receive shared-prefix taxonomy; all original member annotations are retained in audit tables. Different surviving reference sequences can still tie during short-read alignment; those ties retain the existing deterministic best-hit rule. The [GTDB file descriptions](https://data.gtdb.ecogenomic.org/releases/release232/232.0/FILE_DESCRIPTIONS.txt) describe representative SSU selection and its QC limitations.

### Reference length filtering, NR100, and taxonomy conflicts

The reference builder now performs these steps automatically before indexing:

1. Apply existing source parsing and organelle filtering, then normalize sequence case and convert U to T.
2. Retain **Archaea 16S >=900 bp** and **Bacteria 16S >=1200 bp**. These inclusive thresholds apply to both SILVA and GTDB. Override with `--min-length-archaea` and `--min-length-bacteria` (positive integers, bp). No new length cutoff is imposed on 18S or ITS. Length counts normalized FASTA symbols, including ambiguity symbols; this is not a complete SILVA alignment-quality or chimera screen.
3. Group only exact, equal-length sequences within one source/marker FASTA. Reverse complements are equivalent; ambiguity symbols are literal (`N` is not a wildcard). Partial matches and identical prefixes are not merged. SILVA and GTDB remain separate.
4. Write one canonical-strand sequence per group, using its first input member's ID. This ID identifies the sequence; it does **not** select that member's taxonomy. For duplicate groups, retain the common taxonomy prefix and set the first differing or missing rank and all lower ranks to `Unclassified`. Singleton annotations are preserved. For example, different species in the same genus retain that genus; different genera in the same family retain that family. Missing labels are reported separately from disagreement between known labels.
5. Rewrite each processed taxonomy and `ref_taxonomy.tsv` to match the surviving FASTA IDs exactly. Build indexes from these filtered NR100 FASTAs.

The raw downloads are unchanged. `GTDB_r232.sequence_sources.tsv` records imported GTDB IDs, including those later filtered or collapsed; join it to the following QC tables to trace their final status. Source summaries report final NR100 sequence counts; length-QC inputs are records reaching the length stage after source parsing/organelle filtering.

Each processed `NAME.shortid.fasta` has these companion files:

| File suffix appended to FASTA filename | Contents |
|---|---|
| `.length_qc.tsv` | Input, retained, removed counts and retention fraction per marker/domain/phylum, with minimum length |
| `.excluded.tsv` | Removed reference IDs, taxonomy group, measured length, cutoff and reason |
| `.nr100_members.tsv` | Every length-passing original ID, output reference ID, strand relative to output, and original taxonomy |
| `.nr100_groups.tsv` | One row per NR100 group: length, member count, conflicting ranks, first conflict, missing ranks and output taxonomy |
| `.nr100_rank_summary.tsv` | Per-rank conflict/missing counts, with total unique groups, duplicate groups, retained input records and total conflicting groups |

`label_conflict_groups` counts differing known labels at that rank and may overlap across ranks. `first_conflict_groups` counts only the highest-rank disagreement per group. `lineage_conflict_groups` includes groups whose ancestry already conflicts at a higher rank. Missing annotations have their own counter and are not counted as conflicting known names. The total/duplicate-group columns supply explicit denominators; do not interpret the fraction of duplicate groups with conflicts as a fraction of all references.

These reports audit the supplied **parsed labels**. In particular, the existing SILVA header parser uses positional rank mapping; unranked or irregular SILVA paths need validation against official rank metadata before interpreting a rank-conflict report as taxonomic ground truth. NR100 of a SILVA NR99 download audits that input subset only. NR100 shared-prefix labels do not resolve short-read ambiguity between different reference sequences, and the existing read-level ambiguity counters are not a measure of NR100 conflicts.

QC uses a temporary SQLite sequence index under the output directory with a 32 MiB SQLite page cache; sequence/index disk use grows with reference input size, while Python still retains taxonomy metadata. Temporary files are removed on normal completion or handled exceptions. A hard interruption can leave temporary directories and partial build outputs; restart in a new directory or use `--force` only when replacement is intended. An empty filtered FASTA has header-only taxonomy/reports and receives no index; profiling that marker will fail dependency checks rather than use an unrelated reference.

### Updated profiling defaults

The main command now defaults to **`--rank genus`** and **query coverage >=0.80** for 16S, 18S and ITS. Identity remains 0.97/0.97/0.95; minimum aligned length remains 80 bp; MAPQ remains 0. The lineage-read extraction helper uses saved run thresholds, falling back to the new 0.80 coverage defaults only when settings are absent.

For data confirmed to be predominantly PE150, optionally request a 100 bp minimum alignment:

```bash
metamarker_profile --input data_path.tsv --outdir profile_silva_qc \
  --ref-dir refs_silva --markers 16S,ITS \
  --min-aln-len-16s 100 --min-aln-len-its 100
```

At 150 bp read length, the 0.80 coverage requirement already demands at least 120 aligned query bases. The optional 100 bp threshold mainly changes handling of shorter trimmed reads; it is not a claim of species-level accuracy. The 16S reference-length defaults follow the [SILVA reference criteria](https://doi.org/10.1093/nar/gks1219); query coverage is a workflow setting rather than a universal taxonomic boundary.

**Migration:** rebuild reference bundles in new directories to apply length filtering and NR100. Run profiling in new output directories so extraction and alignment use the new FASTA/index. Do not combine old BAM reference IDs with a newly dereplicated taxonomy. If only changing read filters with the same reference bundle, rerun `--steps abundance --force` to bypass existing abundance outputs.

### Performance and resource management

- FASTA preparation defaults to one process, eliminating one Future per sequence and per-record progress updates. `--threads N` retains its option name but now selects N preparation processes with ordered, bounded batches; `--batch-size` defaults to 5000. Increase processes only after measuring your files, since serialization and startup can outweigh the gain.
- Abundance uses the existing Polars engine. Repeated taxonomy/length combinations are aggregated before constructing all rank lineages; integer read counts and weighted lengths preserve the RPM/RPKM formulas.
- CIGAR metrics have a bounded 65,536-entry cache. Workflow queues hold at most twice the active worker count.
- Alignment concurrency reserves two additional CPU slots per task for streaming/I/O and BAM conversion; abundance reserves one for SAM decoding. These are scheduling estimates, not OS-enforced limits. A single task still runs if the requested total is smaller than its estimate. BBDuk heap usage can reach `jobs × --bbmap-mem`; choose jobs to fit RAM. Each abundance process retains its own taxonomy and best-hit dictionaries.
- The builder scans reference bases before indexing to prevent a multi-part `.mmi` and hashes source files for provenance. These extra sequential reads are intentional. Use `--index-jobs 1` to limit peak RAM.

Regression checks: `python -m unittest discover -s tests -v`. Benchmarks must distinguish abundance-only aggregation from end-to-end FASTQ processing; timings depend on storage, reference redundancy, and worker counts.

### Build minimap2 indexes manually

The helper builds `.fasta.mmi` indexes with the `sr` preset. Use the helper for large references: it sizes `-I` above the total reference bases to produce a single-part index. Index construction holds the selected reference in memory. Manual commands for references below 8 billion bases:

```bash
REF_DIR=refs
minimap2 -x sr -I 8G -t 8 -d "$REF_DIR/SILVA_138.2_SSURef_NR99_tax_silva.dna.arc_bac.shortid.fasta.mmi" "$REF_DIR/SILVA_138.2_SSURef_NR99_tax_silva.dna.arc_bac.shortid.fasta"
minimap2 -x sr -I 8G -t 8 -d "$REF_DIR/SILVA_138.2_SSURef_NR99_tax_silva.dna.euk.shortid.fasta.mmi" "$REF_DIR/SILVA_138.2_SSURef_NR99_tax_silva.dna.euk.shortid.fasta"
minimap2 -x sr -I 8G -t 8 -d "$REF_DIR/UNITE_public_all_19.02.2025.shortid.fasta.mmi" "$REF_DIR/UNITE_public_all_19.02.2025.shortid.fasta"
```

Use `--index-jobs` for concurrent FASTA indexes, `--index-threads` for minimap2 threads per index, or `--skip-index` to create only FASTA/taxonomy files. Index construction can use substantial memory, so keep `--index-jobs 1` when memory is limited.

### Combined taxonomy format

`ref_taxonomy.tsv` must contain:

```tsv
ref_id	marker	domain	euk_group	phylum	class	order	family	genus	species
AB000393.1.1510	16S	Bacteria	NA	Pseudomonadota	Gammaproteobacteria	Enterobacterales	Vibrionaceae	Vibrio	Vibrio_halioticoli
UDB016649	ITS	Fungi	Fungi	Ascomycota	Sordariomycetes	Hypocreales	Nectriaceae	Fusarium	Fusarium_sp
```

Reference parsing rules:

- SILVA `Bacteria` and `Archaea` records are treated as `16S`.
- SILVA `Eukaryota` records are treated as `18S`.
- UNITE records are treated as `ITS` and are assigned `euk_group=Fungi` by the current builder.
- `euk_group` is metadata, not an eighth taxonomy rank. Use it to separate fungal eukaryotes from other eukaryotic groups. Recommended values include `Fungi`, `Metazoa`, `Viridiplantae`, `Alveolata`, `Stramenopiles`, `Rhizaria`, and `Amoebozoa`; use `NA` for non-eukaryotic records.
- Taxonomy files without `euk_group` are rejected. Rebuild refs with `scripts/build_ref_files.py` so every record has an explicit `euk_group`.
- SILVA records containing the configured organelle keywords are removed by default (`Mitochondria`, `Chloroplast`, and `Plastid`).

---

## Input format

Multi-sample mode uses a tab-delimited file with a header. Columns are matched by name, not by position.

### Required columns

| Column | Meaning |
|---|---|
| `sample_id` | unique sample ID; avoid spaces and `/` |
| `r1_path` | path to clean R1 FASTQ or FASTQ.gz |
| `r2_path` | path to clean R2 FASTQ or FASTQ.gz |

### Optional metadata columns

`year`, `month`, `depth`, `site`, `site_type`, `group`, `habitat`, `replicate`, or any other metadata columns are allowed. Extra metadata columns are carried into long abundance outputs.

Example:

```tsv
sample_id	year	month	depth	site_type	r1_path	r2_path
202311_MF1_00-10	2023	11	00-10	MF	/data/202311_MF1_00-10_R1.fq.gz	/data/202311_MF1_00-10_R2.fq.gz
202311_MF1_10-20	2023	11	10-20	MF	/data/202311_MF1_10-20_R1.fq.gz	/data/202311_MF1_10-20_R2.fq.gz
```

---

## Run the pipeline

### Default 16S + ITS run

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --markers 16S,ITS \
  --rank genus \
  --jobs 4 \
  --threads-per-sample 10
```

### 16S + 18S + ITS run

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --markers 16S,18S,ITS \
  --rank genus \
  --jobs 4 \
  --threads-per-sample 10
```

### Single-sample run

```bash
metamarker_profile \
  --sample-id 202311_MF1_00-10 \
  --r1 /data/202311_MF1_00-10_R1.fq.gz \
  --r2 /data/202311_MF1_00-10_R2.fq.gz \
  --outdir metamarker_profile_out
```

### Dry run

Use this before long cluster runs:

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --markers 16S,ITS \
  --dry-run
```

### Run only selected steps

```bash
# only count reads
metamarker_profile --input data_path.tsv --outdir metamarker_profile_out --steps reads_count

# extract + align only
metamarker_profile --input data_path.tsv --outdir metamarker_profile_out --steps extract,align

# recompute abundance from existing BAM files
metamarker_profile --input data_path.tsv --outdir metamarker_profile_out --steps abundance --rank genus
```

Selected steps do not automatically create missing upstream files. Use this prerequisite table before starting in the middle:

| Requested step | Files that must already exist when upstream steps are omitted |
|---|---|
| `reads_count` | original R1/R2 FASTQ only |
| `extract` | original R1/R2 FASTQ and selected reference FASTA |
| `align` | `02_marker_reads/<marker>/<sample>.<marker>.R1.fq.gz` and `.R2.fq.gz`, plus the selected minimap2 index |
| `abundance` | `reads_stat.tsv`, every selected `03_align/<marker>/<sample>.<marker>.bam`, and `ref_taxonomy.tsv` |

Always repeat `--input`, `--outdir`, `--ref-dir`, and `--markers` when splitting a run into multiple commands. Repeat any non-default thresholds as well. The program writes the current invocation to `run_config.tsv`; it does not automatically reuse every option from an older invocation.

### Resume and rerun guide

Resume is enabled by default. Reissuing the same complete command skips completed outputs/checkpoints and continues unfinished work. Use `--force` when parameters changed and affected outputs must be regenerated.

| Situation | Recommended action |
|---|---|
| run stopped unexpectedly | rerun the identical command; do not add `--force` initially |
| FASTQ paths or read files changed | rerun `--steps reads_count,extract,align,abundance --force` |
| BBDuk extraction settings changed | rerun `--steps extract,align,abundance --force` |
| minimap2 settings or indexes changed | rerun `--steps align,abundance --force` |
| identity, alignment-length, qcov, MAPQ, or rank changed | rerun `--steps abundance --force` using existing `reads_stat.tsv` and BAM files |
| only add the 18S marker to a completed 16S/ITS run | first run `--markers 16S,18S,ITS --steps extract,align` without `--force` so existing marker tasks resume; then run `--markers 16S,18S,ITS --steps abundance --force` |
| old output contains minimap2/PAF alignments | include `align` to create current BAM outputs; abundance-only cannot consume old PAF files |

`--force` applies to all steps selected in that invocation. Before using it on a large run, confirm the step list so expensive unaffected stages are not repeated. `--no-resume` ignores checkpoints/output checks for the selected steps; for intentional parameter changes, `--force` communicates the overwrite intent more clearly.

---

## Step-by-step parameters

### Step 01 — counting reads

Counts reads from clean FASTQ files and writes `reads_stat.tsv`. In `--read-count-method auto` mode the workflow tries `seqkit stats` first, then falls back to native Python FASTQ counting if `seqkit` does not return complete counts for both mates. R1/R2 may contain different numbers of reads; the workflow records both counts and continues.

| Option | Default | Meaning |
|---|---:|---|
| `--seqkit-threads` | `auto` | threads used by `seqkit stats` per sample |
| `--seqkit-max-threads` | `4` | cap for seqkit threads because gzip/I/O usually bottlenecks first |
| `--read-count-method` | `auto` | `auto`, `seqkit`, or `python`; explicit `seqkit` stays strict |
| `--jobs` | `4` | maximum concurrent workflow tasks |

Output:

```text
reads_stat.tsv
```

Core columns:

```text
sample_id  year  month  depth  r1_path  r2_path  r1_reads  r2_reads  read_count_delta  read_pairs  clean_reads_total
```

Normalization denominator:

```text
clean_reads_total = R1 read count + R2 read count
```

If R1/R2 read counts differ, `read_count_delta` records the difference. Downstream pairing is based on read IDs, not record order.
`read_pairs` is retained as a compatibility estimate (`min(r1_reads, r2_reads)`); abundance normalization uses `clean_reads_total`.

### Step 02 — extract marker candidate reads

Uses `BBDuk` to extract marker-matching R1 and R2 reads independently. This allows input files with different read counts; downstream BAM parsing restores mate relationships by read ID.

| Option | 16S default | 18S default | ITS default | Meaning |
|---|---:|---:|---:|---|
| `--k-*` | `31` | `31` | `25` | k-mer length |
| `--hdist-*` | `0` | `0` | `0` | Hamming distance for k-mer matching |
| `--mkh-*` | `1` | `1` | `1` | minimum k-mer hits |
| `--mink-*` | `0` | `0` | `0` | shorter terminal k-mers; `0` disables |
| `--bbmap-mem` | colspan | colspan | `64G` | Java heap passed to BBDuk |
| `--bbduk-threads` | colspan | colspan | `auto` | BBDuk threads per sample |
| `--bbduk-max-threads` | colspan | colspan | `12` | cap for BBDuk threads |

With the default `mink=0`, BBDuk does not rescue candidates using k-mers shorter than the marker-specific `k` at read ends. A read supported only by a short terminal overlap may therefore be excluded before alignment. Set `--mink-*` to a positive value to enable shorter terminal k-mers.

Output:

```text
02_marker_reads/
├── 16S/<sample>.16S.R1.fq.gz
├── 16S/<sample>.16S.R2.fq.gz
├── ITS/<sample>.ITS.R1.fq.gz
├── ITS/<sample>.ITS.R2.fq.gz
└── stats/<sample>.<marker>.bbduk.stats.txt
```

### Step 03 — align marker reads

Uses one `minimap2` process per sample-marker task and pipes its SAM output directly into `samtools view -b`, producing a compressed BAM without writing an intermediate SAM file. The independently extracted R1 and R2 reads are normalized to `/1` and `/2`, concatenated into one stdin stream, and mapped as independent reads.

R1 and R2 are handled as follows:

```text
raw R1 --BBDuk independently--> marker R1 --label query /1--\
                                                               +--> one FASTQ stdin stream
raw R2 --BBDuk independently--> marker R2 --label query /2--/             |
                                                                            v
                                         minimap2 -a -x sr --frag=no --secondary=yes --sam-hit-only -N 10 INDEX.mmi -
                                                                            |
                                                                     SAM stream
                                                                            |
                                                   samtools view -b -o SAMPLE.MARKER.bam -
                                                                            |
                                                              compressed BAM records
                                                                            |
                                            stream best hit per mate; regroup by read ID
                                                                            |
                                                                 R1/R2 pair arbitration
```

`--frag=no` keeps the labeled mates independent because extracted files may differ in length or order. `--secondary=yes` overrides the `sr` preset's secondary-output setting; `-N` limits secondary hits to 10 by default. `--sam-hit-only` suppresses unmapped records. Pair arbitration remains downstream. Switching aligners can change mappings even with unchanged identity/coverage filters; old and new biological results are not guaranteed identical. See the [minimap2 manual](https://lh3.github.io/minimap2/minimap2.html).

The BAM is intentionally not coordinate-sorted or indexed: Step 04 only needs one sequential scan. This avoids the additional memory, temporary disk, and CPU cost of sorting. BAM compression reduces alignment-file disk usage, while the streaming parser is what reduces peak parsing memory: it retains only the current best alignment for each read mate instead of loading every secondary alignment into Polars.

Minimap2 performs a local alignment of each complete read. Unaligned sequence may remain at either end:

```text
query: 5' [unaligned end] [------ aligned block ------] [unaligned end] 3'
                           ^ identity and aln_len ^
          <------------- query_len; qcov uses aligned query span ------------->
```

The abundance step reconstructs the same metrics from the BAM CIGAR and `NM` edit-distance tag. Query coverage is the query-consuming aligned CIGAR span (`M/I/=/X`) divided by the complete query length, including clipped bases. Alignment length uses `M/I/D/N/=/X`, matching bases are `aln_len - NM`, and identity is `matches / aln_len`. The default `qcov >= 0.80` permits up to 20% of the query to fall outside the aligned span, provided the alignment also passes the minimum identity and 80 bp alignment-length thresholds.

There is no explicit requirement that an alignment touch either end of the query or reference. The parser applies no target-coverage threshold, so a qualifying local hit at a reference end is retained like any other hit.

| Option | Default | Meaning |
|---|---:|---|
| `--minimap2-preset` | `sr` | short-read preset `sr` (must match the index) |
| `--minimap2-N` | `10` | retain and output up to N secondary alignments |
| `--minimap2-threads` | `auto` | minimap2 threads per sample |
| `--minimap2-max-threads` | `12` | cap for minimap2 threads |

Output:

```text
03_align/
├── 16S/<sample>.16S.bam
└── ITS/<sample>.ITS.bam
```

### Step 04 — assign taxonomy and calculate abundance

Streams BAM records through `samtools view -h`, filters alignments, retains one best hit per read mate, assigns each read pair to a single winning hit, and writes long/stat tables. Only the per-mate best hits are converted to Polars tables for abundance aggregation.

| Option | 16S default | 18S default | ITS default | Meaning |
|---|---:|---:|---:|---|
| `--min-identity-*` | `0.97` | `0.97` | `0.95` | minimum alignment identity |
| `--min-aln-len-*` | `80` | `80` | `80` | minimum aligned length |
| `--min-qcov-*` | `0.80` | `0.80` | `0.80` | minimum query coverage |
| `--min-mapq` | colspan | colspan | `0` | minimum MAPQ |
| `--rank` | colspan | colspan | `genus` | `domain,phylum,class,order,family,genus,species,all` |

Best-hit assignment order:

1. identity
2. aligned length
3. matching bases
4. MAPQ
5. query coverage
6. target length
7. mate (`R1` before `R2` only as a deterministic final biological tie-break)
8. target ID

Mate handling is read-level counting with pair-level arbitration by normalized read ID:

- if both mates support the same lineage, both reads are counted for that lineage;
- if only one mate has a valid hit, that one read is counted;
- if mates support different lineages, both reads are assigned to the better mate classification;
- discordant pairs are counted in `discordant_pairs`.
- reads whose own mate-level classification was overridden are counted in `reassigned_discordant_reads`.

Abundance formulas:

```text
marker_rpm  = taxon_marker_reads / clean_reads_total × 1,000,000
marker_rpkm = taxon_marker_reads / (clean_reads_total / 1,000,000) / (mean_target_length_bp / 1,000)
```

Output:

```text
all.marker_rpm.<rank>.long.tsv
all.marker_rpm.<rank>.assignment_stats.tsv
all.marker_rpm.assignment_qc.tsv
```

`assignment_stats` preserves raw assignment counts per requested rank. `assignment_qc` is a rank-independent diagnostic table with rates derived from the same counts; it is not used to filter results.

---

## Extract Reads For Lineage Validation

Use `scripts/extract_lineage_reads_assemble.py` to recover marker reads assigned to a lineage, orient them consistently, and optionally assemble the pooled reads with minimap2 and miniasm. The script can also skip lineage selection and assemble an existing `merged_segments.fq.gz` directly.

### Operating modes

| Mode | Required argument | What it does |
|---|---|---|
| lineage extraction | `--lineage STR` | reads a completed pipeline output, reproduces BAM filtering and pair assignment, extracts matching reads, then optionally assembles them |
| assembly only | `--segments-fastq FILE` | skips the manifest, taxonomy, BAM, and marker-FASTQ stages and assembles the supplied FASTQ |

Lineage extraction follows this flow:

```text
sample_manifest.tsv + run_config.tsv + taxonomy TSV
                         |
                         v
03_align/<marker>/<sample>.<marker>.bam
                         |
              apply saved alignment thresholds
                         |
              choose one best hit per mate
                         |
         assigned pair arbitration or mate-hit filter
                         |
                         v
02_marker_reads/...R1/R2.fq.gz ---> selected_reads.tsv
                         |                    |
                         |                    v
                         +----------> extract selected records
                                              |
                         original R1/R2 FASTQ + oriented merged FASTQ/FASTA
                                              |
                                      minimap2 all-vs-all
                                              |
                                            miniasm
                                              |
                                  GFA + exported FASTA contigs
```

### Input requirements

In lineage-extraction mode, `--outdir` must be a completed `metamarker_profile` output containing:

```text
OUTDIR/
├── sample_manifest.tsv
├── run_config.tsv
├── 02_marker_reads/<MARKER>/<SAMPLE>.<MARKER>.R1.fq.gz
├── 02_marker_reads/<MARKER>/<SAMPLE>.<MARKER>.R2.fq.gz
└── 03_align/<MARKER>/<SAMPLE>.<MARKER>.bam
```

The taxonomy path is taken from `run_config.tsv` unless `--taxonomy FILE` overrides it. The taxonomy TSV must contain `ref_id`, `marker`, `euk_group`, and all seven rank columns from `domain` through `species`; `euk_group` must not be empty. The manifest must contain `sample_id`. Mate identity is recovered from the BAM first/second-mate flags when present, otherwise from the `/1` or `/2` query-name suffix written by the main pipeline; the suffix is stripped to recover the pair ID.

Assembly-only mode expects a standard four-line FASTQ, normally the gzip-compressed `merged_segments.fq.gz` written by this script. `minimap2` and `miniasm` must be in `PATH` when `--assembler miniasm` is selected. They are not required with `--assembler none`.

### Selection details

For each selected sample-marker BAM, the script:

1. Skips unmapped records, targets absent from the taxonomy table, and targets belonging to a different marker; structurally invalid BAM/SAM data is reported as an error.
2. Reconstructs `identity`, alignment length, and query coverage from CIGAR plus the `NM` tag, using the same formulas as Step 04.
3. Applies `min_identity`, `min_aln_len`, `min_qcov`, and `min_mapq` from `OUTDIR/run_config.tsv`. Missing settings fall back to the main workflow defaults: identity `0.97/0.97/0.95`, alignment length `80/80/80`, qcov `0.80/0.80/0.80` for 16S/18S/ITS, and MAPQ `0`.
4. Keeps one best hit for each pair ID and mate, ordered by identity, aligned length, matching bases, MAPQ, qcov, target length, and finally lexical target ID.
5. Applies the requested lineage selection mode.

The script has no separate CLI flags for these alignment thresholds; lineage extraction intentionally reuses the values recorded by the main run.

| `--mode` | Selection behavior |
|---|---|
| `assigned` (default) | reproduces abundance assignment: chooses the better mate classification for each pair and, when that assignment matches the requested lineage, retains every mate in the pair that has a passing hit |
| `mate-hit` | evaluates each mate independently and retains only mates whose own best hit matches the requested lineage |

In `assigned` mode, a discordant pair follows the better mate using the same comparison fields; R1 wins only if all biological comparison fields tie. `read_weight` is the number of passing mates in that assigned pair. In `mate-hit` mode, every selected row has `read_weight=1`.

`--lineage` is tested against both the short value in the selected `--rank` column and the complete prefixed lineage through that rank. It may therefore be either:

```text
Vibrio
d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Vibrionales;f__Vibrionaceae;g__Vibrio
```

Matching is exact by default. Use `--match contains` for substring matching, `--match regex` for a Python regular expression, and `--ignore-case` for case-insensitive matching.

### Sequence extraction and orientation

Selected records are recovered by normalized read ID from the Step 02 marker FASTQs. Output headers are rewritten as:

```text
@<sample_id>|<marker>|<mate>|<pair_id>
```

`reads.R1.fq.gz` and `reads.R2.fq.gz` preserve the original read sequence and quality orientation. By default, reads whose best BAM alignment is on the minus strand are reverse-complemented in `merged_segments.fq.gz` and `merged_segments.fa`; their quality strings are reversed as well. This puts the pooled assembly reads in the reference-hit orientation. Use `--no-orient` to keep their original orientation in the merged files.

If a selected BAM read cannot be found in the marker FASTQ, the script emits a warning and continues. If no reads match the requested lineage, it exits successfully after writing header-only tables and empty FASTQ/FASTA outputs; assembly is skipped.

### Assembly details

With the default assembly settings, the script runs:

```bash
minimap2 -x ava-ont -t 4 merged_segments.fq.gz merged_segments.fq.gz > miniasm.overlaps.paf
miniasm -f merged_segments.fq.gz miniasm.overlaps.paf > miniasm.gfa
```

This is reference-free de novo OLC assembly. The SILVA/UNITE reference is used upstream to select the lineage reads, but no reference sequence is passed to minimap2 overlap discovery or miniasm:

```text
merged reads --all-vs-all overlap--> overlap PAF --layout/string graph--> de novo unitigs
```

Additional tokens from `--minimap2-opts` are inserted before the two FASTQ arguments. Additional tokens from `--miniasm-opts` are inserted before `-f`; quote each option string as one shell argument. GFA `S` records are exported to `miniasm_contigs.fa`. `--min-contig-len` filters this FASTA export only: it does not change overlap detection or graph construction.

Miniasm performs overlap-layout assembly without a polishing step. A successful run can therefore produce zero exported contigs when the input reads do not form a usable overlap graph, and the resulting sequences should be treated as validation/inspection outputs rather than polished consensus sequences.

Miniasm and the minimap2 `ava-ont` preset were designed for long noisy reads. Minimap2's own documentation warns that it does not work well for short-read overlap, and miniasm defaults to a 1000 bp minimum mapping span (`-s 1000`). For typical 100-300 bp marker reads, the default settings will usually be too stringent. The following is an experimental short-overlap starting point, not a universal validated preset:

```bash
python3 scripts/extract_lineage_reads_assemble.py \
  --outdir metamarker_profile_out \
  --rank genus \
  --lineage "Targetus" \
  --markers 16S \
  --assembler miniasm \
  --overlap-preset ava-ont \
  --minimap2-opts "-k 11 -w 5 -m 20" \
  --miniasm-opts "-m 40 -s 40 -c 2"
```

Here `-s 40` lowers miniasm's minimum mapping span/overlap scale, `-m 40` requires at least 40 matching bases, and `-c 2` lowers minimum read coverage during read selection. These permissive values increase false-overlap risk, especially among conserved marker regions or mixed strains, so inspect the overlap graph, read-to-contig coverage, and conflicting bases before accepting a unitig.

### Parameters

Input and lineage matching:

| Option | Default | Description |
|---|---:|---|
| `--lineage STR` | none | lineage value or full lineage path; required unless `--segments-fastq` is used |
| `--segments-fastq FILE` | none | existing merged FASTQ; enables assembly-only mode |
| `--outdir DIR` | `metamarker_profile_out` | completed main-pipeline output directory |
| `--taxonomy FILE` | from `run_config.tsv` | override taxonomy TSV |
| `--rank RANK` | `species` | rank to match: `domain,phylum,class,order,family,genus,species` |
| `--markers LIST` | from run config | comma-separated subset of `16S,18S,ITS`; falls back to all three when absent from the config |
| `--sample-id LIST` | all samples | comma-separated sample IDs |
| `--mode MODE` | `assigned` | `assigned` or `mate-hit` selection semantics described above |
| `--match MODE` | `exact` | `exact`, `contains`, or `regex` |
| `--ignore-case` | off | case-insensitive lineage matching |
| `--output-dir DIR` | generated | lineage mode: `OUTDIR/lineage_extract/<rank>_<safe_lineage>`; assembly-only mode: input FASTQ directory |

For the generated directory name, characters outside letters, digits, `.`, `_`, and `-` are replaced with `_`; leading/trailing punctuation is removed and the lineage component is limited to 80 characters. This sanitization affects the directory name only, not lineage matching.

Assembly:

| Option | Default | Description |
|---|---:|---|
| `--no-orient` | off | do not orient merged reads by their best BAM alignment strand; lineage mode only |
| `--assembler NAME` | `miniasm` | `miniasm` to assemble or `none` to stop after extraction |
| `--assembly-threads INT` | `4` | minimap2 overlap-search threads; does not control BAM parsing |
| `--overlap-preset STR` | `ava-ont` | minimap2 all-vs-all preset |
| `--minimap2-opts STR` | empty | extra minimap2 overlap options, quoted as one string |
| `--miniasm-opts STR` | empty | extra miniasm options, quoted as one string |
| `--min-contig-len INT` | `0` | minimum GFA segment length exported to FASTA |

Runtime, resume, and help:

| Option | Default | Description |
|---|---:|---|
| `--jobs INT` | `4` | parallel sample-marker BAM parsing workers; FASTQ extraction is not parallelized by this setting |
| `--force` | off | recompute completed stages and overwrite their outputs |
| `--no-resume` | off | disable checkpoint-based stage skipping for this run |
| `--quiet` | off | suppress the run-plan panel and progress bars |
| `--help-input` | - | show detailed input requirements and exit; `--help_input` is an alias |
| `--help-default` | - | show inherited thresholds and default commands; `--help_default` is an alias |
| `-h`, `--help` | - | show the full CLI reference |

Resume is enabled by default. A stage is skipped only when `extract_lineage_reads_assemble.log` contains its `STAGE_DONE` marker and every expected output for that stage exists. `--force` and `--no-resume` both cause stages to run again; `--force` explicitly requests replacement of completed results.

### Usage examples

Extract one genus from 16S data and assemble it:

```bash
python3 scripts/extract_lineage_reads_assemble.py \
  --outdir metamarker_profile_out \
  --rank genus \
  --lineage "Targetus" \
  --markers 16S \
  --jobs 8 \
  --assembler miniasm \
  --assembly-threads 8 \
  --minimap2-opts "-k 11 -w 5 -m 20" \
  --miniasm-opts "-m 40 -s 40 -c 2"
```

Keep only mates whose own hit contains the requested genus, limit the scan to two samples, and stop after extraction:

```bash
python3 scripts/extract_lineage_reads_assemble.py \
  --outdir metamarker_profile_out \
  --rank genus \
  --lineage "Target" \
  --match contains \
  --mode mate-hit \
  --sample-id sample01,sample02 \
  --markers 16S,18S \
  --assembler none
```

Match a complete lineage copied from `all.marker_rpm.genus.long.tsv`:

```bash
python3 scripts/extract_lineage_reads_assemble.py \
  --outdir metamarker_profile_out \
  --rank genus \
  --lineage 'd__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Vibrionales;f__Vibrionaceae;g__Vibrio'
```

Assemble an existing merged FASTQ without repeating lineage extraction:

```bash
python3 scripts/extract_lineage_reads_assemble.py \
  --segments-fastq metamarker_profile_out/lineage_extract/genus_Targetus/merged_segments.fq.gz \
  --assembler miniasm \
  --overlap-preset ava-ont \
  --minimap2-opts "-k 11 -w 5 -m 20" \
  --miniasm-opts "-m 40 -s 40 -c 2" \
  --min-contig-len 0 \
  --force
```

### Outputs

Lineage-extraction mode writes the selection tables and extracted sequence files. Both modes write the assembly files when miniasm runs; assembly-only mode otherwise writes just its assembly outputs, run status, and logs.

| Output | Description |
|---|---|
| `selected_reads.tsv` | one row per selected mate, including mate-level and assigned taxonomy, best-hit metrics, strand, target, and read weight |
| `summary.tsv` | selected pair/read counts by sample and marker |
| `reads.R1.fq.gz`, `reads.R2.fq.gz` | selected mate reads in their original orientation |
| `merged_segments.fq.gz` | pooled selected reads, oriented by best-hit strand unless `--no-orient` is set; miniasm input |
| `merged_segments.fa` | FASTA representation of the oriented pooled reads with target and strand metadata |
| `miniasm.overlaps.paf` | minimap2 all-vs-all overlaps |
| `miniasm.gfa` | miniasm assembly graph |
| `miniasm_contigs.fa` | GFA segments passing `--min-contig-len` |
| `assembly_summary.tsv` | assembly input count, overlap-line count, contig count, total/longest bases, options, and elapsed time |
| `run_status.tsv` | final mode, status, selection counts, assembler, and elapsed time |
| `extract_lineage_reads_assemble.log` | stage starts, completion markers, resume decisions, counts, rates, and warnings |
| `minimap2.overlap.log`, `miniasm.log` | exact external command and stderr/runtime logs |

### De novo OLC assembly, BAM coverage, and Geneious Prime

The assembly and coverage steps have different roles and must remain in this order:

```text
merged_segments.fq.gz
        |
        | 1. all-vs-all read overlap; no reference
        v
miniasm.overlaps.paf
        |
        | 2. miniasm layout/string graph; no reference
        v
miniasm.gfa --> miniasm_contigs.fa       de novo OLC result
                         |
                         | 3. map the original reads back to the new contigs
                         v
                  sorted BAM + BAI
                         |
                         v
              contig coverage and Geneious inspection
```

The BAM is generated only after de novo assembly. Mapping reads back to the assembled contigs measures contig support and coverage; it does not make the assembly reference-guided. The SILVA/UNITE reference FASTA must not be supplied to the OLC or BAM commands below.

#### 1. Run de novo OLC

For typical short marker reads, start with explicitly reduced overlap thresholds and use a separate directory for each marker and, when per-sample contigs are required, each sample:

```bash
python3 scripts/extract_lineage_reads_assemble.py \
  --outdir metamarker_profile_out \
  --rank genus \
  --lineage "Targetus" \
  --markers 16S \
  --sample-id sample01 \
  --output-dir metamarker_profile_out/lineage_extract/genus_Targetus_16S_sample01 \
  --assembler miniasm \
  --assembly-threads 8 \
  --overlap-preset ava-ont \
  --minimap2-opts "-k 11 -w 5 -m 20" \
  --miniasm-opts "-m 40 -s 40 -c 2" \
  --min-contig-len 0
```

Omit `--sample-id` only when a pooled, cross-sample assembly is intentional. Pooling samples can merge closely related strains or taxa into one graph and can create branches, collapsed regions, or chimeric unitigs.

Check that OLC produced overlaps, graph segments, and non-empty contigs:

```bash
EXTRACT_DIR=metamarker_profile_out/lineage_extract/genus_Targetus_16S_sample01

wc -l "$EXTRACT_DIR/miniasm.overlaps.paf"
grep -c '^S' "$EXTRACT_DIR/miniasm.gfa"
seqkit stats "$EXTRACT_DIR/merged_segments.fq.gz" "$EXTRACT_DIR/miniasm_contigs.fa"
```

`assembly_summary.tsv` records the input-read, overlap-line, contig, total-base, and longest-contig counts. Zero contigs means no usable OLC graph was produced; do not proceed to BAM generation until the read set and overlap settings have been reviewed.

#### 2. Map reads back to de novo contigs and generate BAM

The server-side commands require `minimap2`, `samtools`, and standard `tar`/SSH tools. `-ax sr` below is appropriate for short marker reads; use a mapping preset appropriate to the actual read technology when the extracted segments are long reads.

```bash
set -euo pipefail

EXTRACT_DIR=metamarker_profile_out/lineage_extract/genus_Targetus_16S_sample01
CONTIGS="$EXTRACT_DIR/miniasm_contigs.fa"
READS="$EXTRACT_DIR/merged_segments.fq.gz"
GENEIOUS_DIR="$EXTRACT_DIR/geneious"
mkdir -p "$GENEIOUS_DIR"

if [ ! -s "$CONTIGS" ]; then
  printf 'No de novo contigs found: %s\n' "$CONTIGS" >&2
  exit 1
fi

minimap2 \
  -ax sr \
  --secondary=no \
  -t 8 \
  "$CONTIGS" \
  "$READS" \
  | samtools sort \
      -@ 4 \
      -o "$GENEIOUS_DIR/reads_to_denovo_contigs.sorted.bam" \
      -

samtools index "$GENEIOUS_DIR/reads_to_denovo_contigs.sorted.bam"
samtools quickcheck -v "$GENEIOUS_DIR/reads_to_denovo_contigs.sorted.bam"
```

This BAM is coordinate-sorted against `miniasm_contigs.fa`. `--secondary=no` prevents secondary mappings from inflating visual coverage, although MAPQ and ambiguous regions should still be inspected. `samtools quickcheck -v` prints nothing when the file passes its basic integrity checks.

#### 3. Export contig coverage

```bash
samtools flagstat \
  "$GENEIOUS_DIR/reads_to_denovo_contigs.sorted.bam" \
  > "$GENEIOUS_DIR/alignment.flagstat.txt"

samtools coverage \
  "$GENEIOUS_DIR/reads_to_denovo_contigs.sorted.bam" \
  > "$GENEIOUS_DIR/contig_coverage.summary.tsv"

samtools depth \
  -aa \
  "$GENEIOUS_DIR/reads_to_denovo_contigs.sorted.bam" \
  > "$GENEIOUS_DIR/contig_coverage.per_base.tsv"
```

`contig_coverage.summary.tsv` reports covered bases, percent covered, and mean depth for each de novo contig. `contig_coverage.per_base.tsv` contains contig ID, 1-based position, and depth, including zero-depth positions. These are read-to-contig validation metrics, not coverage against SILVA/UNITE. See the official [`samtools coverage`](https://www.htslib.org/doc/samtools-coverage.html) and [`samtools depth`](https://www.htslib.org/doc/samtools-depth.html) manuals for optional MAPQ/base-quality filters.

#### 4. Package and download locally

```bash
cp "$CONTIGS" "$GENEIOUS_DIR/"
cp "$EXTRACT_DIR/miniasm.gfa" "$GENEIOUS_DIR/"
cp "$EXTRACT_DIR/miniasm.overlaps.paf" "$GENEIOUS_DIR/"
cp "$EXTRACT_DIR/assembly_summary.tsv" "$GENEIOUS_DIR/"
cp "$READS" "$GENEIOUS_DIR/"
cp "$EXTRACT_DIR/selected_reads.tsv" "$GENEIOUS_DIR/"

tar -czf "$EXTRACT_DIR/geneious_denovo_olc_bundle.tar.gz" \
  -C "$GENEIOUS_DIR" .
```

Run this on the local computer, replacing the login and absolute path:

```bash
scp user@server:/absolute/path/to/genus_Targetus_16S_sample01/geneious_denovo_olc_bundle.tar.gz .
mkdir -p geneious_Targetus_16S_sample01
tar -xzf geneious_denovo_olc_bundle.tar.gz -C geneious_Targetus_16S_sample01
```

For a resumable transfer:

```bash
rsync -avP \
  user@server:/absolute/path/to/genus_Targetus_16S_sample01/geneious/ \
  ./geneious_Targetus_16S_sample01/
```

#### 5. Inspect or repeat de novo assembly in Geneious

1. Keep `reads_to_denovo_contigs.sorted.bam.bai` beside its BAM. Import `miniasm_contigs.fa` and `reads_to_denovo_contigs.sorted.bam` together; if Geneious asks for the sequence used by the BAM, select `miniasm_contigs.fa`.
2. Open the mapped contig document. In **Graphs**, enable **Coverage**, **Identity**, and optionally **Sequence Logo**. Coverage graph values can be exported as CSV. Use **Annotate & Predict > Find Low/High Coverage** to mark unsupported or unusually deep regions.
3. Inspect contig ends, abrupt coverage changes, conflicting bases, and reads with low MAPQ. These are common signs of weak overlaps, collapsed conserved regions, mixed strains, or chimeric layout.
4. To perform an independent de novo assembly in Geneious, import `merged_segments.fq.gz`, select the read list, and run **De Novo Assemble** without selecting a reference. Treat this file as an unpaired read pool.
5. Do not use **Map to Reference** for the requested assembly, and do not use pairwise/multiple alignment as a substitute for assembly. Map to Reference is reference-guided; multiple alignment places homologous sequences into columns but does not perform OLC contig construction.

Geneious supports BAM import and displays coverage in its contig viewer; see the [Geneious import formats](https://help.geneious.com/hc/en-us/articles/360045072251-What-data-file-types-can-be-imported), [Assembly and Mapping manual](https://manual.geneious.com/en/latest/AssemblyMapping.html), and [alignment versus assembly explanation](https://help.geneious.com/hc/en-us/articles/360045072591-What-s-the-difference-between-Pairwise-Multiple-alignment-de-novo-Assembly-and-Map-to-Reference).

Miniasm is explicitly an OLC-based de novo assembler that consumes all-vs-all mappings and produces a layout/string graph, but it has no consensus step and was designed for long noisy reads. For short marker reads, the permissive overlap parameters above are experimental; validate every retained contig with the read-back BAM and consider a short-read de novo assembler when OLC overlap specificity is inadequate. See the [miniasm documentation](https://github.com/lh3/miniasm) and [minimap2 overlap notes](https://github.com/lh3/minimap2/blob/master/cookbook.md#read-overlap).

---

## Main command options

### Input and workflow

| Option | Default | Description |
|---|---:|---|
| `--input FILE` | none | multi-sample TSV input |
| `--sample-id ID` | none | single-sample ID |
| `--r1 FILE` | none | single-sample R1 FASTQ |
| `--r2 FILE` | none | single-sample R2 FASTQ |
| `--outdir DIR` | `metamarker_profile_out` | output directory |
| `--steps LIST` | `all` | `reads_count,extract,align,abundance` or `all` |
| `--markers LIST` | `16S,ITS` | marker set: `16S`, `18S`, `ITS` |
| `--rank RANK` | `genus` | output taxonomy rank or `all` |

### Parallelism and HPC resources

| Option | Default | Description |
|---|---:|---|
| `--jobs INT` | `4` | maximum concurrent workflow tasks |
| `--threads-per-sample INT` | `4` | per-sample CPU budget before tool caps |
| `--seqkit-threads INT\|auto` | `auto` | seqkit threads per sample |
| `--seqkit-max-threads INT` | `4` | cap for seqkit threads |
| `--bbduk-threads INT\|auto` | `auto` | BBDuk threads per sample |
| `--bbduk-max-threads INT` | `12` | cap for BBDuk threads |
| `--minimap2-threads INT\|auto` | `auto` | minimap2 threads per sample |
| `--minimap2-max-threads INT` | `12` | cap for minimap2 threads |
| `--bbmap-mem STR` | `64G` | BBDuk Java heap |

Thread scheduling:

```text
CPU budget = jobs × threads-per-sample
effective tool threads = min(tool request, tool cap)
step parallelism = min(jobs, task count, floor(CPU budget / effective tool threads))
extract/align task count = samples × markers
abundance task count = samples
```

Example for a 40-core node:

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --jobs 4 \
  --threads-per-sample 10 \
  --bbmap-mem 80G
```

With this example, seqkit uses up to 4 threads, while BBDuk/minimap2 use up to 10 threads. If `--threads-per-sample 24` is used, BBDuk/minimap2 are capped at 12; increase `--jobs` explicitly to run more workflow tasks at the same time.

### Resume, overwrite, and logs

| Option | Meaning |
|---|---|
| `--force` | rerun and overwrite existing outputs |
| `--no-resume` | ignore checkpoints |
| `--clean-tmp` | remove temporary files after success |
| `--dry-run` | validate inputs and print run plan only |
| `--check-deps` | check external tools and exit |
| `--keep-task-logs` | keep per-sample logs even when tasks succeed |

---

## Output layout

The current output layout keeps important result files directly under `OUTDIR` and stores large intermediate files in numbered directories. Since v0.2.1, workflow directories follow `--markers` and `--steps`. The example below is a full `--markers 16S --rank genus` run:

```text
metamarker_profile_out/
├── sample_manifest.tsv
├── run_config.tsv
├── metamarker_profile.YYYYmmdd_HHMMSS.log
├── commands/
│   ├── reads_count/
│   ├── extract/
│   └── align/
├── reads_stat.tsv
├── all.marker_rpm.genus.long.tsv
├── all.marker_rpm.genus.assignment_stats.tsv
├── all.marker_rpm.assignment_qc.tsv
├── 02_marker_reads/
│   ├── 16S/
│   ├── stats/
│   └── tmp/
├── 03_align/
│   ├── 16S/<sample>.16S.bam
│   └── tmp/
├── .checkpoints/
└── .tmp/
```

- Only selected markers get subdirectories: `--markers 16S` does not create `18S/` or `ITS/`. Adding a marker later creates its directories while preserving existing results.
- Only selected stages get workflow/checkpoint directories. For example, a fresh `--steps reads_count` run does not create `02_marker_reads/` or `03_align/`; abundance-only runs consume existing BAMs without creating extraction directories.
- `commands/<stage>/` is created when an external command is recorded. Native Python read counting and abundance calculation do not create empty command directories.
- `--dry-run` and `--check-deps` create only the output root and inspection files (log, `run_config.tsv`, and `sample_manifest.tsv` when samples are supplied). They do not create workflow, command, checkpoint, or temporary directories.
- Existing directories are never removed by this initialization change. Upgrading retains old empty marker directories as well as real results; output filenames and checkpoint locations stay compatible with earlier runs. References do not need rebuilding for this update.

### Important output tables

| File | Description |
|---|---|
| `sample_manifest.tsv` | parsed and standardized sample manifest |
| `run_config.tsv` | run-time parameters and resolved reference paths |
| `commands/` | executed command lines grouped by stage and sample |
| `reads_stat.tsv` | R1/R2 read counts, count deltas, legacy read-pair estimate, and clean-read totals |
| `all.marker_rpm.<rank>.long.tsv` | tidy long abundance table |
| `all.marker_rpm.<rank>.assignment_stats.tsv` | alignment filtering, paired-end discordance, reassigned discordant reads, tie-breaking, and assignment statistics |
| `all.marker_rpm.assignment_qc.tsv` | rank-independent diagnostic rates for alignment pass rate, assignment rate, and paired-end discordance |

### Long-table columns

```text
sample_id
marker
domain
euk_group
rank
lineage
rank_lineage
taxon_marker_reads
clean_reads_total
marker_rpm
marker_rpkm
mean_target_length_bp
<additional sample metadata columns>
```

`lineage` is the complete taxonomy path through the requested `rank`, formatted with rank prefixes.
Explicit `--rank species` writes seven ranks:
`d__<domain>;p__<phylum>;c__<class>;o__<order>;f__<family>;g__<genus>;s__<species>`.
By default, `--rank genus` writes six ranks and omits species:
`d__<domain>;p__<phylum>;c__<class>;o__<order>;f__<family>;g__<genus>`.
`euk_group` is reported separately and is not embedded in `lineage`.
`rank_lineage` is the short value at the requested `rank`. Taxonomy values with empty rank fields are reported as `unidentified`; missing domains are reported as `NA`.

---

## Logging and progress

The screen output is designed for HPC runs:

- dependency checks are printed once at the beginning;
- long-running steps use progress bars;
- executed command lines are preserved under `commands/`;
- successful task logs are removed by default;
- failed sample or sample-marker task logs are preserved under `.tmp/task_logs/`;
- the main log is kept as `metamarker_profile.YYYYmmdd_HHMMSS.log`.

Example:

```text
[2026-06-18 17:24:12] [RUN]  counting reads  [======------------------]  25%  16/65  elapsed=3m10s
[2026-06-18 17:35:43] [DONE] counting reads  [========================] 100%  65/65  elapsed=11m31s
[2026-06-18 17:35:43] [RUN]  extract         [====--------------------]  18%  24/130 elapsed=8m04s
```

Keep all per-sample logs for debugging:

```bash
metamarker_profile \
  --input data_path.tsv \
  --outdir metamarker_profile_out \
  --keep-task-logs
```

---

## R analysis templates

The R scripts in `scripts/` are analysis templates. They are intended for RStudio or configured batch use, not as strict command-line tools with stable CLI flags.

General workflow:

1. finish the main pipeline and inspect `reads_stat.tsv` plus `all.marker_rpm.assignment_qc.tsv`;
2. choose one taxonomic rank and abundance column (`marker_rpm` is the usual starting point);
3. decide whether the selected script needs the pipeline long table directly or a sample-by-feature matrix;
4. prepare a separate metadata table when the analysis needs groups, environmental variables, sites, or time;
5. open the selected script and edit its configuration block near the top;
6. run the script and inspect both statistical tables and figures.

Scripts that source `analysis_common.R` use an `MC_CONFIG <- list(...)` block. The older project-specific scripts use variables such as `input_file`, `abund_file`, `env_file`, or `outdir` instead. Edit the appropriate block before running:

```bash
Rscript scripts/taxa_time_rank_spacetime.R
```

When using RStudio, open the script from the repository and click **Source** after editing the same block. Relative input paths are resolved from the R working directory, so absolute paths or paths relative to the repository root are least surprising.

### Shared conventions

Most templates write:

```text
OUTDIR/
├── tables/
├── figures/
└── logs/
```

Figures use a shared clean theme and restrained palette from `scripts/analysis_common.R`, with PDF and 320-dpi PNG output by default.

### R dependencies

Parse every script before a long run to catch accidental editing errors:

```bash
Rscript -e 'files <- list.files("scripts", pattern="[.]R$", full.names=TRUE); invisible(lapply(files, parse))'
```

The reusable templates need a smaller core set; install packages for the branch being run rather than assuming one package list covers every script:

```r
install.packages(c("ggplot2", "vegan", "igraph", "dplyr", "tidyr"))
```

Project-specific scripts may additionally require `tidyverse`, `data.table`, `randomForest`, `xgboost`, `lme4`, `lmerTest`, `broom.mixed`, `ggraph`, `ggridges`, `patchwork`, `ggsci`, `scales`, `lubridate`, or `linkET`. The exact package list is at the top of each script. Install those packages in the R environment used by `Rscript`; on offline compute nodes, install them before submitting the job. `mantel_env_community_heatmap.R` also contains a GitHub installation line for `linkET`, so review that script and prepare the package in advance when compute-node network access is unavailable.

### Reusable template summary

| Category | Template | Input form | Default approach |
|---|---|---|---|
| Diversity | `scripts/diversity_alpha_beta.R` | sample-by-feature matrix + metadata | alpha diversity, PCoA, PERMANOVA, beta dispersion |
| Differential abundance | `scripts/differential_abundance_compositional.R` | sample-by-feature matrix + group/covariates | CLR linear models, contrasts, volcano, BH-FDR |
| Biomarkers | `scripts/biomarker_discovery_nonparametric.R` | sample-by-feature matrix + group | Kruskal-Wallis, Wilcoxon, effect sizes, BH-FDR |
| Correlation / network | `scripts/network_association_analysis.R` | sample-by-feature matrix | CLR + Spearman + BH-FDR, edge/node tables |
| Functional profile | `scripts/functional_profile_analysis.R` | function-by-sample or sample-by-function matrix | top functions, Bray-Curtis PCoA, CLR models |
| Taxa over time/space | `scripts/taxa_time_rank_spacetime.R` | main pipeline long table; optional metadata | target-taxa dynamics, rank diversity, composition |
| Disturbance response | `scripts/disturbance_event_response.R` | sample-by-feature matrix + longitudinal/event metadata | event PERMANOVA, environmental tests, focal-taxa models |

`scripts/analysis_common.R` is a shared helper and should not be run by itself.

### Project-specific analysis scripts

These scripts cover additional branches that were previously easy to miss. Their expected columns are documented at the top of each file, and most use hard-coded input/output variables rather than `MC_CONFIG`.

| Analysis | Script | Main input |
|---|---|---|
| community assembly null model + depth networks | `scripts/community_assembly_network.R` | main genus long table with `sample_id`, `domain`, `rank`, `lineage`, `marker_rpm`, `depth` |
| domain-to-genus temporal disturbance dynamics | `scripts/domain2genus_dynamic_rpm_analysis.R` | adapted long table with `date`, site/depth fields, `domain`, `genus`, `rpm` |
| top taxa reaching a cumulative abundance threshold | `scripts/top_percent_taxa_by_rank.R` | adapted rank-long table with time/site/depth fields, `domain`, `lineage`, `rpm` |
| environment vs alpha/community structure | `scripts/env_factor_microbiome_structure.R` | main genus long table + numeric environmental metadata |
| environment-explained taxa/functions | `scripts/env_explained_variation_taxa_functions.R` | main genus long table + environmental metadata + optional function table |
| Mantel and environmental correlation heatmap | `scripts/mantel_env_community_heatmap.R` | environmental table + `sample_id/domain/taxon/abundance` community long table |
| microbe–ARG correlations | `scripts/microb_ARGs_correlation.R` | main genus long table + long or wide ARG table |
| RF/XGBoost driver screening and model validation | `scripts/key_driver_ML_validation.R` | environmental metadata + standardized long response table |
| RF importance and abundance ridgeline plot | `scripts/plot_rf_importance_ridgeline.R` | RF importance table + specially prepared abundance-long table |

These branches are optional, not mandatory sequential stages. A common analysis order is QC → diversity/composition → differential features or biomarkers → environmental/network analyses → focused validation. Run only the branches justified by the study design.

### Direct long-table input versus feature matrices

The main pipeline writes a tidy long table. The following project scripts can use that table directly after their file path and metadata-column names are configured:

- `taxa_time_rank_spacetime.R`
- `community_assembly_network.R`
- `env_factor_microbiome_structure.R`
- `env_explained_variation_taxa_functions.R`
- `microb_ARGs_correlation.R`

The reusable diversity, differential, biomarker, and generic network templates expect a wide sample-by-feature table by default. They do not pivot the main long table automatically. One reproducible conversion for a genus-level matrix is:

```r
library(dplyr)
library(tidyr)

dir.create("analysis_input", recursive = TRUE, showWarnings = FALSE)

x <- read.delim(
  "metamarker_profile_out/all.marker_rpm.genus.long.tsv",
  sep = "\t",
  check.names = FALSE
)

genus <- x |>
  filter(rank == "genus") |>
  mutate(
    lineage_id = gsub("|", "_", lineage, fixed = TRUE),
    feature_id = paste(domain, marker, paste0(rank, "__", lineage_id), sep = "|")
  ) |>
  group_by(sample_id, feature_id) |>
  summarise(abundance = sum(marker_rpm, na.rm = TRUE), .groups = "drop")

genus_wide <- genus |>
  pivot_wider(names_from = feature_id, values_from = abundance, values_fill = 0)

write.table(
  genus_wide,
  "analysis_input/genus_marker_rpm.sample_rows.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
```

In the selected reusable template, set:

```r
MC_CONFIG <- list(
  table = "analysis_input/genus_marker_rpm.sample_rows.tsv",
  metadata = "metadata.tsv",
  `table-format` = "sample_rows",
  group = "group",
  outdir = "analysis_out/example"
)
```

The separate `metadata.tsv` must contain one row per `sample_id`. The IDs must match those in the matrix exactly. Avoid combining 16S, 18S, and ITS into a single ecological composition unless that comparison is explicitly justified; filtering the main long table by `marker` or `domain` before pivoting is often more interpretable.

### Long-table input example

```tsv
sample_id	marker	domain	euk_group	rank	lineage	rank_lineage	taxon_marker_reads	clean_reads_total	marker_rpm	marker_rpkm
S1	16S	Bacteria	NA	genus	d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Vibrionales;f__Vibrionaceae;g__Vibrio	Vibrio	20	1000000	20	0.13
```

### Example: taxa time-space analysis

```r
MC_CONFIG <- list(
  `long-table` = "metamarker_profile_out/all.marker_rpm.genus.long.tsv",
  metadata = "metadata.tsv",
  taxa = "Vibrio,Fusarium",
  `time-col` = "month",
  `space-col` = "site",
  `group-col` = "site_type",
  `target-rank` = "genus",
  outdir = "analysis_out/taxa_time_space"
)
```

---

## Biological interpretation notes

`metamarker_profile` reports marker-derived read signals, not absolute cell counts.

Important caveats:

- RPM normalizes by sequencing depth but not by marker copy number.
- `marker_rpkm` is an RPKM-like reference-length normalization, not a genome-copy correction.
- 16S, 18S, and ITS have different biological and technical properties; interpret abundances within marker type rather than as direct cross-marker abundance comparisons.
- ITS length and database coverage are uneven, so genus-level summaries are usually safer than species-level interpretation.
- Paired reads are arbitrated before counting; R1/R2 conflicts are counted in `discordant_pairs`, and both mates follow the better mate classification.
- `all.marker_rpm.assignment_qc.tsv` reports diagnostic rates only. It does not apply or recommend ecological filtering.
- For time series or spatial designs, use metadata-aware statistical models rather than simple group means only.

Recommended reporting:

- marker set and reference versions;
- identity, alignment length, and qcov thresholds;
- read-depth normalization formula;
- number of samples and reads per group;
- rank used for ecological comparison;
- whether organellar references were removed;
- how paired-end discordant reads and deterministic tie-breaks were handled.

---

## Troubleshooting

### `seqkit` seems slow or CPU usage is low

`seqkit stats` may be I/O or gzip-decompression limited. Prefer sample-level parallelism first:

```bash
--jobs 4 --threads-per-sample 8
```

By default, seqkit is capped at 4 threads and extra CPU budget is used for more sample-level parallelism. Avoid forcing too many threads onto a single compressed FASTQ file.

### `seqkit stats did not return both mates`

This means the reads-count step received fewer than two data rows from `seqkit stats -T R1 R2`. It is not the normal "R1/R2 read counts differ" case; different read counts are allowed. Check the sample stdout table and task log:

```bash
cat metamarker_profile_out/.tmp/01_reads_count/10.ERR7528964.seqkit.stats.tmp
cat metamarker_profile_out/.tmp/task_logs/reads_count.ERR7528964.log
```

Common causes are a skipped/unreadable mate file, truncated gzip/FASTQ content, or a `seqkit` version/runtime issue. In `--read-count-method auto`, current versions fall back to native Python FASTQ counting and keep the per-sample log for inspection. To bypass `seqkit` explicitly, rerun:

```bash
metamarker_profile --input data_path.tsv --outdir metamarker_profile_out --steps reads_count --read-count-method python --force
```

### BBDuk reports Java heap errors

Increase BBDuk memory:

```bash
--bbmap-mem 120G
```

On shared clusters, request matching memory from the scheduler.

### BBDuk reports different numbers of reads in paired input files

Older versions used BBDuk paired input mode and failed when R1/R2 read counts differed. Current versions extract R1 and R2 independently, so this error usually means the installed package is older than the source tree. Check both files with:

```bash
seqkit stats -T fq/ERR10446187_1.fastq.gz fq/ERR10446187_2.fastq.gz
```

If the read counts differ, rerun with the current `metamarker_profile` version and use `--force` or a fresh output directory so the extract step is regenerated. Pair-level arbitration later uses read IDs, so equal file lengths are not required.

### The run appears stuck during extract or align

Use progress output and inspect failed logs. Failed external commands also print the tail of their task log in the main error message:

```bash
ls metamarker_profile_out/.tmp/task_logs
```

For debugging, rerun with `--keep-task-logs`.

### Reference files are missing

Check resolved paths:

```bash
metamarker_profile --input data_path.tsv --dry-run
cat metamarker_profile_out/run_config.tsv
```

Then rebuild references or run with:

```bash
--ref-dir /path/to/refs
```

### R scripts cannot find output tables

Use the current flat output paths. The pipeline writes long tables, not sample-by-feature matrices. Long-table based scripts can point directly to:

```r
`long-table` = "metamarker_profile_out/all.marker_rpm.genus.long.tsv"
```

Some external analyses may require their own input conversion. This pipeline does not write matrix files.

---

## Checks and diagnostics

```bash
python3 -m compileall metamarker_profile
metamarker_profile --check-deps
metamarker_profile --help
```

---

## License

This project is released under the MIT License. See [`LICENSE`](LICENSE) for details.
