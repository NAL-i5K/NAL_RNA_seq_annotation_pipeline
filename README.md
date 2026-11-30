# NAL RNA-Seq Annotation Pipeline
#This pipeline was developed with assistance from Anthropic Claude Opus 5.5.

**Current release: 2026.11.30**

An RNA-Seq and PacBio Iso-Seq alignment pipeline that produces BAM, CSI index, bigWig
coverage, and splice-junction BED tracks for genome assemblies, and loads them into
JBrowse/Apollo for the i5k Workspace.

Short reads are processed with
[SRA Toolkit](https://github.com/ncbi/sra-tools),
[FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/),
[Trimmomatic](https://github.com/usadellab/Trimmomatic),
[BBMap](https://sourceforge.net/projects/bbmap/) (BBNorm, BBMerge, repair.sh) and
[HISAT2](https://github.com/DaehwanKimLab/hisat2).
PacBio Iso-Seq reads are processed with PacBio's
[ccs, lima and isoseq](https://isoseq.how/) tools and aligned with
[minimap2](https://github.com/lh3/minimap2).
Both share
[samtools](https://github.com/samtools/samtools),
[Picard](https://broadinstitute.github.io/picard/),
[regtools](https://github.com/griffithlab/regtools),
[RSEM](https://github.com/deweylab/RSEM) (`rsem-bam2wig`),
UCSC `wigToBigWig`, and
[bam_to_bigwig](https://github.com/NAL-i5K/bam_to_bigwig).

The pipeline is distributed as a Docker image, which is converted to an Apptainer
image for HPC use. Releases use calendar versions (`YYYY.MM.DD`).

## Contents

- [Overview](#overview)
- [Iso-Seq data](#iso-seq-data)
- [Output modes: merged or per-sample](#output-modes-merged-or-per-sample)
- [Naming](#naming)
- [Container contents](#container-contents)
- [Installation](#installation)
- [Usage](#usage)
- [Running on SCINet with Apptainer and SLURM](#running-on-scinet-with-apptainer-and-slurm)
- [Loading into JBrowse/Apollo](#loading-into-jbrowseapollo)
- [Examples](#examples)
- [Troubleshooting](#troubleshooting)
- [Notes](#notes)
- [Tests](#tests)

## Overview

The pipeline has two parts.

**1. rnannot (alignment), run on HPC (e.g. SCINet Ceres/Atlas)**

Each run is sent down one of two branches according to its platform
(`Platform` column in SRA mode, `--platform` in local mode).

*Short reads (Illumina, Element, ...)*

1. Get reads: download SRA runs (`fasterq-dump`) or use a directory of local FASTQ files
2. FastQC
3. Adapter and quality trimming (Trimmomatic)
4. Read normalization (BBNorm, `target=100`)
5. Build the HISAT2 index (once per run, multithreaded)
6. Align with HISAT2 (`--dta-cufflinks`, which writes XS strand tags)
7. Sort, and merge single- and paired-end alignments (merged mode)

*PacBio Iso-Seq (`PACBIO_SMRT`)*

1. Get reads: download SRA runs (`fasterq-dump`) or read local BAM/FASTQ/FASTA files in place
2. Detect the processing stage of each input (subreads, HiFi, FL, FLNC, ...)
3. Bring the reads to FLNC (full-length non-concatemer) where possible:
   `ccs` → `lima --isoseq` → `isoseq refine`
4. Build the minimap2 index (once per run, `splice:hq`)
5. Align with `minimap2 -ax splice:hq` (`-uf` for oriented reads), `--secondary=no`
6. Add XS strand tags from minimap2's `ts` tag
7. Sort, and merge all Iso-Seq BAMs (merged mode)

No FastQC, trimming, or normalization is applied to Iso-Seq reads.

*Both branches*

8. CSI index, bigWig coverage (`bam_to_bigwig.py`), and junction BED
   (`regtools junctions extract -m 20 -s XS`)

`ABI_SOLID` (colorspace) and `OXFORD_NANOPORE` runs are skipped, and listed at startup.

**2. JBrowse loading, run on the Apollo server**

- `add_trackList.py` copies the outputs into the species directory and adds the BAM,
  bigWig, and junction tracks to `trackList.json`.
- `move_data.py` (legacy) syncs loaded data to apollo-node1.
- Both use the shared naming rules in `i5k_naming.py`, which must be importable by the
  two scripts (see [Troubleshooting](#troubleshooting)).

## Iso-Seq data

### Input stages

PacBio data can arrive at several processing stages. The pipeline detects the stage
from the BAM header (`@PG` and `@RG` lines), then the file name, then (for FASTQ/FASTA)
the read names. Override detection with `--isoseq_stage`.

| Stage | Typical file | What the pipeline does | Needs primers? |
|---|---|---|---|
| `subreads` | `*.subreads.bam` | `ccs` → `lima` → `refine` → align oriented | Yes |
| `hifi` | `*.hifi_reads.bam` | `lima` → `refine` → align oriented | Yes |
| `sreads` | Kinnex/MAS-Seq S-reads (after `skera`) | `lima` → `refine` → align oriented | Yes |
| `fl` | `*.fl.<5p>--<3p>.bam` (after `lima`) | `refine` → align oriented | Yes |
| `flnc` | `*.flnc.bam` | Align oriented | No |
| `clustered` | `isoseq cluster` output | Align oriented (coverage reflects transcripts, not reads) | No |
| `unknown` | Most SRA FASTQ | Align **unoriented** (no `-uf`), with a warning | No |

- If primers are needed but none are given or found, the reads are aligned unoriented,
  with a warning.
- lima and refine are run only on PacBio BAM input. HiFi FASTQ/FASTA is aligned
  unoriented.
- Subreads in FASTQ/FASTA form are rejected: `ccs` needs the original subreads BAM.
- Single-cell Iso-Seq (`*.fltnc.bam`, `isoseq tag`/`correct`/`groupdedup`) is not
  supported, and the sample stops with an error.
- A lima step that only demultiplexed (`--no-clip`, or adapter-barcode presets) does not
  count as primer removal. Such files are treated as HiFi/S-reads and lima is run again.

### Primers

Primer sets are needed only for input upstream of FLNC. They are chosen in this order:

1. `--isoseq_primers FASTA`
2. A bundled set whose file name matches the `BarcodeFile` field in the BAM header

Bundled sets are in `rnannot/data/isoseq_primers/`:

| File | Kit |
|---|---|
| `IsoSeq_v2_primers_12.fasta` | Iso-Seq Express 2.0 / Kinnex, 12-plex (PacBio's official file) |
| `IsoSeq_v1_NEB_Clontech_primers.fasta` | Original (pre-MAS-Seq) Iso-Seq primers |

Every primer name must end in `5p` or `3p`, and the file must contain at least one of
each. Do not rename `IsoSeq_v2_primers_12.fasta`: it is matched against BAM headers by
name.

When a primer file has more than one 5′/3′ pair, lima runs with `--peek-guess` and
`--overwrite-biosample-names`, and each primer pair becomes its own dataset (see
[Output modes](#output-modes-merged-or-per-sample)).

`isoseq refine` runs without `--require-polya` unless `--require_polya` is given.
If refine keeps less than 10% of the reads, the sample stops with an error rather than
producing a nearly empty track.

### What to ask collaborators for

> Please send **FLNC BAMs** (`*.flnc.bam`) if available. If you send HiFi or Kinnex
> reads, include the primer FASTA or the kit name.

FLNC BAMs need no primers and are always aligned with read orientation, which gives the
most reliable junction strands.

### Strand

minimap2 reports the transcript strand in its `ts` tag, relative to the read. The
pipeline converts it to a genome-relative `XS` tag, so regtools assigns junction strands
the same way for both branches.

## Output modes: merged or per-sample

### Merged (default)

All runs or samples are combined into **one** set of outputs per data type in
`<outdir>/<name>/`:

| File | Description |
|---|---|
| `<prefix>_<assembly>_RNA-Seq-alignments_<date>.bam` | Coordinate-sorted alignments |
| `<prefix>_<assembly>_RNA-Seq-alignments_<date>.bam.csi` | CSI index |
| `<prefix>_<assembly>_RNA-Seq-alignments_<date>.bigwig` | Coverage track |
| `<prefix>_<assembly>_RNA-Seq-alignments_<date>.bed` | Splice junctions |
| `Source.txt` | Scientific name, assembly name, date, and list of runs/samples |
| `<run>/` | Per-run logs and FastQC reports |

An Iso-Seq-only run writes the same files with `Iso-seq-alignments` in place of
`RNA-Seq-alignments`.

A batch with **both** short-read and Iso-Seq runs (for example, a mixed SRA TSV) writes
two output sets. Short-read and Iso-Seq BAMs are never merged together, because their
coverage depths are not comparable.

```
<outdir>/<name>/
├── <prefix>_<assembly>_RNA-Seq-alignments_<date>.bam / .bam.csi / .bigwig / .bed
├── Source.txt                  # short-read runs only
├── Iso-seq/
│   ├── <prefix>_<assembly>_Iso-seq-alignments_<date>.bam / .bam.csi / .bigwig / .bed
│   └── Source.txt              # Iso-Seq runs only
└── <run>/                      # per-run logs
```

If one set fails, the other is still produced, and the job exits with an error.

### Per-sample (`--per_sample`, local mode only)

Each sample in `-d` (for example, each tissue) gets its **own** BAM, CSI, bigWig, and
BED in its own folder:

```
<outdir>/<name>/
├── Source.txt                                   # all samples in this run
├── Zacosmia_maculata_Abdomen/
│   ├── Zacosmia_maculata_Abdomen_<assembly>_RNA-Seq-alignments_<date>.bam
│   ├── ...bam.csi  ...bigwig  ...bed
│   ├── Source.txt                               # this sample only (use for loading)
│   └── *.log, *.errlog, FastQC reports
├── Zacosmia_maculata_Head/
└── Zacosmia_maculata_Thorax/
```

How it works:

- The HISAT2 or minimap2 index is built once and shared by all samples in the job.
- Samples are processed one at a time. Each sample's intermediates are deleted before
  the next sample starts, so peak disk use is about one sample's worth of
  intermediates.
- If one sample fails, the others still run. The job then exits with an error and
  lists the failed samples.
- `--sample NAME` processes only the named sample(s). It can be repeated, and it implies
  `--per_sample`. This is useful for running samples in parallel as a Slurm array.
- A multiplexed Iso-Seq file (more than one primer pair) gives one output set per primer
  pair inside that sample's folder, e.g.
  `<prefix>_<label>_IsoSeqX_bc01_5p_IsoSeqX_3p_<assembly>_Iso-seq-alignments_<date>.*`.
  In merged mode, all primer pairs are merged into the single Iso-Seq set.

`<date>` is the day the pipeline runs. With `-t/--tempFile`, intermediate files are
kept: SAM/BAM files, merged normalized FASTQs, the HISAT2 and minimap2 indexes, the
decompressed genome, and Iso-Seq `ccs`/`lima`/`refine` outputs.

## Naming

### Output file names

Choose **at most one** of these options. Combining them is an error.

| Option | Merged mode | Per-sample mode |
|---|---|---|
| _(none)_ | `Genus_species[_subspecies]_<assembly>_<type>_<date>` | `Genus_species[_subspecies]_<label>_<assembly>_<type>_<date>` |
| `--prefix NAME` | `NAME_<assembly>_<type>_<date>` | `NAME_<label>_<assembly>_<type>_<date>` |
| `--input_prefix` | `<prefix from input names>_<assembly>_<type>_<date>` | `<prefix from input names>_<label>_<assembly>_<type>_<date>` |
| `-R, --Run_prefix` | First run ID or sample name, used as the whole name | Each sample name, used as the whole name |

`<type>` is `RNA-Seq-alignments` for short reads and `Iso-seq-alignments` for PacBio
Iso-Seq. With `-R` in a mixed merged batch, the RNA-Seq set is named after the first
short-read run and the Iso-Seq set after the first Iso-Seq run.

In per-sample mode, `<label>` is the sample name with the leading prefix or species
name removed. For example, `Zacosmia_maculata_Head` gives the label `Head`. If nothing
is left (one sample whose name is the prefix), no label is added. If two samples would
get the same name, the run stops before processing.

All output names are printed at the start of the run, before any processing. Check
them in the job log.

#### From the scientific name (default)

| Scientific name | File prefix |
|---|---|
| `Apis mellifera` | `Apis_mellifera` |
| `Apis mellifera ligustica` | `Apis_mellifera_ligustica` |
| `Brassica rapa subsp. pekinensis` | `Brassica_rapa_pekinensis` (rank words such as `subsp.` and `var.` are dropped) |
| `Osmia lignaria_lignaria` | `Osmia_lignaria_lignaria` (underscores are read as spaces) |

- Case is not changed. SRA metadata is already correctly capitalized. With `-d`, type
  the name properly, e.g. `-s "Apis mellifera"`.
- Underscores and extra whitespace in the name are converted to single spaces before
  parsing, and the cleaned name is what goes into `Source.txt`.
- Names with a strain or cultivar label keep it as the last part
  (`Saccharomyces cerevisiae S288C` → `Saccharomyces_cerevisiae_S288C`). Use `--prefix`
  to choose something else.

#### `--prefix`

Used as given. Only letters, digits, and underscores are allowed. Case is kept.

#### `--input_prefix`

- **Local mode (`-d`):** the prefix is the leading part shared by all sample names.
  Short-read sample names are the file names with the extension and the read suffix
  (`_R1`, `_2`, `_R1_001`, ...) removed. Iso-Seq sample names are the file names with
  only the extension removed (`Brain.flnc.bam` → `Brain.flnc`). Names are compared as
  whole words split on `_`, `.`, and `-`, so the prefix never ends in the middle of a
  word. With only one sample (including a single `--sample`), the prefix is the whole
  sample name.
- **SRA mode (`-i`):** the prefix is the TSV file name without `.tsv`, `.txt`, `.csv`,
  or `.gz`.
- Characters other than letters, digits, and underscores become `_`.
- If the sample names share no leading word, the run stops and asks for `--prefix`.

| Input | Prefix |
|---|---|
| `Zacosmia_maculata_{Abdomen,Head,Thorax}_R{1,2}.fastq.gz` | `Zacosmia_maculata` |
| `sampleA_S1_L001_R1_001.fastq.gz` … `sampleA_S1_L002_R2_001.fastq.gz` | `sampleA_S1` |
| A single sample, `sampleB.fastq.gz` | `sampleB` |
| `Ctrl_rep1_R1.fq.gz` … and `Heat_rep1_R1.fq.gz` … | Stops: no common prefix |
| `-i Apis_runs.tsv` | `Apis_runs` |
| `-i 1049336.tsv` | `1049336` (usually not what you want; use the default or `--prefix`) |

When the files already start with `Genus_species`, as in the Zacosmia example,
`--input_prefix` gives the same result as the default.

### JBrowse species directories (loaders)

The i5k directory convention is changing. Legacy species keep their `gggsss`
directories, and new species use full names. The loaders detect which applies:

| Situation | Species directory |
|---|---|
| A legacy directory already exists (`apimel`, or `apmeli` for a trinomial) | The legacy directory |
| New species | `Genus_species[_subspecies]` |
| `--species_dir` given | Exactly that |
| Both legacy and full-name directories exist | Stops; choose with `--species_dir` |
| More than one legacy code matches | Stops; choose with `--species_dir` |

A trinomial is checked against both legacy codes. For example,
`Osmia lignaria lignaria` checks `osmlig` and `oslili`. If a directory for the
binomial already exists (`osmlig`), the subspecies is loaded there unless you pass
`--species_dir`.

`--species_dir` (aliases `-g`, `--gggsss`) accepts letters, digits, and underscores,
so both `apimel` and `Saccharomyces_eubayanus` are valid. If an underscore is rejected
with "must contain only letters and digits", you are running a pre-2026.11.13 copy of
the loader scripts. Replace `add_trackList.py`, `move_data.py`, and `i5k_naming.py`
with the current versions.

The analyses folder is `<species_dir>-RNA-Seq_v1.0`, shared by all RNA-Seq and Iso-Seq
datasets for an assembly. The dated file names, the `RNA-Seq`/`Iso-seq` type, and the
sample label in per-sample mode keep datasets distinct.

**Always run `add_trackList.py --dry_run` the first time you load a species.** The
script prints which directory it chose and why.

## Container contents

Tool versions are set as `ARG`s in the `Dockerfile`.

| Component | Version |
|---|---|
| Base image | Ubuntu 24.04 |
| Python | 3.12 (virtual environment at `/opt/venv`) |
| Java | OpenJDK 21 (`default-jre-headless`) |
| samtools / pysam | 1.24 / 0.24.1 |
| SRA Toolkit | 3.4.1 |
| FastQC | 0.12.1 |
| Trimmomatic | 0.39 |
| HISAT2 | 2.2.1 |
| BBMap | 39.33 |
| Picard | 3.4.0 |
| regtools | 1.0.0 |
| minimap2 | 2.31 (Bioconda) |
| lima, isoseq, pbccs (`ccs`) | Bioconda (versions recorded in the release notes) |
| RSEM, NCBI EDirect | Ubuntu 24.04 packages |
| wigToBigWig | UCSC binary, installed with rsync from `hgdownload.soe.ucsc.edu` (SHA-256 recorded in the release notes) |
| bam_to_bigwig | pinned commit `715778648040763912e7fe048a8957d77cb6a1ff` |

The long-read tools are installed with micromamba into their own environment
(`/opt/longread`) so they cannot shadow the pipeline's samtools, Java, or Python. Only
`minimap2`, `lima`, `ccs`, and `isoseq` (or `isoseq3`) are linked into `/usr/local/bin`.

The exact versions in each release are listed in `release-<version>.txt`. The build log
prints the installed long-read tool versions (`micromamba list`).

## Installation

### Build the Docker image

```shell
git clone https://github.com/NAL-i5K/NAL_RNA_seq_annotation_pipeline.git
cd NAL_RNA_seq_annotation_pipeline
docker build --pull --no-cache --progress=plain -t nal-rnaseq:2026.11.30 . 2>&1 | tee build-2026.11.30.log
```

The build needs outbound TCP port 873 (rsync) for the wigToBigWig download, and HTTPS
access to `micro.mamba.pm`, conda-forge, and Bioconda for the long-read tools.

The PacBio tools are x86-64 Linux only. On an Apple Silicon Mac, build with
`docker build --platform=linux/amd64 ...`.

### Convert to Apptainer

On the machine where the image was built:

```shell
apptainer build nal-rnaseq_2026.11.30.sif docker-daemon:nal-rnaseq:2026.11.30
```

Building on one machine and running on another:

```shell
docker save nal-rnaseq:2026.11.30 -o nal-rnaseq_2026.11.30.tar
# copy the .tar to the cluster, then:
apptainer build nal-rnaseq_2026.11.30.sif docker-archive:nal-rnaseq_2026.11.30.tar
```

After **any** code change, rebuild the Docker image **and** reconvert the SIF. Then
confirm that the new code is inside the SIF (see [Tests](#tests)).

### Python package only (advanced)

```shell
pip install .        # or: pip install -e .  so edits take effect without reinstalling
```

All external tools must then be installed separately. Set `RNANNOT_LIB` to the
directory containing them (the same layout as `rnannot/lib` in the container), and put
`samtools`, `fasterq-dump`, `rsem-bam2wig`, `wigToBigWig`, `minimap2`, `lima`, `ccs`,
and `isoseq` on `PATH`. `pysam` is installed as a dependency.

Set `RNANNOT_ISOSEQ_PRIMERS` to use a primer-set folder other than the bundled
`rnannot/data/isoseq_primers/`.

## Usage

### Get SRA metadata

```shell
download_sra_metadata.py [-t TAXID] [-o OUTPUT]
  -t, --taxid TAXID        find all RNA-Seq SRA runs for a taxid
  -o, --output OUTPUT      output tsv (default: current folder)

download_sra_metadata_by_accessions.py [-a ACCESSION ...] [-o OUTPUT ...]
  -a, --accession          one or more SRA accessions (space-separated)
  -o, --output             output file for each accession (default: ACCESSION.tsv)
```

The output tsv is the `-i` input for `RNAseq_annotate.py`.

### Run the pipeline

```shell
RNAseq_annotate.py (-i INPUT | -d FASTQ_DIR -s "Genus species") -g GENOME
                   [--per_sample | --sample NAME ...]
                   [-R | --prefix PREFIX | --input_prefix]
                   [Iso-Seq options] [options]
```

**Input**

| Option | Description |
|---|---|
| `-i, --input` | SRA metadata tsv (from `download_sra_metadata*.py`). `PACBIO_SMRT` rows are processed as Iso-Seq |
| `-d, --fastq_dir` | Directory of local read files. Use instead of `-i`. Requires `-s` |
| `-s, --species` | Scientific name, e.g. `"Apis mellifera"` or `"Apis mellifera ligustica"`. Required with `-d`, even with `--input_prefix` (it is written to `Source.txt`) |
| `--platform` | Platform for local files, e.g. `ILLUMINA` or `PACBIO_SMRT`. Case-insensitive; `PacBio` and `IsoSeq` are accepted for `PACBIO_SMRT`. Default `ILLUMINA` |
| `--model` | Instrument model for local short-read files, e.g. `"Illumina HiSeq 2500"` or `"Element AVITI"`. Selects the adapter set. Ignored for `PACBIO_SMRT` |
| `-g, --genome` | Genome FASTA (`.gz` accepted). Required |

**Iso-Seq options (`PACBIO_SMRT` runs only)**

| Option | Description |
|---|---|
| `--isoseq_stage` | `auto` (default), `subreads`, `hifi`, `sreads`, `fl`, `flnc`, or `clustered`. Overrides stage detection for **every** PacBio run in the job. Leave on `auto` for mixed SRA TSVs |
| `--isoseq_primers FASTA` | Primer FASTA for subreads, HiFi/S-read, or FL input. Names must end in `5p`/`3p`. If omitted, a bundled set named in the BAM header is used when available |
| `--require_polya` | Pass `--require-polya` to `isoseq refine` (keep only reads with a poly(A) tail of at least 20 bp). Off by default |
| `--junc_bed BED` | Gene annotation (BED12, or 5-column intron BED) to guide minimap2 splicing. Convert GTF/GFF with `paftools.js gff2bed anno.gtf > anno.bed` |

Hyphenated spellings (`--isoseq-stage`, `--isoseq-primers`, `--require-polya`,
`--junc-bed`) are also accepted. With local short-read input, these options are ignored
with a warning.

**Per-sample outputs (local mode only)**

| Option | Description |
|---|---|
| `--per_sample` | Align each sample in `-d` separately and write a BAM, CSI, bigWig, and BED for each |
| `--sample NAME` | Process only this sample (repeatable). Implies `--per_sample`. Names are as detected from `-d`, e.g. `Zacosmia_maculata_Head` |

**Output location and resources**

| Option | Description |
|---|---|
| `-o, --outdir` | Parent directory for the output folder (must already exist). Default: current folder |
| `-n, --name` | Output folder name (must **not** already exist). Default: start time |
| `-a, --assembly` | Assembly name, used in output file names. Default `AssemblyName` |
| `-t, --tempFile` | Keep intermediate files |
| `-m, --MaximumSRA` | SRA mode only: randomly select at most this many runs (short-read and Iso-Seq together). Default 10 |
| `-T, --threads_num` | Number of threads, or `auto` (default) to use all CPUs allocated to the job. Values above the allocation are capped |
| `-M, --mem_gb` | Memory in GB, or `auto` (default) to use the job's Slurm/cgroup memory limit. Values above the limit are capped |

**Output naming** (use at most one; see [Naming](#naming))

| Option | Description |
|---|---|
| `--prefix` | Output file prefix (letters, digits, underscores) |
| `--input_prefix` | Take the prefix from the input file names: the common start of the sample names with `-d`, or the TSV file name with `-i` |
| `-R, --Run_prefix` | Use the run ID or sample name as the whole output name |

Exactly one of `-i` or `-d` must be given.

### What happens at startup

Before any processing, the pipeline:

1. Prints the path of the script being run (`RNAseq_annotate.py: /opt/...`), the
   thread count, the memory limit and its source.
2. Stops if `<outdir>/<name>/` already exists.
3. Reads the TSV or scans the input directory, and stops on input errors.
4. Lists any skipped runs (unsupported platforms) and any Iso-Seq runs.
5. Decides and prints the output name(s), and stops on naming errors.
6. Only then creates `<outdir>/<name>/` and `Source.txt`.

An input or naming error therefore leaves nothing behind, so you can fix it and rerun
with the same `-n`. Primer FASTA and junction BED problems are also caught at this
stage, by the argument parser.

### Input: SRA metadata tsv

Tab-separated, with a header row containing at least:

| Column | Use |
|---|---|
| `Run` | SRA run accession |
| `Platform` | e.g. `ILLUMINA`, `ELEMENT`, `PACBIO_SMRT`. `ABI_SOLID` and `OXFORD_NANOPORE` are skipped |
| `Model` | Instrument model. Selects the adapter set (short reads) |
| `LibraryLayout` | `SINGLE` or `PAIRED` (ignored for `PACBIO_SMRT`) |
| `ScientificName` | Used for output names and `Source.txt` |

If the runs have different scientific names (e.g. several subspecies from a taxid
pull), the pipeline prints a warning and uses the first name. Use `--prefix` to set
the name yourself. SRA mode always produces merged outputs.

Most PacBio runs from SRA are detected as stage `unknown` and aligned without assuming
read orientation. Older RS II runs are often subreads, which cannot be processed from
SRA FASTQ.

### Input: local FASTQ directory (short reads)

All `.fastq`, `.fq`, `.fastq.gz`, and `.fq.gz` files directly in the directory are
used. Subdirectories are not searched. Pairs are detected from file names:

| File names | Detected as |
|---|---|
| `Zacosmia_maculata_Head_R1.fastq.gz` + `..._R2.fastq.gz` | PAIRED, sample `Zacosmia_maculata_Head` |
| `sampleA_S1_L001_R1_001.fastq.gz` + `..._R2_001.fastq.gz` | PAIRED, sample `sampleA_S1_L001` |
| `sampleA_R1.fq.gz` + `sampleA_R2.fq.gz` | PAIRED, sample `sampleA` |
| `sampleA_1.fastq` + `sampleA_2.fastq` | PAIRED, sample `sampleA` |
| `sampleB.fastq.gz` | SINGLE, sample `sampleB` |

- Detected samples are printed at startup. The run stops before processing if there
  are duplicate read files or a sample has both single and paired files.
- A sample with only a read-2 file is processed as single-end, with a warning.
- Original files are only read, never modified or deleted, so read-only directories
  work. Plain FASTQs are symlinked. Gzipped FASTQs are decompressed into the sample
  folder and removed at cleanup.
- In merged mode, multi-lane samples are processed separately and merged before
  alignment. In per-sample mode, each lane is its own sample.
- `-m/--MaximumSRA` does not apply. Every file (or every `--sample`) is used.

### Input: local Iso-Seq directory (`--platform PACBIO_SMRT`)

All `.bam`, `.fastq`, `.fq`, `.fasta`, and `.fa` files (optionally `.gz`, except BAM)
directly in the directory are used.

- Every file is its own sample. No read-pair detection is applied.
- The sample name is the file name with the extension removed
  (`Brain.flnc.bam` → `Brain.flnc`).
- Index files such as `.pbi` and `.bai` are ignored.
- Files are read in place and never copied, linked, or modified.
- Keep PacBio BAMs as BAM where possible: their headers are what stage and primer
  detection use.

Preview the samples and output names without running the pipeline:

```shell
apptainer exec --cleanenv --bind "$FASTQ" nal-rnaseq_2026.11.30.sif python3 -c "
from rnannot.RNAseq_annotate import discover_local_fastq, make_input_name_prefix, make_name_prefix, sample_label
samples = [s[0] for s in discover_local_fastq('$FASTQ')]
sp = make_name_prefix('$SPECIES')
print('--input_prefix gives:', make_input_name_prefix(samples))
print('per-sample labels:', {s: sample_label(s, [sp]) for s in samples})"
```

For an Iso-Seq directory, use `discover_local_long_reads` instead of
`discover_local_fastq`. To check the detected stage of one file:

```shell
apptainer exec --cleanenv --bind "$FASTQ" nal-rnaseq_2026.11.30.sif python3 -c "
from rnannot.RNAseq_annotate import detect_isoseq_stage
print(detect_isoseq_stage('$FASTQ/sample.hifi_reads.bam'))"
```

### Adapter selection (short reads)

| Platform / Model | Adapters |
|---|---|
| `ILLUMINA` + `Illumina HiSeq*` or `Illumina MiSeq*`; any `Element AVITI*` model | TruSeq3 |
| `ILLUMINA` + `Illumina Genome Analyzer II*` | TruSeq2 |
| Anything else (including empty `--model`) | Paired: detected with BBMerge. Single: BBMap `adapters.fa` |

## Running on SCINet with Apptainer and SLURM

Paths used inside the container must be bound with `--bind`. Use `readlink -f` so
symlinked project paths resolve correctly.

### One job (merged, or all samples one after another)

```shell
#!/bin/bash
#SBATCH --job-name=rnannot
#SBATCH --cpus-per-task=16        # at least 12: bam_to_bigwig.py uses 12 threads internally
#SBATCH --mem=64G
#SBATCH --time=48:00:00           # per-sample mode: allow time for every sample
#SBATCH --output=rnannot_%j.out   # stdout and stderr go to this file if --error is not set

set -euo pipefail                         # stop the script if a command fails
export APPTAINERENV_PYTHONUNBUFFERED=1    # keep log output in order (works with --cleanenv)
module load apptainer

SIF=$(readlink -f /project/nal_genomics/tools/nal-rnaseq/nal-rnaseq_2026.11.30.sif)
WORK=$(readlink -f /project/nal_genomics/$USER/rnaseq/zacosmia)
GENOME=$(readlink -f /path/to/genome.fna.gz)

# --- SRA mode (merged; PACBIO_SMRT rows go to an Iso-seq/ subfolder) ---
# apptainer exec --cleanenv --bind "$WORK" --bind "$(dirname "$GENOME")" --pwd "$WORK" "$SIF" \
#     RNAseq_annotate.py -i "$WORK/7460.tsv" -g "$GENOME" -a Amel_HAv3.1 -o "$WORK"

# --- Local mode, one output set per tissue ---
FASTQ=$(readlink -f /path/to/raw_reads/Zacosmia_maculata)
apptainer exec --cleanenv --bind "$WORK" --bind "$FASTQ" --bind "$(dirname "$GENOME")" \
    --pwd "$WORK" "$SIF" \
    RNAseq_annotate.py -d "$FASTQ" -s "Zacosmia maculata" -g "$GENOME" -a "<assembly>" \
        --per_sample -o "$WORK" -n Zacosmia_maculata_rnaseq
```

Remove `--per_sample` to merge all samples into one output set instead.

### Local Iso-Seq files

Same header and variables as above. Bind the primer file or annotation directory too
if you use `--isoseq_primers` or `--junc_bed`.

```shell
ISOSEQ=$(readlink -f /path/to/isoseq/Zacosmia_maculata)
apptainer exec --cleanenv --bind "$WORK" --bind "$ISOSEQ" --bind "$(dirname "$GENOME")" \
    --pwd "$WORK" "$SIF" \
    RNAseq_annotate.py -d "$ISOSEQ" --platform PACBIO_SMRT -s "Zacosmia maculata" \
        -g "$GENOME" -a "<assembly>" --per_sample -o "$WORK" -n Zacosmia_maculata_isoseq
```

### Slurm array (samples in parallel)

Each task processes one sample from the same directory. Each task needs its own `-n`
and builds its own index.

```shell
#SBATCH --array=0-2               # one task per sample (3 here)
# ... same header and variables as above ...

mapfile -t SAMPLES < <(ls "$FASTQ" | sed -nE 's/_R1\.fastq\.gz$//p' | sort)
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}

apptainer exec --cleanenv --bind "$WORK" --bind "$FASTQ" --bind "$(dirname "$GENOME")" \
    --pwd "$WORK" "$SIF" \
    RNAseq_annotate.py -d "$FASTQ" -s "Zacosmia maculata" -g "$GENOME" -a "<assembly>" \
        --sample "$S" -o "$WORK" -n "$S"
```

The `sed` pattern assumes `_R1.fastq.gz`. Adjust it for `_R1_001.fastq.gz`, `.fq.gz`,
and so on. For Iso-Seq files, list the files and strip only the extension
(e.g. `sed -nE 's/\.bam$//p'`). Use `--array=0-2%1` to run one task at a time if disk
space is limited.

### Threads (`-T`) and memory (`-M`)

- By default the pipeline uses every CPU and all the memory Slurm allocated to the job.
  CPUs come from the process's CPU affinity. Memory is the smaller of the Slurm
  allocation and the cgroup memory limit. When `--cleanenv` removes the Slurm
  variables, they are read from the parent batch shell.
- The job log shows `Using N threads`, `Memory limit source: ...`, and
  `Using N GB memory limit (BBTools -Xmx...)`. These should match `--cpus-per-task`
  and `--mem`.
- BBTools (BBNorm, BBMerge, repair.sh) get an explicit `-Xmx` of 80% of the limit.
  Trimmomatic gets 80% of at most 10 GB. `samtools sort` memory per thread is set so
  the total stays within half the limit (100 MB–4 GB per thread).
- minimap2 runs with one thread fewer than `-T`, because it adds its own I/O thread.
  Its index is built as a single part (sized to the genome), so expect memory use to
  grow with genome size.
- Inside a Slurm job, if the memory limit can't be determined, the run stops and asks
  for `-M`. Outside Slurm, all physical RAM is assumed, with a warning.
- Always set `--cpus-per-task`. Without it, Slurm allocates one CPU and the pipeline
  runs single-threaded.
- If you wrap the command in `srun`, repeat the CPU request:
  `srun --cpus-per-task="$SLURM_CPUS_PER_TASK" apptainer exec ...`

### Monitoring

- The first log line shows which `RNAseq_annotate.py` is running. Check it after
  rebuilding the SIF.
- Failures in alignment, sorting, indexing, bigWig, or regtools stop the run (or, in
  per-sample mode, that sample) with an error in the job log.
- Per-sample logs are in each sample folder: `hisat2.errlog`, `samtools.errlog`,
  `*.trimmomatic.errlog`, ... for short reads; `*.ccs.errlog`, `*.lima.errlog`,
  `*.refine.errlog`, `*.minimap2.errlog` for Iso-Seq.
- For Iso-Seq, the log prints the detected stage of each input and
  `refine kept N/M reads` for each primer pair.
- Check resource use after a run:
  `sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed,MaxRSS,ReqMem` or `seff <jobid>`.
- A plain `hisat2-build` needs roughly 8 GB of RAM for a human-sized genome.

## Loading into JBrowse/Apollo

### add_trackList.py

```shell
add_trackList.py -op OUTPUT_PATH -j JBROWSE_SIF -bam BAM -bigwig BIGWIG \
                 -csi CSI -bed BED -track TRACKLIST -s SOURCE \
                 [--species_dir DIR] [--prefix PREFIX] [--overwrite] [--dry_run]
```

| Option | Description |
|---|---|
| `-op, --output_path` | Species data root, e.g. `/app/data/other_species` |
| `-j, --jbrowse_path` | JBrowse container (run with `singularity exec`) |
| `-bam`, `-bigwig`, `-csi`, `-bed` | Pipeline output files |
| `-track, --input_track` | `trackList.json` path (a `.bak` backup is written first) |
| `-s, --Source` | `Source.txt` from the pipeline run. In per-sample mode, use the one in the sample folder. For the Iso-Seq set of a mixed run, use `Iso-seq/Source.txt` |
| `--species_dir` (aliases `-g`, `--gggsss`) | Species directory (letters, digits, underscores). Default: existing legacy directory, otherwise full name |
| `--prefix` | File prefix used by the pipeline. Give the value passed to the pipeline's `--prefix`, or, after an `--input_prefix` run, the prefix it printed. Not needed when outputs use the default species prefix |
| `--overwrite` | Replace files that already exist in the analyses folder |
| `--dry_run` | Print the resolved paths and exit without copying or editing anything |

Files are copied to
`<output_path>/<species_dir>/<assembly>/scaffold/analyses/<species_dir>-RNA-Seq_v1.0/`.
Track labels are the BAM name without `.bam`, plus `_coverage` and `_junctions` for the
bigWig and BED tracks. The script warns if the BAM name doesn't start with the expected
prefix.

Iso-Seq outputs are loaded the same way. Their names contain `Iso-seq-alignments`, so
they appear as separate tracks from the RNA-Seq ones.

**Per-sample outputs** are loaded once per sample:

```shell
RUN=$WORK/Zacosmia_maculata_rnaseq
for D in "$RUN"/*/; do
  for B in "$D"*.bam; do
    [ -e "$B" ] || continue
    add_trackList.py -op /app/data/other_species -j /path/to/jbrowse.sif \
      -bam "$B" -csi "$B.csi" -bigwig "${B%.bam}.bigwig" -bed "${B%.bam}.bed" \
      -track <trackList.json> -s "$D/Source.txt" --dry_run
  done
done
```

The inner loop also handles multiplexed Iso-Seq samples, which have one BAM per primer
pair. Each tissue (or primer pair) gets its own BAM, coverage, and junction tracks in
the shared analyses folder. Remove `--dry_run` once the paths look right.

### move_data.py (legacy)

```shell
move_data.py -Node1a user@apollo-node1.nal.usda.gov -s Source.txt \
             [--species_dir DIR] [--prefix PREFIX] [--label LABEL] \
             [--base_path /app/data/other_species] [--dry_run]
```

Syncs the analyses folder and junction track to apollo-node1, creates the
`jbrowse/data/analyses` symlink if it is missing, and copies `trackList.json` last.
Use the same `--species_dir` and `--prefix` values given to `add_trackList.py`. Use
`--label` only if the pipeline ran with `-R/--Run_prefix`.

### Legacy and new species

- Legacy species loaded before this release keep working. Their directories, dated
  analyses folders, and `trackList.json` entries are untouched.
- New species directories must be registered in Apollo under their new paths. That
  happens outside these scripts.
- To migrate a legacy species, rename its directory and update the `urlTemplate` /
  `csiUrlTemplate` paths in `trackList.json`. Once only the full-name directory exists,
  the loaders pick it automatically.

## Examples

### SRA mode

```shell
# 1. Metadata
download_sra_metadata.py -t 1049336 -o 1049336.tsv

# 2. Genome
wget "https://i5k.nal.usda.gov/data/Arthropoda/ephdan-(Ephemera_danica)/BCM-After-Atlas/1.Genome%20Assembly/BCM-After-Atlas/Scaffolds/Edan07162013.scaffolds.fa.gz"

# 3. Pipeline (inside the container, see the SLURM example above)
RNAseq_annotate.py -i 1049336.tsv -g Edan07162013.scaffolds.fa.gz -a Edan_2.0
#   -> Ephemera_danica_Edan_2.0_RNA-Seq-alignments_<date>.bam / .bam.csi / .bigwig / .bed
#   If the TSV also has PACBIO_SMRT runs:
#   -> Iso-seq/Ephemera_danica_Edan_2.0_Iso-seq-alignments_<date>.*

# 4. Check where the loader will put it (legacy directory ephdan exists, so it is used)
add_trackList.py -op /app/data/other_species -j /path/to/jbrowse.sif \
  -bam Ephemera_danica_Edan_2.0_RNA-Seq-alignments_<date>.bam \
  -csi Ephemera_danica_Edan_2.0_RNA-Seq-alignments_<date>.bam.csi \
  -bigwig Ephemera_danica_Edan_2.0_RNA-Seq-alignments_<date>.bigwig \
  -bed Ephemera_danica_Edan_2.0_RNA-Seq-alignments_<date>.bed \
  -track /app/data/other_species/ephdan/Edan_2.0/jbrowse/data/trackList.json \
  -s Source.txt --dry_run

# 5. Load (same command without --dry_run)
```

### Local FASTQ, one output set per tissue

```shell
# $FASTQ contains:
#   Zacosmia_maculata_Abdomen_R1.fastq.gz  Zacosmia_maculata_Abdomen_R2.fastq.gz
#   Zacosmia_maculata_Head_R1.fastq.gz     Zacosmia_maculata_Head_R2.fastq.gz
#   Zacosmia_maculata_Thorax_R1.fastq.gz   Zacosmia_maculata_Thorax_R2.fastq.gz
RNAseq_annotate.py -d "$FASTQ" -s "Zacosmia maculata" -g genome.fa.gz \
    -a <assembly> --per_sample -o "$WORK" -n Zacosmia_maculata_rnaseq
```

The log should show, within seconds:

```
Detected 3 local sample(s):
  Zacosmia_maculata_Abdomen      PAIRED  ...
Derived file name prefix: Zacosmia_maculata
Per-sample mode: 3 sample(s), each with its own BAM/CSI/bigWig/BED
Per-sample output names:
  Zacosmia_maculata_Abdomen -> Zacosmia_maculata_Abdomen/Zacosmia_maculata_Abdomen_<assembly>_RNA-Seq-alignments_<date>.*
  Zacosmia_maculata_Head    -> Zacosmia_maculata_Head/Zacosmia_maculata_Head_<assembly>_RNA-Seq-alignments_<date>.*
  Zacosmia_maculata_Thorax  -> Zacosmia_maculata_Thorax/Zacosmia_maculata_Thorax_<assembly>_RNA-Seq-alignments_<date>.*
Building HISAT2 index...
```

### Local FASTQ, all tissues merged

```shell
RNAseq_annotate.py -d "$FASTQ" -s "Zacosmia maculata" -g genome.fa.gz \
    -a <assembly> -o "$WORK" -n Zacosmia_maculata_merged
#   -> Zacosmia_maculata_<assembly>_RNA-Seq-alignments_<date>.*
```

### Local Iso-Seq FLNC BAMs, one output set per tissue

```shell
# $ISOSEQ contains:
#   Zacosmia_maculata_Head.flnc.bam  Zacosmia_maculata_Thorax.flnc.bam
RNAseq_annotate.py -d "$ISOSEQ" --platform PACBIO_SMRT -s "Zacosmia maculata" \
    -g genome.fa.gz -a <assembly> --per_sample -o "$WORK" -n Zacosmia_maculata_isoseq
#   -> Zacosmia_maculata_Head.flnc/Zacosmia_maculata_Head_flnc_<assembly>_Iso-seq-alignments_<date>.*
```

The `.flnc` part of the file name stays in the sample name. Rename the files
(e.g. `Zacosmia_maculata_Head.bam`) if you want shorter labels.

### Local Iso-Seq HiFi BAMs with a known primer set

```shell
RNAseq_annotate.py -d "$ISOSEQ" --platform PACBIO_SMRT -s "Zacosmia maculata" \
    -g genome.fa.gz -a <assembly> -o "$WORK" -n Zacosmia_maculata_isoseq \
    --isoseq_primers /opt/RNA_repo/rnannot/data/isoseq_primers/IsoSeq_v2_primers_12.fasta
```

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `AttributeError: 'Namespace' object has no attribute 'input_prefix'` (or `per_sample`) | An older `parser.py` is being imported | Replace `rnannot/parser.py`, rebuild the image and SIF, and check `RNAseq_annotate.py --help` |
| Run ends seconds after the naming lines, with no `Per-sample mode:` line | An older `RNAseq_annotate.py` is in the SIF, or `--per_sample` isn't on the command line | Check the first log line (script path) and the job script's command line |
| `ERROR: output folder already exists` | `-n` folder from an earlier run | Remove `<outdir>/<name>/` or choose another `-n` |
| `argument ...: not allowed with argument ...` | More than one naming option given | Use only one of `-R`, `--prefix`, `--input_prefix` |
| `--per_sample/--sample require -d/--fastq_dir` | Per-sample options with `-i` | Per-sample mode is local-only |
| `Sample(s) not found` | `--sample` name doesn't match a detected sample | Use a name from the `Detected samples:` list (no read suffix or extension) |
| `input sample names have no common prefix` | `--input_prefix` with unrelated sample names | Use `--prefix` |
| `No FASTQ files found` for a folder of PacBio BAMs | `--platform` not set | Add `--platform PACBIO_SMRT` |
| `Skipping unsupported platform(s): ... (OXFORD_NANOPORE)` | Nanopore runs in the TSV | Expected; Nanopore is not supported yet |
| `minimap2: command not found` (or `lima`, `isoseq`, `ccs`) | SIF built from an older Dockerfile | Rebuild the image and SIF; see [Tests](#tests) |
| `primer names must end in 5p or 3p` / `needs at least one 5p and one 3p primer` | Hand-copied primer file, often with a header line missing its `>` | Use PacBio's downloaded file or a bundled set |
| `... looks like GTF/GFF` for `--junc_bed` | GTF/GFF given instead of BED | `paftools.js gff2bed anno.gtf > anno.bed` |
| `WARNING: ... Iso-Seq stage unknown` | Stage can't be detected (common for SRA FASTQ) | Fine for unknown SRA data; for collaborator data set `--isoseq_stage` |
| `WARNING: ... no primer set given or found` | HiFi/FL input without primers | Pass `--isoseq_primers`, or ask the collaborator for FLNC BAMs |
| `lima found no full-length reads` | Wrong primer set, or primers already removed | Check the kit; try `--isoseq_stage fl` |
| `refine kept N/M reads` with an error | Primers still present, wrong primer set, or no poly(A) tails | Remove `--require_polya`; for headers showing `lima --no-clip`, use `--isoseq_stage hifi` |
| `single-cell Iso-Seq is not supported` | 10x single-cell Iso-Seq input | Not supported |
| `subreads in FASTQ/FASTA cannot be turned into HiFi reads` | Old PacBio subreads from SRA, or exported to FASTQ | Obtain the original `*.subreads.bam` |
| Iso-Seq junction strands look wrong in JBrowse | Unoriented reads aligned as oriented (`--isoseq_stage` forced) | Leave `--isoseq_stage auto`, or set the correct stage |
| Loader warns `bam file ... does not start with "Osmia_lignarialignaria_"` | Line 1 of an older `Source.txt` has an underscore (`Osmia lignaria_lignaria`) | Fix line 1 to `Osmia lignaria lignaria`, or update `i5k_naming.py` to read underscores as spaces |
| Log lines out of order, or a traceback above earlier output | Python output buffering in a combined Slurm log | Set `APPTAINERENV_PYTHONUNBUFFERED=1` |
| Job reports success but nothing was produced | The job script kept going after Python failed | Add `set -euo pipefail`; check `sacct` ExitCode |
| Loader imports the wrong `i5k_naming.py` | The loader adds its parent's parent directory to `sys.path` | Print `i5k_naming.__file__` to check which copy is loaded; remove stale copies |

## Notes

- **SRA Toolkit configuration.** Current SRA Toolkit releases don't need interactive
  configuration. If downloads fail, run `vdb-config --restore-defaults`.
- **Disk space.** `fasterq-dump` needs roughly 17× the accession size during
  conversion. Gzipped local FASTQs are decompressed, and trimmed, repaired, and
  normalized copies are written alongside them. The pipeline also writes uncompressed
  SAM files before sorting. Iso-Seq processing writes `ccs`, `lima`, and `refine` BAMs
  and an uncompressed FASTQ before alignment. Plan for several times the compressed
  input size; per-sample mode needs this for one sample at a time. Run in a project or
  scratch directory, not `$HOME`.
- **Normalization.** Short reads are normalized with BBNorm before alignment. The bigWig
  shows normalized depth for annotation evidence, not expression levels, so coverage
  is not comparable between tissues as a measure of expression. Iso-Seq reads are not
  normalized, so Iso-Seq and RNA-Seq coverage are not comparable either.
- **Iso-Seq coverage.** Coverage from FLNC reads reflects read support. Coverage from
  clustered transcripts reflects transcripts, not reads. minimap2 often misses small
  exons, so check short exons against the RNA-Seq junction track.
- **Local samples in JBrowse metadata.** The "Data source" field links each entry in
  `Source.txt` to an SRA search. For local-mode runs these are sample names, so the
  links won't resolve.
- **Older `Source.txt` files.** Files created by hand before subspecies support may
  have the scientific name in file-name form (e.g. `Osmia lignaria_lignaria`). Fix
  line 1 before loading.
- **Legacy Docker Hub image.** `k2025242322/i5k_rna_seq_annotation_pipeline` predates
  this release. Use the image built from this repository.
- **Upstream documentation.** Iso-Seq workflow: <https://isoseq.how/>.
  minimap2: <https://lh3.github.io/minimap2>.

## Tests

```shell
python -m unittest -f tests/test_parser.py
```

Quick checks after rebuilding the SIF:

```shell
# Options are present
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif RNAseq_annotate.py --help \
  | grep -E 'input_prefix|per_sample|--sample|isoseq_stage|isoseq_primers|junc_bed'

# Long-read tools are present and start
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif sh -c \
  'minimap2 --version; lima --version | head -1; ccs --version | head -1; { isoseq --version || isoseq3 --version; } | head -1'

# Bundled primer sets are in the image
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif python3 -c "
from rnannot.utils import list_isoseq_primer_sets, get_isoseq_primer_path
print(list_isoseq_primer_sets())
print(get_isoseq_primer_path('/any/path/IsoSeq_v2_primers_12.fasta'))"

# The right code is loaded
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif python3 -c "
import rnannot.parser as p, rnannot.RNAseq_annotate as r
print(p.__file__); print(r.__file__)
print(all(hasattr(r, f) for f in ['make_input_name_prefix', 'sample_label', 'align_sample',
                                  'detect_isoseq_stage', 'run_isoseq_sample', 'finalize_tracks']))"

# Naming rules
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif python3 -c "
from rnannot.RNAseq_annotate import make_name_prefix, make_input_name_prefix, sample_label, resolve_mem_gb, java_xmx
for n in ['Saccharomyces eubayanus', 'Apis mellifera ligustica', 'Brassica rapa subsp. pekinensis', 'Osmia lignaria_lignaria']:
    print(n, '->', make_name_prefix(n))
print(make_input_name_prefix(['Zacosmia_maculata_Abdomen', 'Zacosmia_maculata_Head', 'Zacosmia_maculata_Thorax']))
print(sample_label('Zacosmia_maculata_Head', ['Zacosmia_maculata']))
m = resolve_mem_gb('auto'); print('memory limit GB:', round(m), java_xmx(m))"

# Iso-Seq options parse
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif python3 -c "
from rnannot.parser import parse_args
a = parse_args(['-d','x','-s','Apis mellifera','-g','g.fa','--platform','pacbio','--isoseq-stage','flnc'])
print(a.platform, a.isoseq_stage, a.isoseq_primers, a.require_polya, a.junc_bed)"
```

Expected output: `Saccharomyces_eubayanus`, `Apis_mellifera_ligustica`,
`Brassica_rapa_pekinensis`, `Osmia_lignaria_lignaria`, `Zacosmia_maculata`, `Head`,
then the job's memory limit (run inside a Slurm job to see the cgroup limit). The
parser check prints `PACBIO_SMRT flnc None False None`.

Option checks (these should fail with an error):

```shell
# conflicting naming options
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif \
  RNAseq_annotate.py -d . -s "Apis mellifera" -g x.fa --input_prefix -R

# per-sample mode with SRA input
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif \
  RNAseq_annotate.py -i runs.tsv -g x.fa --per_sample

# GTF given as a junction BED
apptainer exec --cleanenv nal-rnaseq_2026.11.30.sif \
  RNAseq_annotate.py -d . --platform PACBIO_SMRT -s "Apis mellifera" -g x.fa --junc_bed anno.gtf
```

### Iso-Seq test data

PacBio publishes small public datasets that exercise each input stage:

- Subreads and CCS (1% Alzheimer subset):
  `https://downloads.pacbcloud.com/public/dataset/IsoSeq_sandbox/2020_Alzheimer8M_subset/alz.1perc.subreads.bam`
  and `.../alz.1perc.ccs.bam`
- Kinnex S-reads and a 12-plex HiFi BAM, linked from the Iso-Seq docs examples

Run one short-read-only job as well, to confirm that existing behavior is unchanged.
