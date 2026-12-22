# ReVITA

**ReVITA** is a long-read sequencing pipeline for multi-strain viral haplotype assembly. It integrates SNV/indel detection, sliding-window variant filtering, graph-based haplotype path inference, full-length sequence reconstruction, and iterative polishing (majority voting, FreeBayes, and Medaka).

## Requirements

- Linux (multiprocessing uses `fork`) with Conda or Mamba
- Alignment file (`SAM`/`BAM`) mapped to a **single-contig** reference `FASTA`
- Optional raw reads (`FASTQ`/`FASTQ.GZ`) for polishing (extracted from the BAM if omitted)

## Installation

```bash
conda env create -f environment.yml
conda activate revita

chmod +x ReVITA.sh src/iterative_polish_pipeline.sh
```

*(Mamba can be used as a drop-in replacement for `conda`.)*

## Usage

**Full pipeline:**

```bash
./ReVITA.sh \
  -i data/sample.bam \
  -r data/reference.fasta \
  -q data/reads.fastq.gz \
  -o results/sample_run \
  -p sample \
  -t 16
```

**SNV detection only (stop after conditional-probability refinement):**

```bash
./ReVITA.sh -i data/sample.bam -r data/reference.fasta -o results/snv_only -p sample -os 1
```

> **Note:** If the specified output directory (`-o`) already exists, it will be recreated before running.

## Main Options

| Option | Description | Default |
|---|---|---:|
| `-i`, `--input` | Input alignment file (`SAM`/`BAM`, required) | — |
| `-r`, `--reference` | Single-contig reference `FASTA` (required) | — |
| `-q`, `--reads` | Raw reads (`FASTQ`/`FASTQ.GZ`) for polishing | Extracted from BAM |
| `-o`, `--out` | Output directory | `./result` |
| `-p`, `--prefix` | Prefix for intermediate and log files | `ReVITA` |
| `-t`, `--thread` | Number of CPU threads | `8` |
| `-e`, `--error_rate` | Expected sequencing error rate | `0.1` |
| `-os`, `--only_snv` | Stop after SNV detection/refinement (`0` or `1`) | `0` |

Run `./ReVITA.sh --help` to view all variant-calling and coordinate parameters (`-mq`, `-s`, `-c`, `-f`, `-g`, `-ss`, `-sp`, `-ep`, `--src_dir`).

## Main Output Files

| File | Description |
|---|---|
| `ReVITA_final_haplotypes.fasta` | Final polished and deduplicated haplotype sequences |
| `assembled_haplotypes/ReVITA_assembled_strains.fasta` | Pre-polishing reconstructed haplotype sequences |
| `<prefix>_snv_detail.txt` | Refined SNV positions, alleles, and frequencies |
| `<prefix>_runtime_and_resources.txt` | Per-step runtime and memory usage summary |

## Datasets

The simulated datasets and some of the real datasets used in this study are provided in the data/ directory. The remaining real datasets are available from the authors upon request via email.
