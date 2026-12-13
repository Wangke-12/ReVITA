# ReVITA

**ReVITA** is a long-read sequencing-based research pipeline for multi-strain viral genome assembly. It combines candidate SNV and indel identification, variant-window construction and filtering, graph-based haplotype path inference, full-length sequence reconstruction, and optional iterative read reassignment and polishing.

> **Development status:** research software under active verification. Please read the input requirements and known limitations below before running the complete pipeline.

## Overview

ReVITA is organized into the following stages:

1. **Alignment preprocessing** — filter secondary and supplementary alignments, sort the alignment file, and create an index.
2. **Variant identification** — calculate nucleotide and indel support, detect candidate SNVs using two-stage binomial tests, and refine candidate SNVs using conditional-probability filtering.
3. **SNV/indel integration** — estimate an indel frequency threshold, filter indels, and combine SNV and indel information.
4. **Read-level variant extraction** — extract reads that cover candidate variant positions and summarize read statistics.
5. **Window construction and filtering** — construct fixed-size sliding windows over variant positions, rescue eligible windows, and perform the initial and dynamic pattern-filtering stages.
6. **Graph construction and path inference** — represent window patterns as graph vertices, connect compatible patterns in adjacent windows, and infer read-supported haplotype paths.
7. **Sequence reconstruction** — reconstruct full-length candidate haplotypes from the inferred paths.
8. **Optional polishing** — reassign reads to reconstructed haplotypes and perform majority-vote correction, FreeBayes-based correction, Medaka consensus polishing, and redundancy filtering.

## Repository structure

The repository is expected to have the following layout:

```text
ReVITA/
├── ReVITA.sh
├── environment.yml
├── README.md
└── src/
    ├── build_variant_graph.py
    ├── conditional_probability.py
    ├── count_frequency.py
    ├── extract_snv_reads.py
    ├── filter_indels.py
    ├── filter_window_patterns.py
    ├── filter_window_patterns_dynamic.py
    ├── find_haplotype_paths.py
    ├── generate_final_fasta.py
    ├── global_variant_windowing.py
    ├── iterative_polish_pipeline.sh
    ├── merge_snv_indel.py
    ├── plot_snv_frequency.py
    └── two_binomial.py
```

Keep the filenames shown above unchanged because `ReVITA.sh` calls the scripts by these names.

## Requirements

- Linux (the current multiprocessing implementation uses the `fork` start method).
- Conda or Mamba.
- A SAM or BAM alignment file mapped against the supplied reference FASTA.
- A single-contig reference FASTA for the current implementation.
- Raw FASTQ/FASTQ.GZ reads for the polishing stage, unless reads are to be extracted from the alignment file.

The alignment file and reference FASTA must describe the same reference sequence. The reference FASTA should contain **one sequence record**, and the alignment header should contain the corresponding reference contig.

## Installation

Create the environment from the supplied YAML file:

```bash
conda config --set channel_priority strict
conda env create -f environment.yml
conda activate revita
```

Mamba can also be used:

```bash
mamba env create -f environment.yml
conda activate revita
```

Make the shell scripts executable:

```bash
chmod +x ReVITA.sh
chmod +x src/iterative_polish_pipeline.sh
```

Check that the main dependencies are available:

```bash
python -c "import numpy, pandas, scipy, pysam, networkx, matplotlib, Bio, edlib"
samtools --version
minimap2 --version
freebayes --version
bcftools --version
medaka_consensus --help
dot -V
```

## Input files

### Required inputs

| Input | Description |
|---|---|
| Alignment (`-i`) | SAM or BAM file containing reads aligned to the reference genome. The pipeline performs sorting and indexing internally. |
| Reference (`-r`) | FASTA file containing the reference sequence used to generate the alignment. The current implementation expects one FASTA record. |

### Optional input

| Input | Description |
|---|---|
| Raw reads (`-q`) | FASTQ or FASTQ.GZ file used by Step 13. If omitted, reads are extracted from the preprocessed alignment file. Read identifiers should correspond to those in the alignment file. |

## Usage

Run the complete ONT-oriented pipeline:

```bash
./ReVITA.sh \
  -i data/sample.sorted.bam \
  -r data/reference.fasta \
  -q data/reads.fastq.gz \
  -o results/sample_run_01 \
  -p sample \
  -t 16 \
  -pl ont
```

To run the assembly stages and skip Step 13 polishing:

```bash
./ReVITA.sh \
  -i data/sample.sorted.bam \
  -r data/reference.fasta \
  -o results/sample_run_01 \
  -p sample \
  -t 16 \
  --skip_polish
```

To run only SNV detection and refinement (stop after Step 3):

```bash
./ReVITA.sh \
  -i data/sample.sorted.bam \
  -r data/reference.fasta \
  -o results/snv_only \
  -p sample \
  -os 1
```

View all available options:

```bash
./ReVITA.sh --help
```

## Command-line options

| Option | Description | Default |
|---|---|---:|
| `-i`, `--input` | Input alignment file (SAM/BAM). Required. | — |
| `-r`, `--reference` | Reference FASTA. Required. | — |
| `-q`, `--reads` | Raw reads in FASTQ/FASTQ.GZ format for polishing. | Extract from BAM |
| `-o`, `--out` | Output directory. | `./result` |
| `-p`, `--prefix` | Prefix used for output files. | `ReVITA` |
| `-t`, `--thread` | Number of threads/processes. | `8` |
| `-pl`, `--platform` | Alignment preset for polishing: `ont` or `pb`. | `ont` |
| `-e`, `--error_rate` | Expected sequencing error rate, expressed as a fraction (e.g. `0.10` for 10%). | `0.1` |
| `-mq`, `--map_qual` | Minimum mapping quality used during alignment preprocessing. | `0` |
| `-s`, `--signi_level` | Significance level for binomial tests. | `0.05` |
| `-c`, `--cond_pro` | Conditional-probability threshold for SNV refinement. | `0.65` |
| `-f`, `--fre_snv` | Dominant-base frequency threshold used during SNV verification. | `0.80` |
| `-g`, `--gap` | Minimum distance between SNV sites. | `15` |
| `-ss`, `--smallest_snv` | Minimum number of refined SNV sites required for assembly. | `20` |
| `-os`, `--only_snv` | Set to `1` to stop after SNV detection/refinement. | `0` |
| `-sp`, `--start_pos` | Start coordinate on the reference (1-based). | `1` |
| `-ep`, `--end_pos` | End coordinate on the reference (1-based). | `10000000000` |
| `--src_dir` | Directory containing the Python scripts and polishing shell script. | Auto-detected |
| `--skip_polish` | Skip Step 13 and retain the initial assembled FASTA. | Disabled |
| `-h`, `--help` | Display help. | — |

## Main output files

Let `PREFIX` denote the value supplied with `-p`.

| Output | Description |
|---|---|
| `PREFIX_snv.txt` | Refined SNV positions. |
| `PREFIX_snv_detail.txt` | Detailed SNV information. |
| `PREFIX_snv_frequency.png` | SNV major-variant frequency distribution. |
| `PREFIX_indels.txt` | Indel support table used by the filtering stage. |
| `PREFIX_filtered_indels.txt` | Filtered indel details. |
| `PREFIX_snv_indel_detail.txt` | Merged SNV and indel details. |
| `PREFIX_extracted_raw_variant_reads.txt` | Read-level variant profiles. |
| `PREFIX_fixed_windows.txt` | Fixed-window variant patterns. |
| `PREFIX_dynamic_filtered_window_analysis.txt` | Dynamic window-filtering result. |
| `PREFIX_dynamic_stepB_plus_diversity_results.txt` | Step B+ diversity result used during path inference. |
| `PREFIX_graph.graphml` | Directed variant-combination graph. |
| `PREFIX_vertices.csv`, `PREFIX_edges.csv` | Graph vertex and edge tables. |
| `haplotype_paths/strain_*_path.txt` | Inferred haplotype paths. |
| `assembled_haplotypes/ReVITA_assembled_strains.fasta` | Initial reconstructed haplotypes. |
| `PREFIX_assembled_haplotypes.fasta` | Initial assembled FASTA copied to the main output directory. |
| `PREFIX_final_polished_haplotypes.fasta` | Final polished FASTA when Step 13 completes successfully. |
| `PREFIX_runtime_and_resources.txt` | Runtime and computational-resource report. |

## Platform and polishing notes

The current polishing script performs read reassignment, majority-vote correction, FreeBayes-based correction, Medaka consensus polishing, and sequence-redundancy filtering.

- The `ont` setting selects the `map-ont` minimap2 preset and is the intended mode for the current Medaka polishing workflow.
- The `pb` setting selects the `map-pb` preset, but the current script still invokes `medaka_consensus`. A PacBio-specific polishing workflow has not yet been implemented and validated. For PacBio data, use `--skip_polish` until that workflow is added.
- Medaka model selection depends on the read/basecaller type. For simulated or non-standard FASTQ files, confirm that Medaka can resolve a compatible model before relying on the polished output.

## Known limitations under review

The following issues have been identified in the current source snapshot and should be addressed before describing this version as a fully validated public release:

1. **Insertion-state normalization:** `extract_snv_reads.py` can emit a base and an insertion state at the same anchor position. The current `normalize_variant_state()` in `global_variant_windowing.py` prioritizes the ordinary base and can discard the insertion state. The representation of simultaneous base substitutions and insertions needs to be made consistent across windowing, graph construction, and FASTA reconstruction.
2. **Per-position depth indexing:** `count_frequency.py` stores pileup depths in a compact list but later indexes that list using reference coordinates when calculating indel denominators. Uncovered reference positions can therefore shift the index. A reference-length depth array indexed by genomic coordinate should be used.
3. **Output-directory safety:** the supplied `ReVITA.sh` currently removes the directory passed to `-o` before creating it. Use a dedicated disposable output directory and do not point `-o` at a directory containing files that must be retained. This behavior should be replaced with a safer output-directory policy before public release.
4. **Shell line endings:** save `ReVITA.sh` with Unix LF line endings before running it on Linux.
5. **PacBio polishing:** the `pb` preset does not currently switch to a PacBio-specific polishing tool; see the platform notes above.

The Python modules and the supplied polishing shell script pass syntax checks in the current review. This does not replace an end-to-end test with a representative SAM/BAM, reference FASTA, and raw-read FASTQ dataset. The Conda environment should also be resolved and tested on the target Linux system before release.

## License

A license file has not yet been included in this repository. Add a `LICENSE` file before distributing the code as open-source software.
