#!/usr/bin/env bash
set -euo pipefail

file_sam=""
file_ref=""

file_reads=""
file_path="./result"
prefix="ReVITA"
mq=0
thread=8
error_rate=0.1
signi_level=0.05
cond_pro=0.65
fre_snv=0.8
gap=15
smallest_snv=20
only_snv=0
s_pos=1
e_pos=10000000000
platform="ont"
src_dir=""
skip_polish=0

function help_info() {
    echo "Usage: $0 -i alignment.sam/bam -r ref_genome.fasta [options]"
    echo ""
    echo "Multi-strain Viral Genome Assembly Pipeline (Step 1 ~ Step 13)"
    echo ""
    echo "Required:"
    echo "    -i  | --input FILE:          Alignment file (SAM or BAM)"
    echo "    -r  | --reference FILE:      Reference genome (FASTA)"
    echo ""
    echo "Options:"
    echo "    -q  | --reads FILE:          Raw sequencing reads (FASTQ/FASTQ.GZ) for Step 13 polishing."
    echo "                                 (Optional: if omitted, reads will be extracted from sorted BAM)"
    echo "    -o  | --out DIR:             Output directory. (default: ./result)"
    echo "    -p  | --prefix STR:          Prefix of output files. (default: ReVITA)"
    echo "    -t  | --thread INT:          Number of CPU threads. (default: 8)"
    echo "    -pl | --platform STR:        Sequencing platform for polishing: ont | pb. (default: ont)"
    echo "    -e  | --error_rate FLOAT:    Sequencing error rate. (default: 0.1)"
    echo "    -mq | --map_qual INT:        Minimum mapping quality for reads. (default: 0)"
    echo "    -s  | --signi_level FLOAT:   Significance level for binomial tests. (default: 0.05)"
    echo "    -c  | --cond_pro FLOAT:      Maximum conditional probability threshold for SNVs. (default: 0.65)"
    echo "    -f  | --fre_snv FLOAT:       Dominant base frequency threshold for verification. (default: 0.80)"
    echo "    -g  | --gap INT:             Minimum distance between SNV sites. (default: 15)"
    echo "    -ss | --smallest_snv INT:    Minimum number of SNV sites for assembly. (default: 20)"
    echo "    -os | --only_snv (0|1):      Only run SNV detection (stop after Step 3). (default: 0)"
    echo "    -sp | --start_pos INT:       Start position on reference. (default: 1)"
    echo "    -ep | --end_pos INT:         End position on reference. (default: 10000000000)"
    echo "    --src_dir DIR:               Directory containing all .py scripts and iterative_polish_pipeline.sh."
    echo "                                 (Auto-detected: ./src -> <script_dir>/src -> <script_dir>)"
    echo "    --skip_polish:               Skip Step 13 iterative polishing."
    echo "    -h  | --help:                Print this help message."
    echo ""
    exit 0
}

if [[ "$#" -eq 0 ]]; then
    help_info
fi

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        -h | --help )
            help_info
            ;;
        -i | --input )
            [[ "$#" -lt 2 || "${2:0:1}" == "-" ]] && { echo "Error: missing value for $1"; exit 1; }
            file_sam="$2"
            shift 2
            ;;
        -r | --ref_genome | --reference )
            [[ "$#" -lt 2 || "${2:0:1}" == "-" ]] && { echo "Error: missing value for $1"; exit 1; }
            file_ref="$2"
            shift 2
            ;;
        -q | --reads )
            [[ "$#" -lt 2 || "${2:0:1}" == "-" ]] && { echo "Error: missing value for $1"; exit 1; }
            file_reads="$2"
            shift 2
            ;;
        -o | --out )
            [[ "$#" -lt 2 || "${2:0:1}" == "-" ]] && { echo "Error: missing value for $1"; exit 1; }
            file_path="$2"
            shift 2
            ;;
        -p | --prefix )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            prefix="$2"
            shift 2
            ;;
        -mq | --map_qual )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            mq="$2"
            shift 2
            ;;
        -t | --thread )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            thread="$2"
            shift 2
            ;;
        -pl | --platform )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            platform="$2"
            if [[ "$platform" != "ont" && "$platform" != "pb" ]]; then
                echo "Error: platform must be 'ont' or 'pb'"
                exit 1
            fi
            shift 2
            ;;
        -e | --error_rate )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            error_rate="$2"
            shift 2
            ;;
        -s | --signi_level )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            signi_level="$2"
            shift 2
            ;;
        -c | --cond_pro )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            cond_pro="$2"
            shift 2
            ;;
        -f | --fre_snv )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            fre_snv="$2"
            shift 2
            ;;
        -g | --gap )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            gap="$2"
            shift 2
            ;;
        -ss | --smallest_snv )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            smallest_snv="$2"
            shift 2
            ;;
        -os | --only_snv )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            only_snv="$2"
            shift 2
            ;;
        -sp | --start_pos )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            s_pos="$2"
            shift 2
            ;;
        -ep | --end_pos )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            e_pos="$2"
            shift 2
            ;;
        --src_dir )
            [[ "$#" -lt 2 ]] && { echo "Error: missing value for $1"; exit 1; }
            src_dir="$2"
            shift 2
            ;;
        --skip_polish )
            skip_polish=1
            shift 1
            ;;
        * )
            echo "Error: unknown argument '$1'"
            exit 1
            ;;
    esac
done

# Basic argument validation
if [[ -z "$file_sam" ]]; then
    echo "Error: no alignment file (-i) provided."
    exit 1
fi
if [[ ! -f "$file_sam" ]]; then
    echo "Error: alignment file not found: $file_sam"
    exit 1
fi
if [[ -z "$file_ref" ]]; then
    echo "Error: no reference genome (-r) provided."
    exit 1
fi
if [[ ! -f "$file_ref" ]]; then
    echo "Error: reference genome not found: $file_ref"
    exit 1
fi
if [[ -n "$file_reads" && ! -f "$file_reads" ]]; then
    echo "Error: raw reads file not found: $file_reads"
    exit 1
fi

# Auto-detect script directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -z "$src_dir" ]]; then
    if [[ -f "./src/count_frequency.py" ]]; then
        src_dir="./src"
    elif [[ -f "${SCRIPT_DIR}/src/count_frequency.py" ]]; then
        src_dir="${SCRIPT_DIR}/src"
    elif [[ -f "${SCRIPT_DIR}/count_frequency.py" ]]; then
        src_dir="${SCRIPT_DIR}"
    else
        echo "Error: cannot locate count_frequency.py. Please specify --src_dir."
        exit 1
    fi
fi

# Normalize output directory and prefix
file_path="${file_path%/}"
[[ -z "$file_path" ]] && file_path="."
file_prefix="${file_path}/${prefix}"

echo "========================================================================="
echo "[*] Starting the full multi-strain viral genome assembly pipeline"
echo "    Input Alignment : ${file_sam}"
echo "    Reference FASTA : ${file_ref}"
echo "    Raw Reads FASTQ : ${file_reads:-<auto-extract from BAM>}"
echo "    Output Dir      : ${file_path}"
echo "    Prefix          : ${prefix}"
echo "    Threads         : ${thread}"
echo "    Platform        : ${platform}"
echo "    Scripts Dir     : ${src_dir}"
echo "========================================================================="

# Prepare output directories
if [[ "$file_path" != "." ]]; then
    rm -rf "$file_path"
    mkdir -p "$file_path"
fi
rm -rf "${file_path}/alignment"
mkdir -p "${file_path}/alignment"

# ==============================================================================
# Runtime & Resource Profiling Setup
# ==============================================================================
resource_log="${file_prefix}_runtime_and_resources.txt"
PIPELINE_START_EPOCH="$(python3 -c 'import time; print(f"{time.time():.6f}")')"
PIPELINE_START_STR="$(date '+%Y-%m-%d %H:%M:%S')"

python3 - "$resource_log" "$PIPELINE_START_STR" "$file_sam" "$file_ref" "${file_reads:-<auto-extract from BAM>}" "$file_path" "$prefix" "$thread" "$platform" <<'PYEOF'
import os
import platform
import socket
import sys

log_file, start_str, file_sam, file_ref, file_reads, out_dir, prefix, threads, seq_platform = sys.argv[1:10]

cpu_cores = os.cpu_count() or 1
cpu_model = platform.processor() or "Unknown"
total_mem_gb = "Unknown"

try:
    if os.path.exists("/proc/cpuinfo"):
        with open("/proc/cpuinfo", "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("model name"):
                    cpu_model = line.split(":", 1)[1].strip()
                    break
    if os.path.exists("/proc/meminfo"):
        with open("/proc/meminfo", "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    mem_kb = float(line.split()[1])
                    total_mem_gb = f"{mem_kb / (1024.0 * 1024.0):.2f} GB"
                    break
except Exception:
    pass

with open(log_file, "w", encoding="utf-8") as f:
    f.write("=========================================================================\n")
    f.write("ReVITA Pipeline Runtime & Computational Resource Report\n")
    f.write("=========================================================================\n")
    f.write(f"Start Time          : {start_str}\n")
    f.write(f"Hostname            : {socket.gethostname()}\n")
    f.write(f"OS / Kernel         : {platform.system()} {platform.release()} ({platform.machine()})\n")
    f.write(f"CPU Model           : {cpu_model}\n")
    f.write(f"Available CPU Cores : {cpu_cores}\n")
    f.write(f"Allocated Threads   : {threads}\n")
    f.write(f"Total System Memory : {total_mem_gb}\n")
    f.write(f"Sequencing Platform : {seq_platform}\n")
    f.write(f"Input Alignment     : {file_sam}\n")
    f.write(f"Reference FASTA     : {file_ref}\n")
    f.write(f"Raw Reads FASTQ     : {file_reads}\n")
    f.write(f"Output Directory    : {out_dir}\n")
    f.write(f"Output Prefix       : {prefix}\n")
    f.write("=========================================================================\n\n")
    f.write("Step\tWall_Time\tWall_Sec\tUser_CPU_Sec\tSys_CPU_Sec\tTotal_CPU_Sec\tCPU_Util\tPeak_RSS_MB\tPeak_RSS_GB\tExit_Code\n")
PYEOF

run_step() {
    local step_label="$1"
    shift
    python3 - "$step_label" "$resource_log" "$@" <<'PYEOF'
import os
import sys
import time
import subprocess

step_label = sys.argv[1]
log_file = sys.argv[2]
cmd = sys.argv[3:]

def fmt_duration(sec):
    h = int(sec // 3600)
    m = int((sec % 3600) // 60)
    s = sec % 60
    return f"{h:02d}:{m:02d}:{s:05.2f}"

t0 = time.perf_counter()
proc = subprocess.Popen(cmd)
_, status, rusage = os.wait4(proc.pid, 0)
wall = time.perf_counter() - t0

if hasattr(os, "waitstatus_to_exitcode"):
    exit_code = os.waitstatus_to_exitcode(status)
else:
    exit_code = os.WEXITSTATUS(status) if os.WIFEXITED(status) else (128 + os.WTERMSIG(status))

user_t = rusage.ru_utime
sys_t = rusage.ru_stime
cpu_t = user_t + sys_t
cpu_pct = (cpu_t / wall * 100.0) if wall > 0 else 0.0
rss_mb = (rusage.ru_maxrss / (1024.0 * 1024.0)) if sys.platform == "darwin" else (rusage.ru_maxrss / 1024.0)
rss_gb = rss_mb / 1024.0

print(
    f"[Resource] {step_label} | Wall: {fmt_duration(wall)} ({wall:.2f}s) | "
    f"User: {user_t:.2f}s | Sys: {sys_t:.2f}s | CPU: {cpu_pct:.1f}% | "
    f"Peak RSS: {rss_mb:.2f} MB ({rss_gb:.3f} GB)"
)

with open(log_file, "a", encoding="utf-8") as f:
    f.write(
        f"{step_label}\t{fmt_duration(wall)}\t{wall:.2f}\t"
        f"{user_t:.2f}\t{sys_t:.2f}\t{cpu_t:.2f}\t{cpu_pct:.1f}%\t"
        f"{rss_mb:.2f}\t{rss_gb:.3f}\t{exit_code}\n"
    )

sys.exit(exit_code)
PYEOF
}

FINAL_RESULT_PATH=""

finalize_resource_report() {
    local exit_status=$?
    local end_epoch
    local end_str
    end_epoch="$(python3 -c 'import time; print(f"{time.time():.6f}")')"
    end_str="$(date '+%Y-%m-%d %H:%M:%S')"

    if [[ -f "$resource_log" ]]; then
        python3 - "$resource_log" "$PIPELINE_START_EPOCH" "$end_epoch" "$end_str" "$exit_status" "${FINAL_RESULT_PATH:-N/A}" <<'PYEOF'
import sys

log_file, start_ep, end_ep, end_str, exit_status, final_out = sys.argv[1:7]
total_wall = max(0.0, float(end_ep) - float(start_ep))

def fmt_duration(sec):
    h = int(sec // 3600)
    m = int((sec % 3600) // 60)
    s = sec % 60
    return f"{h:02d}:{m:02d}:{s:05.2f}"

total_user = 0.0
total_sys = 0.0
total_cpu = 0.0
max_rss_mb = 0.0
peak_step = "N/A"
step_count = 0

with open(log_file, "r", encoding="utf-8") as f:
    in_table = False
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("Step\tWall_Time"):
            in_table = True
            continue
        if in_table and line.strip():
            parts = line.split("\t")
            if len(parts) >= 9:
                try:
                    step_name = parts[0]
                    u_t = float(parts[3])
                    s_t = float(parts[4])
                    c_t = float(parts[5])
                    rss = float(parts[7])
                    total_user += u_t
                    total_sys += s_t
                    total_cpu += c_t
                    step_count += 1
                    if rss >= max_rss_mb:
                        max_rss_mb = rss
                        peak_step = step_name
                except ValueError:
                    pass

avg_cpu_pct = (total_cpu / total_wall * 100.0) if total_wall > 0 else 0.0
max_rss_gb = max_rss_mb / 1024.0

summary_lines = [
    "",
    "=========================================================================",
    "Pipeline Execution & Resource Summary",
    "=========================================================================",
    f"End Time            : {end_str}",
    f"Pipeline Exit Code  : {exit_status}",
    f"Completed Steps     : {step_count}",
    f"Total Wall Time     : {fmt_duration(total_wall)} ({total_wall:.2f} s)",
    f"Total User CPU Time : {total_user:.2f} s",
    f"Total Sys CPU Time  : {total_sys:.2f} s",
    f"Total CPU Time      : {total_cpu:.2f} s",
    f"Average CPU Usage   : {avg_cpu_pct:.1f}%",
    f"Overall Peak Memory : {max_rss_mb:.2f} MB ({max_rss_gb:.3f} GB) [{peak_step}]",
    f"Final Output File   : {final_out}",
    f"Resource Log File   : {log_file}",
    "=========================================================================",
]

with open(log_file, "a", encoding="utf-8") as f:
    f.write("\n".join(summary_lines) + "\n")

print("\n".join(summary_lines))
PYEOF
    fi
}

trap finalize_resource_report EXIT

# ==============================================================================
# Step 0: Alignment preprocessing (filter secondary/supplementary, sort, index)
# ==============================================================================
echo ""
echo ">>> [Step 0] Preprocessing alignment file (SAM/BAM -> sorted BAM)..."
file_bam_sorted="${file_path}/alignment/${prefix}_sorted.bam"
run_step "Step 0: Alignment preprocessing" \
    bash -c 'set -euo pipefail; samtools view -b -F 0x900 -q "$1" -@ "$2" "$3" | samtools sort -@ "$2" -o "$4"; samtools index "$4"' \
    _ "$mq" "$thread" "$file_sam" "$file_bam_sorted"

# ==============================================================================
# Step 1: Genome-wide nucleotide and indel frequency counting
# ==============================================================================
echo ""
echo ">>> [Step 1] Counting nucleotide and indel frequencies (count_frequency.py)..."
file_acgt="${file_prefix}_acgt.txt"
file_indels="${file_prefix}_indels.txt"
run_step "Step 1: Count nucleotide & indel frequencies" \
    python3 "${src_dir}/count_frequency.py" "$file_bam_sorted" "$file_acgt" "$file_ref"

# ==============================================================================
# Step 2: Candidate SNV detection via two-stage binomial tests
# ==============================================================================
echo ""
echo ">>> [Step 2] Detecting candidate SNVs via two-stage binomial tests (two_binomial.py)..."
file_snv="${file_prefix}_snv.txt"
file_snv_detail="${file_prefix}_snv_detail.txt"
run_step "Step 2: Two-stage binomial SNV detection" \
    python3 "${src_dir}/two_binomial.py" \
    "$error_rate" "$signi_level" "$file_acgt" "$file_snv" "$file_snv_detail" \
    "$thread" "$s_pos" "$e_pos" "$file_ref"

if grep -q "Zero SNV sites" "$file_snv"; then
    echo "[!] No SNV sites detected (single haplotype). Pipeline terminated."
    exit 0
fi

# ==============================================================================
# Step 3: SNV refinement via conditional probability
# ==============================================================================
echo ""
echo ">>> [Step 3] Refining SNV sites via conditional probability (conditional_probability.py)..."
run_step "Step 3: Conditional probability SNV refinement" \
    python3 "${src_dir}/conditional_probability.py" \
    "$file_bam_sorted" "$file_snv" "$cond_pro" "$smallest_snv" "$gap" \
    "$fre_snv" "$thread" "$only_snv" "$file_acgt"

if [[ "$only_snv" != "0" ]]; then
    FINAL_RESULT_PATH="$file_snv_detail"
    echo "[*] only_snv=${only_snv}, SNV detection and refinement completed. Pipeline finished."
    exit 0
fi

if grep -q "A small number of SNV sites" "$file_snv" || grep -q "No enough SNV sites" "$file_snv_detail"; then
    echo "[!] Number of refined SNV sites is below smallest_snv (${smallest_snv}). Pipeline terminated."
    exit 0
fi

# ==============================================================================
# Step 4: SNV frequency distribution & automatic indel threshold calculation
# ==============================================================================
echo ""
echo ">>> [Step 4] Analyzing SNV frequency distribution and determining indel threshold (plot_snv_frequency.py)..."
file_indel_threshold="${file_prefix}_indel_threshold.txt"
run_step "Step 4: SNV frequency & indel threshold" \
    python3 "${src_dir}/plot_snv_frequency.py" "$file_snv_detail" "$file_prefix"

# ==============================================================================
# Step 5: Indel filtering and merging with SNV positions
# ==============================================================================
echo ""
echo ">>> [Step 5] Filtering indels and merging variant positions (filter_indels.py)..."
file_filtered_indels="${file_prefix}_filtered_indels.txt"
file_snv_indels="${file_prefix}_snv_indels.txt"
run_step "Step 5: Filter indels & merge positions" \
    python3 "${src_dir}/filter_indels.py" "$file_indels" "$file_filtered_indels"

# ==============================================================================
# Step 6: Merging SNV and Indel detailed information
# ==============================================================================
echo ""
echo ">>> [Step 6] Merging SNV and Indel details (merge_snv_indel.py)..."
file_snv_indel_detail="${file_prefix}_snv_indel_detail.txt"
run_step "Step 6: Merge SNV & Indel details" \
    python3 "${src_dir}/merge_snv_indel.py" "$file_snv_detail" "$file_filtered_indels" "$file_snv_indel_detail"

# ==============================================================================
# Step 7: Extracting variant-bearing reads
# ==============================================================================
echo ""
echo ">>> [Step 7] Extracting variant-bearing reads (extract_snv_reads.py)..."
file_read_stats="${file_prefix}_read_stats.txt"
file_variant_reads="${file_prefix}_extracted_raw_variant_reads.txt"
run_step "Step 7: Extract variant-bearing reads" \
    python3 "${src_dir}/extract_snv_reads.py" "$file_bam_sorted" "$file_ref" "$file_snv_indels" "$file_prefix"

# ==============================================================================
# Step 8: Global fixed-window partitioning & rescue
# ==============================================================================
echo ""
echo ">>> [Step 8] Performing global fixed-window partitioning & rescue (global_variant_windowing.py)..."
file_fixed_windows="${file_prefix}_fixed_windows.txt"
run_step "Step 8: Global variant windowing" \
    python3 "${src_dir}/global_variant_windowing.py" "$file_variant_reads" "$file_read_stats" "$file_prefix"

# ==============================================================================
# Step 9: Window pattern filtering (fixed threshold -> dynamic threshold)
# ==============================================================================
echo ""
echo ">>> [Step 9a] Initial window pattern filtering (filter_window_patterns.py)..."
file_first_filter="${file_prefix}_filtered_window_analysis.txt"
run_step "Step 9a: Initial window pattern filtering" \
    python3 "${src_dir}/filter_window_patterns.py" \
    "$file_fixed_windows" "$file_snv_indel_detail" "$file_indel_threshold" "$file_prefix"

echo ""
echo ">>> [Step 9b] Dynamic window pattern filtering & denoising (filter_window_patterns_dynamic.py)..."
file_dynamic_windows="${file_prefix}_dynamic_filtered_window_analysis.txt"
file_stepB_plus="${file_prefix}_dynamic_stepB_plus_diversity_results.txt"
run_step "Step 9b: Dynamic window pattern filtering" \
    python3 "${src_dir}/filter_window_patterns_dynamic.py" \
    "$file_fixed_windows" "$file_snv_indel_detail" "$file_indel_threshold" "$file_first_filter" "$file_prefix"

# ==============================================================================
# Step 10: Building global variant combination directed graph
# ==============================================================================
echo ""
echo ">>> [Step 10] Building global variant combination graph (build_variant_graph.py)..."
file_graphml="${file_prefix}_graph.graphml"
run_step "Step 10: Build variant graph" \
    python3 "${src_dir}/build_variant_graph.py" "$file_dynamic_windows" "$file_prefix"

# ==============================================================================
# Step 11: Haplotype path inference on variant graph
# ==============================================================================
echo ""
echo ">>> [Step 11] Searching haplotype paths on variant graph (find_haplotype_paths.py)..."
pathway_dir="${file_path}/haplotype_paths"
run_step "Step 11: Find haplotype paths" \
    python3 "${src_dir}/find_haplotype_paths.py" \
    "$file_graphml" "$file_stepB_plus" "$file_bam_sorted" "$file_ref" "$pathway_dir"

# ==============================================================================
# Step 12: Reconstructing full-length haplotype FASTA sequences
# ==============================================================================
echo ""
echo ">>> [Step 12] Reconstructing full-length haplotype sequences (generate_final_fasta.py)..."
assembled_dir="${file_path}/assembled_haplotypes"
file_assembled_fasta="${assembled_dir}/ReVITA_assembled_strains.fasta"
run_step "Step 12: Reconstruct full-length FASTA" \
    python3 "${src_dir}/generate_final_fasta.py" \
    "$pathway_dir" "$file_ref" "$file_fixed_windows" "$assembled_dir"

if [[ ! -s "$file_assembled_fasta" ]]; then
    echo "[!] Error: Step 12 failed to generate a valid assembled sequence file: ${file_assembled_fasta}"
    exit 1
fi

# Copy initial assembled haplotypes into the main output folder
file_assembled_main="${file_prefix}_assembled_haplotypes.fasta"
cp "$file_assembled_fasta" "$file_assembled_main"

if [[ "$skip_polish" -eq 1 ]]; then
    FINAL_RESULT_PATH="$file_assembled_main"
    echo ""
    echo "[*] --skip_polish is set. Skipping Step 13 iterative polishing."
    echo "[*] Final assembled sequences copied to: ${file_assembled_main}"
    exit 0
fi

# ==============================================================================
# Step 13: Iterative read reassignment & polishing
# ==============================================================================
echo ""
echo ">>> [Step 13] Iterative read reassignment & polishing (iterative_polish_pipeline.sh)..."
polish_dir="${file_path}/polished_haplotypes"

if [[ -z "$file_reads" ]]; then
    echo "[*] No raw FASTQ (-q) specified. Extracting reads from the filtered BAM..."
    file_reads="${file_path}/alignment/${prefix}_reads_for_polish.fastq"
    run_step "Step 13a: Extract FASTQ from BAM" \
        bash -c 'set -euo pipefail; samtools fastq -@ "$1" "$2" > "$3"' \
        _ "$thread" "$file_bam_sorted" "$file_reads"
fi

run_step "Step 13b: Iterative polishing" \
    bash "${src_dir}/iterative_polish_pipeline.sh" \
    "$file_assembled_fasta" "$file_reads" "$polish_dir" "$thread" "$platform"

final_polished_src="${polish_dir}/final_filtered_polished_strains.fasta"
final_output="${file_prefix}_final_polished_haplotypes.fasta"

if [[ -s "$final_polished_src" ]]; then
    cp "$final_polished_src" "$final_output"
    FINAL_RESULT_PATH="$final_output"
    echo ""
    echo "========================================================================="
    echo "[*] Full pipeline (Step 1 ~ Step 13) completed!"
    echo "[*] Initial assembled sequences : ${file_assembled_main}"
    echo "[*] Final polished sequences    : ${final_output}"
    echo "[*] Runtime & resource report   : ${resource_log}"
    echo "========================================================================="
else
    echo "[!] Warning: Final polished result file not found: ${final_polished_src}. Please check the Step 13 logs."
    exit 1
fi