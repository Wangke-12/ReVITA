#!/usr/bin/env bash
set -euo pipefail
export HDF5_USE_FILE_LOCKING=FALSE

if [[ "$#" -lt 3 || "$#" -gt 4 ]]; then
    echo "Usage: $0 <input_fasta> <raw_reads_fastq> <out_dir> [threads]"
    exit 1
fi

INPUT_FASTA=$1
RAW_READS=$2
OUT_DIR=$3
THREADS=${4:-8}
MINIMAP_PRESET="map-ont"

if [[ ! "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "[!] THREADS must be a positive integer."
    exit 1
fi

[[ -s "$INPUT_FASTA" ]] || { echo "[!] Input FASTA not found or empty: $INPUT_FASTA"; exit 1; }
[[ -s "$RAW_READS" ]] || { echo "[!] Raw reads not found or empty: $RAW_READS"; exit 1; }

for command_name in minimap2 samtools freebayes bcftools bgzip medaka_consensus python3; do
    command -v "$command_name" >/dev/null 2>&1 || { echo "[!] Required command not found: $command_name"; exit 1; }
done

python3 -c "import pysam, edlib; from Bio import SeqIO" >/dev/null 2>&1 || { echo "[!] Required Python modules are missing: pysam, edlib, biopython."; exit 1; }

mkdir -p "$OUT_DIR"
WORK_DIR="${OUT_DIR}/.iterative_polish_work"
rm -rf "$WORK_DIR"
mkdir -p "$WORK_DIR"
rm -f "${OUT_DIR}"/medaka_*.log

assign_reads() {
    local ref_fasta="$1"
    local assigned_dir="$2"
    local step_name="$3"
    local map_bam="${assigned_dir}/mapping.sorted.bam"

    echo "[*] [${step_name}] Aligning and reassigning reads..."
    mkdir -p "$assigned_dir"
    rm -f "${assigned_dir}"/*_pure.fastq

    samtools faidx "$ref_fasta"
    minimap2 -ax "$MINIMAP_PRESET" -t "$THREADS" "$ref_fasta" "$RAW_READS" | samtools view -bS -F 4 -@ "$THREADS" - | samtools sort -@ "$THREADS" -o "$map_bam"
    samtools index -@ "$THREADS" "$map_bam"

    MAP_BAM="$map_bam" RAW_READS="$RAW_READS" ASSIGNED_DIR="$assigned_dir" STEP_NAME="$step_name" python3 - <<'PY'
import gzip
import os
import pysam

bam_path = os.environ["MAP_BAM"]
raw_reads_path = os.environ["RAW_READS"]
out_dir = os.environ["ASSIGNED_DIR"]
step_name = os.environ["STEP_NAME"]

read_best_target = {}
with pysam.AlignmentFile(bam_path, "rb") as bam:
    for read in bam.fetch():
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        qname = read.query_name
        ref_name = read.reference_name
        score = read.get_tag("AS") if read.has_tag("AS") else -read.get_tag("NM") if read.has_tag("NM") else 0
        if qname not in read_best_target or score > read_best_target[qname][1]:
            read_best_target[qname] = (ref_name, score)

strain_handles = {}
assigned_count = 0

def get_handle(strain):
    if strain not in strain_handles:
        strain_handles[strain] = open(os.path.join(out_dir, f"{strain}_pure.fastq"), "w", encoding="utf-8")
    return strain_handles[strain]

open_func = gzip.open if raw_reads_path.lower().endswith(".gz") else open
try:
    with open_func(raw_reads_path, "rt" if raw_reads_path.lower().endswith(".gz") else "r") as fastq:
        while True:
            record = [fastq.readline() for _ in range(4)]
            if not record[0]:
                break
            if any(not line for line in record):
                raise ValueError(f"Incomplete FASTQ record in {raw_reads_path}")
            header = record[0].strip().split()
            if not header or not header[0].startswith("@") or not record[2].startswith("+"):
                raise ValueError(f"Invalid FASTQ record in {raw_reads_path}")
            if len(record[1].rstrip("\r\n")) != len(record[3].rstrip("\r\n")):
                raise ValueError(f"Sequence/quality length mismatch in {raw_reads_path}")
            target = read_best_target.get(header[0][1:])
            if target:
                get_handle(target[0]).write("".join(record))
                assigned_count += 1
finally:
    for handle in strain_handles.values():
        handle.close()

print(f"[*] [{step_name}] Assigned {assigned_count} reads to {len(strain_handles)} strains.")
PY

    rm -f "$map_bam" "${map_bam}.bai"
}

INIT_FASTA="${WORK_DIR}/00_init_strains.fasta"
sed '/^>/s/ /_/g' "$INPUT_FASTA" > "$INIT_FASTA"
grep -q '^>' "$INIT_FASTA" || { echo "[!] No FASTA records found in $INPUT_FASTA"; exit 1; }

ASSIGNED_R1="${WORK_DIR}/01_assigned_round1"
VOTE_DIR="${WORK_DIR}/02_voting_output"
VOTED_COMBINED_FASTA="${VOTE_DIR}/all_strains_voted.fasta"
mkdir -p "$VOTE_DIR"
: > "$VOTED_COMBINED_FASTA"

assign_reads "$INIT_FASTA" "$ASSIGNED_R1" "Round 1"
echo "[*] [Round 1] Running majority-vote polishing..."

while IFS= read -r STRAIN_NAME; do
    STRAIN_RAW_FA="${VOTE_DIR}/${STRAIN_NAME}_raw.fasta"
    samtools faidx "$INIT_FASTA" "$STRAIN_NAME" > "$STRAIN_RAW_FA"
    samtools faidx "$STRAIN_RAW_FA"

    PURE_READS="${ASSIGNED_R1}/${STRAIN_NAME}_pure.fastq"
    if [[ ! -s "$PURE_READS" ]]; then
        cat "$STRAIN_RAW_FA" >> "$VOTED_COMBINED_FASTA"
        rm -f "$STRAIN_RAW_FA" "${STRAIN_RAW_FA}.fai"
        continue
    fi

    VOTE_BAM="${VOTE_DIR}/${STRAIN_NAME}_vote.bam"
    minimap2 -ax "$MINIMAP_PRESET" -t "$THREADS" "$STRAIN_RAW_FA" "$PURE_READS" 2>/dev/null | samtools view -bS -F 4 -@ "$THREADS" - 2>/dev/null | samtools sort -@ "$THREADS" -o "$VOTE_BAM"
    samtools index -@ "$THREADS" "$VOTE_BAM"

    STRAIN_VOTED_FA="${VOTE_DIR}/${STRAIN_NAME}_voted.fasta"
    REF_FASTA="$STRAIN_RAW_FA" BAM_FILE="$VOTE_BAM" OUT_FASTA="$STRAIN_VOTED_FA" STRAIN_NAME="$STRAIN_NAME" python3 - <<'PY'
import os
import pysam
from collections import Counter

ref_fa = os.environ["REF_FASTA"]
bam_file = os.environ["BAM_FILE"]
out_fa = os.environ["OUT_FASTA"]
strain = os.environ["STRAIN_NAME"]

with pysam.FastaFile(ref_fa) as fasta, pysam.AlignmentFile(bam_file, "rb") as bam:
    sequence = list(fasta.fetch(strain))
    for column in bam.pileup(strain, truncate=True, min_base_quality=7):
        pos = column.pos
        if pos >= len(sequence):
            continue
        bases = [pileup_read.alignment.query_sequence[pileup_read.query_position].upper() for pileup_read in column.pileups if not pileup_read.is_del and not pileup_read.is_refskip and pileup_read.query_position is not None]
        if len(bases) >= 3:
            top_base, top_count = Counter(bases).most_common(1)[0]
            if top_count / len(bases) >= 0.60 and top_base != sequence[pos].upper():
                sequence[pos] = top_base

with open(out_fa, "w", encoding="utf-8") as handle:
    handle.write(f">{strain}\n")
    fixed_sequence = "".join(sequence)
    for start in range(0, len(fixed_sequence), 80):
        handle.write(fixed_sequence[start:start + 80] + "\n")
PY
    cat "$STRAIN_VOTED_FA" >> "$VOTED_COMBINED_FASTA"
    rm -f "$STRAIN_RAW_FA" "${STRAIN_RAW_FA}.fai" "$STRAIN_VOTED_FA" "$VOTE_BAM" "${VOTE_BAM}.bai"
done < <(awk '/^>/{sub(/^>/, ""); print $1}' "$INIT_FASTA")

[[ -s "$VOTED_COMBINED_FASTA" ]] || { echo "[!] Majority-vote stage produced an empty FASTA."; exit 1; }
rm -rf "$ASSIGNED_R1"
rm -f "$INIT_FASTA" "${INIT_FASTA}.fai"

ASSIGNED_R2="${WORK_DIR}/03_assigned_round2"
FB_DIR="${WORK_DIR}/04_freebayes_output"
FB_COMBINED_FASTA="${FB_DIR}/all_strains_freebayes.fasta"
mkdir -p "$FB_DIR"
: > "$FB_COMBINED_FASTA"

assign_reads "$VOTED_COMBINED_FASTA" "$ASSIGNED_R2" "Round 2"
echo "[*] [Round 2] Running FreeBayes polishing..."

while IFS= read -r STRAIN_NAME; do
    STRAIN_DIR="${FB_DIR}/${STRAIN_NAME}"
    mkdir -p "$STRAIN_DIR"

    STRAIN_DRAFT="${STRAIN_DIR}/${STRAIN_NAME}_draft.fasta"
    samtools faidx "$VOTED_COMBINED_FASTA" "$STRAIN_NAME" > "$STRAIN_DRAFT"
    samtools faidx "$STRAIN_DRAFT"

    PURE_READS="${ASSIGNED_R2}/${STRAIN_NAME}_pure.fastq"
    if [[ ! -s "$PURE_READS" ]]; then
        cat "$STRAIN_DRAFT" >> "$FB_COMBINED_FASTA"
        rm -f "$STRAIN_DRAFT" "${STRAIN_DRAFT}.fai"
        continue
    fi

    RAW_BAM="${STRAIN_DIR}/${STRAIN_NAME}_raw.bam"
    FB_BAM="${STRAIN_DIR}/${STRAIN_NAME}_fb.bam"
    minimap2 -t "$THREADS" -ax "$MINIMAP_PRESET" "$STRAIN_DRAFT" "$PURE_READS" 2>/dev/null | samtools view -bS - 2>/dev/null | samtools sort -@ "$THREADS" -o "$RAW_BAM"
    samtools view -@ "$THREADS" -bS -F 4 -q 20 "$RAW_BAM" > "$FB_BAM"
    samtools index -@ "$THREADS" "$FB_BAM"

    FB_VCF="${STRAIN_DIR}/${STRAIN_NAME}_fb.vcf"
    FB_VCFGZ="${STRAIN_DIR}/${STRAIN_NAME}_fb.vcf.gz"
    FB_POLISHED="${STRAIN_DIR}/${STRAIN_NAME}_fb_polished.fasta"
    FB_LOG="${STRAIN_DIR}/freebayes.log"
    FILTER_LOG="${STRAIN_DIR}/bcftools_filter.log"
    INDEX_LOG="${STRAIN_DIR}/bcftools_index.log"
    CONSENSUS_LOG="${STRAIN_DIR}/bcftools_consensus.log"

    freebayes -f "$STRAIN_DRAFT" -p 1 --min-alternate-fraction 0.6 --min-coverage 5 --min-base-quality 0 "$FB_BAM" > "$FB_VCF" 2> "$FB_LOG"
    bcftools filter -e 'QUAL<10' "$FB_VCF" 2> "$FILTER_LOG" | bgzip -@ "$THREADS" -c > "$FB_VCFGZ"
    bcftools index --threads "$THREADS" "$FB_VCFGZ" 2> "$INDEX_LOG"
    bcftools consensus -H a -f "$STRAIN_DRAFT" "$FB_VCFGZ" > "$FB_POLISHED" 2> "$CONSENSUS_LOG"

    if [[ -s "$FB_POLISHED" ]]; then
        cat "$FB_POLISHED" >> "$FB_COMBINED_FASTA"
    else
        cat "$STRAIN_DRAFT" >> "$FB_COMBINED_FASTA"
    fi

    rm -f "$RAW_BAM" "$FB_BAM" "${FB_BAM}.bai" "$FB_VCF" "$FB_VCFGZ" "${FB_VCFGZ}.tbi" "${FB_VCFGZ}.csi" "$FB_POLISHED" "$STRAIN_DRAFT" "${STRAIN_DRAFT}.fai" "$FB_LOG" "$FILTER_LOG" "$INDEX_LOG" "$CONSENSUS_LOG"
done < <(awk '/^>/{sub(/^>/, ""); print $1}' "$VOTED_COMBINED_FASTA")

[[ -s "$FB_COMBINED_FASTA" ]] || { echo "[!] FreeBayes stage produced an empty FASTA."; exit 1; }
rm -rf "$ASSIGNED_R2" "$VOTE_DIR"

ASSIGNED_R3="${WORK_DIR}/05_assigned_round3"
MEDAKA_DIR="${WORK_DIR}/06_medaka_output"
MEDAKA_COMBINED_FASTA="${MEDAKA_DIR}/all_strains_medaka.fasta"
mkdir -p "$MEDAKA_DIR"
: > "$MEDAKA_COMBINED_FASTA"

assign_reads "$FB_COMBINED_FASTA" "$ASSIGNED_R3" "Round 3"
echo "[*] [Round 3] Running Medaka consensus polishing..."

while IFS= read -r STRAIN_NAME; do
    STRAIN_DIR="${MEDAKA_DIR}/${STRAIN_NAME}"
    mkdir -p "$STRAIN_DIR"

    STRAIN_DRAFT="${STRAIN_DIR}/${STRAIN_NAME}_draft.fasta"
    samtools faidx "$FB_COMBINED_FASTA" "$STRAIN_NAME" > "$STRAIN_DRAFT"

    PURE_READS="${ASSIGNED_R3}/${STRAIN_NAME}_pure.fastq"
    if [[ ! -s "$PURE_READS" ]]; then
        cat "$STRAIN_DRAFT" >> "$MEDAKA_COMBINED_FASTA"
        rm -f "$STRAIN_DRAFT"
        continue
    fi

    SINGLE_OUT="${STRAIN_DIR}/medaka_out"
    MEDAKA_LOG="${OUT_DIR}/medaka_${STRAIN_NAME}.log"
    rm -rf "$SINGLE_OUT"

    if medaka_consensus -i "$PURE_READS" -d "$STRAIN_DRAFT" -o "$SINGLE_OUT" -t "$THREADS" > "$MEDAKA_LOG" 2>&1; then
        MEDAKA_STATUS=0
    else
        MEDAKA_STATUS=$?
    fi

    if [[ -s "${SINGLE_OUT}/consensus.fasta" ]]; then
        sed "1s/.*/>${STRAIN_NAME}/" "${SINGLE_OUT}/consensus.fasta" >> "$MEDAKA_COMBINED_FASTA"
        [[ "$MEDAKA_STATUS" -ne 0 ]] || rm -f "$MEDAKA_LOG"
    else
        cat "$STRAIN_DRAFT" >> "$MEDAKA_COMBINED_FASTA"
        [[ -s "$MEDAKA_LOG" ]] || echo "Medaka did not produce consensus.fasta; the previous sequence was retained." > "$MEDAKA_LOG"
    fi

    rm -rf "$SINGLE_OUT"
    rm -f "$STRAIN_DRAFT"
done < <(awk '/^>/{sub(/^>/, ""); print $1}' "$FB_COMBINED_FASTA")

[[ -s "$MEDAKA_COMBINED_FASTA" ]] || { echo "[!] Medaka stage produced an empty FASTA."; exit 1; }
rm -rf "$ASSIGNED_R3" "$FB_DIR"

FINAL_FASTA="${OUT_DIR}/final_filtered_polished_strains.fasta"
FINAL_TMP="${WORK_DIR}/final_filtered_polished_strains.fasta"

INPUT_FA="$MEDAKA_COMBINED_FASTA" OUTPUT_FA="$FINAL_TMP" python3 - <<'PY'
import os
import re
import edlib
from Bio import SeqIO

input_fa = os.environ["INPUT_FA"]
output_fa = os.environ["OUTPUT_FA"]
sim_threshold = 0.99
records = list(SeqIO.parse(input_fa, "fasta"))

if not records:
    raise RuntimeError(f"No FASTA records found in {input_fa}")

def extract_strain_num(header):
    match = re.search(r"strain[_\-]?(\d+)", header, re.IGNORECASE)
    return int(match.group(1)) if match else 999999

records.sort(key=lambda record: extract_strain_num(record.id))
kept_records = []
dropped_strains = set()

for record in records:
    current_id = record.id
    if current_id in dropped_strains:
        continue
    current_sequence = str(record.seq).upper()
    is_duplicate = False

    for accepted_record in kept_records:
        accepted_sequence = str(accepted_record.seq).upper()
        result = edlib.align(current_sequence, accepted_sequence, task="distance")
        edit_distance = result["editDistance"]
        max_length = max(len(current_sequence), len(accepted_sequence))
        similarity = 1.0 - edit_distance / max_length

        if similarity >= sim_threshold:
            is_duplicate = True
            dropped_strains.add(current_id)
            break

    if not is_duplicate:
        kept_records.append(record)

SeqIO.write(kept_records, output_fa, "fasta")
print(f"[*] Similarity filtering completed: {len(records)} -> {len(kept_records)} strains retained.")
PY

[[ -s "$FINAL_TMP" ]] || { echo "[!] Final redundancy filtering produced an empty FASTA."; exit 1; }
mv -f "$FINAL_TMP" "$FINAL_FASTA"
rm -rf "$WORK_DIR"

echo "[*] Iterative polishing completed -> ${FINAL_FASTA}"
