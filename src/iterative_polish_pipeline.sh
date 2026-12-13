#!/usr/bin/env bash
set -euo pipefail
export HDF5_USE_FILE_LOCKING=FALSE

if [ "$#" -lt 3 ]; then
    echo "Error: Missing required arguments."
    echo "Usage: $0 <input_fasta> <raw_reads_fastq> <out_dir> [threads (default: 8)] [platform: ont|pb (default: ont)]"
    echo "Example: $0 ReVITA_assembled_strains.fasta raw_reads.fastq polish_output 16 ont"
    exit 1
fi

INPUT_FASTA=$1
RAW_READS=$2
OUT_DIR=$3
THREADS=${4:-8}
PLATFORM=${5:-ont}

if [ "$PLATFORM" = "pb" ]; then
    MINIMAP_PRESET="map-pb"
else
    MINIMAP_PRESET="map-ont"
fi

mkdir -p "$OUT_DIR"

assign_reads() {
    local ref_fasta="$1"
    local assigned_dir="$2"
    local step_name="$3"

    echo "[*] [${step_name}] Aligning and reassigning reads..."

    mkdir -p "$assigned_dir"
    rm -f "${assigned_dir}"/*_pure.fastq

    local map_bam="${assigned_dir}/mapping.sorted.bam"

    samtools faidx "$ref_fasta"
    minimap2 -ax "$MINIMAP_PRESET" -t "$THREADS" "$ref_fasta" "$RAW_READS" | \
        samtools view -bS -F 4 -@ "$THREADS" - | \
        samtools sort -@ "$THREADS" -o "$map_bam"
    samtools index "$map_bam"

    python3 - <<EOF
import os, pysam, gzip

bam_path = "${map_bam}"
raw_reads_path = "${RAW_READS}"
out_dir = "${assigned_dir}"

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

read_to_strain = {q: target[0] for q, target in read_best_target.items()}

strain_handles = {}
def get_handle(strain):
    if strain not in strain_handles:
        p = os.path.join(out_dir, f"{strain}_pure.fastq")
        strain_handles[strain] = open(p, "w", encoding="utf-8")
    return strain_handles[strain]

open_func = gzip.open if raw_reads_path.endswith(".gz") else open
mode = "rt" if raw_reads_path.endswith(".gz") else "r"

with open_func(raw_reads_path, mode) as fq:
    while True:
        l1 = fq.readline()
        if not l1:
            break
        l2 = fq.readline()
        l3 = fq.readline()
        l4 = fq.readline()
        qname = l1.strip().split()[0][1:]
        strain = read_to_strain.get(qname)
        if strain:
            h = get_handle(strain)
            h.write(f"{l1}{l2}{l3}{l4}")

for h in strain_handles.values():
    h.close()
EOF
    rm -f "$map_bam" "${map_bam}.bai"
}

INIT_FASTA="${OUT_DIR}/00_init_strains.fasta"
sed '/^>/s/ /_/g' "$INPUT_FASTA" > "$INIT_FASTA"
samtools faidx "$INIT_FASTA"

# Round 1: Majority voting polishing (>= 60%)
ASSIGNED_R1="${OUT_DIR}/01_assigned_round1"
VOTE_DIR="${OUT_DIR}/02_voting_output"
mkdir -p "$VOTE_DIR"

assign_reads "$INIT_FASTA" "$ASSIGNED_R1" "Round 1"
echo "[*] [Round 1] Running majority voting polishing..."

VOTED_COMBINED_FASTA="${VOTE_DIR}/all_strains_voted.fasta"
> "$VOTED_COMBINED_FASTA"

grep "^>" "$INIT_FASTA" | sed 's/>//g' | awk '{print $1}' | while read -r STRAIN_NAME; do
    STRAIN_RAW_FA="${VOTE_DIR}/${STRAIN_NAME}_raw.fasta"
    samtools faidx "$INIT_FASTA" "$STRAIN_NAME" > "$STRAIN_RAW_FA"
    samtools faidx "$STRAIN_RAW_FA"

    PURE_READS="${ASSIGNED_R1}/${STRAIN_NAME}_pure.fastq"
    if [ ! -s "$PURE_READS" ]; then
        cat "$STRAIN_RAW_FA" >> "$VOTED_COMBINED_FASTA"
        continue
    fi

    VOTE_BAM="${VOTE_DIR}/${STRAIN_NAME}_vote.bam"
    minimap2 -ax "$MINIMAP_PRESET" -t "$THREADS" "$STRAIN_RAW_FA" "$PURE_READS" 2>/dev/null | \
        samtools view -bS -F 4 -@ "$THREADS" - 2>/dev/null | \
        samtools sort -@ "$THREADS" -o "$VOTE_BAM"
    samtools index "$VOTE_BAM"

    STRAIN_VOTED_FA="${VOTE_DIR}/${STRAIN_NAME}_voted.fasta"

    python3 - <<EOF
import pysam
from collections import Counter

ref_fa = "${STRAIN_RAW_FA}"
bam_file = "${VOTE_BAM}"
out_fa = "${STRAIN_VOTED_FA}"
strain = "${STRAIN_NAME}"

fasta = pysam.FastaFile(ref_fa)
seq = list(fasta.fetch(strain))
bam = pysam.AlignmentFile(bam_file, "rb")

for pileupcolumn in bam.pileup(strain, truncate=True, min_base_quality=7):
    pos = pileupcolumn.pos
    if pos >= len(seq):
        continue

    bases = [
        pileupread.alignment.query_sequence[pileupread.query_position].upper()
        for pileupread in pileupcolumn.pileups
        if not pileupread.is_del and not pileupread.is_refskip and pileupread.query_position is not None
    ]

    if len(bases) >= 3:
        counts = Counter(bases)
        top_base, top_count = counts.most_common(1)[0]
        ref_base = seq[pos].upper()

        if (top_count / len(bases)) >= 0.60 and top_base != ref_base:
            seq[pos] = top_base

with open(out_fa, "w") as f:
    f.write(f">{strain}\n")
    fixed_seq = "".join(seq)
    for i in range(0, len(fixed_seq), 80):
        f.write(fixed_seq[i:i+80] + "\n")

bam.close()
fasta.close()
EOF
    cat "$STRAIN_VOTED_FA" >> "$VOTED_COMBINED_FASTA"
    rm -f "$VOTE_BAM" "${VOTE_BAM}.bai"
done

# Round 2: FreeBayes variant polishing
ASSIGNED_R2="${OUT_DIR}/03_assigned_round2"
FB_DIR="${OUT_DIR}/04_freebayes_output"
mkdir -p "$FB_DIR"

assign_reads "$VOTED_COMBINED_FASTA" "$ASSIGNED_R2" "Round 2"
echo "[*] [Round 2] Running FreeBayes polishing..."

FB_COMBINED_FASTA="${FB_DIR}/all_strains_freebayes.fasta"
> "$FB_COMBINED_FASTA"

samtools faidx "$VOTED_COMBINED_FASTA"

grep "^>" "$VOTED_COMBINED_FASTA" | sed 's/>//g' | awk '{print $1}' | while read -r STRAIN_NAME; do
    STRAIN_DIR="${FB_DIR}/${STRAIN_NAME}"
    mkdir -p "$STRAIN_DIR"

    STRAIN_DRAFT="${STRAIN_DIR}/${STRAIN_NAME}_draft.fasta"
    samtools faidx "$VOTED_COMBINED_FASTA" "$STRAIN_NAME" > "$STRAIN_DRAFT"
    samtools faidx "$STRAIN_DRAFT"

    PURE_READS="${ASSIGNED_R2}/${STRAIN_NAME}_pure.fastq"
    if [ ! -s "$PURE_READS" ]; then
        cat "$STRAIN_DRAFT" >> "$FB_COMBINED_FASTA"
        continue
    fi

    RAW_BAM="${STRAIN_DIR}/${STRAIN_NAME}_raw.bam"
    FB_BAM="${STRAIN_DIR}/${STRAIN_NAME}_fb.bam"

    minimap2 -t "$THREADS" -ax "$MINIMAP_PRESET" "$STRAIN_DRAFT" "$PURE_READS" 2>/dev/null | \
        samtools view -bS - 2>/dev/null | \
        samtools sort -@ "$THREADS" -o "$RAW_BAM"

    samtools view -bS -F 4 -q 20 "$RAW_BAM" > "$FB_BAM"
    samtools index "$FB_BAM"
    rm -f "$RAW_BAM"

    FB_VCF="${STRAIN_DIR}/${STRAIN_NAME}_fb.vcf"
    FB_VCFGZ="${STRAIN_DIR}/${STRAIN_NAME}_fb.vcf.gz"
    FB_POLISHED="${STRAIN_DIR}/${STRAIN_NAME}_fb_polished.fasta"

    freebayes -f "$STRAIN_DRAFT" -p 1 \
              --min-alternate-fraction 0.6 \
              --min-coverage 5 \
              --min-base-quality 0 \
              "$FB_BAM" > "$FB_VCF" 2>/dev/null

    bcftools filter -e 'QUAL<10' "$FB_VCF" 2>/dev/null | bgzip -c > "$FB_VCFGZ"
    bcftools index "$FB_VCFGZ" 2>/dev/null

    bcftools consensus -H a -f "$STRAIN_DRAFT" "$FB_VCFGZ" > "$FB_POLISHED" 2>/dev/null

    if [ -s "$FB_POLISHED" ]; then
        cat "$FB_POLISHED" >> "$FB_COMBINED_FASTA"
    else
        cat "$STRAIN_DRAFT" >> "$FB_COMBINED_FASTA"
    fi
    rm -f "$FB_BAM" "${FB_BAM}.bai" "$FB_VCF"
done

# Round 3: Medaka consensus polishing
ASSIGNED_R3="${OUT_DIR}/05_assigned_round3"
MEDAKA_DIR="${OUT_DIR}/06_medaka_output"
mkdir -p "$MEDAKA_DIR"

assign_reads "$FB_COMBINED_FASTA" "$ASSIGNED_R3" "Round 3"
echo "[*] [Round 3] Running Medaka consensus polishing..."

MEDAKA_COMBINED_FASTA="${MEDAKA_DIR}/all_strains_medaka.fasta"
> "$MEDAKA_COMBINED_FASTA"

samtools faidx "$FB_COMBINED_FASTA"

grep "^>" "$FB_COMBINED_FASTA" | sed 's/>//g' | awk '{print $1}' | while read -r STRAIN_NAME; do
    STRAIN_DIR="${MEDAKA_DIR}/${STRAIN_NAME}"
    mkdir -p "$STRAIN_DIR"

    STRAIN_DRAFT="${STRAIN_DIR}/${STRAIN_NAME}_draft.fasta"
    samtools faidx "$FB_COMBINED_FASTA" "$STRAIN_NAME" > "$STRAIN_DRAFT"

    PURE_READS="${ASSIGNED_R3}/${STRAIN_NAME}_pure.fastq"
    if [ ! -s "$PURE_READS" ]; then
        cat "$STRAIN_DRAFT" >> "$MEDAKA_COMBINED_FASTA"
        continue
    fi

    SINGLE_OUT="${STRAIN_DIR}/medaka_out"
    rm -rf "$SINGLE_OUT"

    medaka_consensus -i "$PURE_READS" \
                     -d "$STRAIN_DRAFT" \
                     -o "$SINGLE_OUT" \
                     -t "$THREADS" > "${OUT_DIR}/medaka_${STRAIN_NAME}.log" 2>&1 || true

    if [ -s "${SINGLE_OUT}/consensus.fasta" ]; then
        sed "1s/.*/>${STRAIN_NAME}/" "${SINGLE_OUT}/consensus.fasta" >> "$MEDAKA_COMBINED_FASTA"
    else
        cat "$STRAIN_DRAFT" >> "$MEDAKA_COMBINED_FASTA"
    fi
done

# Round 4: Redundancy filtering (similarity >= 99%)
echo "[*] [Round 4] Filtering redundant strains (similarity >= 99%)..."

FINAL_FASTA="${OUT_DIR}/final_filtered_polished_strains.fasta"

python3 - <<EOF
import re
import edlib
from Bio import SeqIO

input_fa = "${MEDAKA_COMBINED_FASTA}"
output_fa = "${FINAL_FASTA}"
sim_threshold = 0.99

records = list(SeqIO.parse(input_fa, "fasta"))

def extract_strain_num(header):
    match = re.search(r'strain[_\-]?(\d+)', header, re.IGNORECASE)
    if match:
        return int(match.group(1))
    return 999999

records.sort(key=lambda r: extract_strain_num(r.id))

kept_records = []
dropped_strains = set()

for i in range(len(records)):
    cur_record = records[i]
    cur_id = cur_record.id

    if cur_id in dropped_strains:
        continue

    is_duplicate = False
    cur_seq = str(cur_record.seq).upper()

    for accepted_record in kept_records:
        acc_seq = str(accepted_record.seq).upper()

        res = edlib.align(cur_seq, acc_seq, task="distance")
        edit_dist = res["editDistance"]
        max_len = max(len(cur_seq), len(acc_seq))
        similarity = 1.0 - (edit_dist / max_len)

        if similarity >= sim_threshold:
            is_duplicate = True
            dropped_strains.add(cur_id)
            break

    if not is_duplicate:
        kept_records.append(cur_record)

SeqIO.write(kept_records, output_fa, "fasta")
print(f"[*] Similarity filtering completed: {len(records)} -> {len(kept_records)} strains retained.")
EOF

echo "[*] Iterative polishing pipeline completed -> ${FINAL_FASTA}"