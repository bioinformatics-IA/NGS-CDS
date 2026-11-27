#!/usr/bin/env bash
set -euo pipefail

GTF=ref/annotation.gtf
FASTA=ref/genome.fa
BAMDIR=star_bams
OUT=DownstreamAnalysis/A10_splicing
THREADS=8
G1=groupA          # set to your sample_groups.tsv level names
G2=groupB
READLEN=150

mkdir -p "$OUT"/{salmon,rmats,suppa2,fusion}

# ---------- 0. Salmon transcript quantification (feeds SUPPA2) ----------
cut -f1 sample_groups.tsv | tail -n +2 | while read -r s; do
[ -d "$OUT/salmon/$s" ] && continue
salmon quant -i ref/salmon_index -l A \
-1 "fastq/${s}_1.fastq.gz" -2 "fastq/${s}_2.fastq.gz" \
-p "$THREADS" --validateMappings -o "$OUT/salmon/$s"
done

# collapse to a transcript x sample TPM matrix
python3 - "$OUT" <<'PY'
import sys, os, csv, glob
out = sys.argv[1]
samples = sorted(os.listdir(f"{out}/salmon"))
rows = {}
for s in samples:
  with open(f"{out}/salmon/{s}/quant.sf") as fh:
  for r in csv.DictReader(fh, delimiter="\t"):
  rows.setdefault(r["Name"], {})[s] = float(r["TPM"])
with open(f"{out}/suppa2/tpm_matrix.tsv", "w", newline="") as fh:
  w = csv.writer(fh, delimiter="\t")
w.writerow(["transcript_id"] + samples)
for t, d in rows.items():
  w.writerow([t] + [f"{d.get(s, 0.0):.4f}" for s in samples])
print(f"wrote {len(rows)} transcripts x {len(samples)} samples")
PY

# ---------- 1. rMATS (replicate-aware event testing) -------------------
awk -F'\t' -v g="$G1" 'NR>1 && $2==g {print "'"$BAMDIR"'/"$1".bam"}' sample_groups.tsv > "$OUT/b1.txt"
awk -F'\t' -v g="$G2" 'NR>1 && $2==g {print "'"$BAMDIR"'/"$1".bam"}' sample_groups.tsv > "$OUT/b2.txt"

python3 rmats.py \
--b1 "$OUT/b1.txt" --b2 "$OUT/b2.txt" \
--gtf "$GTF" --od "$OUT/rmats" --tmp "$OUT/rmats_tmp" \
-t paired --readLength "$READLEN" --variable-read-length \
--nthread "$THREADS" --cstat 0.0001

# per-event sashimi plots for the five event types
for t in SE A5SS A3SS MXE RI; do
f="$OUT/rmats/${t}.MATS.JCEC.txt"
[ -s "$f" ] || continue
rmats2sashimiplot --b1 "$OUT/b1.txt" --b2 "$OUT/b2.txt" -t "$t" \
-e "$f" --l1 "$G1" --l2 "$G2" -o "$OUT/rmats_sashimi_${t}" || true
done

# ---------- 2. SUPPA2 (uncertainty-aware, gene-corrected) --------------
suppa.py generateEvents -i "$GTF" -o "$OUT/suppa2/events" \
-e SE SS MX RI FL -f ioe

for f in "$OUT"/suppa2/events_*.ioe; do
b=$(basename "$f" .ioe)
suppa.py psiPerEvent -i "$f" -e "$OUT/suppa2/tpm_matrix.tsv" \
-o "$OUT/suppa2/$b"
done

suppa.py diffSplice -m empirical -gc \
-i "$OUT"/suppa2/events_*.ioe \
-p "$OUT"/suppa2/psi_*.psi \
-e "$OUT"/suppa2/psi_*.tpm \
-o "$OUT/suppa2/diffSplice" \
--area 1000 --lower-bound 0.05 --gene-correction

# ---------- 3. STAR with chimeric output (required by Arriba) ---------
for s in $(cut -f1 sample_groups.tsv | tail -n +2); do
STAR --runThreadN "$THREADS" --genomeDir ref/star_index \
--readFilesIn "fastq/${s}_1.fastq.gz" "fastq/${s}_2.fastq.gz" \
--readFilesCommand zcat --outSAMtype BAM SortedByCoordinate \
--outFileNamePrefix "$BAMDIR/$s." \
--chimSegmentMin 12 --chimJunctionOverhangMin 12 \
--chimOutType WithinBAM SoftClip --chimMainSegmentMultNmax 1 \
--chimScoreSeparation 10 --chimScoreJunctionNonGTAG 0
done

# ---------- 4. Arriba (runs directly on STAR BAM) ----------------------
for s in $(cut -f1 sample_groups.tsv | tail -n +2); do
arriba -x "$BAMDIR/$s.Aligned.sortedByCoord.out.bam" \
-o "$OUT/fusion/${s}.arriba.tsv" \
-O "$OUT/fusion/${s}.arriba.discarded.tsv" \
-a "$FASTA" -g "$GTF" \
-b ref/blacklist_hg38.tsv -p ref/protein_domains.gff3 -t "$THREADS"
done

# ---------- 5. STAR-Fusion (independent caller) ------------------------
mkdir -p "$OUT/fusion/starfusion"
STAR-Fusion --genome_lib_dir ref/ctat_genome_lib \
--chimeric_junction "$BAMDIR"/*.Chimeric.out.junction \
--output_dir "$OUT/fusion/starfusion" --CPU "$THREADS"

echo "A10 shell stage complete"