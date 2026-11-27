#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./pivot_samples.sh merged_annH_all.tsv pivoted_by_sample.tsv
# Output: one row per unique annotation (all columns except Sample),
#         plus one column per sample with "1" if that sample contains the row, "." otherwise.

INPUT="${1:-merged_annH_all.tsv}"
OUTPUT="${2:-pivoted_annH.tsv}"

if [[ ! -f "$INPUT" ]]; then
  echo "Error: input file not found: $INPUT" >&2
  exit 1
fi
echo "-> Step 1: Extracting sample list and sorting data for memory-efficient streaming..."

# 1. Extract header and identify column indices using awk
eval "$(awk -F'\t' '
NR==1 {
  ncols = NF
  for (i=1; i<=ncols; i++) {
    h = $i
    if (h == "Sample") scol = i
    if (h == "Zygosity") zcol = i
  }
  if (scol == "") { print "ERROR: no Sample column" > "/dev/stderr"; exit 1 }
  
  nb = 0
  for (i=1; i<=ncols; i++) {
    h = $i
    if (h == "Sample" || h == "Zygosity" || h == "GT" || h == "AD" || \
        h == "Sample_DP" || h == "GQ" || h == "VAF" || \
        h == "ID" || h == "QUAL" || h == "FILTER") continue
    base[++nb] = i
    print "b" nb "=" i ";"
  }
  print "scol=" scol ";";
  print "zcol=" (zcol == "" ? "0" : zcol) ";";
  print "ncols=" ncols ";";
  exit
}
' "$INPUT")"

# 2. Get unique sorted list of all samples
SAMPLES_TMP=$(mktemp)
awk -F'\t' -v scol="$scol" 'NR>1 {print $scol}' "$INPUT" | sort -u > "$SAMPLES_TMP"
NSAMPLES=$(wc -l < "$SAMPLES_TMP")

echo "-> Found $NSAMPLES unique samples. Pivoting and streaming output..."

# 3. Stream process: Sort data by the variant base columns, then group-process in awk
awk -F'\t' -v OFS='\t' -v scol="$scol" -v zcol="$zcol" -v nsamples_file="$SAMPLES_TMP" '
# Load sample list into an array
BEGIN {
  ns = 0
  while ((getline s < nsamples_file) > 0) {
    samples[++ns] = s
    s_idx[s] = ns
  }
  close(nsamples_file)

  # Build base column lookup from eval variables passed dynamically
  # (We reconstruct base[] from the header row during processing)
}

NR==1 {
  # Print Header
  hdr_line = ""
  for (j=1; j<=nb; j++) {
    hdr_line = hdr_line (j==1 ? "" : OFS) $base[j]
  }
  for (j=1; j<=ns; j++) {
    hdr_line = hdr_line OFS samples[j]
  }
  print hdr_line
  next
}

{
  # Build key for current row
  k = ""
  for (j=1; j<=nb; j++) {
    k = k (j>1 ? SUBSEP : "") $base[j]
  }
  
  s = $scol
  z = (zcol > 0 ? $zcol : "1")

  # If we hit a new variant key, flush the previous one
  if (k != prev_key && prev_key != "") {
    print_row()
    # Reset for new key
    for (j=1; j<=ns; j++) row_gt[j] = "."
    row_base = ""
    for (j=1; j<=nb; j++) row_base = row_base (j>1 ? OFS : "") $base[j]
  }

  if (prev_key == "") {
    row_base = ""
    for (j=1; j<=nb; j++) row_base = row_base (j>1 ? OFS : "") $base[j]
    for (j=1; j<=ns; j++) row_gt[j] = "."
  }

  prev_key = k
  if (s_idx[s] > 0) {
    row_gt[s_idx[s]] = z
  }
}

END {
  if (prev_key != "") {
    print_row()
  }
}

function print_row() {
  out = row_base
  for (j=1; j<=ns; j++) {
    out = out OFS row_gt[j]
  }
  print out
}
' <(head -n 1 "$INPUT"; tail -n +2 "$INPUT" | sort -t$'\t' -k1,1) "$OUTPUT" # Stream sorted input




# awk -F'\t' -v OFS='\t' '
# NR==1 {
#   ncols = NF
#   for (i=1; i<=ncols; i++) {
#     hdr[i] = $i
#     if ($i == "Sample")   scol = i
#     if ($i == "Zygosity") zcol = i
#   }
#   if (scol == "") { print "ERROR: no Sample column" > "/dev/stderr"; exit 1 }
#   nb = 0
# for (i=1; i<=ncols; i++) {
#     h = hdr[i]
#     if (h == "Sample" || h == "Zygosity" || h == "GT" || h == "AD" || \
#         h == "Sample_DP" || h == "GQ" || h == "VAF" || \
#         h == "ID" || h == "QUAL" || h == "FILTER") continue
#     base[++nb] = i
#   }
#   next
# }
# {
#   key = ""
#   for (j=1; j<=nb; j++) key = key (j>1 ? SUBSEP : "") $(base[j])
#   s = $(scol)
#   z = (zcol != "" ? $(zcol) : "1")
#   if (!(s in seen_s)) { seen_s[s]=1; samples[++ns]=s }
#   if (!(key in seen_k)) {
#     seen_k[key]=1; order[++nk]=key; row[key]=""
#     for (j=1; j<=nb; j++) row[key] = row[key] (j>1 ? OFS : "") $(base[j])
#   }
#   if (gt[key SUBSEP s] == "") gt[key SUBSEP s] = z
# }
# END {
#   for (j=1; j<=nb; j++) printf "%s%s", hdr[base[j]], OFS
#   for (j=1; j<=ns; j++) printf "%s%s", samples[j], (j<ns ? OFS : "\n")
#   for (k=1; k<=nk; k++) {
#     key = order[k]
#     printf "%s", row[key]
#     for (j=1; j<=ns; j++) {
#       v = gt[key SUBSEP samples[j]]; if (v == "") v = "."
#       printf "%s%s", OFS, v
#     }
#     printf "\n"
#   }
# }
# ' "$INPUT" > "$OUTPUT"

# echo "Merged TSV (Wide Format) created at: $OUTPUT"









#This is the OLD one


#  for (i=1; i<=ncols; i++) if (i != scol && i != zcol) base[++nb] = i

# # determine number of columns in header
# ncols=$(awk -F'\t' 'NR==1{print NF; exit}' "$INPUT")
# if (( ncols < 2 )); then
#   echo "Error: input must have at least 2 columns" >&2
#   exit 1
# fi
# base_cols=$(( ncols - 1 ))   # all columns except last (Sample)

# awk -F'\t' -v OFS='\t' -v base_cols="$base_cols" '
# NR==1 {
#   # store header names (columns 1..base_cols)
#   for(i=1;i<=base_cols;i++) hdr[i]=$i
#   next
# }
# {
#   # build a stable key from the base columns using SUBSEP
#   key = $1
#   for(i=2;i<=base_cols;i++) key = key SUBSEP $i

#   # sample name is the last column
#   sample = $(base_cols+1)

#   # record sample order (first appearance)
#   if(!(sample in samp_seen)){
#     samp_seen[sample]=1
#     samples[++ns]=sample
#   }

#   # mark presence
#   present[key SUBSEP sample] = 1

#   # record the first encountered base-column string for this key (to print later)
#   if(!(key in seen)){
#     seen[key]=1
#     stored[key] = $1
#     for(i=2;i<=base_cols;i++) stored[key] = stored[key] OFS $i
#     order[++kcount] = key
#   }
# }
# END {
#   # print header: base headers then sample names (in order of appearance)
#   for(i=1;i<=base_cols;i++){
#     printf("%s", hdr[i])
#     if(i<base_cols) printf(OFS)
#   }
#   for(j=1;j<=ns;j++) printf("%s%s", OFS, samples[j])
#   printf("\n")

#   # print rows in the order they were first seen
#   for(k=1;k<=kcount;k++){
#     key = order[k]
#     printf("%s", stored[key])
#     for(j=1;j<=ns;j++){
#       s = samples[j]
#       if( (key SUBSEP s) in present ) v = "1"; else v = "."
#       printf("%s%s", OFS, v)
#     }
#     printf("\n")
#   }
# }
# ' "$INPUT" > "$OUTPUT"

# #echo "Wrote pivoted file: $OUTPUT"
# echo "Merged TSV (Wide Format) created at: $OUTPUT"
