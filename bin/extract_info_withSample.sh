#!/bin/bash
set -euo pipefail

# Usage: ./extract_ann_snpeff.sh input.vcf output.tsv
INPUT_VCF="$1"
OUTPUT_TSV="$2"

if [[ -z "${INPUT_VCF:-}" || -z "${OUTPUT_TSV:-}" ]]; then
  echo "Usage: $0 input.vcf output.tsv"
  exit 1
fi

# Check file exists
if [[ ! -r "$INPUT_VCF" ]]; then
  echo "Cannot read input file: $INPUT_VCF" >&2
  exit 1
fi

#  Extract sample name (column after FORMAT in the #CHROM header line)
SAMPLE_NAME=$(grep -m1 '^#CHROM' "$INPUT_VCF" | awk '{print $10}')
if [[ -z "${SAMPLE_NAME:-}" ]]; then
  echo "Could not detect sample name (no FORMAT/sample column found)"
  SAMPLE_NAME="."
fi

# Get the ANN header line (if any)
ANN_LINE=$(grep -m1 '^##INFO=<ID=ANN' "$INPUT_VCF" || true)
if [[ -z "$ANN_LINE" ]]; then
  echo "No ANN header found in $INPUT_VCF" >&2
  exit 1
fi

# Extract the description text inside Description="...".
DESC=$(echo "$ANN_LINE" | sed -n 's/.*Description="\([^"]*\)".*/\1/p')

# Try to get the list after "Format:" (preferred), otherwise after the first ':'
if echo "$DESC" | grep -q 'Format:'; then
  FIELDS_PART=$(echo "$DESC" | sed -E 's/.*Format: *//')
else
  FIELDS_PART=$(echo "$DESC" | sed -E 's/.*: *//')
fi

# Normalize separators and whitespace, then split into array
FIELDS_PART=$(echo "$FIELDS_PART" | sed "s/^'//; s/'$//; s/ *| */|/g")

IFS='|' read -r -a ANN_NAMES <<< "$FIELDS_PART"
N_FIELDS=${#ANN_NAMES[@]}

# # Write header (add Sample column at the end)
# printf 'CHROM\tPOS\tREF\tALT' > "$OUTPUT_TSV"
# for name in "${ANN_NAMES[@]}"; do
#   name=$(echo "$name" | sed -E 's/[ \/]+/_/g; s/[^A-Za-z0-9_.-]/_/g; s/^_+|_+$//g')
#   printf '\t%s' "$name" >> "$OUTPUT_TSV"
# done

# #Adding new columns
# printf 'CHROM\tPOS\tREF\tALT\tID\tQUAL\tFILTER\tGT\tAD\tSample_DP\tGQ\tVAF\tZygosity\tQD\tFS\tMQ\tSOR\tReadPosRankSum\tMQRankSum\tBaseQRankSum\tMLEAC\tMLEAF\tExcessHet\tCLNSIG\tCLNREVSTAT\tCLNDN\tCLNDISDB\tAF_dbSNP\tAF_EXAC\tAF_TGP\tAF_ESP\tCAF\tCOMMON\tRS\tRSPOS\tVC\tMC\tGENEINFO' > "$OUTPUT_TSV"

{
 printf 'CHROM\tPOS\tREF\tALT\tID\tQUAL\tFILTER\tGT\tAD\tSample_DP\tGQ\tVAF\tZygosity\tQD\tFS\tMQ\tSOR\tReadPosRankSum\tMQRankSum\tBaseQRankSum\tMLEAC\tMLEAF\tExcessHet\tCLNSIG\tCLNREVSTAT\tCLNDN\tCLNDISDB\tAF_dbSNP\tAF_EXAC\tAF_TGP\tAF_ESP\tCAF\tCOMMON\tRS\tRSPOS\tVC\tMC\tGENEINFO'              
  for name in "${ANN_NAMES[@]}"; do
    name=$(echo "$name" | sed -E 's/[ \/]+/_/g; s/[^A-Za-z0-9_.-]/_/g; s/^_+|_+$//g')
    printf '\t%s' "$name"
  done
  printf '\tSample\n'
} > "$OUTPUT_TSV"


# Extract and write data rows
awk -v nfields="$N_FIELDS" -v sample="$SAMPLE_NAME" '
  # --- Helper functions ---
  function fval(fmt, samp, tag,   nf,i,ns,fa,sa) {
    nf = split(fmt, fa, ":"); ns = split(samp, sa, ":")
    for (i=1; i<=nf; i++) if (fa[i] == tag) return (i<=ns && sa[i] != "") ? sa[i] : "."
    return "."
  }

  function zygosity(gt,   n,a) {
    if (gt == "" || gt == "." || gt == "./." || gt == ".|.") return "Unknown"
    gsub(/\|/, "/", gt)
    n = split(gt, a, "/")
    if (n == 1) return "Hemizygous"
    if (a[1] == "." || a[2] == ".") return "Unknown"
    if (a[1] == a[2]) return "Hom"
    if (a[1] == "0" || a[2] == "0") return "Het"
    return "Het_comp"
  }

  function get_info_val(info, tag,    n, parts, i, kv) {
    n = split(info, parts, ";")
    for (i=1; i<=n; i++) {
      split(parts[i], kv, "=")
      if (kv[1] == tag) return kv[2]
    }
    return "."
  }

  BEGIN{OFS="\t"}
  /^#/ { next }
  {
    info = $8

    # Format & Sample field extractions
    gt  = fval($9, $10, "GT")
    ad  = fval($9, $10, "AD")
    sdp = fval($9, $10, "DP")
    gq  = fval($9, $10, "GQ")
    zyg = zygosity(gt)

    vaf = "."
    if (ad != ".") {
      na = split(ad, adf, ",")
      if (na >= 2 && (adf[1] + adf[2]) > 0) vaf = sprintf("%.4f", adf[2]/(adf[1] + adf[2]))
    }

    # Extract Variant QC / INFO metadata fields
    vid       = ($3 != "" ? $3 : ".")
    vqual     = ($6 != "" ? $6 : ".")
    vfilter   = ($7 != "" ? $7 : ".")
    qd        = get_info_val(info, "QD")
    fs        = get_info_val(info, "FS")
    mq        = get_info_val(info, "MQ")
    sor       = get_info_val(info, "SOR")
    rprs      = get_info_val(info, "ReadPosRankSum")
    mqrs      = get_info_val(info, "MQRankSum")
    bqrs      = get_info_val(info, "BaseQRankSum")
    mleac     = get_info_val(info, "MLEAC")
    mleaf     = get_info_val(info, "MLEAF")
    exhet     = get_info_val(info, "ExcessHet")
    clnsig    = get_info_val(info, "CLNSIG")
    clnrev    = get_info_val(info, "CLNREVSTAT")
    clndn     = get_info_val(info, "CLNDN")
    clndisdb  = get_info_val(info, "CLNDISDB")
    af_dbsnp  = get_info_val(info, "AF") # or custom tag if mapped
    af_exac   = get_info_val(info, "AF_EXAC")
    af_tgp    = get_info_val(info, "AF_TGP")
    af_esp    = get_info_val(info, "AF_ESP")
    caf       = get_info_val(info, "CAF")
    common    = get_info_val(info, "COMMON")
    rs        = get_info_val(info, "RS")
    rspos     = get_info_val(info, "RSPOS")
    vc        = get_info_val(info, "VC")
    mc        = get_info_val(info, "MC")
    geneinfo  = get_info_val(info, "GENEINFO")

    gsub(/\|/, "/", clndn)

    # --- process ANN field ---
    if (match(info, /ANN=[^;]*/)) {
      ann_block = substr(info, RSTART+4, RLENGTH-4)
      n = split(ann_block, anns, ",")
      for(i=1;i<=n;i++){
        split(anns[i], f, "|")
        alt_allele = (f[1] != "" ? f[1] : $5)
       # Print base columns + metadata + format stats (38 placeholders matching header)
        printf("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s",
               $1, $2, $4, alt_allele, vid, vqual, vfilter, gt, ad, sdp, gq, vaf, zyg,
               qd, fs, mq, sor, rprs, mqrs, bqrs, mleac, mleaf, exhet,
               clnsig, clnrev, clndn, clndisdb, af_dbsnp, af_exac, af_tgp, af_esp, caf, common, rs, rspos, vc, mc, geneinfo)

        
        # Print SnpEff ANN fields
        for(j=1;j<=nfields;j++){
          v = (j in f && f[j] != "") ? f[j] : "."
          printf("\t%s", v)
        }
        # Print Sample name at the end
        printf("\t%s\n", sample)
      }
    }
  }' "$INPUT_VCF" >> "$OUTPUT_TSV"
echo "Output written to: $OUTPUT_TSV"
#printf '\tZygosity\tSample\n' >> "$OUTPUT_TSV"
# # Changing: Extract and write data rows
# awk -v nfields="$N_FIELDS" -v sample="$SAMPLE_NAME" 'BEGIN{OFS="\t"}
#   /^#/ { next }
#   {
#     info=$8

#     # --- extract GT position from FORMAT ---
#     nfmt = split($9, fmt, ":")
#     gt_idx = 0
#     for (k=1; k<=nfmt; k++) {
#       if (fmt[k] == "GT") {
#         gt_idx = k
#         break
#       }
#     }

#     # --- extract GT value from sample ---
#     zyg = "."
#     if (gt_idx > 0) {
#       ns = split($10, samp, ":")
#       gt = samp[gt_idx]

#       if (gt ~ /^[0-9]+\/[0-9]+$/) {
#         split(gt, g, "/")
#         if (g[1] == g[2])
#           zyg = "Hom"
#         else
#           zyg = "Het"
#       }
#     }

#     # --- process ANN field ---
#     if (match(info, /ANN=[^;]*/)) {
#       ann_block = substr(info, RSTART+4, RLENGTH-4)
#       n = split(ann_block, anns, ",")
#       for(i=1;i<=n;i++){
#         split(anns[i], f, "|")
#         printf("%s\t%s\t%s\t%s", $1, $2, $4, $5)
#         for(j=1;j<=nfields;j++){
#           v = (j in f && f[j] != "") ? f[j] : "."
#           printf("\t%s", v)
#         }
#         printf("\t%s\t%s\n",  zyg, sample)
#       }
#     }
#   }' "$INPUT_VCF" >> "$OUTPUT_TSV"
#echo "Output written to: $OUTPUT_TSV"


    # Print base columns + metadata + format stats
        # printf("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s", 
        #        $1, $2, $4, $5, vid, vqual, vfilter, gt, ad, sdp, gq, vaf, zyg, 
        #        qd, fs, mq, sor, rprs, mqrs, bqrs, mleac, mleaf, exhet, 
        #        clnsig, clnrev, clndn, clndisdb, af_dbsnp, af_exac, af_tgp, af_esp, caf, common, rs, rspos, vc, mc, geneinfo)
    