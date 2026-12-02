#!/usr/bin/env bash
# Extract KMT2C-window substitutions, indels and Battenberg segments for ICGC-560.
# Session cell 159. Run from work/ ; writes bi/subs_kmt2c.tsv, bi/indels_kmt2c.tsv, bi/kmt2c_cn.csv
set -euo pipefail
# edit DRIVE to match config.LOCAL_DATA_ROOT
D="${KMT2C_DRIVE:-$HOME/data repo}/breast ICGC"
mkdir -p bi
# substitutions: keep KMT2C CDS-window rows with tumour base counts (cols 39-47 are GT-Tum,FAZ..RTZ)
awk -F'\t' -v OFS='\t' 'substr($0,1,1)=="#"{for(i=1;i<=NF;i++) h[$i]=i; next}
  $5=="7" && $6>=151832010 && $6<=152133090 {
    print $2,$6,$7,$8,$10,$16,$17,$(h["FAZ-Tum"]),$(h["FCZ-Tum"]),$(h["FGZ-Tum"]),$(h["FTZ-Tum"]),$(h["RAZ-Tum"]),$(h["RCZ-Tum"]),$(h["RGZ-Tum"]),$(h["RTZ-Tum"])
  }' "$D/calls/subs/Caveman_560_20Nov14_clean.txt" > bi/subs_kmt2c.tsv
awk -F'\t' -v OFS='\t' 'substr($0,1,1)=="#"{for(i=1;i<=NF;i++) h[$i]=i; next}
  $5=="7" && $6>=151832010 && $6<=152133090 {
    print $2,$6,$7,$8,$10,$16,$17,$(h["PU-Tum"]),$(h["NU-Tum"]),$(h["PR-Tum"]),$(h["NR-Tum"])
  }' "$D/calls/indels/Pindel_560_20Nov14_noFemaleY_SUMMS_REP.txt.1000gFiltered" > bi/indels_kmt2c.tsv
wc -l bi/subs_kmt2c.tsv bi/indels_kmt2c.tsv
# Battenberg segment overlapping KMT2C, per sample
for f in "$D/Battenbergs/"*.bb.summary.csv; do
  s=$(basename "$f" .bb.summary.csv)
  awk -F, -v s="$s" '$2=="7" && $3<=152133090 && $4>=151832010 {print s","$3","$4","$7","$8}' "$f"
done > bi/kmt2c_cn.csv
wc -l bi/kmt2c_cn.csv; head -3 bi/kmt2c_cn.csv