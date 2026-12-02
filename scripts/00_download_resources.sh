#!/usr/bin/env bash
# Re-download every external resource this analysis uses, and check its checksum.
#
#   bash scripts/00_download_resources.sh                  # reference files only
#   bash scripts/00_download_resources.sh --tcga TOKEN     # also the TCGA WGS VCFs
#
# Reference files go to reference/ (about 0.9 GB download, 3.2 GB unpacked).
# Files that already exist and pass their checksum are skipped.
#
# The TCGA VCFs are CONTROLLED ACCESS (dbGaP phs000178). Downloading them needs a GDC
# token file and the gdc-client tool (https://gdc.cancer.gov/access-data/gdc-data-transfer-tool).
# They are written to tcga_vcfs/ and split into SNV and indel files, in the same layout
# the analysis expects (see README, "Re-creating the TCGA data").
set -euo pipefail
cd "$(dirname "$0")/.."
PY=${PYTHON:-python}      # the Python of the activated virtual environment
mkdir -p reference

check() {  # check <file> <algorithm> <expected checksum>
    local got
    got=$("${2}sum" "$1" | cut -d' ' -f1)
    if [[ "$got" != "$3" ]]; then echo "CHECKSUM MISMATCH for $1: $got != $3" >&2; exit 1; fi
    echo "ok   $1"
}

fetch() {  # fetch <url> <file> <algorithm> <expected checksum>
    if [[ -f "$2" ]] && [[ "$("${3}sum" "$2" | cut -d' ' -f1)" == "$4" ]]; then
        echo "have $2"; return
    fi
    echo "get  $2"
    curl -fsSL --retry 3 -o "$2" "$1"
    check "$2" "$3" "$4"
}

# 1. MANE Select v1.5 gene annotation, GRCh38 (NCBI/EMBL-EBI)
fetch https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz \
      reference/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz sha256 \
      71d4b3c89c9d948683bf0db5d81b00d9ae9f3b943177b74cbd87e68f08e34d66

# 2. MSK-IMPACT 468-gene panel (cBioPortal datahub, git-lfs object)
fetch https://media.githubusercontent.com/media/cBioPortal/datahub/master/reference_data/gene_panels/data_gene_panel_impact468.txt \
      reference/impact468.txt sha256 \
      1d20d9412c9c05cdd96d576fdda61276f58cb7bb5bf293101a364541748db056

# 3. GDC GRCh38.d1.vd1 reference genome: the one the TCGA VCFs were called against.
#    https://gdc.cancer.gov/about-data/gdc-data-processing/gdc-reference-files
if [[ ! -f reference/GRCh38.d1.vd1.fa ]]; then
    fetch https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834 \
          reference/GRCh38.d1.vd1.fa.tar.gz md5 3ffbcfe2d05d43206f57f81ebb251dc9
    tar -xzf reference/GRCh38.d1.vd1.fa.tar.gz -C reference
    rm reference/GRCh38.d1.vd1.fa.tar.gz
fi
check reference/GRCh38.d1.vd1.fa sha256 fbde121e898f00cc064eaafe5acc58940d7fe069ad14d34acd40c5d675e6b69b
if [[ ! -f reference/GRCh38.d1.vd1.fa.fai ]]; then
    $PY -c "import pysam; pysam.faidx('reference/GRCh38.d1.vd1.fa')"
fi

# 4. (optional) TCGA WGS Mutect2 VCFs, controlled access. Needs gdc-client on PATH.
if [[ "${1:-}" == "--tcga" ]]; then
    token="${2:?give the path to your GDC token file after --tcga}"
    $PY scripts/tcga_redownload.py manifest > tcga_vcfs_manifest.tsv
    mkdir -p tcga_vcfs
    gdc-client download -t "$token" -m tcga_vcfs_manifest.tsv -d tcga_vcfs
    $PY scripts/tcga_redownload.py split tcga_vcfs
    echo "now run the analysis with:  export TCGA_ROOT=$PWD/tcga_vcfs"
fi
echo "done"
