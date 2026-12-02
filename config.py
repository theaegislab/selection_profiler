"""Paths and constants for the KMT2C selection analysis.

Edit LOCAL_DATA_ROOT to point at your own copy of the breast WGS call files.
Everything else is either shipped in data/ or downloaded by the scripts.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"          # shipped intermediates and result tables
WORK = ROOT / "work"          # large downloads and scratch (not shipped)
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
for _d in (DATA, WORK, RESULTS, FIGURES):
    _d.mkdir(exist_ok=True)

# ---------------------------------------------------------------- local data
# Breast WGS cohorts and Battenberg copy number. These are NOT shipped.
LOCAL_DATA_ROOT = Path("/Users/dglodzik/Library/CloudStorage/"
                       "GoogleDrive-d.glodzik@gmail.com/My Drive/data repo")
ICGC_SUBS   = LOCAL_DATA_ROOT / "breast ICGC/calls/subs/Caveman_560_20Nov14_clean.txt"
ICGC_INDELS = LOCAL_DATA_ROOT / ("breast ICGC/calls/indels/"
                                 "Pindel_560_20Nov14_noFemaleY_SUMMS_REP.txt.1000gFiltered")
ICGC_REARR  = LOCAL_DATA_ROOT / "breast ICGC/calls/rearrangements/allRearrangements.29.11.RData"
ICGC_BB     = LOCAL_DATA_ROOT / "breast ICGC/Battenbergs"
ICGC_PURITY = LOCAL_DATA_ROOT / "breast ICGC/CopyNumber/samplePloidy2.csv"
SCANB_SUBS   = LOCAL_DATA_ROOT / "Lund/calls/subs/subs.bulk.1639.1000gFiltered.pub"
SCANB_INDELS = LOCAL_DATA_ROOT / "Lund/calls/indels/indels.bulk.1639.1000gFiltered.pub"
SCANB_REARR  = LOCAL_DATA_ROOT / ("Lund/calls/rearrangements/"
                                  "rearrangements.bulk.1639.simple.filtered.pub")

# ------------------------------------------------------------------ KMT2C
TRANSCRIPT = "ENST00000262189"          # MANE NM_170606.3
GENE_ID    = "ENSG00000055609"
PROTEIN_LEN = 4911
CDS_LEN     = 14736
# transcript span, GRCh37 (ICGC-560, SCAN-B, cBioPortal SV)
SPAN37 = (151_832_010, 152_133_090)
# CDS span, GRCh38 (GDC MAF, ASCAT segments)
CDS38  = (152_136_832, 152_435_786)
CHROM  = "7"

# --------------------------------------------------------------- endpoints
GDC      = "https://api.gdc.cancer.gov"
ENSEMBL38 = "https://rest.ensembl.org"
ENSEMBL37 = "https://grch37.rest.ensembl.org"
CBIO     = "https://www.cbioportal.org/api"
REPLISEQ_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM923nnn/GSM923442/suppl/"
                "GSM923442_hg19_wgEncodeUwRepliSeqMcf7WaveSignalRep1.bigWig")
GTF37_URL = ("https://ftp.ensembl.org/pub/grch37/current/gtf/homo_sapiens/"
             "Homo_sapiens.GRCh37.87.gtf.gz")
ASCAT_PURITY_URL = ("https://raw.githubusercontent.com/VanLoo-lab/ascat/master/ReleasedData/"
                    "TCGA_SNP6_hg38/summary.ascatv3TCGA.penalty70.hg38.tsv")

# ------------------------------------------------------------ class groups
TRUNCATING_MAF = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"}
FS_MAF = ["Frame_Shift_Del", "Frame_Shift_Ins"]
IF_MAF = ["In_Frame_Del", "In_Frame_Ins"]
BIN = 100_000                            # SV null model bin size

ICGC_PURITY_XLSX = LOCAL_DATA_ROOT / "breast ICGC/CopyNumber/CopyNumberUsedForCaveman31Oct14.xlsx"
