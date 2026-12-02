"""All paths and settings in one place. Each path can be overridden by an environment
variable of the same name, e.g.  export TCGA_ROOT=/my/copy/of/Chromoscope_TCGA_PORTABLE"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def _path(name, default):
    return Path(os.environ.get(name, default))


# --- inputs -----------------------------------------------------------------------------
TCGA_ROOT = _path("TCGA_ROOT", "/n/data1/bidmc/path/glodzik/lab/Chromoscope_TCGA_PORTABLE")
CHROMOSCOPE_CONFIG = TCGA_ROOT / "config" / "Chromoscope_portable.json"
REFERENCE_FASTA = _path("REFERENCE_FASTA", ROOT / "reference" / "GRCh38.d1.vd1.fa")
MANE_GTF = _path("MANE_GTF", ROOT / "reference" / "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz")
IMPACT_PANEL = _path("IMPACT_PANEL", ROOT / "reference" / "impact468.txt")

# --- outputs ----------------------------------------------------------------------------
WORK = ROOT / "work"          # intermediate tables
RESULTS = ROOT / "results"    # final tables and the figure

# --- analysis ---------------------------------------------------------------------------
FOCUS_GENE = "KMT2C"
CONTROL_GENES = ["TTN"]       # large gene, expected to be (nearly) neutral
BREAST_PROJECT = "TCGA-BRCA"  # cohort 1; cohort 2 = every other TCGA project
# Hypermutated tumours (MSI, POLE, but also e.g. UV-heavy melanomas) are excluded: they carry
# most of the indels, and their repeat-slippage indels distort the indel background.
# Burden = all extracted mutations / total length of the gene spans (~45 Mb).
MAX_MUTATIONS_PER_MB = float(os.environ.get("MAX_MUTATIONS_PER_MB", 10))
N_PROCESSES = int(os.environ.get("N_PROCESSES", 8))
