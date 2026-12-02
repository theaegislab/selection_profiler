#!/usr/bin/env python
"""Download the public inputs that are too large to ship with this project.

  tracks/mcf7_wave.bigWig   10 MB    MCF-7 Repli-seq wavelet signal (GEO GSM923442)   -> src/07
  tracks/grch37.gtf.gz      42 MB    Ensembl GRCh37.87 gene annotation                -> src/07

The two really large sets are downloaded by the stage scripts themselves, because
each is thousands of files and the loop is part of the analysis:

  src/02_tcga_mafs.py       ~820 MB  10,640 TCGA open-access ensemble MAFs (GDC)
  src/10_biallelic_tcga.py  ~1.5 GB  23,225 ASCAT allele-specific copy-number segments (GDC)

Run:  python fetch_public_data.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import requests

from config import WORK, REPLISEQ_URL, GTF37_URL

TARGETS = [(REPLISEQ_URL, "tracks/mcf7_wave.bigWig"), (GTF37_URL, "tracks/grch37.gtf.gz")]


def get(url, dest):
    p = WORK / dest
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists() and p.stat().st_size > 0:
        print(f"have   {dest}  ({p.stat().st_size/1e6:.1f} MB)")
        return
    print(f"get    {dest}  <- {url}")
    with requests.get(url, stream=True, timeout=1800) as r:
        r.raise_for_status()
        with open(p, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    print(f"       {p.stat().st_size/1e6:.1f} MB")


if __name__ == "__main__":
    for url, dest in TARGETS:
        get(url, dest)
    print("\ndone - now run src/07_sv_null_model.py")
