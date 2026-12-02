"""Are in-frame indels missense-equivalent? Length, recurrence and domain overlap of every
in-frame KMT2C indel in TCGA and ICGC-560.
Outputs: results/kmt2c_inframe_indels.csv.

Assembled from the interactive session, cells 123, 124, 125.
"""
import os, sys, json, re, pickle
_SRC = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _SRC); sys.path.insert(0, os.path.dirname(_SRC))
import numpy as np
import pandas as pd
import requests
from config import *                                   # noqa: F401,F403
from _helpers import (pois_ci, exc, binom_ci, save_state, load_state,  # noqa: F401
                      pick, res_path)
os.chdir(WORK)                                         # intermediates live under work/
os.makedirs("handoff", exist_ok=True)


# ---- inputs produced by earlier stages
IF = IF_MAF

# ---------------------------------------------------------------- cell 123   (first 18 lines only; the remainder errored and was superseded below)
s38=pd.read_pickle("kmt2c_sites_grch38.pkl")
cds=s38.drop_duplicates("cds_i").sort_values("cds_i").ref_cds.values
CDS="".join(cds)
std={'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V','TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R','AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
prot="".join(std[CDS[i:i+3]] for i in range(0,len(CDS),3))
for pos,lab in [(1097,"E1097 (recurrent 3x)"),(308,"Y308"),(664,"Q664"),(4239,"S4239")]:
    aa=prot[pos-11:pos+10]; nt=CDS[(pos-4)*3:(pos+3)*3]
    print(f"{lab:24s} aa {pos-10}-{pos+9}: {aa}  | nt around codon: {nt}")
print("\nresidue at 1097:",prot[1096],"| local E-run length:",
      len(re.match(r'E*', prot[1096:]).group(0)) + len(re.match(r'E*', prot[:1097][::-1]).group(0)) - 1)
# WGS in-frame coding indels
cols=["sample","chrom","pos","ref","alt","filter","gene","type","effect"]
cdsset=set(int(p) for p in s38.gpos.unique())  # GRCh38 - need GRCh37 for WGS
s37=pd.read_pickle("kmt2c_sites.pkl"); cds37=set(int(p) for p in s37.gpos.unique())
for nm,f in [("ICGC-560","wgs/icgc560_indels.window.tsv"),("SCAN-B","wgs/scanb_indels.window.tsv")]:
    d=pd.read_csv(f,sep="\t",names=cols,dtype={"chrom":str,"pos":int})
    d=d[d["filter"]=="PASS"].copy()
    d["ilen"]=[abs(len(str(r).replace("-",""))-len(str(a).replace("-",""))) for r,a in zip(d.ref,d.alt)]

# ---------------------------------------------------------------- cell 124
for nm,f in [("ICGC-560","wgs/icgc560_indels.window.tsv"),("SCAN-B","wgs/scanb_indels.window.tsv")]:
    d=pd.read_csv(f,sep="\t",names=cols,dtype={"chrom":str,"pos":int})
    d=d[d["filter"]=="PASS"].copy()
    d["ilen"]=[abs(len(str(r).replace("-",""))-len(str(a).replace("-",""))) for r,a in zip(d.ref,d.alt)]
    incds=np.array([p in cds37 for p in d.pos])
    c=d[incds & (d.ilen.values>0)]
    inf=c[c.ilen%3==0]
    print(f"{nm}: coding indels {len(c)} | in-frame {len(inf)} | frameshift {len(c)-len(inf)}")
    if len(inf): print(inf[["sample","pos","ref","alt","ilen","effect"]].to_string(index=False))
print("\nPHD-type 7 spans aa 1084-1139; E1097 lies inside it. PHD-type 1 spans 283-331; Y308 lies inside it.")
inside=[("Y308",308),("E1097",1097),("E1097",1097),("E1097",1097),("E1165",1165),("Q664",664),
        ("Q1787",1787),("E3050",3050),("A3763",3763),("S4239",4239)]
doms=[(283,331),(341,391),(344,389),(388,438),(464,520),(957,1010),(1007,1057),(1084,1139),
      (4399,4439),(4460,4507),(436,489),(4545,4605),(4606,4691),(4771,4887),(4895,4911)]
n_in=sum(any(s<=p<=e for s,e in doms) for _,p in inside)
print(f"TCGA in-frame indels inside an annotated domain/zinc finger: {n_in} of {len(inside)}")
print(f"fraction of protein covered by those features: {sum(e-s+1 for s,e in set(doms))/4911:.1%}")

# ---------------------------------------------------------------- cell 125
def dom_of(p):
    named={(283,331):"PHD-1",(341,391):"PHD-2",(344,389):"RING",(388,438):"PHD-3",(436,489):"DHHC",
           (464,520):"PHD-4",(957,1010):"PHD-5",(1007,1057):"PHD-6",(1084,1139):"PHD-7",
           (4399,4439):"pre-PHD-2",(4460,4507):"PHD-8",(4545,4605):"FYRN",(4606,4691):"FYRC",
           (4771,4887):"SET",(4895,4911):"post-SET"}
    return ";".join(n for (s,e),n in named.items() if s<=p<=e) or "-"
T=IF[["project","Variant_Classification","HGVSp_Short","nt"]].copy()
T["codons"]=(T.nt//3).astype(int)
T["aa_pos"]=[int(re.search(r'(\d+)',h).group(1)) for h in T.HGVSp_Short]
T["domain"]=[dom_of(p) for p in T.aa_pos]
T["dataset"]="TCGA"
extra=pd.DataFrame([{"project":"ICGC-560","Variant_Classification":"In_Frame_Del","HGVSp_Short":"18 bp del (6 codons)",
                     "nt":18,"codons":6,"aa_pos":np.nan,"domain":"not mapped","dataset":"ICGC-560 WGS"}])
T=pd.concat([T,extra],ignore_index=True)
T.to_csv(str(RESULTS / "kmt2c_inframe_indels.csv"),index=False)
print(T.to_string(index=False))
from scipy.stats import binomtest
bt=binomtest(4,10,0.171,alternative="greater")
print(f"\n4/10 TCGA in-frame indels in domains covering 17.1% of protein; one-sided binomial p = {bt.pvalue:.3f}")

# ---- hand state to later stages
save_state("08", pick(["cds37","cols"], globals()))
