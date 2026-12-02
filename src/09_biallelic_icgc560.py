"""Biallelic inactivation in ICGC-560: Battenberg copy number at 7q36, LOH, mutation copy number
from VAF and purity, two-hit versus hit+LOH classification.
Run src/09a_extract_icgc560.sh first.
Outputs: results/kmt2c_biallelic_icgc560.csv.

Assembled from the interactive session, cells 160, 162, 163, 164, 165, 166.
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
p = str(ICGC_PURITY_XLSX)

# ---------------------------------------------------------------- cell 160
import zipfile, xml.etree.ElementTree as ET, re, pandas as pd
NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def read_xlsx(path, sheet_idx=0):
    z=zipfile.ZipFile(path)
    shared=[]
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")):
            shared.append("".join(t.text or "" for t in si.iter(NS+"t")))
    sheets=sorted(n for n in z.namelist() if re.match(r"xl/worksheets/sheet\d+\.xml$",n))
    root=ET.fromstring(z.read(sheets[sheet_idx]))
    rows=[]
    for row in root.iter(NS+"row"):
        cells={}
        for c in row.iter(NS+"c"):
            ref=c.get("r"); col=re.match(r"([A-Z]+)",ref).group(1)
            v=c.find(NS+"v"); t=c.get("t")
            if v is None: val=None
            elif t=="s": val=shared[int(v.text)]
            else:
                try: val=float(v.text)
                except: val=v.text
            cells[col]=val
        rows.append(cells)
    cols=sorted({k for r in rows for k in r}, key=lambda s:(len(s),s))
    return pd.DataFrame([{c:r.get(c) for c in cols} for r in rows]), z.namelist()
pur,names=read_xlsx(p)
print("sheets in file:",[n for n in names if "worksheets" in n])
print(pur.shape); print(pur.head(6).to_string())

# ---------------------------------------------------------------- cell 162   (artifact-store reads replaced by res_path during packaging)
s = pd.read_csv("bi/subs_kmt2c.tsv", sep="\t", header=None,
    names=["sample","pos","ref","alt","filter","type","effect","FAZ","FCZ","FGZ","FTZ","RAZ","RCZ","RGZ","RTZ"])
i = pd.read_csv("bi/indels_kmt2c.tsv", sep="\t", header=None,
    names=["sample","pos","ref","alt","filter","type","effect","PU","NU","PR","NR"])
print("subs:", s.shape, "| indels:", i.shape)

# ---------------------------------------------------------------- cell 163
import numpy as np
GS,GE=151832010,152133090
cn=pd.read_csv("bi/kmt2c_cn.csv",header=None,names=["sample","start","end","nMaj","nMin"])
cn["ov"]=np.minimum(cn.end,GE)-np.maximum(cn.start,GS)+1
cn=cn[cn.ov>0]
# dominant segment per sample = largest overlap with the gene
dom=cn.sort_values("ov",ascending=False).drop_duplicates("sample").set_index("sample")
dom["ntot"]=dom.nMaj+dom.nMin
frac=cn.groupby("sample").ov.sum()/(GE-GS+1)
print("samples with CN at KMT2C:",len(dom),"| median gene coverage by segments:",round(float(frac.median()),3))
print("segments per sample:",cn.groupby('sample').size().value_counts().to_dict())
pur=pd.read_csv("{LOCAL}/breast ICGC/CopyNumber/samplePloidy2.csv",
                header=None,names=["sample","ploidy","purity","method"])
pur["method"]=pur.method.str.strip()
print("purity table:",pur.shape,"| methods:",pur.method.value_counts().to_dict())
TRUNC={"nonsense","frameshift","ess splice"}
s2=s[s["filter"]=="PASS"].copy(); i2=i[i["filter"]=="PASS"].copy()
s2["cls"]=s2.effect; i2["cls"]=i2.effect
hits=pd.concat([s2[["sample","pos","cls"]],i2[["sample","pos","cls"]]],ignore_index=True)
hits=hits[hits.cls.isin(TRUNC|{"missense"})]
print("\nKMT2C coding hits:",hits.cls.value_counts().to_dict())
print("samples with >=1 truncating hit:",hits[hits.cls.isin(TRUNC)].sample_.nunique() if False else hits[hits.cls.isin(TRUNC)]["sample"].nunique())

# ---------------------------------------------------------------- cell 164
BASE={"A":("FAZ","RAZ"),"C":("FCZ","RCZ"),"G":("FGZ","RGZ"),"T":("FTZ","RTZ")}
cols=["FAZ","FCZ","FGZ","FTZ","RAZ","RCZ","RGZ","RTZ"]
s2["depth"]=s2[cols].sum(axis=1)
s2["alt_ct"]=[r[BASE[a][0]]+r[BASE[a][1]] if a in BASE else np.nan for a,(_,r) in zip(s2.alt,s2.iterrows())]
s2["vaf"]=s2.alt_ct/s2.depth
H=hits.merge(dom[["nMaj","nMin","ntot"]],left_on="sample",right_index=True,how="left") \
      .merge(pur[["sample","purity","ploidy","method"]],on="sample",how="left")
H=H.merge(s2[["sample","pos","vaf","depth"]],on=["sample","pos"],how="left")
H["mut_cn"]=H.vaf*(H.purity*H.ntot+2*(1-H.purity))/H.purity
per=H.groupby("sample").agg(n_trunc=("cls",lambda c:sum(x in TRUNC for x in c)),
                            n_mis=("cls",lambda c:sum(x=="missense" for x in c)),
                            nMaj=("nMaj","first"),nMin=("nMin","first"),ntot=("ntot","first"),
                            purity=("purity","first"),max_mut_cn=("mut_cn","max")).reset_index()
per["n_hits"]=per.n_trunc+per.n_mis
def classify(r,require_trunc=True):
    if pd.isna(r.ntot): return "CN unavailable"
    if r.ntot==0: return "biallelic: homozygous deletion"
    n = r.n_trunc if require_trunc else r.n_hits
    if n>=2: return "biallelic: two somatic hits"
    if n==1 and r.nMin==0: return "biallelic: hit + LOH"
    if n==1: return "monoallelic (one hit, no LOH)"
    return "no qualifying hit"
per["call_trunc"]=per.apply(lambda r:classify(r,True),axis=1)
per["call_any"]=per.apply(lambda r:classify(r,False),axis=1)
print("samples with >=1 coding hit:",len(per))
print("\n--- truncating hits only ---"); print(per[per.n_trunc>0].call_trunc.value_counts().to_string())
print("\n--- any coding hit (truncating or missense) ---"); print(per.call_any.value_counts().to_string())

# ---------------------------------------------------------------- cell 165
from scipy.stats import fisher_exact
coh=set(pur["sample"])
cnc=dom[dom.index.isin(coh)].copy()
mut_tr=set(per.loc[per.n_trunc>0,"sample"]); mut_any=set(per.loc[per.n_hits>0,"sample"])
cnc["loh"]=(cnc.nMin==0)
print("cohort samples with CN at KMT2C:",len(cnc),"| LOH (minor CN = 0) overall:",
      f"{cnc.loh.sum()}/{len(cnc)} = {100*cnc.loh.mean():.1f}%")
for lab,mset in [("truncating-mutant",mut_tr),("any-coding-mutant",mut_any)]:
    a=cnc[cnc.index.isin(mset)]; b=cnc[~cnc.index.isin(mset)]
    tbl=[[int(a.loh.sum()),int((~a.loh).sum())],[int(b.loh.sum()),int((~b.loh).sum())]]
    orr,pv=fisher_exact(tbl)
    print(f"  {lab}: LOH {tbl[0][0]}/{sum(tbl[0])} ({100*tbl[0][0]/sum(tbl[0]):.0f}%) vs "
          f"non-mutant {tbl[1][0]}/{sum(tbl[1])} ({100*tbl[1][0]/sum(tbl[1]):.0f}%) | OR {orr:.2f}, Fisher p = {pv:.3f}")
hl=per[(per.call_trunc=="biallelic: hit + LOH")]
print("\nhit+LOH samples — purity, CN and mutation copy number:")
print(hl[["sample","n_trunc","nMaj","nMin","purity","max_mut_cn"]].round(2).to_string(index=False))

# ---------------------------------------------------------------- cell 166
lam=32/560.0
from scipy.stats import poisson
exp2=560*(1-poisson.cdf(1,lam))
exp_loh=29*cnc.loh.mean()
print(f"expected samples with >=2 truncating hits under a uniform Poisson model: {exp2:.1f} (observed 2)")
print(f"expected 'hit + LOH' among 29 truncating-mutant samples at background LOH rate: {exp_loh:.1f} (observed 8)")
def tier(r):
    if pd.isna(r.ntot): return "CN unavailable"
    if r.ntot==0: return "homozygous deletion"
    if r.n_trunc>=2: return "two somatic truncating hits"
    if r.n_trunc==1 and r.nMin==0 and r.nMaj==1: return "hit + LOH, single retained copy"
    if r.n_trunc==1 and r.nMin==0 and r.nMaj>=2: return "hit + LOH, multiple retained copies"
    if r.n_trunc==1: return "one hit, no LOH"
    return "no truncating hit"
per["tier"]=per.apply(tier,axis=1)
tt=per[per.n_trunc>0].tier.value_counts()
print("\nTruncating-mutant samples (n=30) by tier:"); print(tt.to_string())
strict=int(tt.get("two somatic truncating hits",0)+tt.get("hit + LOH, single retained copy",0)+tt.get("homozygous deletion",0))
literal=strict+int(tt.get("hit + LOH, multiple retained copies",0))
ev=30-int(tt.get("CN unavailable",0))
print(f"\nstrict biallelic (no wild-type copy left): {strict}/{ev} = {100*strict/ev:.0f}%")
print(f"literal biallelic (2 hits or any LOH):     {literal}/{ev} = {100*literal/ev:.0f}%")
per.to_csv(str(RESULTS / "kmt2c_biallelic_icgc560.csv"),index=False)

# ---- hand state to later stages
save_state("09", pick(["tt"], globals()))
