"""Biallelic inactivation in TCGA: download ASCAT allele-specific copy-number segments, intersect
with KMT2C, and repeat the two-tier classification pan-cancer and in BRCA.
Outputs: results/kmt2c_biallelic_tcga.csv.

Assembled from the interactive session, cells 173, 174, 175, 178, 179, 185, 186, 187, 188, 190, 191, 192, 193, 194.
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


# ---------------------------------------------------------------- cell 173
import requests, json, pandas as pd
G="https://api.gdc.cancer.gov"
flt={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.program.name","value":["TCGA"]}},
 {"op":"in","content":{"field":"data_category","value":["Copy Number Variation"]}},
 {"op":"in","content":{"field":"access","value":["open"]}}]}
r=requests.get(G+"/files",params={"filters":json.dumps(flt),"size":"0",
    "facets":"data_type,analysis.workflow_type,experimental_strategy","format":"json"},timeout=180)
f=r.json()["data"]["aggregations"]
for k in ["data_type","analysis.workflow_type","experimental_strategy"]:
    print(f"--- {k} ---")
    for b in f[k]["buckets"][:8]: print(f"   {b['doc_count']:>7}  {b['key']}")

# ---------------------------------------------------------------- cell 174
f2={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-BRCA"]}},
 {"op":"in","content":{"field":"data_type","value":["Allele-specific Copy Number Segment"]}},
 {"op":"in","content":{"field":"access","value":["open"]}}]}
r=requests.get(G+"/files",params={"filters":json.dumps(f2),"size":"3",
   "fields":"file_id,file_name,file_size,analysis.workflow_type,cases.samples.submitter_id,cases.samples.sample_type",
   "format":"json"},timeout=180)
j=r.json()["data"]; print("BRCA allele-specific files:",j["pagination"]["total"])
for h in j["hits"]: print(" ",h["file_name"],h["file_size"],h.get("analysis",{}).get("workflow_type"))
fid=j["hits"][0]["file_id"]
txt=requests.get(G+"/data/"+fid,timeout=180).text
print("\n--- head ---"); print("\n".join(txt.split("\n")[:4]))

# ---------------------------------------------------------------- cell 175
sites38=pd.read_pickle(res_path("kmt2c_sites_grch38.pkl"))
G38S,G38E=int(sites38.gpos.min()),int(sites38.gpos.max())
print("KMT2C CDS span GRCh38: chr7",G38S,"-",G38E)
km=pd.read_pickle(res_path("kmt2c_mutations.pkl"))
print("KMT2C MAF rows:",len(km),"| BRCA:",int((km.project=='TCGA-BRCA').sum()))
man=[]
for frm in range(0,3000,500):
    rr=requests.get(G+"/files",params={"filters":json.dumps(f2),"size":"500","from":str(frm),
        "fields":"file_id,file_size,analysis.workflow_type,cases.samples.submitter_id,cases.samples.sample_type",
        "format":"json"},timeout=300)
    hits=rr.json()["data"]["hits"]
    if not hits: break
    for h in hits:
        smp=h.get("cases",[{}])[0].get("samples",[{}])[0]
        man.append({"file_id":h["file_id"],"wf":h.get("analysis",{}).get("workflow_type"),
                    "sample":smp.get("submitter_id"),"stype":smp.get("sample_type")})
M=pd.DataFrame(man).drop_duplicates("file_id")
print("manifest:",len(M),"| sample types:",M.stype.value_counts().to_dict())
M=M[M.stype=="Primary Tumor"].copy()
M["pref"]=(M.wf=="ASCAT3").astype(int)
M=M.sort_values("pref",ascending=False).drop_duplicates("sample")
print("primary-tumour samples, one file each:",len(M),"| workflow:",M.wf.value_counts().to_dict())
M.to_csv("brca_ascat_manifest.csv",index=False)

# ---------------------------------------------------------------- cell 178
import requests, json, pandas as pd, os, io, tarfile, gzip
from concurrent.futures import ThreadPoolExecutor
G="https://api.gdc.cancer.gov"
flt={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.program.name","value":["TCGA"]}},
 {"op":"in","content":{"field":"data_type","value":["Allele-specific Copy Number Segment"]}},
 {"op":"in","content":{"field":"access","value":["open"]}}]}
rows=[]
for frm in range(0,30000,500):
    rr=requests.get(G+"/files",params={"filters":json.dumps(flt),"size":"500","from":str(frm),
        "fields":"file_id,analysis.workflow_type,cases.project.project_id,cases.samples.submitter_id,cases.samples.sample_type",
        "format":"json"},timeout=600)
    hits=rr.json()["data"]["hits"]
    if not hits: break
    for h in hits:
        proj=h["cases"][0]["project"]["project_id"]
        tum=[s for s in h["cases"][0].get("samples",[]) if "Tumor" in str(s.get("sample_type")) or "Metastatic" in str(s.get("sample_type"))]
        if not tum: continue
        rows.append({"file_id":h["file_id"],"wf":h.get("analysis",{}).get("workflow_type"),
                     "project":proj,"sample":tum[0]["submitter_id"],"stype":tum[0]["sample_type"]})
M=pd.DataFrame(rows).drop_duplicates("file_id")
M=M[M.stype=="Primary Tumor"].copy()
M["pref"]=M.wf.map({"ASCAT3":2,"ASCAT2":1}).fillna(0)
M=M.sort_values("pref",ascending=False).drop_duplicates("sample")
M.to_csv("tcga_ascat_manifest.csv",index=False)
os.makedirs("ascat",exist_ok=True)
ids=M.file_id.tolist(); BS=400
batches=[ids[i:i+BS] for i in range(0,len(ids),BS)]
def run(k):
    out=f"ascat/part_{k:03d}.csv.gz"
    if os.path.exists(out): return out
    for a in range(3):
        try:
            rb=requests.post(G+"/data",json={"ids":batches[k]},timeout=1800)
            if rb.status_code!=200: raise RuntimeError(rb.status_code)
            tf=tarfile.open(fileobj=io.BytesIO(rb.content)); fr=[]
            for m in tf.getmembers():
                if not m.name.endswith(".txt"): continue
                d=pd.read_csv(io.BytesIO(tf.extractfile(m).read()),sep="\t")
                d=d[(d.Chromosome=="chr7")]
                if len(d): fr.append(d)
            if fr: pd.concat(fr,ignore_index=True).to_csv(out,index=False)
            else: pd.DataFrame(columns=["GDC_Aliquot"]).to_csv(out,index=False)
            return out
        except Exception as e:
            if a==2: return f"FAIL {k} {e}"
with ThreadPoolExecutor(4) as ex: res=list(ex.map(run,range(len(batches))))
print("manifest samples:",len(M),"| projects:",M.project.nunique(),"| batches:",len(batches),
      "| failures:",sum(1 for r in res if str(r).startswith("FAIL")))

# ---------------------------------------------------------------- cell 179
import requests, pandas as pd, io, tarfile, json, os
M=pd.read_csv("tcga_ascat_manifest.csv")
print("manifest:",len(M),"| files present:",len(os.listdir("ascat")) if os.path.exists("ascat") else 0)
ids=M.file_id.head(5).tolist()
rb=requests.post("https://api.gdc.cancer.gov/data",json={"ids":ids},timeout=600)
print("status",rb.status_code,"| bytes",len(rb.content),"| ctype",rb.headers.get("Content-Type"))
try:
    tf=tarfile.open(fileobj=io.BytesIO(rb.content))
    names=[m.name for m in tf.getmembers()]
    print("members:",len(names),names[:3])
    m=[x for x in tf.getmembers() if x.name.endswith(".txt")][0]
    raw=tf.extractfile(m).read()
    d=pd.read_csv(io.BytesIO(raw),sep="\t")
    print("parsed:",d.shape,list(d.columns)[:7])
except Exception as e:
    print("ERR",type(e).__name__,str(e)[:300]); print(rb.content[:200])

# ---------------------------------------------------------------- cell 185
import requests, pandas as pd, os, io, tarfile
from concurrent.futures import ThreadPoolExecutor
G="https://api.gdc.cancer.gov"
M=pd.read_csv(res_path("tcga_ascat_manifest.csv"))
os.makedirs("ascat",exist_ok=True)
ids=M.file_id.tolist(); BS=400
batches=[ids[i:i+BS] for i in range(0,len(ids),BS)]
def run(k):
    out=f"ascat/part_{k:03d}.csv.gz"
    if os.path.exists(out): return out
    for a in range(3):
        try:
            rb=requests.post(G+"/data",json={"ids":batches[k]},timeout=1800)
            if rb.status_code!=200: raise RuntimeError(f"http {rb.status_code}")
            tf=tarfile.open(fileobj=io.BytesIO(rb.content)); fr=[]
            for m in tf.getmembers():
                if not m.name.endswith(".seg.txt"): continue
                d=pd.read_csv(io.BytesIO(tf.extractfile(m).read()),sep="\t")
                if "Chromosome" not in d.columns: continue
                d=d[d.Chromosome=="chr7"]
                if len(d): fr.append(d)
            (pd.concat(fr,ignore_index=True) if fr else pd.DataFrame()).to_csv(out,index=False)
            return out
        except Exception as e:
            if a==2: return f"FAIL {k} {type(e).__name__} {e}"
with ThreadPoolExecutor(4) as ex: res=list(ex.map(run,range(len(batches))))
fails=[r for r in res if str(r).startswith("FAIL")]
good=[r for r in res if not str(r).startswith("FAIL")]
seg=pd.concat([pd.read_csv(p) for p in good if os.path.getsize(p)>50],ignore_index=True)
seg.to_pickle("ascat_chr7.pkl")
print("batches",len(batches),"| failures",len(fails),fails[:2])
print("chr7 segments",seg.shape,"| aliquots",seg.GDC_Aliquot.nunique())

# ---------------------------------------------------------------- cell 186
import requests, pandas as pd, os, io, tarfile, time
from concurrent.futures import ThreadPoolExecutor
G="https://api.gdc.cancer.gov"
M=pd.read_csv(res_path("tcga_ascat_manifest.csv"))
ids=M.file_id.tolist(); BS=400
batches=[ids[i:i+BS] for i in range(0,len(ids),BS)]
missing=[k for k in range(len(batches)) if not os.path.exists(f"ascat/part_{k:03d}.csv.gz")]
print("missing batches:",missing)
def run(k,sub=200):
    out=f"ascat/part_{k:03d}.csv.gz"; fr=[]
    for chunk in [batches[k][i:i+sub] for i in range(0,len(batches[k]),sub)]:
        for a in range(4):
            try:
                rb=requests.post(G+"/data",json={"ids":chunk},timeout=1800)
                if rb.status_code!=200: raise RuntimeError(f"http {rb.status_code}")
                tf=tarfile.open(fileobj=io.BytesIO(rb.content))
                for m in tf.getmembers():
                    if not m.name.endswith(".seg.txt"): continue
                    d=pd.read_csv(io.BytesIO(tf.extractfile(m).read()),sep="\t")
                    if "Chromosome" not in d.columns: continue
                    d=d[d.Chromosome=="chr7"]
                    if len(d): fr.append(d)
                break
            except Exception as e:
                if a==3: return f"FAIL {k} {e}"
                time.sleep(10)
    (pd.concat(fr,ignore_index=True) if fr else pd.DataFrame()).to_csv(out,index=False)
    return out
with ThreadPoolExecutor(3) as ex: r2=list(ex.map(run,missing))
print("retry:",[str(x)[:40] for x in r2])
good=[f"ascat/{f}" for f in sorted(os.listdir("ascat")) if f.endswith(".csv.gz")]
seg=pd.concat([pd.read_csv(p) for p in good if os.path.getsize(p)>50],ignore_index=True)
seg.to_pickle("ascat_chr7.pkl")
print("chr7 segments:",seg.shape,"| aliquots:",seg.GDC_Aliquot.nunique(),"| of manifest:",len(M))

# ---------------------------------------------------------------- cell 187
import numpy as np
GS,GE=152136832,152435786   # KMT2C CDS span, GRCh38
seg=pd.read_pickle("ascat_chr7.pkl")
M=pd.read_csv(res_path("tcga_ascat_manifest.csv"))
ali2samp=dict(zip(M.file_id,M["sample"]))
# aliquot id in seg == the GDC_Aliquot uuid; map via file -> sample requires file_id. Use filename? check overlap
print("seg aliquot example:",seg.GDC_Aliquot.iloc[0])
print("manifest file_id example:",M.file_id.iloc[0])
print("direct overlap:",len(set(seg.GDC_Aliquot)&set(M.file_id)))

# ---------------------------------------------------------------- cell 188
import json
from concurrent.futures import ThreadPoolExecutor
flt={"op":"and","content":[
 {"op":"in","content":{"field":"cases.project.program.name","value":["TCGA"]}},
 {"op":"in","content":{"field":"data_type","value":["Allele-specific Copy Number Segment"]}},
 {"op":"in","content":{"field":"access","value":["open"]}}]}
def page(frm):
    for a in range(3):
        try:
            r=requests.get(G+"/files",params={"filters":json.dumps(flt),"size":"500","from":str(frm),
                "fields":"file_id,file_name","format":"json"},timeout=300)
            return r.json()["data"]["hits"]
        except Exception: time.sleep(3)
    return []
with ThreadPoolExecutor(6) as ex:
    pages=list(ex.map(page,range(0,23500,500)))
fn=pd.DataFrame([h for p in pages for h in p]).drop_duplicates("file_id")
fn["aliquot"]=fn.file_name.str.split(".").str[1]
mm=M.merge(fn[["file_id","aliquot"]],on="file_id",how="left")
print("manifest rows:",len(mm),"| aliquot resolved:",mm.aliquot.notna().sum())
print("seg aliquots matched to manifest:",len(set(seg.GDC_Aliquot)&set(mm.aliquot.dropna())))
mm.to_csv("tcga_ascat_manifest_aliq.csv",index=False)

# ---------------------------------------------------------------- cell 190
pur=pd.read_csv(res_path("ascat_purity.tsv"),sep="\t",low_memory=False)
key=lambda s: s.str[:15]
mm=pd.read_csv("tcga_ascat_manifest_aliq.csv"); mm["key"]=key(mm["sample"].astype(str))
pur["key"]=key(pur.barcodeTumour.astype(str)); km["key"]=key(km.Tumor_Sample_Barcode.astype(str))
s7=seg.merge(mm[["aliquot","key","project"]],left_on="GDC_Aliquot",right_on="aliquot",how="inner")
s7["ov"]=np.minimum(s7.End,GE)-np.maximum(s7.Start,GS)+1
s7=s7[s7.ov>0]
dom=s7.sort_values("ov",ascending=False).drop_duplicates("key").set_index("key")
pq=pur[pur.QC=="Pass"].drop_duplicates("key").set_index("key")
print("samples with CN over KMT2C CDS:",len(dom),"| QC-pass purity:",len(pq),
      "| CN∩purity:",len(set(dom.index)&set(pq.index)),"| CN∩MAF:",len(set(dom.index)&set(km.key)))
print("CN cols:",[c for c in dom.columns if "Copy" in c])
print("segments per sample over the CDS:",s7.groupby('key').size().value_counts().head(3).to_dict())

# ---------------------------------------------------------------- cell 191
from scipy.stats import fisher_exact, poisson
TRUNC={"Nonsense_Mutation","Frame_Shift_Del","Frame_Shift_Ins","Splice_Site"}
k=km[km.Variant_Classification.isin(TRUNC|{"Missense_Mutation"})].copy()
k["is_tr"]=k.Variant_Classification.isin(TRUNC)
k["vaf"]=k.t_alt_count/k.t_depth
agg=k.groupby("key").agg(project=("project","first"),n_trunc=("is_tr","sum"),
                         n_hits=("is_tr","size"),max_vaf=("vaf","max")).reset_index()
agg["n_mis"]=agg.n_hits-agg.n_trunc
A=agg.merge(dom[["Major_Copy_Number","Minor_Copy_Number","Copy_Number"]],left_on="key",right_index=True,how="left") \
     .merge(pq[["purity","ploidy","cancer_type"]],left_on="key",right_index=True,how="left")
A=A.rename(columns={"Major_Copy_Number":"nMaj","Minor_Copy_Number":"nMin","Copy_Number":"ntot"})
A["mut_cn"]=A.max_vaf*(A.purity*A.ntot+2*(1-A.purity))/A.purity
def tier(r):
    if pd.isna(r.ntot): return "CN unavailable"
    if r.ntot==0: return "homozygous deletion"
    if r.n_trunc>=2: return "two somatic truncating hits"
    if r.n_trunc==1 and r.nMin==0 and r.nMaj==1: return "hit + LOH, single retained copy"
    if r.n_trunc==1 and r.nMin==0 and r.nMaj>=2: return "hit + LOH, multiple retained copies"
    if r.n_trunc==1: return "one hit, no LOH"
    return "no truncating hit"
A["tier"]=A.apply(tier,axis=1)
A.to_csv(str(RESULTS / "kmt2c_biallelic_tcga.csv"),index=False)
def summarise(sub,label):
    t=sub[sub.n_trunc>0].tier.value_counts()
    ev=int((sub.n_trunc>0).sum())-int(t.get("CN unavailable",0))
    strict=int(t.get("two somatic truncating hits",0)+t.get("hit + LOH, single retained copy",0)+t.get("homozygous deletion",0))
    lit=strict+int(t.get("hit + LOH, multiple retained copies",0))
    print(f"\n=== {label} === truncating-mutant samples: {int((sub.n_trunc>0).sum())} (evaluable {ev})")
    print(t.to_string())
    print(f"strict biallelic (no wild-type copy): {strict}/{ev} = {100*strict/ev:.0f}%")
    print(f"literal biallelic (2 hits or any LOH): {lit}/{ev} = {100*lit/ev:.0f}%")
    return t,ev,strict,lit
pan=summarise(A,"TCGA pan-cancer")
brca=summarise(A[A.project=="TCGA-BRCA"],"TCGA-BRCA")

# ---------------------------------------------------------------- cell 192
fmaf={"op":"and","content":[
 {"op":"in","content":{"field":"data_type","value":["Masked Somatic Mutation"]}},
 {"op":"in","content":{"field":"access","value":["open"]}},
 {"op":"in","content":{"field":"cases.project.program.name","value":["TCGA"]}}]}
def pg(frm):
    for a in range(3):
        try:
            r=requests.get(G+"/files",params={"filters":json.dumps(fmaf),"size":"500","from":str(frm),
              "fields":"file_id,cases.samples.submitter_id,cases.samples.sample_type","format":"json"},timeout=300)
            return r.json()["data"]["hits"]
        except Exception: time.sleep(3)
    return []
with ThreadPoolExecutor(6) as ex: pp=list(ex.map(pg,range(0,11000,500)))
rows=[]
for h in [x for p in pp for x in p]:
    tum=[s for s in h["cases"][0].get("samples",[]) if "Tumor" in str(s.get("sample_type")) or "Metastatic" in str(s.get("sample_type"))]
    if tum: rows.append(tum[0]["submitter_id"])
seqk=set(pd.Series(rows).str[:15])
print("MAF-sequenced tumour samples:",len(rows),"| unique keys:",len(seqk))
print("sequenced ∩ CN:",len(seqk&set(dom.index)))

# ---------------------------------------------------------------- cell 193
base=dom[dom.index.isin(seqk)].copy()
base["loh"]=(base.Minor_Copy_Number==0)
base["proj"]=base["project"]
mut_tr=set(A.loc[A.n_trunc>0,"key"])
def loh_test(sub,label):
    a=sub[sub.index.isin(mut_tr)]; b=sub[~sub.index.isin(mut_tr)]
    tbl=[[int(a.loh.sum()),int((~a.loh).sum())],[int(b.loh.sum()),int((~b.loh).sum())]]
    orr,pv=fisher_exact(tbl)
    print(f"{label}: LOH in mutant {tbl[0][0]}/{sum(tbl[0])} ({100*tbl[0][0]/max(1,sum(tbl[0])):.0f}%) vs "
          f"non-mutant {tbl[1][0]}/{sum(tbl[1])} ({100*tbl[1][0]/sum(tbl[1]):.0f}%) | OR {orr:.2f}, p = {pv:.3g}")
    return tbl,orr,pv
print("evaluable (sequenced ∩ CN):",len(base))
pan_t=loh_test(base,"TCGA pan-cancer")
brca_t=loh_test(base[base.proj=="TCGA-BRCA"],"TCGA-BRCA      ")
# two-hit excess, burden-aware: expected from per-sample KMT2C-truncating probability scaled by that sample's total mutation burden
nh=A.set_index("key").n_trunc
tot_tr=int(nh.sum()); nsamp=len(base)
lam=tot_tr/nsamp
# PACKAGING FIX: two counts live here and an earlier draft of the report conflated them.
#   n_trunc >= 2            - every sample with two or more truncating hits (mutation-level).
#                             This is the set the Poisson comparison and the burden stats below
#                             describe, and it does NOT require copy number.
#   tier == "two somatic truncating hits" - the subset that also has ASCAT copy number, so it
#                             could be tiered; samples without CN fall into "CN unavailable".
# They differ, so both are printed with the difference spelled out.
n_mutlevel = int((nh >= 2).sum())
n_tiered = int((A.tier == "two somatic truncating hits").sum())
n_nocn = int(((A.n_trunc >= 2) & (A.tier == "CN unavailable")).sum())
print(f"\ntwo-or-more truncating hits: {n_mutlevel} samples (mutation-level, no CN needed)"
      f" | uniform-Poisson expectation {nsamp*(1-poisson.cdf(1,lam)):.1f}")
print(f"  of these, {n_tiered} have ASCAT copy number and are tiered 'two somatic truncating hits'; "
      f"{n_nocn} are 'CN unavailable'")
assert n_mutlevel == n_tiered + n_nocn, "two-hit counts do not reconcile"
print("  -> quote the mutation-level count with the Poisson/burden statistics, the tiered count "
      "with the biallelic table")
hyper=A[(A.n_trunc>=2)].project.value_counts()
print(f"projects contributing the {n_mutlevel} mutation-level two-hit samples:",hyper.head(6).to_dict())

# ---------------------------------------------------------------- cell 194
allk=km.groupby("key").size().rename("kmt2c_all")   # every KMT2C MAF row, any class
A2=A.merge(allk,left_on="key",right_index=True,how="left")
two=A2[A2.n_trunc>=2]; one=A2[A2.n_trunc==1]
print("total KMT2C mutations (any class) per sample:")
print(f"  two-truncating-hit samples (n={len(two)}): median {two.kmt2c_all.median():.0f}, "
      f"max {two.kmt2c_all.max():.0f}, mean {two.kmt2c_all.mean():.1f}")
print(f"  one-hit samples (n={len(one)}):            median {one.kmt2c_all.median():.0f}, "
      f"max {one.kmt2c_all.max():.0f}, mean {one.kmt2c_all.mean():.1f}")
lowb=A2[A2.kmt2c_all<=2]
nb=len(set(lowb.key))
obs2=int((lowb.n_trunc>=2).sum())
print(f"\nrestricting to samples with <=2 total KMT2C mutations: {obs2} two-hit samples of {int((lowb.n_trunc>0).sum())} truncating-mutant")
t=lowb[lowb.n_trunc>0].tier.value_counts()
ev=int((lowb.n_trunc>0).sum())-int(t.get("CN unavailable",0))
strict=int(t.get("two somatic truncating hits",0)+t.get("hit + LOH, single retained copy",0)+t.get("homozygous deletion",0))
lit=strict+int(t.get("hit + LOH, multiple retained copies",0))
print(t.to_string())
print(f"strict {strict}/{ev} = {100*strict/ev:.0f}% | literal {lit}/{ev} = {100*lit/ev:.0f}%")

# ---- hand state to later stages
save_state("10", {"A": A})
