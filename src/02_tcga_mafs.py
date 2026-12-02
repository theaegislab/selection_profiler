"""Download the 10,640 open-access TCGA ensemble MAFs from the GDC (~820 MB) and concatenate
them into 2,570,542 mutations over 33 projects and 10,549 tumours.
Outputs: work/maf.pkl, work/handoff/kmt2c_mutations.pkl.

Assembled from the interactive session, cells 13, 14, 16, 21, 22, 24, 25.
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


# ---------------------------------------------------------------- cell 13
import requests, pandas as pd, json, os
G="https://api.gdc.cancer.gov"
flt={"op":"and","content":[
  {"op":"in","content":{"field":"data_type","value":["Masked Somatic Mutation"]}},
  {"op":"in","content":{"field":"access","value":["open"]}},
  {"op":"in","content":{"field":"cases.project.program.name","value":["TCGA"]}}]}
r=requests.get(G+"/files",params={"filters":json.dumps(flt),"size":"200",
    "fields":"file_id,file_name,file_size,cases.project.project_id,experimental_strategy,analysis.workflow_type",
    "format":"json"},timeout=120)
j=r.json()["data"]
print(r.status_code, j["pagination"]["total"])
rows=[{"file_id":h["file_id"],"file_name":h["file_name"],"size_mb":round(h["file_size"]/1e6,1),
       "wf":h.get("analysis",{}).get("workflow_type")} for h in j["hits"]]
mf=pd.DataFrame(rows); print(mf.wf.value_counts().to_dict()); print(mf.size_mb.sum())
print(mf.head(4).to_string())

# ---------------------------------------------------------------- cell 14
f2={"op":"and","content":[
 {"op":"in","content":{"field":"ssms.consequence.transcript.gene.symbol","value":["KMT2C"]}},
 {"op":"in","content":{"field":"case.project.program.name","value":["TCGA"]}}]}
r=requests.get(G+"/ssm_occurrences",params={"filters":json.dumps(f2),"size":"3",
  "fields":",".join(["ssm.ssm_id","ssm.chromosome","ssm.start_position","ssm.reference_allele",
   "ssm.tumor_allele","ssm.mutation_subtype","ssm.genomic_dna_change",
   "ssm.consequence.transcript.consequence_type","ssm.consequence.transcript.transcript_id",
   "ssm.consequence.transcript.is_canonical","ssm.consequence.transcript.gene.symbol",
   "case.project.project_id","case.case_id"]),"format":"json"},timeout=180)
print(r.status_code)
d=r.json()["data"]; print("total occurrences:",d["pagination"]["total"])
print(json.dumps(d["hits"][0],indent=1)[:1500])

# ---------------------------------------------------------------- cell 16
import time
# pull full file manifest for TCGA ensemble MAFs
allf=[]
for frm in range(0,11000,1000):
    rr=requests.get(G+"/files",params={"filters":json.dumps(flt),"size":"1000","from":str(frm),
        "fields":"file_id,file_size,cases.project.project_id","format":"json"},timeout=180)
    hits=rr.json()["data"]["hits"]
    if not hits: break
    for h in hits:
        allf.append({"file_id":h["file_id"],"size":h["file_size"],
                     "project":h["cases"][0]["project"]["project_id"] if h.get("cases") else None})
man=pd.DataFrame(allf).drop_duplicates("file_id")
print(len(man), round(man["size"].sum()/1e6,1),"MB", man.project.nunique())
man.to_csv("gdc_maf_manifest.csv",index=False)
t=time.time()
rb=requests.post(G+"/data",json={"ids":man.file_id.head(100).tolist()},timeout=600)
print("bundle100:",rb.status_code, round(len(rb.content)/1e6,2),"MB", round(time.time()-t,1),"s")
open("bundle_test.tar.gz","wb").write(rb.content)

# ---------------------------------------------------------------- cell 21
import os, tarfile, gzip, io, requests, pandas as pd, json
from concurrent.futures import ThreadPoolExecutor
os.makedirs("maf_parts",exist_ok=True)
man=pd.read_csv("gdc_maf_manifest.csv")
proj=dict(zip(man.file_id,man.project))
KEEP=["Hugo_Symbol","Gene","Chromosome","Start_Position","Reference_Allele","Tumor_Seq_Allele2",
      "Variant_Classification","Variant_Type","Tumor_Sample_Barcode","HGVSp_Short","Transcript_ID",
      "One_Consequence","CONTEXT","MANE","t_depth","t_alt_count"]
ids=man.file_id.tolist(); BS=400
batches=[ids[i:i+BS] for i in range(0,len(ids),BS)]

def run(k):
    out=f"maf_parts/part_{k:03d}.csv.gz"
    if os.path.exists(out): return out
    for attempt in range(3):
        try:
            rb=requests.post("https://api.gdc.cancer.gov/data",json={"ids":batches[k]},timeout=1800)
            if rb.status_code!=200: raise RuntimeError(rb.status_code)
            tf=tarfile.open(fileobj=io.BytesIO(rb.content))
            frames=[]
            for m in tf.getmembers():
                if not m.name.endswith(".maf.gz"): continue
                fid=m.name.split("/")[0]
                txt=gzip.decompress(tf.extractfile(m).read()).decode()
                ls=[l for l in txt.split("\n") if l and not l.startswith("#")]
                if len(ls)<2: continue
                d=pd.read_csv(io.StringIO("\n".join(ls)),sep="\t",low_memory=False,usecols=lambda c:c in KEEP)
                d["project"]=proj.get(fid); d["file_id"]=fid
                frames.append(d)
            pd.concat(frames,ignore_index=True).to_csv(out,index=False)
            return out
        except Exception as e:
            if attempt==2: return f"FAIL {k} {e}"
with ThreadPoolExecutor(4) as ex:
    res=list(ex.map(run,range(len(batches))))
print(sum(1 for r in res if str(r).startswith("FAIL")),"failures of",len(batches))
print(sum(os.path.getsize(p) for p in res if not str(p).startswith("FAIL"))/1e6,"MB parts")

# ---------------------------------------------------------------- cell 22
import pandas as pd, glob, numpy as np
parts=sorted(glob.glob("maf_parts/part_*.csv.gz"))
maf=pd.concat([pd.read_csv(p,low_memory=False) for p in parts],ignore_index=True)
print(maf.shape, maf.project.nunique(), maf.Tumor_Sample_Barcode.nunique())
print(maf.Variant_Classification.value_counts().to_dict())
maf.to_pickle("tcga_maf.pkl")

# ---------------------------------------------------------------- cell 24
km=maf[maf.Hugo_Symbol=="KMT2C"].copy()
print("KMT2C rows:",len(km), "| canonical tx:", km.Transcript_ID.value_counts().head(3).to_dict())
print(km.Variant_Classification.value_counts().to_dict())
print("MANE:",km.MANE.value_counts(dropna=False).head(3).to_dict())
# per-project sample counts (denominators) and burden
samp=maf.groupby(["project","Tumor_Sample_Barcode"]).size().rename("n_mut").reset_index()
print("samples per project head:"); print(samp.groupby("project").size().sort_values(ascending=False).head(5).to_dict())
print("BRCA samples:", (samp.project=="TCGA-BRCA").sum())
print("KMT2C in BRCA:", km[km.project=="TCGA-BRCA"].Variant_Classification.value_counts().to_dict())

# ---------------------------------------------------------------- cell 25
sil=maf[maf.Variant_Classification=="Silent"].groupby("project").size().sort_values(ascending=False)
print(sil.head(8).to_dict()); print("min/median silent per project:", sil.min(), int(sil.median()))
print("BRCA silent total:", sil.get("TCGA-BRCA"))
print("CONTEXT example:", maf.CONTEXT.dropna().iloc[0], "| len", len(str(maf.CONTEXT.dropna().iloc[0])))
print("SNP frac:", (maf.Variant_Type=="SNP").mean().round(3))
km.to_pickle("kmt2c_mutations.pkl")

# ---- hand state to later stages
maf.to_pickle("maf.pkl")
km.to_pickle("handoff/kmt2c_mutations.pkl")
