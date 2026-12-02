"""Structural-variant breakpoints in KMT2C in the MSK panel cohorts (cBioPortal), against a
gene-span-length null built from Ensembl spans of every panel gene.
Outputs: results/sv_panels.csv.

Assembled from the interactive session, cells 1, 2, 3, 9, 18, 33, 42, 43, 44.
"""
import os, sys, json, re, pickle
_SRC = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _SRC); sys.path.insert(0, os.path.dirname(_SRC))
import numpy as np
import pandas as pd
import requests
from config import *                                   # noqa: F401,F403
from _helpers import (pois_ci, exc, binom_ci, save_state, load_state,  # noqa: F401
                      pick, res_path, require_complete)
os.chdir(WORK)                                         # intermediates live under work/
os.makedirs("handoff", exist_ok=True)


# ---------------------------------------------------------------- cell 1
import requests, json
out={}
for name,url in [("cbioportal","https://www.cbioportal.org/api/cancer-types?pageSize=2"),
                 ("ensembl","https://rest.ensembl.org/lookup/symbol/homo_sapiens/KMT2C?content-type=application/json")]:
    try:
        r=requests.get(url,timeout=30)
        out[name]=(r.status_code,r.text[:200])
    except Exception as e:
        out[name]=("ERR",str(e)[:200])
for k,v in out.items(): print(k,v)

# ---------------------------------------------------------------- cell 2
import requests, pandas as pd, json
S=requests.Session()
B="https://www.cbioportal.org/api"
st=S.get(B+"/studies",params={"projection":"DETAILED","pageSize":2000},timeout=60).json()
df=pd.DataFrame(st)
print(df.shape, [c for c in df.columns])
pan=df[df.studyId.str.contains("pan_can_atlas_2018")]
print("panCanAtlas studies:",len(pan), pan.sequencedSampleCount.sum(), pan.structuralVariantCount.sum())
print(pan[["studyId","sequencedSampleCount","structuralVariantCount","cnaSampleCount"]].head(40).to_string())

# ---------------------------------------------------------------- cell 3
top=df.sort_values("structuralVariantCount",ascending=False)[["studyId","name","sequencedSampleCount","structuralVariantCount","referenceGenome"]].head(15)
print(top.to_string())
br=df[df.cancerTypeId.isin(["brca"])].sort_values("sequencedSampleCount",ascending=False)[["studyId","sequencedSampleCount","structuralVariantCount","referenceGenome"]].head(15)
print(br.to_string())
# test bulk mutation fetch without gene filter
r=S.post(B+"/molecular-profiles/brca_tcga_pan_can_atlas_2018_mutations/mutations/fetch",
         params={"projection":"DETAILED","pageSize":5},
         json={"sampleListId":"brca_tcga_pan_can_atlas_2018_all"},timeout=120)
print("nogene:",r.status_code, r.text[:300])

# ---------------------------------------------------------------- cell 9
import requests, pandas as pd
C=requests.Session(); B="https://www.cbioportal.org/api"
PAN=sorted(df[df.studyId.str.contains("pan_can_atlas_2018")].studyId)
profiles=[s+"_mutations" for s in PAN]
r=C.post(B+"/mutations/fetch",params={"projection":"DETAILED"},
         json={"molecularProfileIds":profiles,"entrezGeneIds":[58508]},timeout=180)
print(r.status_code)
km=pd.DataFrame(r.json())
print(km.shape)
print(sorted(km.columns.tolist()))
print(km.mutationType.value_counts().to_dict())

# ---------------------------------------------------------------- cell 18
import requests, pandas as pd, json
B="https://www.cbioportal.org/api"; C=requests.Session()
studies=["msk_impact_2017","msk_chord_2024","breast_msk_2025","msk_met_2021","msk_impact_50k_2026"]
sv={}
for s in studies:
    pid=s+"_structural_variants"
    try:
        r=C.post(B+"/structural-variant/fetch",json={"molecularProfileIds":[pid]},timeout=900)
        sv[s]=(r.status_code,len(r.json()) if r.status_code==200 else r.text[:200])
        if r.status_code==200:
            pd.DataFrame(r.json()).to_csv(f"sv_{s}.csv.gz",index=False)
    except Exception as e:
        sv[s]=("ERR",str(e)[:150])
# TCGA PanCanAtlas SVs
stx=C.get(B+"/studies",params={"projection":"SUMMARY","pageSize":2000},timeout=120).json()
pan=[d["studyId"] for d in stx if "pan_can_atlas_2018" in d["studyId"]]
try:
    r=C.post(B+"/structural-variant/fetch",json={"molecularProfileIds":[p+"_structural_variants" for p in pan]},timeout=900)
    sv["tcga_pancan"]=(r.status_code,len(r.json()) if r.status_code==200 else r.text[:200])
    if r.status_code==200: pd.DataFrame(r.json()).to_csv("sv_tcga_pancan.csv.gz",index=False)
except Exception as e: sv["tcga_pancan"]=("ERR",str(e)[:150])
# gene panels
gp=C.get(B+"/gene-panels",params={"pageSize":1000},timeout=120).json()
pd.DataFrame(gp).to_csv("gene_panels_list.csv",index=False)
genes={}
for pn in ["IMPACT341","IMPACT410","IMPACT468","IMPACT505","MSK-IMPACT-HEME-400"]:
    try:
        d=C.get(B+f"/gene-panels/{pn}",timeout=120).json()
        genes[pn]=[g["hugoGeneSymbol"] for g in d["genes"]]
    except Exception as e: genes[pn]=[]
json.dump(genes,open("handoff/panels.json","w"))
json.dump({k:str(v) for k,v in sv.items()},open("handoff/sv_status.json","w"),indent=1)
print(json.dumps({k:str(v)[:80] for k,v in sv.items()},indent=1))
print({k:len(v) for k,v in genes.items()})

# ---------------------------------------------------------------- cell 33
import pandas as pd, numpy as np
svs={s:pd.read_csv(f"sv_{s}.csv.gz",low_memory=False) for s in
     ["msk_impact_2017","msk_met_2021","msk_chord_2024","breast_msk_2025"]}
for s,d in svs.items():
    print(s, d.shape, "| somatic+dna:", ((d.svStatus=="SOMATIC")&(d.dnaSupport=="Yes")).sum(),
          "| samples:", d.sampleId.nunique())
d=svs["msk_impact_2017"]
k=d[(d.site1HugoSymbol=="KMT2C")|(d.site2HugoSymbol=="KMT2C")]
print("\nKMT2C SV records:",len(k))
print(k.variantClass.value_counts().to_dict())
print(k[["site1HugoSymbol","site2HugoSymbol","site1Region","site2Region","variantClass","length"]].head(20).to_string())

# ---------------------------------------------------------------- cell 42
import requests, json, os, time
from concurrent.futures import ThreadPoolExecutor
E="https://rest.ensembl.org"; HDR={"Content-Type":"application/json","Accept":"application/json"}
panels=json.load(open("handoff/panels.json"))
syms=sorted({g for v in panels.values() for g in v}|{"KMT2C"})
b=[syms[i:i+50] for i in range(0,len(syms),50)]
os.makedirs("spanparts",exist_ok=True)
def f(k):
    """Fetch one batch of gene spans. Returns True on success, False if it gave up.

    PACKAGING FIX. The original version swallowed every failure: after four attempts it
    returned None, no file was written, and the caller never checked. Three batches failed
    that way in the first run, so the expectation below was built from 355 of 505 panel
    genes and every MSK SV estimate came out ~20% too low. Failures are now returned and
    the caller refuses to continue.
    """
    p = f"spanparts/sp_{k:02d}.json"
    if os.path.exists(p):
        return True
    s = requests.Session(); s.headers.update(HDR)
    for attempt in range(5):
        try:
            r = s.post(f"{E}/lookup/symbol/homo_sapiens", json={"symbols": b[k]}, timeout=180)
            if r.status_code == 200:
                # store what was asked for as well as what came back, so an unresolved
                # symbol (legitimate: withdrawn or aliased) is distinguishable from a
                # request that never succeeded.
                json.dump({"requested": b[k],
                           "resolved": {kk: {"chrom": v.get("seq_region_name"), "start": v.get("start"),
                                             "end": v.get("end"), "biotype": v.get("biotype"), "id": v.get("id")}
                                        for kk, v in r.json().items() if v}},
                          open(p, "w"))
                return True
        except Exception:
            pass
        time.sleep(3 * (attempt + 1))
    return False


with ThreadPoolExecutor(3) as ex:
    status = list(ex.map(f, range(len(b))))
failed = [k for k, ok in enumerate(status) if not ok]
if failed:
    raise SystemExit(
        f"gene-span lookup failed for {len(failed)} of {len(b)} batches ({failed}). "
        "Successful batches are cached in spanparts/, so simply rerun this script; "
        "do NOT continue with a partial gene set - it silently biases the SV null.")

out = {}
for p in sorted(os.listdir("spanparts")):
    d = json.load(open("spanparts/" + p))
    out.update(d["resolved"] if "resolved" in d else d)   # tolerate the pre-fix cache format
require_complete(out, syms, what="panel-gene spans",
                 missing_path="handoff/gene_spans_missing.json")
json.dump(out,open("handoff/gene_spans.json","w"))
print("spans",len(out),"of",len(syms))

# ---------------------------------------------------------------- cell 43
import json
spans=json.load(open("handoff/gene_spans.json"))
spans={k:v for k,v in spans.items() if v.get("start") and v.get("chrom") and len(str(v["chrom"]))<=2}
print("genes with spans:",len(spans),"| KMT2C:",spans.get("KMT2C"))
span_kb={g:(v["end"]-v["start"]+1)/1000 for g,v in spans.items()}
# PACKAGING FIX: record what the denominator is actually built from. The first run computed
# this from 355 of 505 panel genes and nothing in the output said so.
if "KMT2C" not in span_kb:
    raise SystemExit("KMT2C has no usable span; the SV null cannot be computed")
n_null_genes = len(span_kb)
n_panel_genes = len(sorted({g for v in panels.values() for g in v} | {"KMT2C"}))
print(f"SV null denominator built from {n_null_genes} of {n_panel_genes} panel genes")
if n_null_genes < 0.98 * n_panel_genes:
    raise SystemExit("refusing to build the SV null from a partial panel-gene set")
sv_rows=[]
for coh,d in svs.items():
    bp_sites=pd.concat([d[["site1HugoSymbol"]].rename(columns={"site1HugoSymbol":"g"}),
                        d[["site2HugoSymbol"]].rename(columns={"site2HugoSymbol":"g"})])
    bp_sites=bp_sites[bp_sites.g.isin(span_kb)]
    cnt=bp_sites.g.value_counts()
    tot_bp=int(cnt.sum()); tot_kb=sum(span_kb[g] for g in span_kb)
    obs=int(cnt.get("KMT2C",0)); exp=tot_bp*span_kb["KMT2C"]/tot_kb
    lo,hi=pois_ci(obs)
    dens=pd.Series({g:cnt.get(g,0)/span_kb[g] for g in span_kb}).sort_values(ascending=False)
    rank=int((dens>dens["KMT2C"]).sum())+1
    sv_rows.append({"cohort":coh,"sv_samples":int(d.sampleId.nunique()),"breakpoints_in_panel_genes":tot_bp,
                    "observed_KMT2C":obs,"expected_KMT2C":round(exp,2),"obs_over_exp":round(obs/exp,2),
                    "ci_lo":round(lo/exp,2),"ci_hi":round(hi/exp,2),
                    "density_rank_of_panel_genes":rank,
                    "n_genes_in_null":n_null_genes,"n_panel_genes":n_panel_genes})
svres=pd.DataFrame(sv_rows); print(svres.to_string(index=False))
print("\nKMT2C span (kb):",round(span_kb["KMT2C"],1),"| median panel gene span (kb):",round(np.median(list(span_kb.values())),1))

# ---------------------------------------------------------------- cell 44
brk=[]
for coh,d in svs.items():
    k=d[(d.site1HugoSymbol=="KMT2C")|(d.site2HugoSymbol=="KMT2C")]
    intra=int(((k.site1HugoSymbol=="KMT2C")&(k.site2HugoSymbol=="KMT2C")).sum())
    brk.append({"cohort":coh,"sv_records":len(k),"intragenic_KMT2C_KMT2C":intra,
                **{f"n_{c}":int((k.variantClass==c).sum()) for c in ["DELETION","DUPLICATION","INVERSION","TRANSLOCATION"]}})
bd=pd.DataFrame(brk); print(bd.to_string(index=False))

# ---- hand state to later stages
pd.DataFrame(svres).to_csv(RESULTS / "sv_panels.csv", index=False)
save_state("05", {"svres": svres, "brk": brk})
