"""Replication-timing and transcription null for SV breakpoint density: MCF-7 Repli-seq wavelet
signal plus Ensembl GRCh37 genes binned at 100 kb, negative-binomial fit, and the
timing-corrected KMT2C breakpoint enrichment.
Outputs: results/sv_null_model_results.csv.

The GTEx breast expression covariate (data/gtex_breast_top5k.json) was fetched from the GTEx
API; it is shipped here because this project has no GTEx client of its own.

Assembled from the interactive session, cells 107, 109, 110, 114, 115, 116, 117, 118, 119.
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
# Required inputs beyond the shipped data:
#   tracks/mcf7_wave.bigWig, tracks/grch37.gtf.gz  -> python fetch_public_data.py
#   wgs/icgc560_breakpoints.tsv                    -> src/06b_rearrangements.R
#   wgs/scanb_breakpoints.tsv                      -> src/06_wgs_breast.py
for _f in ("tracks/mcf7_wave.bigWig", "tracks/grch37.gtf.gz"):
    if not os.path.exists(_f):
        raise SystemExit(f"missing {_f} - run: python fetch_public_data.py")

# ---------------------------------------------------------------- cell 107   (first 4 lines only; the remainder errored and was superseded below)
import numpy as np, pandas as pd, gzip, json, os
from bx.bbi.bigwig_file import BigWigFile
BIN=100_000
bw=BigWigFile(open("tracks/mcf7_wave.bigWig","rb"))

# ---------------------------------------------------------------- cell 109
import requests, numpy as np, pandas as pd
asm=requests.get("https://grch37.rest.ensembl.org/info/assembly/homo_sapiens",
                 headers={"Content-Type":"application/json"},timeout=180).json()
CL={k["name"]:k["length"] for k in asm["top_level_region"] if k["coord_system"]=="chromosome"}
AUTO=[str(i) for i in range(1,23)]+["X"]
CL={k:CL[k] for k in AUTO}
BIN=100_000
rows=[]
for c,L in CL.items():
    n=L//BIN
    s=bw.summarize("chr"+c,0,n*BIN,n)
    if s is None:
        rows.append(pd.DataFrame({"chrom":c,"start":np.arange(n)*BIN,"rt_mean":np.nan,"rt_valid":0.0})); continue
    mean=np.where(s.valid_count>0, s.sum_data/np.maximum(s.valid_count,1), np.nan)
    rows.append(pd.DataFrame({"chrom":c,"start":np.arange(n)*BIN,"rt_mean":mean,"rt_valid":s.valid_count}))
B=pd.concat(rows,ignore_index=True); B["end"]=B.start+BIN
print("bins:",len(B),"| RT-covered bins:",int((B.rt_valid>0).sum()))
print("RT mean range:",round(float(np.nanmin(B.rt_mean)),2),"to",round(float(np.nanmax(B.rt_mean)),2))
B.to_pickle("bins_rt.pkl"); print(B.head(3).to_string())

# ---------------------------------------------------------------- cell 110
import gzip, re, json
genes=[]
with gzip.open("tracks/grch37.gtf.gz","rt") as f:
    for line in f:
        if line[0]=="#": continue
        p=line.split("\t",9)
        if p[2]!="gene": continue
        if 'gene_biotype "protein_coding"' not in p[8]: continue
        gid=re.search(r'gene_id "([^"]+)"',p[8]).group(1)
        genes.append((gid,p[0],int(p[3]),int(p[4])))
G=pd.DataFrame(genes,columns=["gene_id","chrom","start","end"])
G=G[G.chrom.isin(AUTO)]
print("protein-coding genes (GRCh37, chr1-22+X):",len(G))
gt=json.load(open(res_path("gtex_breast_top5k.json")))
E=pd.DataFrame(gt)[["gencodeId","geneSymbol","median"]]
E["gene_id"]=E.gencodeId.str.split(".").str[0]
E=E.groupby("gene_id",as_index=False)["median"].max()
GE=G.merge(E,on="gene_id",how="inner")
print("expressed genes (GTEx breast top-5k) mapped to GRCh37 coords:",len(GE))
print("KMT2C in set:", (GE.gene_id=="ENSG00000055609").any(),
      "| TPM:", float(GE.loc[GE.gene_id=='ENSG00000055609','median'].iloc[0]) if (GE.gene_id=="ENSG00000055609").any() else None)

# ---------------------------------------------------------------- cell 114
nb={c:len(B[B.chrom==c]) for c in AUTO}
idx0={}; off=0
for c in AUTO: idx0[c]=off; off+=nb[c]
def cover(df, weight=None):
    out=np.zeros(len(B))
    w=np.ones(len(df)) if weight is None else weight
    for (gid,c,s,e),wi in zip(df[["gene_id","chrom","start","end"]].itertuples(index=False,name=None), w):
        n=nb[c]; b0=max(s//BIN,0); b1=min((e-1)//BIN,n-1)
        if b1<b0: continue
        for b in range(b0,b1+1):
            ov=min(e,(b+1)*BIN)-max(s,b*BIN)
            if ov>0: out[idx0[c]+b]+=ov*wi
    return out
B["genic_frac"]=cover(G)/BIN
B["expr_density"]=cover(GE, np.log10(1+GE["median"].values))/BIN
cut=float(pd.DataFrame(gt)["median"].min())
print(f"expression covariate threshold (5000th gene TPM) = {cut:.2f}; KMT2C breast TPM = 15.41")
print("genic_frac:", B.genic_frac.describe()[["mean","50%","max"]].round(3).to_dict())
print("expr_density:", B.expr_density.describe()[["mean","50%","max"]].round(3).to_dict())

# breakpoint counts per bin
def bin_counts(chroms_, pos_):
    out=np.zeros(len(B))
    for c,p in zip(chroms_,pos_):
        if c not in nb: continue
        b=p//BIN
        if 0<=b<nb[c]: out[idx0[c]+b]+=1
    return out
bp560=pd.read_csv("wgs/icgc560_breakpoints.tsv",sep="\t",dtype={"chr":str})
sv=pd.read_csv("{LOCAL}/Lund/calls/rearrangements/rearrangements.bulk.1639.simple.filtered.pub",
               sep="\t",header=None,dtype={0:str,3:str})
scb=pd.concat([sv[[0,1]].rename(columns={0:"chr",1:"position"}),
               sv[[3,4]].rename(columns={3:"chr",4:"position"})],ignore_index=True)
B["bp_icgc560"]=bin_counts(bp560.chr.astype(str).values, bp560.position.values)
B["bp_scanb"]=bin_counts(scb.chr.astype(str).values, scb.position.values)
print("breakpoints binned — ICGC-560:",int(B.bp_icgc560.sum()),"SCAN-B:",int(B.bp_scanb.sum()))
B.to_pickle("bins_model.pkl")

# ---------------------------------------------------------------- cell 115
def union_cover(df):
    out=np.zeros(len(B))
    for c,sub in df.groupby("chrom"):
        iv=sub[["start","end"]].values
        iv=iv[np.argsort(iv[:,0])]
        merged=[]
        cs,ce=iv[0]
        for s,e in iv[1:]:
            if s<=ce: ce=max(ce,e)
            else: merged.append((cs,ce)); cs,ce=s,e
        merged.append((cs,ce))
        n=nb[c]
        for s,e in merged:
            b0=max(s//BIN,0); b1=min((e-1)//BIN,n-1)
            if b1<b0: continue
            for b in range(b0,b1+1):
                ov=min(e,(b+1)*BIN)-max(s,b*BIN)
                if ov>0: out[idx0[c]+b]+=ov
    return out/BIN
B["genic_frac"]=np.clip(union_cover(G),0,1)
print("genic_frac:", B.genic_frac.describe()[["mean","50%","max"]].round(3).to_dict())
B.to_pickle("bins_model.pkl")
kb=B[(B.chrom=="7")&(B.start>=151_800_000)&(B.start<152_200_000)]
print("\nKMT2C-overlapping bins:"); print(kb[["chrom","start","rt_mean","genic_frac","expr_density","bp_icgc560","bp_scanb"]].to_string(index=False))
print("\nRT percentile of KMT2C bins within genome:",
      [round(100*float((B.rt_mean<v).mean()),1) for v in kb.rt_mean])

# ---------------------------------------------------------------- cell 116
import statsmodels.api as sm
gs,ge=151_832_010,152_133_090
B["is_kmt2c"]=(B.chrom=="7")&(B.end>gs)&(B.start<ge)
fit=B[(B.rt_valid>1000)&(~B.is_kmt2c)].copy()
print("bins used for fitting:",len(fit),"| excluded KMT2C bins:",int(B.is_kmt2c.sum()))
# empirical relationship first
fit["rt_dec"]=pd.qcut(fit.rt_mean,10,labels=False,duplicates="drop")
emp=fit.groupby("rt_dec").apply(lambda d: pd.Series({
    "rt_mid":d.rt_mean.median(),"bp_per_Mb_560":1e6*d.bp_icgc560.sum()/d.rt_valid.sum(),
    "bp_per_Mb_scanb":1e6*d.bp_scanb.sum()/d.rt_valid.sum(),"nbins":len(d)}),include_groups=False)
print("\nbreakpoint density by replication-timing decile (decile 0 = latest):")
print(emp.round(2).to_string())

# ---------------------------------------------------------------- cell 117
def make_edges(x,q):
    e=np.unique(np.quantile(x,np.linspace(0,1,q+1))); e[0]=-np.inf; e[-1]=np.inf; return e
rt_e=make_edges(fit.rt_mean.values,10); gf_e=make_edges(fit.genic_frac.values,5)
pos=fit.expr_density[fit.expr_density>0]
ex_e=np.concatenate([[-np.inf,1e-12],np.unique(np.quantile(pos,[.25,.5,.75])),[np.inf]])
def design(df):
    d=[np.ones(len(df))]
    for col,e in [("rt_mean",rt_e),("genic_frac",gf_e),("expr_density",ex_e)]:
        k=np.digitize(df[col].values,e[1:-1])
        for lv in range(1,len(e)-1): d.append((k==lv).astype(float))
    return np.column_stack(d)
Xf=design(fit); Xk=design(B[B.is_kmt2c])
res={}
for coh,col in [("ICGC-560","bp_icgc560"),("SCAN-B","bp_scanb")]:
    y=fit[col].values; offs=np.log(fit.rt_valid.values)
    pois=sm.GLM(y,Xf,family=sm.families.Poisson(),offset=offs).fit()
    nb=sm.GLM(y,Xf,family=sm.families.NegativeBinomial(alpha=1.0),offset=offs).fit()
    kb=B[B.is_kmt2c]
    ov=np.minimum(kb.end.values,ge)-np.maximum(kb.start.values,gs)
    valid_in_span=ov*(kb.rt_valid.values/BIN)
    exp_p=float(np.sum(np.exp(Xk@pois.params)*valid_in_span))
    exp_n=float(np.sum(np.exp(Xk@nb.params)*valid_in_span))
    obs=int(((bp560 if coh=="ICGC-560" else scb).pipe(
        lambda d: ((d.chr.astype(str)=="7")&(d.position>=gs)&(d.position<=ge)).sum())))
    res[coh]={"obs":obs,"exp_poisson":round(exp_p,2),"exp_nb":round(exp_n,2),
              "w_poisson":round(obs/exp_p,3),"w_nb":round(obs/exp_n,3),
              "deviance_ratio":round(pois.deviance/pois.df_resid,2)}
    print(coh,res[coh])

# ---------------------------------------------------------------- cell 118
from scipy.stats import chi2 as _chi2
def pois_ci(o): return (0.0 if o==0 else 0.5*_chi2.ppf(0.025,2*o), 0.5*_chi2.ppf(0.975,2*o+2))
# matched-window empirical null: tile genome into 3-bin (300 kb) windows
W=B[B.rt_valid>1000].copy()
W["wid"]=W.start//(3*BIN)
agg=W.groupby(["chrom","wid"]).agg(rt=("rt_mean","mean"),gf=("genic_frac","mean"),
      valid=("rt_valid","sum"),n=("start","size"),
      bp560=("bp_icgc560","sum"),bpscb=("bp_scanb","sum"),km=("is_kmt2c","max")).reset_index()
agg=agg[agg.n==3]
k_rt=float(B.loc[B.is_kmt2c,"rt_mean"].mean()); k_gf=float(B.loc[B.is_kmt2c,"genic_frac"].mean())
rt_d=np.digitize([k_rt],rt_e[1:-1])[0]; gf_d=np.digitize([k_gf],gf_e[1:-1])[0]
agg["rt_d"]=np.digitize(agg.rt.values,rt_e[1:-1]); agg["gf_d"]=np.digitize(agg.gf.values,gf_e[1:-1])
m=agg[(agg.rt_d==rt_d)&(agg.gf_d==gf_d)&(agg.km==0)]
print(f"KMT2C window: RT {k_rt:.1f} (decile {rt_d}), genic_frac {k_gf:.2f} (quintile {gf_d})")
print(f"matched 300 kb windows: n = {len(m)}")
out=[]
for coh,col,obs in [("ICGC-560","bp560",28),("SCAN-B","bpscb",20)]:
    v=m[col].values
    pct=100*float((v<obs).mean()); mean_m=float(v.mean())
    phi=float(res[coh]["deviance_ratio"])
    w=res[coh]["w_poisson"]; se=np.sqrt(phi/obs)
    out.append({"cohort":coh,"observed":obs,
                "exp_uniform":15.41 if coh=="ICGC-560" else 7.19,
                "w_uniform":1.82 if coh=="ICGC-560" else 2.78,
                "exp_covariate_model":res[coh]["exp_poisson"],"w_covariate":w,
                "w_ci_lo":round(w*np.exp(-1.96*se),2),"w_ci_hi":round(w*np.exp(1.96*se),2),
                "dispersion_phi":phi,"matched_window_mean":round(mean_m,2),
                "w_matched":round(obs/mean_m,2),"empirical_percentile":round(pct,1)})
R=pd.DataFrame(out); print(); print(R.to_string(index=False))
R.to_csv(str(RESULTS / "sv_null_model_results.csv"),index=False)

# ---------------------------------------------------------------- cell 119
obs_t=48; exp_t=res["ICGC-560"]["exp_poisson"]+res["SCAN-B"]["exp_poisson"]
phi_t=(res["ICGC-560"]["deviance_ratio"]*28+res["SCAN-B"]["deviance_ratio"]*20)/48
w_t=obs_t/exp_t; se_t=np.sqrt(phi_t/obs_t)
pooled={"cohort":"Breast WGS pooled","observed":obs_t,"exp_uniform":22.60,"w_uniform":2.12,
        "exp_covariate_model":round(exp_t,2),"w_covariate":round(w_t,3),
        "w_ci_lo":round(w_t*np.exp(-1.96*se_t),2),"w_ci_hi":round(w_t*np.exp(1.96*se_t),2),
        "dispersion_phi":round(phi_t,2),"matched_window_mean":round(16.09+8.33,2),
        "w_matched":round(48/(16.09+8.33),2),"empirical_percentile":np.nan}
R2=pd.concat([R,pd.DataFrame([pooled])],ignore_index=True)
R2.to_csv(str(RESULTS / "sv_null_model_results.csv"),index=False)
print(R2.to_string(index=False))
print(f"\nexcess fraction under covariate-aware null — pooled: {100*(1-1/w_t):.0f}% "
      f"({100*(1-1/pooled['w_ci_lo']):.0f}-{100*(1-1/pooled['w_ci_hi']):.0f}%)")
print("try style:", "apply_figure_style" in dir())

# ---- hand state to later stages
save_state("07", pick(["res","emp","k_rt","B"], globals()))
