"""dN/dS and rate-model obs/exp for KMT2C missense, nonsense, frameshift and in-frame classes,
pan-cancer and in TCGA-BRCA, with exact conditional binomial intervals.
Outputs: results/kmt2c_selection_results.csv.

Assembled from the interactive session, cells 39, 40, 41, 45.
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
maf = pd.read_pickle("maf.pkl")
globals().update(load_state("03"))
svres = pd.read_csv(RESULTS / "sv_panels.csv").to_dict("records") if (RESULTS / "sv_panels.csv").exists() else []

# ---------------------------------------------------------------- cell 39
from scipy.stats import beta
sites=pd.read_pickle("kmt2c_sites_grch38.pkl")
sites["chidx"]=sites.channel.map(ch2idx)
assert sites.chidx.notna().all()
K=np.zeros((96,3))   # syn, mis, non
for j,cl in enumerate(["synonymous","missense","nonsense"]):
    v=sites[sites.cls==cl].groupby("chidx").size()
    K[v.index.astype(int),j]=v.values
S_syn=tot[:,0].astype(float)
km=pd.read_pickle("kmt2c_mutations.pkl")
kmsnp=km[km.Variant_Type=="SNP"]
CLSMAP={"Silent":"synonymous","Missense_Mutation":"missense","Nonsense_Mutation":"nonsense"}

bgN=silk.groupby(["project","channel"]).size().unstack(fill_value=0).reindex(columns=CH,fill_value=0)
q_pan=bgN.sum(0).values/bgN.values.sum()

def expected(projects, k_pseudo=96.0):
    n=bgN.loc[bgN.index.intersection(projects)]
    E=np.zeros(3)
    for p,row in n.iterrows():
        N=row.values.sum()
        if N==0: continue
        spec=(row.values + k_pseudo*q_pan)/(N+k_pseudo)
        r=np.divide(spec*N, S_syn, out=np.zeros(96), where=S_syn>0)
        E+=r@K
    return E

def ratio_ci(ox,os_,Ex,Es,alpha=0.05):
    T=ox+os_
    if T==0 or Ex==0 or Es==0: return (np.nan,np.nan,np.nan)
    w=(ox/Ex)/(os_/Es) if os_>0 else np.inf
    lo_p=beta.ppf(alpha/2,ox,T-ox+1) if ox>0 else 0.0
    hi_p=beta.ppf(1-alpha/2,ox+1,T-ox) if ox<T else 1.0
    f=Es/Ex
    wlo=(lo_p/(1-lo_p))*f if lo_p<1 else np.inf
    whi=(hi_p/(1-hi_p))*f if hi_p<1 else np.inf
    return w,wlo,whi

PROJ=sorted(bgN.index)
rows=[]
for label,projs in [("Pan-cancer (TCGA, 33 projects)",PROJ),("Breast (TCGA-BRCA)",["TCGA-BRCA"])]:
    sub=kmsnp[kmsnp.project.isin(projs)]
    obs={c:(sub.Variant_Classification==k).sum() for k,c in CLSMAP.items()}
    E=expected(projs)
    nsamp=maf[maf.project.isin(projs)].Tumor_Sample_Barcode.nunique()
    for j,cl in enumerate(["synonymous","missense","nonsense"]):
        rows.append({"cohort":label,"n_samples":nsamp,"class":cl,"observed":int(obs[cl]),
                     "expected_bg":round(E[j],2),"obs_over_exp_bg":round(obs[cl]/E[j],3)})
    for j,cl in [(1,"missense"),(2,"nonsense")]:
        w,lo,hi=ratio_ci(obs[cl],obs["synonymous"],E[j],E[0])
        rows.append({"cohort":label,"n_samples":nsamp,"class":cl+" (dN/dS)","observed":int(obs[cl]),
                     "expected_bg":round(E[j]*(obs['synonymous']/E[0]),2),"w":round(w,3),
                     "w_lo":round(lo,3),"w_hi":round(hi,3)})
res=pd.DataFrame(rows)
print(res.to_string(index=False))

# ---------------------------------------------------------------- cell 40
FS=["Frame_Shift_Del","Frame_Shift_Ins"]; IF=["In_Frame_Del","In_Frame_Ins"]
bg_all=maf[maf.Gene.isin(keep_genes)]
KM_CDS=14736; BG_CDS=bp
def homopoly_frac(s,minrun=4):
    n=0;i=0
    while i<len(s):
        j=i
        while j+1<len(s) and s[j+1]==s[i]: j+=1
        if j-i+1>=minrun: n+=j-i+1
        i=j+1
    return n/len(s)
import pickle
kcds="".join([])  # reconstruct KMT2C CDS from site table
kc=sites.drop_duplicates("cds_i").sort_values("cds_i")
KCDS="".join(kc.ref_cds.values)
hp_km=homopoly_frac(KCDS)
hp_bg=np.mean([homopoly_frac(cds[canon[g]]) for g in list(keep_genes)[:600]])
print(f"homopolymer(>=4) fraction: KMT2C {hp_km:.4f} vs background mean {hp_bg:.4f}; CDS len {len(KCDS)}")

ind_rows=[]
for label,projs in [("Pan-cancer (TCGA, 33 projects)",PROJ),("Breast (TCGA-BRCA)",["TCGA-BRCA"])]:
    sub=km[km.project.isin(projs)]; bgs=bg_all[bg_all.project.isin(projs)]
    syn_corr=(kmsnp[kmsnp.project.isin(projs)].Variant_Classification=="Silent").sum()/expected(projs)[0]
    for name,cls in [("frameshift indel",FS),("in-frame indel",IF)]:
        o=int(sub.Variant_Classification.isin(cls).sum())
        nbg=int(bgs.Variant_Classification.isin(cls).sum())
        e=nbg/BG_CDS*KM_CDS*syn_corr
        lo,hi=(0 if o==0 else 0.5*__import__("scipy.stats",fromlist=["chi2"]).chi2.ppf(0.025,2*o)), 0.5*__import__("scipy.stats",fromlist=["chi2"]).chi2.ppf(0.975,2*o+2)
        ind_rows.append({"cohort":label,"class":name,"observed":o,"bg_count":nbg,"expected":round(e,2),
                         "obs_over_exp":round(o/e,2),"ci_lo":round(lo/e,2),"ci_hi":round(hi/e,2),
                         "local_rate_corr":round(syn_corr,3)})
ind=pd.DataFrame(ind_rows); print(ind.to_string(index=False))

# ---------------------------------------------------------------- cell 41
from scipy.stats import chi2
def pois_ci(o): return (0 if o==0 else 0.5*chi2.ppf(0.025,2*o), 0.5*chi2.ppf(0.975,2*o+2))
# per-sample coding indel burden; flag top decile within each project
ind_bur=(maf[maf.Variant_Classification.isin(FS+IF)].groupby(["project","Tumor_Sample_Barcode"]).size())
thr=ind_bur.groupby("project").quantile(0.90)
hyper={s for (p,s),v in ind_bur.items() if v>thr[p]}
print("hypermutator-indel samples flagged:",len(hyper))
rows2=[]
for label,projs in [("Pan-cancer (TCGA, 33 projects)",PROJ),("Breast (TCGA-BRCA)",["TCGA-BRCA"])]:
    sub=km[km.project.isin(projs)&~km.Tumor_Sample_Barcode.isin(hyper)]
    bgs=bg_all[bg_all.project.isin(projs)&~bg_all.Tumor_Sample_Barcode.isin(hyper)]
    o=int(sub.Variant_Classification.isin(FS).sum()); nbg=int(bgs.Variant_Classification.isin(FS).sum())
    e=nbg/BG_CDS*KM_CDS
    lo,hi=pois_ci(o)
    rows2.append({"cohort":label,"class":"frameshift indel (excl. top-decile indel burden)","observed":o,
                  "bg_count":nbg,"expected":round(e,2),"obs_over_exp":round(o/e,2),
                  "ci_lo":round(lo/e,2),"ci_hi":round(hi/e,2)})
sens=pd.DataFrame(rows2); print(sens.to_string(index=False))
print()
for label,projs in [("Pan-cancer",PROJ),("BRCA",["TCGA-BRCA"])]:
    s=km[km.project.isin(projs)]
    print(label,"splice_site:",int((s.Variant_Classification=="Splice_Site").sum()),
          "| splice_region:",int((s.Variant_Classification=="Splice_Region").sum()),
          "| total KMT2C muts:",len(s))

# ---------------------------------------------------------------- cell 45
def exc(w): return np.nan if (w is None or not np.isfinite(w)) else max(0.0,1-1/w)
R=[]
def add(cohort,cls,obs,exp,w,lo,hi,method,note=""):
    R.append({"cohort":cohort,"mutation_class":cls,"observed":obs,"expected_neutral":round(exp,2),
              "ratio_w":round(w,3),"w_ci_lo":round(lo,3) if np.isfinite(lo) else lo,
              "w_ci_hi":round(hi,3) if np.isfinite(hi) else hi,
              "excess_fraction":round(exc(w),3),
              "excess_ci_lo":round(exc(lo),3),"excess_ci_hi":round(exc(hi),3),
              "est_selected_mutations":round(obs*exc(w),1),"method":method,"note":note})

for label,projs in [("Pan-cancer (TCGA, 33 projects)",PROJ),("Breast (TCGA-BRCA)",["TCGA-BRCA"])]:
    sub=kmsnp[kmsnp.project.isin(projs)]
    obs={c:int((sub.Variant_Classification==k).sum()) for k,c in CLSMAP.items()}
    E=expected(projs); corr=obs["synonymous"]/E[0]
    lo,hi=pois_ci(obs["synonymous"])
    add(label,"synonymous (calibration)",obs["synonymous"],E[0],obs["synonymous"]/E[0],lo/E[0],hi/E[0],
        "obs/exp vs background trinucleotide model","model validation: expect ~1")
    for j,cl in [(1,"missense"),(2,"nonsense")]:
        w,l,h=ratio_ci(obs[cl],obs["synonymous"],E[j],E[0]); add(label,cl,obs[cl],E[j]*corr,w,l,h,
            "dN/dS (normalised to KMT2C synonymous)")
        o_e=obs[cl]/E[j]; pl,ph=pois_ci(obs[cl])
        add(label,cl+" [bg-normalised]",obs[cl],E[j],o_e,pl/E[j],ph/E[j],
            "obs/exp vs background trinucleotide model")
    sk=km[km.project.isin(projs)]; bgs=bg_all[bg_all.project.isin(projs)]
    for name,cls in [("frameshift indel",FS),("in-frame indel",IF)]:
        o=int(sk.Variant_Classification.isin(cls).sum()); e=bgs.Variant_Classification.isin(cls).sum()/BG_CDS*KM_CDS*corr
        pl,ph=pois_ci(o); add(label,name,o,e,o/e,pl/e,ph/e,"obs/exp vs background indel rate per CDS bp")
    o=int(sk[~sk.Tumor_Sample_Barcode.isin(hyper)].Variant_Classification.isin(FS).sum())
    e=bgs[~bgs.Tumor_Sample_Barcode.isin(hyper)].Variant_Classification.isin(FS).sum()/BG_CDS*KM_CDS*corr
    pl,ph=pois_ci(o); add(label,"frameshift indel (excl. hypermutators)",o,e,o/e,pl/e,ph/e,
        "obs/exp vs background indel rate per CDS bp","top-decile indel-burden samples removed")
for _,r in svres.iterrows():
    coh="Breast (MSK, breast_msk_2025)" if r.cohort=="breast_msk_2025" else f"Pan-cancer (MSK, {r.cohort})"
    add(coh,"SV breakpoint",int(r.observed_KMT2C),r.expected_KMT2C,r.obs_over_exp,r.ci_lo,r.ci_hi,
        "obs/exp vs panel-gene breakpoint density per genomic kb",
        f"density rank {r.density_rank_of_355}/355 panel genes")
res=pd.DataFrame(R)
res.to_csv(str(RESULTS / "kmt2c_selection_results.csv"),index=False)
print(res.to_string(index=False))

# ---- hand state to later stages
save_state("04", pick(["res","bgN"], globals()))
