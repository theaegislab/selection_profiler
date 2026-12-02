"""Regenerate the markdown tables used in the report straight from the saved result CSVs, so no
number in the document is ever retyped.
Outputs: results/report_tables.md.

Assembled from the interactive session, cells 126, 127, 128, 131, 136, 137, 142.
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


# ---------------------------------------------------------------- cell 126   (artifact-store reads replaced by res_path during packaging)
ids = {"summary": "kmt2c_selection_summary_all.csv", "wgs": "kmt2c_selection_wgs_breast.csv",
       "svnull": "sv_null_model_results.csv", "tcga": "kmt2c_selection_results.csv",
       "inframe": "kmt2c_inframe_indels.csv"}
D = {k: pd.read_csv(res_path(v)) for k, v in ids.items()}
for k, v in D.items(): print(k, v.shape)
print("\n--- svnull ---"); print(D["svnull"].to_string(index=False))

# ---------------------------------------------------------------- cell 127
S=D["summary"]; W=D["wgs"]; N=D["svnull"]
def md(df,cols,hdr,fmt=None):
    fmt=fmt or {}
    out=["| "+" | ".join(hdr)+" |","|"+"|".join(["---"]*len(hdr))+"|"]
    for _,r in df.iterrows():
        cells=[]
        for c in cols:
            v=r[c]
            cells.append(fmt[c](r) if c in fmt else ("—" if pd.isna(v) else (f"{v:g}" if isinstance(v,float) else str(v))))
        out.append("| "+" | ".join(cells)+" |")
    return "\n".join(out)
pct=lambda r: "—" if pd.isna(r.pct_under_selection) else f"**{r.pct_under_selection:.0f}%** ({r.pct_ci_lo:.0f}–{r.pct_ci_hi:.0f}%)"
oe =lambda r: f"{r.observed} / {r.expected_neutral:.2f}"
wci=lambda r: f"{r.obs_over_exp:.2f} ({r.w_ci_lo:.2f}–{r.w_ci_hi:.2f})"
grid=S[S.assay!="pooled"].copy()
pooled=S[S.assay=="pooled"].copy()
print(md(pooled.sort_values("mutation_class"),["mutation_class","observed","expected_neutral","obs_over_exp","pct_under_selection"],
         ["Class","Obs","Exp","w","% selected"],{"observed":oe,"obs_over_exp":wci,"pct_under_selection":pct})[:900])
print("\npooled datasets strings:"); print(pooled[["mutation_class","dataset","n_samples"]].to_string(index=False))

# ---------------------------------------------------------------- cell 128
T_pool=md(pooled.sort_values("mutation_class",key=lambda s:s.map({"missense":0,"nonsense":1,"frameshift indel":2,"in-frame indel":3,"SV breakpoint":4})),
          ["mutation_class","observed","obs_over_exp","pct_under_selection"],
          ["Class","Observed / expected","w (95% CI)","Proportion under selection"],
          {"observed":oe,"obs_over_exp":wci,"pct_under_selection":pct})
wgs_rows=W[W.mutation_class.isin(["missense [intron-normalised]","nonsense [intron-normalised]",
        "frameshift indel","in-frame indel","SV breakpoint","synonymous (calibration)",
        "nonsense vs missense"])].copy()
def wtab(coh):
    d=wgs_rows[wgs_rows.cohort==coh]
    return md(d,["mutation_class","observed","expected_neutral","ratio_w","excess_fraction"],
              ["Class","Obs","Exp","w","% selected"],
              {"expected_neutral":lambda r:"—" if pd.isna(r.expected_neutral) else f"{r.expected_neutral:.2f}",
               "ratio_w":lambda r:"—" if pd.isna(r.ratio_w) else f"{r.ratio_w:.2f} ({r.w_ci_lo:.2f}–{r.w_ci_hi:.2f})",
               "excess_fraction":lambda r:"—" if pd.isna(r.excess_fraction) else f"{100*r.excess_fraction:.0f}%"})
T_svnull=md(N,["cohort","observed","exp_uniform","w_uniform","exp_covariate_model","w_covariate","w_matched","empirical_percentile"],
    ["Cohort","Obs","Exp (uniform)","w (uniform)","Exp (covariate)","w (covariate, 95% CI)","w (matched windows)","Percentile"],
    {"exp_uniform":lambda r:f"{r.exp_uniform:.2f}","exp_covariate_model":lambda r:f"{r.exp_covariate_model:.2f}",
     "w_covariate":lambda r:f"**{r.w_covariate:.2f}** ({r.w_ci_lo:.2f}–{r.w_ci_hi:.2f})",
     "empirical_percentile":lambda r:"—" if pd.isna(r.empirical_percentile) else f"{r.empirical_percentile:.1f}th"})
open("tables.txt","w").write(T_pool+"\n\n"+wtab("ICGC-560 breast WGS")+"\n\n"+wtab("SCAN-B breast WGS")+"\n\n"+T_svnull)
print(T_svnull)

# ---------------------------------------------------------------- cell 131
import pandas as pd, numpy as np
from scipy.stats import chi2
tc=pd.read_csv(res_path("kmt2c_selection_results.csv"))
wg=pd.read_csv(res_path("kmt2c_selection_wgs_breast.csv"))
def g(df,coh,cls): 
    r=df[(df.cohort==coh)&(df.mutation_class==cls)]
    return (int(r.iloc[0].observed), float(r.iloc[0].expected_neutral)) if len(r) else None
rows=[]
for cls,keys in [("missense",[("dnds",[(tc,"Breast (TCGA-BRCA)","missense"),(wg,"ICGC-560 breast WGS","missense"),(wg,"SCAN-B breast WGS","missense")]),
                              ("obsexp",[(tc,"Breast (TCGA-BRCA)","missense [bg-normalised]"),(wg,"ICGC-560 breast WGS","missense [intron-normalised]"),(wg,"SCAN-B breast WGS","missense [intron-normalised]")])]),
                 ("nonsense",[("dnds",[(tc,"Breast (TCGA-BRCA)","nonsense"),(wg,"ICGC-560 breast WGS","nonsense"),(wg,"SCAN-B breast WGS","nonsense")]),
                              ("obsexp",[(tc,"Breast (TCGA-BRCA)","nonsense [bg-normalised]"),(wg,"ICGC-560 breast WGS","nonsense [intron-normalised]"),(wg,"SCAN-B breast WGS","nonsense [intron-normalised]")])])]:
    for norm,specs in keys:
        O=sum(g(d,c,m)[0] for d,c,m in specs); E=sum(g(d,c,m)[1] for d,c,m in specs)
        lo,hi=(0.5*chi2.ppf(0.025,2*O), 0.5*chi2.ppf(0.975,2*O+2))
        w=O/E
        rows.append({"class":cls,"normalisation":"dN/dS (synonymous denominator)" if norm=="dnds" else "obs/exp (background or intron model)",
                     "observed":O,"expected":round(E,2),"w":round(w,3),
                     "pct_selected":round(100*max(0,1-1/w),1),
                     "pct_lo":round(100*max(0,1-1/(lo/E)),1) if lo>0 else 0.0,
                     "pct_hi":round(100*max(0,1-1/(hi/E)),1)})
C=pd.DataFrame(rows)
print(C.to_string(index=False))

# ---------------------------------------------------------------- cell 136
from scipy.stats import beta
tcb="Breast (TCGA-BRCA)"
syn_o = 6+9+4
syn_e = 6.07+2.911+1.047
mis_o, mis_e = 46, 20.34+10.535+3.755
non_o, non_e = 43, 2.09+0.951+0.290
def cond_ci(ox,os_,Ex,Es,a=0.05):
    T=ox+os_; w=(ox/Ex)/(os_/Es); f=Es/Ex
    lo=beta.ppf(a/2,ox,T-ox+1) if ox>0 else 0.0
    hi=beta.ppf(1-a/2,ox+1,T-ox) if ox<T else 1.0
    return w, (lo/(1-lo))*f, (hi/(1-hi))*f
exc=lambda w: max(0.0,1-1/w)
for nm,o,e in [("missense",mis_o,mis_e),("nonsense",non_o,non_e)]:
    w,lo,hi=cond_ci(o,syn_o,e,syn_e)
    print(f"{nm:9s} dN/dS w={w:.3f} ({lo:.2f}-{hi:.2f})  -> {100*exc(w):.0f}% ({100*exc(lo):.0f}-{100*exc(hi):.0f}%)")
print(f"pooled synonymous: {syn_o} obs / {syn_e:.2f} exp  (obs/exp {syn_o/syn_e:.2f})")
print(f"pooled raw expectations: missense {mis_e:.2f}, nonsense {non_e:.2f}")

# ---------------------------------------------------------------- cell 137
rows=[]
for nm,o,e in [("missense",mis_o,mis_e),("nonsense",non_o,non_e)]:
    w,lo,hi=cond_ci(o,syn_o,e,syn_e)
    rows.append({"class":nm,"null":"dN/dS (KMT2C synonymous denominator)","observed":o,
                 "expected_raw":round(e,2),"synonymous_obs":syn_o,"synonymous_exp":round(syn_e,2),
                 "w":round(w,3),"w_ci_lo":round(lo,3),"w_ci_hi":round(hi,3),
                 "pct_selected":round(100*exc(w),1),"pct_lo":round(100*exc(lo),1),"pct_hi":round(100*exc(hi),1),
                 "ci_method":"exact conditional binomial (Clopper-Pearson)"})
pc=pd.read_csv(res_path("kmt2c_selection_summary_all.csv"))
pc=pc[(pc.assay=="pooled")&(pc.mutation_class.isin(["missense","nonsense"]))]
for _,r in pc.iterrows():
    rows.append({"class":r.mutation_class,"null":"rate model (background-gene exome / intron WGS)",
                 "observed":int(r.observed),"expected_raw":round(r.expected_neutral,2),
                 "synonymous_obs":"n/a","synonymous_exp":"n/a","w":round(r.obs_over_exp,3),
                 "w_ci_lo":round(r.w_ci_lo,3),"w_ci_hi":round(r.w_ci_hi,3),
                 "pct_selected":r.pct_under_selection,"pct_lo":r.pct_ci_lo,"pct_hi":r.pct_ci_hi,
                 "ci_method":"Poisson on observed"})
CMP=pd.DataFrame(rows).sort_values(["class","null"])
CMP.to_csv(str(RESULTS / "normalisation_comparison.csv"),index=False)
print(CMP.to_string(index=False))

# ---------------------------------------------------------------- cell 142
def arm_table(coh):
    d=tc[tc.cohort==coh].set_index("mutation_class")
    def row(label,dn,rm):
        def cell(k):
            if k is None or k not in d.index: return "— no synonymous denominator exists"
            r=d.loc[k]
            return f"{r.expected_neutral:.2f} · {r.ratio_w:.2f} ({r.w_ci_lo:.2f}–{r.w_ci_hi:.2f}) · **{100*max(0,1-1/r.ratio_w):.0f}%**"
        obs=int(d.loc[rm if rm in d.index else dn].observed)
        return f"| {label} | {obs} | {cell(dn)} | {cell(rm)} |"
    L=["| Class | Observed | [dN/dS] exp · w (95% CI) · % | [rate model] exp · w (95% CI) · % |","|---|---|---|---|"]
    L.append(row("missense","missense","missense [bg-normalised]"))
    L.append(row("nonsense","nonsense","nonsense [bg-normalised]"))
    L.append(row("frameshift indel",None,"frameshift indel"))
    L.append(row("in-frame indel",None,"in-frame indel"))
    r=d.loc["synonymous (calibration)"]
    L.append(f"| *synonymous (calibration)* | *{int(r.observed)}* | *—* | *{r.expected_neutral:.2f} · {r.ratio_w:.3f} · expect ~1* |")
    return "\n".join(L)
PAN=arm_table("Pan-cancer (TCGA, 33 projects)"); BRCA=arm_table("Breast (TCGA-BRCA)")
open("arm_tables.txt","w").write(PAN+"\n\n"+BRCA)
print(PAN); print(); print(BRCA)

# ---- hand state to later stages
open(RESULTS / "report_tables.md", "w").write(
    "# Tables regenerated from the result CSVs\n\n"
    + open("tables.txt").read() + "\n\n" + open("arm_tables.txt").read())
print("wrote", RESULTS / "report_tables.md")
