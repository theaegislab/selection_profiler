"""Every figure: spectrum fit, observed-versus-expected, the two dN/dS forests, the selection
summary heatmap, the SV null model, and the two biallelic panels.
Outputs: figures/*.png.

Assembled from the interactive session, cells 47, 49, 50, 51, 80, 81, 83, 84, 85, 120, 121, 167, 168, 195, 197, 198.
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
from figstyle import apply_figure_style, set_frame, META_GREY
globals().update(load_state("04", ["bgN"]))
globals().update(load_state("03", ["CH"]))
globals().update(load_state("06", ["wgs"]))
globals().update(load_state("07"))
globals().update(load_state("09", ["tt"]))
globals().update(load_state("10", ["A"]))

# ---------------------------------------------------------------- cell 47   (first 13 lines only; the remainder errored and was superseded below)
import matplotlib as mpl, matplotlib.pyplot as plt
apply_figure_style()
# ---- Figure 1: fitted 96-channel spectra
pan_spec=bgN.sum(0).values/bgN.sum(0).values.sum()
brca_spec=bgN.loc["TCGA-BRCA"].values/bgN.loc["TCGA-BRCA"].values.sum()
subs=[c.split(">")[0][1]+">"+c.split(">")[1] for c in CH]
order=np.argsort([f"{s}_{CH[i]}" for i,s in enumerate(subs)])
colors={'C>A':'#2b7bba','C>G':'#111111','C>T':'#d1322c','T>A':'#9a9a9a','T>C':'#5aa02c','T>G':'#e4a0b7'}
fig,axes=plt.subplots(2,1,figsize=(7.2,4.0),sharex=True)
for ax,spec,lab in zip(axes,[pan_spec,brca_spec],["Pan-cancer (33 TCGA projects)","Breast (TCGA-BRCA)"]):
    ax.bar(range(96),spec[order],color=[colors[subs[i]] for i in order],width=0.78)
    ax.set_ylabel("mutation\nprobability"); ax.margins(x=0.01)
    ax.text(0.995,0.92,lab,transform=ax.transAxes,ha="right",va="top",fontsize=7)

# ---------------------------------------------------------------- cell 49
fig,axes=plt.subplots(2,1,figsize=(7.2,4.0),sharex=True)
for ax,spec,lab in zip(axes,[pan_spec,brca_spec],["Pan-cancer (33 TCGA projects)","Breast (TCGA-BRCA)"]):
    ax.bar(range(96),spec[order],color=[colors[subs[i]] for i in order],width=0.78)
    ax.set_ylabel("mutation\nprobability"); ax.margins(x=0.01)
    ax.text(0.995,0.92,lab,transform=ax.transAxes,ha="right",va="top",fontsize=7)
    set_frame(ax,"open")
pos=0
for s in ['C>A','C>G','C>T','T>A','T>C','T>G']:
    n=sum(1 for i in order if subs[i]==s)
    axes[0].text(pos+n/2-0.5,axes[0].get_ylim()[1]*1.03,s,ha="center",va="bottom",fontsize=7,color=colors[s])
    pos+=n
axes[1].set_xticks([]); axes[1].set_xlabel("96 trinucleotide substitution channels (pyrimidine convention)")
fig.suptitle("Substitution spectra fitted from background-gene synonymous mutations",fontsize=8,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(str(FIGURES / "spectrum_fit.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("text overlaps:",sum(1 for i,(a,ba) in enumerate(ts) for b,bb in ts[i+1:] if ba.overlaps(bb)))

# ---------------------------------------------------------------- cell 50
CLS=["synonymous","missense","nonsense","frameshift indel"]
def grab(coh,cls):
    r=res[(res.cohort==coh)&(res.mutation_class==cls if cls!="synonymous" else res.mutation_class.str.startswith("synonymous"))]
    return r.iloc[0]
fig,axes=plt.subplots(1,2,figsize=(7.2,3.1))
for ax,coh,tag in zip(axes,["Pan-cancer (TCGA, 33 projects)","Breast (TCGA-BRCA)"],
                      ["Pan-cancer: 10,549 tumours","Breast: 991 tumours"]):
    o=[grab(coh,c).observed for c in CLS]; e=[grab(coh,c).expected_neutral for c in CLS]
    x=np.arange(len(CLS)); wd=0.38
    ax.bar(x-wd/2,e,wd,color="#b9c6d2",label="expected under neutrality")
    ax.bar(x+wd/2,o,wd,color="#c0392b",label="observed")
    for xi,(oo,ee) in enumerate(zip(o,e)):
        ax.text(xi+wd/2,oo,f"{oo:.0f}",ha="center",va="bottom",fontsize=6)
        ax.text(xi-wd/2,ee,f"{ee:.0f}" if ee>=10 else f"{ee:.1f}",ha="center",va="bottom",fontsize=6,color="#55606b")
    ax.set_xticks(x); ax.set_xticklabels(["synony-\nmous","missense","nonsense","frameshift\nindel"])
    ax.set_ylabel("mutations in KMT2C"); ax.set_title(tag,fontsize=8,loc="left")
    ax.margins(y=0.14); set_frame(ax,"open")
axes[0].legend(frameon=False,fontsize=7,loc="upper left")
fig.suptitle("Truncating mutations in $\\it{KMT2C}$ exceed the neutral expectation; synonymous mutations match it",
             fontsize=8,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(str(FIGURES / "obs_vs_exp.png"),dpi=300)
print("ok")

# ---------------------------------------------------------------- cell 51
fig,axes=plt.subplots(1,2,figsize=(7.2,3.1))
for ax,coh,tag in zip(axes,["Pan-cancer (TCGA, 33 projects)","Breast (TCGA-BRCA)"],
                      ["Pan-cancer: 10,549 tumours","Breast: 991 tumours"]):
    o=[grab(coh,c).observed for c in CLS]; e=[grab(coh,c).expected_neutral for c in CLS]
    x=np.arange(len(CLS)); wd=0.38
    b1=ax.bar(x-wd/2,e,wd,color="#b9c6d2",label="expected under neutrality")
    b2=ax.bar(x+wd/2,o,wd,color="#c0392b",label="observed")
    for xi,(oo,ee) in enumerate(zip(o,e)):
        ax.text(xi+wd/2,oo,f"{oo:.0f}",ha="center",va="bottom",fontsize=6)
        ax.text(xi-wd/2,ee,f"{ee:.0f}" if ee>=10 else f"{ee:.1f}",ha="center",va="bottom",fontsize=6,color="#55606b")
    ax.set_xticks(x); ax.set_xticklabels(["synony-\nmous","missense","nonsense","frameshift\nindel"])
    ax.set_ylabel("mutations in KMT2C"); ax.set_title(tag,fontsize=8,loc="left")
    ax.set_ylim(0,max(max(o),max(e))*1.32); set_frame(ax,"open")
axes[0].legend(frameon=False,fontsize=7,loc="upper left",handlelength=1.2,borderaxespad=0.2)
fig.suptitle("Truncating mutations in $\\it{KMT2C}$ exceed the neutral expectation; synonymous mutations match it",
             fontsize=8,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(str(FIGURES / "obs_vs_exp.png"),dpi=300)

# ---- Figure 3: forest plot
rowsF=[("Pan-cancer (TCGA, 33 projects)","missense","missense"),
       ("Pan-cancer (TCGA, 33 projects)","nonsense","nonsense"),
       ("Pan-cancer (TCGA, 33 projects)","frameshift indel","frameshift indel"),
       ("Pan-cancer (MSK, msk_met_2021)","SV breakpoint","SV breakpoint (MSK MetTropism)"),
       ("Breast (TCGA-BRCA)","missense","missense"),
       ("Breast (TCGA-BRCA)","nonsense","nonsense"),
       ("Breast (TCGA-BRCA)","frameshift indel","frameshift indel"),
       ("Breast (MSK, breast_msk_2025)","SV breakpoint","SV breakpoint (MSK breast)")]
fig3,ax=plt.subplots(figsize=(6.6,3.6))
y=0; yt=[]; ylab=[]
for i,(coh,cls,lab) in enumerate(rowsF):
    r=res[(res.cohort==coh)&(res.mutation_class==cls)].iloc[0]
    col="#c0392b" if "Breast" in coh else "#2b4f72"
    ax.plot([r.w_ci_lo,r.w_ci_hi],[y,y],color=col,lw=1.4,solid_capstyle="butt")
    ax.plot([r.ratio_w],[y],"o",color=col,ms=5)
    ax.text(r.w_ci_hi*1.12,y,f"{r.ratio_w:.2f}  ({100*r.excess_fraction:.0f}% excess)",va="center",fontsize=6.5,color=col)
    yt.append(y); ylab.append(lab); y-=1
    if i==3: y-=0.7
ax.axvline(1,color="#777777",lw=0.8,ls="--")
ax.set_xscale("log"); ax.set_xlim(0.5,70)
ax.set_xticks([0.5,1,2,5,10,20,50]); ax.set_xticklabels(["0.5","1","2","5","10","20","50"])
ax.set_yticks(yt); ax.set_yticklabels(ylab); ax.set_ylim(min(yt)-0.6,0.6)
ax.set_xlabel("observed / expected  (w)   →  stronger positive selection")
ax.text(0.55,0.5,"pan-cancer",fontsize=7,color="#2b4f72",fontweight="bold")
ax.text(0.55,-4.2,"breast",fontsize=7,color="#c0392b",fontweight="bold")
set_frame(ax,"open")
fig3.suptitle("Fraction of each $\\it{KMT2C}$ mutation class attributable to selection",fontsize=8,x=0.02,ha="left")
fig3.tight_layout(rect=[0,0,1,0.94]); fig3.savefig(str(FIGURES / "dnds_forest.png"),dpi=300)
print("ok")

# ---------------------------------------------------------------- cell 80
import matplotlib as mpl, matplotlib.pyplot as plt
apply_figure_style()
tc=pd.read_csv(res_path("kmt2c_selection_results.csv"))
def pick(df,coh,cls,cols=("ratio_w","w_ci_lo","w_ci_hi","observed")):
    r=df[(df.cohort==coh)&(df.mutation_class==cls)]
    return None if r.empty else tuple(r.iloc[0][c] for c in cols)
GROUPS=[("missense",[("TCGA-BRCA exome",pick(tc,"Breast (TCGA-BRCA)","missense [bg-normalised]")),
                     ("ICGC-560 WGS",pick(wgs,"ICGC-560 breast WGS","missense [intron-normalised]")),
                     ("SCAN-B WGS",pick(wgs,"SCAN-B breast WGS","missense [intron-normalised]"))]),
        ("nonsense",[("TCGA-BRCA exome",pick(tc,"Breast (TCGA-BRCA)","nonsense [bg-normalised]")),
                     ("ICGC-560 WGS",pick(wgs,"ICGC-560 breast WGS","nonsense [intron-normalised]")),
                     ("SCAN-B WGS",pick(wgs,"SCAN-B breast WGS","nonsense [intron-normalised]"))]),
        ("frameshift indel",[("TCGA-BRCA exome",pick(tc,"Breast (TCGA-BRCA)","frameshift indel")),
                     ("ICGC-560 WGS",pick(wgs,"ICGC-560 breast WGS","frameshift indel")),
                     ("SCAN-B WGS",pick(wgs,"SCAN-B breast WGS","frameshift indel"))]),
        ("SV breakpoint",[("MSK breast panel",pick(tc,"Breast (MSK, breast_msk_2025)","SV breakpoint")),
                     ("ICGC-560 WGS",pick(wgs,"ICGC-560 breast WGS","SV breakpoint")),
                     ("SCAN-B WGS",pick(wgs,"SCAN-B breast WGS","SV breakpoint"))])]
CLR={"TCGA-BRCA exome":"#8a8a8a","MSK breast panel":"#8a8a8a","ICGC-560 WGS":"#1f5c8b","SCAN-B WGS":"#c0392b"}
fig,ax=plt.subplots(figsize=(7.0,4.6)); y=0; yt=[]; ylab=[]
for cls,items in GROUPS:
    ax.text(0.22,y+0.95,cls,fontsize=7.5,fontweight="bold",va="top")
    for lab,v in items:
        if v is None: continue
        w,lo,hi,obs=v
        ax.plot([lo,min(hi,150)],[y,y],color=CLR[lab],lw=1.4,solid_capstyle="butt")
        ax.plot([w],[y],"o",color=CLR[lab],ms=5)
        ax.text(min(hi,150)*1.15,y,f"{w:.1f}  (n={int(obs)})",va="center",fontsize=6.5,color=CLR[lab])
        yt.append(y); ylab.append(lab); y-=1
    y-=1.2
ax.axvline(1,color="#777777",lw=0.8,ls="--")
ax.set_xscale("log"); ax.set_xlim(0.2,400)
ax.set_xticks([0.5,1,2,5,10,20,50]); ax.set_xticklabels(["0.5","1","2","5","10","20","50"])
ax.set_yticks(yt); ax.set_yticklabels(ylab); ax.set_ylim(y+0.6,1.0)
ax.set_xlabel("observed / expected  (w)   →  stronger positive selection")
set_frame(ax,"open")
fig.suptitle("$\\it{KMT2C}$ in breast cancer: truncating excess replicates in whole genomes, missense does not",
             fontsize=8,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.94]); fig.savefig(str(FIGURES / "wgs_breast_forest.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",sum(1 for i,(a,ba) in enumerate(ts) for b,bb in ts[i+1:] if ba.overlaps(bb)))

# ---------------------------------------------------------------- cell 81
fig,ax=plt.subplots(figsize=(7.0,4.6)); y=0; yt=[]; ylab=[]
for cls,items in GROUPS:
    ax.text(0.22,y+0.95,cls,fontsize=7.5,fontweight="bold",va="top")
    for lab,v in items:
        if v is None: continue
        w,lo,hi,obs=v
        ax.plot([lo,min(hi,150)],[y,y],color=CLR[lab],lw=1.4,solid_capstyle="butt")
        ax.plot([w],[y],"o",color=CLR[lab],ms=5)
        ax.text(min(hi,150)*1.15,y,f"{w:.1f}  (n={int(obs)})",va="center",fontsize=6.5,color=CLR[lab])
        yt.append(y); ylab.append(lab); y-=1
    y-=1.2
ax.axvline(1,color="#777777",lw=0.8,ls="--")
ax.set_xscale("log"); ax.set_xlim(0.2,400)
ax.set_xticks([0.5,1,2,5,10,20,50]); ax.set_xticklabels(["0.5","1","2","5","10","20","50"])
ax.set_yticks(yt); ax.set_yticklabels(ylab); ax.set_ylim(y+0.6,1.0)
ax.set_xlabel("observed / expected  (w)   →  stronger positive selection")
set_frame(ax,"open")
fig.suptitle("Selection on $\\it{KMT2C}$ by mutation class in three independent breast cohorts",
             fontsize=8,x=0.02,ha="left")
fig.text(0.02,0.015,"n = mutations observed in $\\it{KMT2C}$. Dashed line = neutral expectation. "
         "SCAN-B frameshift and nonsense estimates rest on 1 and 2 mutations respectively.",fontsize=6,color="#55606b")
fig.tight_layout(rect=[0,0.04,1,0.94]); fig.savefig(str(FIGURES / "wgs_breast_forest.png"),dpi=300)
print("re-rendered")

# ---------------------------------------------------------------- cell 83
import pandas as pd, numpy as np
from scipy.stats import chi2
tc=pd.read_csv(res_path("kmt2c_selection_results.csv")); wg=pd.read_csv(res_path("kmt2c_selection_wgs_breast.csv"))
def pois_ci(o): return (0.0 if o==0 else 0.5*chi2.ppf(0.025,2*o), 0.5*chi2.ppf(0.975,2*o+2))
def exc(w): return np.nan if not np.isfinite(w) else max(0.0,1-1/w)
SPEC=[  # (display dataset, arm, assay, n_samples, source df, cohort key, {class: row label})
 ("TCGA pan-cancer","Pan-cancer","exome",10549,tc,"Pan-cancer (TCGA, 33 projects)",
   {"missense":"missense [bg-normalised]","nonsense":"nonsense [bg-normalised]",
    "frameshift indel":"frameshift indel","in-frame indel":"in-frame indel"}),
 ("MSK-IMPACT 2017","Pan-cancer","panel",1667,tc,"Pan-cancer (MSK, msk_impact_2017)",{"SV breakpoint":"SV breakpoint"}),
 ("MSK MetTropism","Pan-cancer","panel",5410,tc,"Pan-cancer (MSK, msk_met_2021)",{"SV breakpoint":"SV breakpoint"}),
 ("MSK-CHORD","Pan-cancer","panel",5399,tc,"Pan-cancer (MSK, msk_chord_2024)",{"SV breakpoint":"SV breakpoint"}),
 ("TCGA-BRCA","Breast","exome",991,tc,"Breast (TCGA-BRCA)",
   {"missense":"missense [bg-normalised]","nonsense":"nonsense [bg-normalised]",
    "frameshift indel":"frameshift indel","in-frame indel":"in-frame indel"}),
 ("MSK breast","Breast","panel",861,tc,"Breast (MSK, breast_msk_2025)",{"SV breakpoint":"SV breakpoint"}),
 ("ICGC-560","Breast","WGS",546,wg,"ICGC-560 breast WGS",
   {"missense":"missense [intron-normalised]","nonsense":"nonsense [intron-normalised]",
    "frameshift indel":"frameshift indel","in-frame indel":"in-frame indel","SV breakpoint":"SV breakpoint"}),
 ("SCAN-B","Breast","WGS",222,wg,"SCAN-B breast WGS",
   {"missense":"missense [intron-normalised]","nonsense":"nonsense [intron-normalised]",
    "frameshift indel":"frameshift indel","in-frame indel":"in-frame indel","SV breakpoint":"SV breakpoint"}),
]
rows=[]
for ds,arm,assay,ns,df,key,m in SPEC:
    for cls,lab in m.items():
        r=df[(df.cohort==key)&(df.mutation_class==lab)]
        if r.empty: continue
        r=r.iloc[0]
        if not np.isfinite(r.ratio_w): continue
        rows.append({"dataset":ds,"arm":arm,"assay":assay,"n_samples":ns,"mutation_class":cls,
                     "observed":int(r.observed),"expected_neutral":float(r.expected_neutral),
                     "obs_over_exp":float(r.ratio_w),"w_ci_lo":float(r.w_ci_lo),"w_ci_hi":float(r.w_ci_hi),
                     "pct_under_selection":round(100*exc(float(r.ratio_w)),1),
                     "pct_ci_lo":round(100*exc(float(r.w_ci_lo)),1),"pct_ci_hi":round(100*exc(float(r.w_ci_hi)),1)})
S=pd.DataFrame(rows)
# pooled breast rows (sum observed and expected across datasets within a class)
for cls,sub in S[S.arm=="Breast"].groupby("mutation_class"):
    use=sub if cls!="SV breakpoint" else sub[sub.assay=="WGS"]
    o=int(use.observed.sum()); e=float(use.expected_neutral.sum())
    if e<=0: continue
    lo,hi=pois_ci(o); w=o/e
    rows.append({"dataset":"Breast pooled ("+", ".join(use.dataset)+")","arm":"Breast","assay":"pooled",
                 "n_samples":int(use.n_samples.sum()),"mutation_class":cls,"observed":o,
                 "expected_neutral":round(e,2),"obs_over_exp":round(w,3),"w_ci_lo":round(lo/e,3),
                 "w_ci_hi":round(hi/e,3),"pct_under_selection":round(100*exc(w),1),
                 "pct_ci_lo":round(100*exc(lo/e),1),"pct_ci_hi":round(100*exc(hi/e),1)})
S=pd.DataFrame(rows)
S.to_csv(str(RESULTS / "kmt2c_selection_summary_all.csv"),index=False)
print(S[["dataset","arm","assay","mutation_class","observed","expected_neutral","obs_over_exp","pct_under_selection","pct_ci_lo","pct_ci_hi"]].to_string(index=False))

# ---------------------------------------------------------------- cell 84
import matplotlib as mpl, matplotlib.pyplot as plt
apply_figure_style()
S2=S.copy(); S2.loc[S2.assay=="pooled","dataset"]="Breast pooled"
ROWORD=[("TCGA pan-cancer","exome, 10,549"),("MSK MetTropism","panel, 5,410"),("MSK-CHORD","panel, 5,399"),
        ("MSK-IMPACT 2017","panel, 1,667"),("TCGA-BRCA","exome, 991"),("MSK breast","panel, 861"),
        ("ICGC-560","WGS, 546"),("SCAN-B","WGS, 222"),("Breast pooled","1,759")]
COLORD=["missense","nonsense","frameshift indel","in-frame indel","SV breakpoint"]
M=np.full((len(ROWORD),len(COLORD)),np.nan); N=np.full(M.shape,"",dtype=object)
for i,(ds,_) in enumerate(ROWORD):
    for j,c in enumerate(COLORD):
        r=S2[(S2.dataset==ds)&(S2.mutation_class==c)]
        if r.empty: continue
        M[i,j]=r.iloc[0].pct_under_selection; N[i,j]=f"{M[i,j]:.0f}%\n(n={int(r.iloc[0].observed)})"
fig,ax=plt.subplots(figsize=(6.6,4.6))
im=ax.imshow(M,cmap="YlGnBu",vmin=0,vmax=100,aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if np.isnan(M[i,j]):
            ax.text(j,i,"n.d.",ha="center",va="center",fontsize=6.5,color="#999999")
        else:
            ax.text(j,i,N[i,j],ha="center",va="center",fontsize=6.5,
                    color="white" if M[i,j]>58 else "#1a1a1a")
ax.set_xticks(range(len(COLORD))); ax.set_xticklabels(["missense","nonsense","frameshift\nindel","in-frame\nindel","SV\nbreakpoint"])
ax.set_yticks(range(len(ROWORD))); ax.set_yticklabels([f"{a}  ({b})" for a,b in ROWORD])
ax.axhline(3.5,color="#333333",lw=1.1); ax.axhline(7.5,color="#bbbbbb",lw=0.7,ls=":")
ax.text(-0.46,-0.62,"PAN-CANCER",fontsize=6.5,fontweight="bold",color="#555555")
ax.text(-0.46,3.9,"BREAST",fontsize=6.5,fontweight="bold",color="#555555")
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
cb=fig.colorbar(im,ax=ax,fraction=0.035,pad=0.02); cb.set_label("% of observed mutations attributable to selection",fontsize=7)
cb.ax.tick_params(labelsize=6); cb.outline.set_visible(False)
fig.suptitle("$\\it{KMT2C}$: estimated proportion of variants under positive selection",fontsize=8.5,x=0.02,ha="left")
fig.text(0.02,0.015,"n = mutations observed in $\\it{KMT2C}$; each cell is observed / neutral expectation under that cohort's own "
         "background model,\nexpressed as (w−1)/w. n.d. = class not assayed by that platform. Pooled row sums observed and expected "
         "across breast datasets.",fontsize=5.8,color="#55606b")
fig.tight_layout(rect=[0,0.055,1,0.95]); fig.savefig(str(FIGURES / "selection_summary_heatmap.png"),dpi=300)
print("saved")

# ---------------------------------------------------------------- cell 85
fig,ax=plt.subplots(figsize=(7.0,4.7))
im=ax.imshow(M,cmap="YlGnBu",vmin=0,vmax=100,aspect="auto")
scanb_i=[i for i,(d,_) in enumerate(ROWORD) if d=="SCAN-B"][0]; inf_j=COLORD.index("in-frame indel")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if np.isnan(M[i,j]):
            txt="0 obs\n(no exp.)" if (i==scanb_i and j==inf_j) else "n.d."
            ax.text(j,i,txt,ha="center",va="center",fontsize=6.3,color="#8a8a8a")
        else:
            ax.text(j,i,N[i,j],ha="center",va="center",fontsize=6.5,
                    color="white" if M[i,j]>58 else "#1a1a1a")
ax.set_xticks(range(len(COLORD))); ax.set_xticklabels(["missense","nonsense","frameshift\nindel","in-frame\nindel","SV\nbreakpoint"])
ax.set_yticks(range(len(ROWORD))); ax.set_yticklabels([f"{a}  ({b})" for a,b in ROWORD])
ax.axhline(3.5,color="#333333",lw=1.1); ax.axhline(7.5,color="#bbbbbb",lw=0.7,ls=":")
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
cb=fig.colorbar(im,ax=ax,fraction=0.035,pad=0.02); cb.set_label("% of observed mutations attributable to selection",fontsize=7)
cb.ax.tick_params(labelsize=6); cb.outline.set_visible(False)
fig.suptitle("$\\it{KMT2C}$: estimated proportion of variants under positive selection",fontsize=8.5,x=0.02,ha="left")
fig.tight_layout(rect=[0.055,0.075,1,0.95])
inv=fig.transFigure.inverted()
for rows_,lab in [((0,3),"PAN-CANCER"),((4,8),"BREAST")]:
    yc=np.mean([inv.transform(ax.transData.transform((0,r)))[1] for r in rows_])
    fig.text(0.012,yc,lab,rotation=90,fontsize=6.5,fontweight="bold",color="#555555",ha="left",va="center")
fig.text(0.02,0.012,"n = mutations observed in $\\it{KMT2C}$; each cell is observed / neutral expectation under that cohort's own background model, "
         "expressed as (w−1)/w.\nn.d. = class not assayed by that platform; '0 obs' = assayed, none seen, expectation not estimable. "
         "Pooled row sums observed and expected across breast datasets.",fontsize=5.8,color="#55606b")
fig.savefig(str(FIGURES / "selection_summary_heatmap.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("text overlaps:",sum(1 for i,(a,ba) in enumerate(ts) for b,bb in ts[i+1:] if ba.overlaps(bb)))

# ---------------------------------------------------------------- cell 120
import matplotlib as mpl, matplotlib.pyplot as plt
apply_figure_style()
fig,axes=plt.subplots(1,2,figsize=(7.2,3.3))
ax=axes[0]
ax.plot(emp.rt_mid,emp.bp_per_Mb_560,"o-",color="#1f5c8b",ms=4,lw=1.3,label="ICGC-560")
ax.plot(emp.rt_mid,emp.bp_per_Mb_scanb,"s-",color="#c0392b",ms=4,lw=1.3,label="SCAN-B")
ax.axvline(k_rt,color="#444444",lw=0.9,ls="--")
ax.text(k_rt,ax.get_ylim()[1]*0.97,"  $\\it{KMT2C}$",fontsize=6.5,va="top",ha="left",color="#444444")
ax.set_xlabel("Repli-seq wavelet signal, MCF-7\n(higher = earlier replication)")
ax.set_ylabel("SV breakpoints per Mb")
ax.set_title("Breakpoints concentrate in early-replicating DNA",fontsize=8,loc="left")
ax.legend(frameon=False,fontsize=6.5,loc="lower right"); set_frame(ax,"open")
ax=axes[1]
labels=["uniform\ngenome length","timing + gene-density\nmodel","matched 300 kb\nwindows"]
x=np.arange(3); wd=0.36
v560=[1.82,1.607,1.74]; vscb=[2.78,2.382,2.40]
ax.bar(x-wd/2,v560,wd,color="#1f5c8b",label="ICGC-560")
ax.bar(x+wd/2,vscb,wd,color="#c0392b",label="SCAN-B")
for xi,(a,b) in enumerate(zip(v560,vscb)):
    ax.text(xi-wd/2,a,f"{a:.2f}",ha="center",va="bottom",fontsize=6)
    ax.text(xi+wd/2,b,f"{b:.2f}",ha="center",va="bottom",fontsize=6)
ax.axhline(1,color="#777777",lw=0.9,ls="--")
ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylabel("observed / expected breakpoints")
ax.set_ylim(0,3.3); ax.set_title("Excess persists under every null",fontsize=8,loc="left")
ax.legend(frameon=False,fontsize=6.5,loc="upper right"); set_frame(ax,"open")
fig.suptitle("$\\it{KMT2C}$ SV breakpoints: replication-timing and transcription-aware null",fontsize=8.5,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.92]); fig.savefig(str(FIGURES / "sv_null_model.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",sum(1 for i,(a,ba) in enumerate(ts) for b,bb in ts[i+1:] if ba.overlaps(bb)))

# ---------------------------------------------------------------- cell 121
fig,axes=plt.subplots(1,2,figsize=(7.2,3.5))
ax=axes[0]
ax.plot(emp.rt_mid,emp.bp_per_Mb_560,"o-",color="#1f5c8b",ms=4,lw=1.3,label="ICGC-560")
ax.plot(emp.rt_mid,emp.bp_per_Mb_scanb,"s-",color="#c0392b",ms=4,lw=1.3,label="SCAN-B")
ax.axvline(k_rt,color="#444444",lw=0.9,ls="--")
ax.text(k_rt-1.5,ax.get_ylim()[1]*0.60,"$\\it{KMT2C}$",fontsize=6.5,va="top",ha="right",color="#444444")
ax.set_xlabel("Repli-seq wavelet signal, MCF-7\n(higher = earlier replication)")
ax.set_ylabel("SV breakpoints per Mb")
ax.set_title("Breakpoints concentrate in early-replicating DNA",fontsize=8,loc="left")
ax.legend(frameon=False,fontsize=6.5,loc="lower right"); set_frame(ax,"open")
ax=axes[1]
x=np.arange(3); wd=0.36
ax.bar(x-wd/2,v560,wd,color="#1f5c8b",label="ICGC-560")
ax.bar(x+wd/2,vscb,wd,color="#c0392b",label="SCAN-B")
for xi,(a,b) in enumerate(zip(v560,vscb)):
    ax.text(xi-wd/2,a,f"{a:.2f}",ha="center",va="bottom",fontsize=6)
    ax.text(xi+wd/2,b,f"{b:.2f}",ha="center",va="bottom",fontsize=6)
ax.axhline(1,color="#777777",lw=0.9,ls="--")
ax.set_xticks(x); ax.set_xticklabels(["uniform\ngenome length","timing + gene-density\nmodel","matched 300 kb\nwindows"])
ax.set_ylabel("observed / expected breakpoints"); ax.set_ylim(0,3.4)
ax.set_title("Estimate by choice of null model",fontsize=8,loc="left")
ax.legend(frameon=False,fontsize=6.5,loc="upper right"); set_frame(ax,"open")
fig.suptitle("$\\it{KMT2C}$ SV breakpoints under a replication-timing and transcription-aware null",fontsize=8.5,x=0.02,ha="left")
fig.text(0.02,0.015,"Deciles of MCF-7 Repli-seq signal, breakpoints normalised to covered bases. Under the covariate model the pooled breast-WGS "
    "estimate is w = 1.86 (95% CI 1.11–3.11,\noverdispersion-adjusted, $\\phi$ = 3.3); per cohort 1.61 (0.76–3.41) and 2.38 (1.25–4.54). "
    "Dashed line = neutral expectation.",fontsize=5.8,color="#55606b")
fig.tight_layout(rect=[0,0.07,1,0.92]); fig.savefig(str(FIGURES / "sv_null_model.png"),dpi=300)
print("re-rendered")

# ---------------------------------------------------------------- cell 167
import matplotlib as mpl, matplotlib.pyplot as plt
apply_figure_style()
order=["two somatic truncating hits","hit + LOH, single retained copy","hit + LOH, multiple retained copies",
       "one hit, no LOH","CN unavailable"]
vals=[int(tt.get(k,0)) for k in order]
colr=["#1a5c3a","#2e8b57","#9ec9a8","#c9ced4","#eceef0"]
fig,axes=plt.subplots(1,2,figsize=(7.2,3.2))
ax=axes[0]
lab=["two somatic\ntruncating hits","hit + LOH,\n1 retained copy","hit + LOH,\n≥2 retained copies","one hit,\nno LOH","CN\nunavailable"]
b=ax.bar(range(5),vals,color=colr,edgecolor="#555555",linewidth=0.4)
for x,v in enumerate(vals): ax.text(x,v,str(v),ha="center",va="bottom",fontsize=7)
ax.set_xticks(range(5)); ax.set_xticklabels(lab); ax.set_ylabel("tumours")
ax.set_ylim(0,max(vals)*1.25); set_frame(ax,"open")
ax.annotate("", xy=(1.5,max(vals)*1.12), xytext=(-0.4,max(vals)*1.12),
            arrowprops=dict(arrowstyle="-",lw=1.0,color="#1a5c3a"))
ax.text(0.55,max(vals)*1.14,"no wild-type copy left: 4 / 29 (14%)",fontsize=6.5,color="#1a5c3a",ha="center")
ax.set_title("Second hit in 30 truncating-mutant tumours",fontsize=8,loc="left")
ax=axes[1]
grp=["$\\it{KMT2C}$-truncating\n(n=29)","no $\\it{KMT2C}$ coding\nmutation (n=502)"]
loh=[100*8/29,100*127/502]
ax.bar(range(2),loh,color=["#2e8b57","#9a9a9a"],width=0.55,edgecolor="#555555",linewidth=0.4)
for x,v in enumerate(loh): ax.text(x,v,f"{v:.0f}%",ha="center",va="bottom",fontsize=7)
ax.set_xticks(range(2)); ax.set_xticklabels(grp); ax.set_ylabel("tumours with LOH at $\\it{KMT2C}$ (%)")
ax.set_ylim(0,42); set_frame(ax,"open")
ax.text(0.5,37,"OR 1.12, Fisher $p$ = 0.83",fontsize=6.5,ha="center",color="#444444")
ax.set_title("LOH is not enriched in mutant tumours",fontsize=8,loc="left")
fig.suptitle("Biallelic inactivation of $\\it{KMT2C}$ in 560 breast whole genomes (ICGC-560)",fontsize=8.5,x=0.02,ha="left")
fig.text(0.02,0.015,"LOH = minor allele copy number 0 at the locus (Battenberg). Truncating = nonsense, frameshift or essential splice. "
         "Background LOH at 7q36 is 25.4% of the cohort,\nso the 8 observed 'hit + LOH' tumours match the 7.4 expected by chance.",
         fontsize=5.8,color="#55606b")
fig.tight_layout(rect=[0,0.06,1,0.93]); fig.savefig(str(FIGURES / "biallelic_kmt2c.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",sum(1 for i,(a_,ba) in enumerate(ts) for b_,bb in ts[i+1:] if ba.overlaps(bb)))

# ---------------------------------------------------------------- cell 168
fig,axes=plt.subplots(1,2,figsize=(7.2,3.3))
ax=axes[0]
lab=["2 hits","hit + LOH\n(1 copy left)","hit + LOH\n(≥2 copies)","1 hit,\nno LOH","CN n/a"]
ax.bar(range(5),vals,color=colr,edgecolor="#555555",linewidth=0.4)
for x,v in enumerate(vals): ax.text(x,v,str(v),ha="center",va="bottom",fontsize=7)
ax.set_xticks(range(5)); ax.set_xticklabels(lab,fontsize=6.5); ax.set_ylabel("tumours")
ax.set_ylim(0,max(vals)*1.32); set_frame(ax,"open")
ax.plot([-0.35,1.35],[max(vals)*1.16]*2,color="#1a5c3a",lw=1.0)
ax.text(0.5,max(vals)*1.19,"no wild-type copy left\n4 / 29 (14%)",fontsize=6.5,color="#1a5c3a",ha="center",va="bottom")
ax.set_title("Second hit in 30 truncating-mutant tumours",fontsize=8,loc="left")
ax=axes[1]
ax.bar(range(2),loh,color=["#2e8b57","#9a9a9a"],width=0.55,edgecolor="#555555",linewidth=0.4)
for x,v in enumerate(loh): ax.text(x,v,f"{v:.0f}%",ha="center",va="bottom",fontsize=7)
ax.set_xticks(range(2)); ax.set_xticklabels(grp,fontsize=6.5)
ax.set_ylabel("tumours with LOH at $\\it{KMT2C}$ (%)")
ax.set_ylim(0,42); set_frame(ax,"open")
ax.text(0.5,38,"OR 1.12, Fisher $p$ = 0.83",fontsize=6.5,ha="center",color="#444444")
ax.set_title("LOH is not enriched in mutant tumours",fontsize=8,loc="left")
fig.suptitle("Biallelic inactivation of $\\it{KMT2C}$ in 560 breast whole genomes (ICGC-560)",fontsize=8.5,x=0.02,ha="left")
fig.text(0.02,0.015,"LOH = minor allele copy number 0 at the locus (Battenberg). Truncating = nonsense, frameshift or essential splice. "
         "Background LOH at 7q36 is 25.4% of the cohort,\nso the 8 observed 'hit + LOH' tumours match the 7.4 expected by chance.",
         fontsize=5.8,color="#55606b")
fig.tight_layout(rect=[0,0.07,1,0.93]); fig.savefig(str(FIGURES / "biallelic_kmt2c.png"),dpi=300)
print("re-rendered")

# ---------------------------------------------------------------- cell 195   (first 8 lines only; the remainder errored and was superseded below)
ic=pd.read_csv(res_path("kmt2c_biallelic_icgc560.csv"))
ict=ic[ic.n_trunc>0].tier.value_counts()
TIERS=["two somatic truncating hits","hit + LOH, single retained copy","hit + LOH, multiple retained copies","one hit, no LOH"]
def frac(t,ev): return [100*int(t.get(x,0))/ev for x in TIERS]
rowsf=[("ICGC-560 WGS\n(breast, n=29)",frac(ict,29)),
       ("TCGA-BRCA\n(breast, n=58)",frac(A[A.project=="TCGA-BRCA"][lambda d:d.n_trunc>0].tier.value_counts(),58)),
       ("TCGA pan-cancer\n(n=316)",frac(A[A.n_trunc>0].tier.value_counts(),316))]
import matplotlib as mpl, matplotlib.pyplot as plt

# ---------------------------------------------------------------- cell 197
grp=["ICGC-560\n(breast WGS)","TCGA-BRCA","TCGA\npan-cancer"]
mut=[100*8/29,100*4/58,100*38/316]; non=[100*127/502,100*140/904,100*998/9157]
fig,axes=plt.subplots(1,2,figsize=(7.4,3.6))
ax=axes[0]; colr=["#1a5c3a","#2e8b57","#9ec9a8","#c9ced4"]
lab=["two somatic hits","hit + LOH, 1 copy left","hit + LOH, ≥2 copies","one hit, no LOH"]
left=np.zeros(3)
for j,(c,l) in enumerate(zip(colr,lab)):
    v=[r[1][j] for r in rowsf]
    ax.barh(range(3),v,left=left,color=c,label=l,height=0.6,edgecolor="white",linewidth=0.6)
    for i,(x0,xx) in enumerate(zip(left,v)):
        if xx>5: ax.text(x0+xx/2,i,f"{xx:.0f}",ha="center",va="center",fontsize=6.5,
                         color="white" if j<2 else "#1a1a1a")
    left=left+np.array(v)
ax.set_yticks(range(3)); ax.set_yticklabels([r[0] for r in rowsf],fontsize=6.5)
ax.set_xlabel("% of truncating-mutant tumours"); ax.set_xlim(0,100); set_frame(ax,"open")
ax.legend(frameon=False,fontsize=6,loc="upper center",bbox_to_anchor=(0.5,-0.26),ncol=2)
ax.set_title("Most truncating mutations stay monoallelic",fontsize=8,loc="left")
ax=axes[1]
x=np.arange(3); wd=0.36
ax.bar(x-wd/2,mut,wd,color="#2e8b57",label="$\\it{KMT2C}$-truncating")
ax.bar(x+wd/2,non,wd,color="#9a9a9a",label="no truncating mutation")
for xi,(a_,b_) in enumerate(zip(mut,non)):
    ax.text(xi-wd/2,a_,f"{a_:.0f}%",ha="center",va="bottom",fontsize=6.5)
    ax.text(xi+wd/2,b_,f"{b_:.0f}%",ha="center",va="bottom",fontsize=6.5)
ax.set_xticks(x); ax.set_xticklabels(grp,fontsize=6.5); ax.set_ylabel("tumours with LOH at $\\it{KMT2C}$ (%)")
ax.set_ylim(0,40); set_frame(ax,"open"); ax.legend(frameon=False,fontsize=6.5,loc="upper right")
for xi,pv in enumerate(["$p$ = 0.83","$p$ = 0.087","$p$ = 0.52"]):
    ax.text(xi,31,pv,ha="center",fontsize=6,color="#444444")
ax.set_title("LOH is never enriched in mutant tumours",fontsize=8,loc="left")
fig.suptitle("Biallelic inactivation of $\\it{KMT2C}$: ICGC-560, TCGA-BRCA and TCGA pan-cancer",fontsize=8.5,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(str(FIGURES / "biallelic_tcga.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",sum(1 for i,(a_,ba) in enumerate(ts) for b_,bb in ts[i+1:] if ba.overlaps(bb)))

# ---------------------------------------------------------------- cell 198
fig,axes=plt.subplots(1,2,figsize=(7.4,3.6))
ax=axes[0]
left=np.zeros(3)
for j,(c,l) in enumerate(zip(colr,lab)):
    v=[r[1][j] for r in rowsf]
    ax.barh(range(3),v,left=left,color=c,label=l,height=0.6,edgecolor="white",linewidth=0.6)
    for i,(x0,xx) in enumerate(zip(left,v)):
        if xx>5: ax.text(x0+xx/2,i,f"{xx:.0f}",ha="center",va="center",fontsize=6.5,
                         color="white" if j<2 else "#1a1a1a")
    left=left+np.array(v)
ax.set_yticks(range(3)); ax.set_yticklabels([r[0] for r in rowsf],fontsize=6.5)
ax.set_xlabel("% of truncating-mutant tumours"); ax.set_xlim(0,100); set_frame(ax,"open")
ax.legend(frameon=False,fontsize=6,loc="upper center",bbox_to_anchor=(0.5,-0.26),ncol=2)
ax.set_title("Most truncating mutations stay monoallelic",fontsize=8,loc="left")
ax=axes[1]
ax.bar(x-wd/2,mut,wd,color="#2e8b57",label="$\\it{KMT2C}$-truncating")
ax.bar(x+wd/2,non,wd,color="#9a9a9a",label="no truncating mutation")
for xi,(a_,b_) in enumerate(zip(mut,non)):
    ax.text(xi-wd/2,a_,f"{a_:.0f}%",ha="center",va="bottom",fontsize=6.5)
    ax.text(xi+wd/2,b_,f"{b_:.0f}%",ha="center",va="bottom",fontsize=6.5)
    ax.text(xi,max(a_,b_)+3.2,["$p$ = 0.83","$p$ = 0.087","$p$ = 0.52"][xi],ha="center",fontsize=6,color="#444444")
ax.set_xticks(x); ax.set_xticklabels(grp,fontsize=6.5); ax.set_ylabel("tumours with LOH at $\\it{KMT2C}$ (%)")
ax.set_ylim(0,42); set_frame(ax,"open")
ax.legend(frameon=False,fontsize=6.5,loc="upper right",bbox_to_anchor=(1.02,1.04))
ax.set_title("LOH is never enriched in mutant tumours",fontsize=8,loc="left")
fig.suptitle("Biallelic inactivation of $\\it{KMT2C}$: ICGC-560, TCGA-BRCA and TCGA pan-cancer",fontsize=8.5,x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(str(FIGURES / "biallelic_tcga.png"),dpi=300)
r=fig.canvas.get_renderer()
ts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print("overlaps:",sum(1 for i,(a_,ba) in enumerate(ts) for b_,bb in ts[i+1:] if ba.overlaps(bb)))
