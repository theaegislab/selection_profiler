"""ICGC-560 and SCAN-B breast WGS: pull KMT2C-window substitutions and indels, classify them
against the GRCh37 CDS, and compute dN/dS plus an intron-calibrated rate model.
Needs the local Drive folder (config.LOCAL_DATA_ROOT).
Outputs: results/kmt2c_selection_wgs_breast.csv.

Assembled from the interactive session, cells 64, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78.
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


# ---------------------------------------------------------------- cell 64
import requests, json, os
os.makedirs("wgs",exist_ok=True)
E37="https://grch37.rest.ensembl.org"; S=requests.Session()
S.headers.update({"Content-Type":"application/json","Accept":"application/json"})
LO,HI=149832010,154133090
seq=[]
for s in range(LO,HI+1,1000000):
    e=min(s+999999,HI)
    r=S.get(f"{E37}/sequence/region/human/7:{s}..{e}:1",timeout=600)
    seq.append((s,e,r.status_code,r.json().get("seq","").upper() if r.status_code==200 else ""))
WIN="".join(x[3] for x in seq)
print("chunks:",[(x[0],x[2],len(x[3])) for x in seq])
print("window len:",len(WIN),"expected:",HI-LO+1)
json.dump({"lo":LO,"hi":HI},open("wgs/window.json","w"))
open("wgs/window_seq.txt","w").write(WIN)

# ---------------------------------------------------------------- cell 68
cdsreg=[]
for s in range(LO,HI+1,1000000):
    e=min(s+999999,HI)
    r=S.get(f"{E37}/overlap/region/human/7:{s}..{e}?feature=cds",timeout=600)
    if r.status_code==200: cdsreg+=r.json()
    else: print("ERR",s,r.status_code,r.text[:120])
print("cds features:",len(cdsreg))
import numpy as np
mask=np.zeros(HI-LO+1,bool)
for f in cdsreg:
    a=max(f["start"],LO); b=min(f["end"],HI)
    if a<=b: mask[a-LO:b-LO+1]=True
print("coding bases in window:",int(mask.sum()),f"({100*mask.mean():.2f}%)")
np.save("wgs/window_cds_mask.npy",mask)

# ---------------------------------------------------------------- cell 69
import pandas as pd, numpy as np
from scipy.stats import beta, chi2
B4="ACGT"; b2i={b:i for i,b in enumerate(B4)}; comp_i=np.array([3,2,1,0]); COMP={'A':'T','T':'A','G':'C','C':'G','N':'N'}
CH=[]
for r_ in "CT":
    for a_ in [x for x in B4 if x!=r_]:
        for f5 in B4:
            for f3 in B4: CH.append((f5+r_+f3)+">"+a_)
ch2idx={c:i for i,c in enumerate(CH)}
def channel_idx(f5,ref,f3,alt):
    pur=(ref==0)|(ref==2)
    r=np.where(pur,comp_i[ref],ref); a5=np.where(pur,comp_i[f3],f5); a3=np.where(pur,comp_i[f5],f3)
    al=np.where(pur,comp_i[alt],alt)
    return (((r==3).astype(int)*3+np.where(al<r,al,al-1))*4+a5)*4+a3
def chan_str(tri,alt):
    if tri[1] in "AG": tri="".join(COMP[b] for b in reversed(tri)); alt=COMP[alt]
    return tri+">"+alt

WIN=open("wgs/window_seq.txt").read().strip(); LO,HI=149832010,154133090
mask=np.load("wgs/window_cds_mask.npy")
lut=np.full(256,-1,np.int8)
for ch,i in b2i.items(): lut[ord(ch)]=i
W=lut[np.frombuffer(WIN.encode(),dtype="S1").view(np.uint8)]
valid=(W>=0); valid[0]=valid[-1]=False
neutral=valid&(~mask)
neutral[1:]&=valid[:-1]; neutral[:-1]&=valid[1:]
idx=np.where(neutral)[0]
S_neu=np.zeros(96,np.int64)
for alt in range(4):
    m=W[idx]!=alt
    ii=idx[m]
    np.add.at(S_neu,channel_idx(W[ii-1],W[ii],W[ii+1],np.full(ii.shape,alt)),1)
print("neutral positions:",len(idx),"| site-alt combos:",S_neu.sum())

sites=pd.read_pickle("kmt2c_sites.pkl")   # GRCh37
sites["chidx"]=sites.channel.map(ch2idx)
K=np.zeros((96,3))
for j,cl in enumerate(["synonymous","missense","nonsense"]):
    v=sites[sites.cls==cl].groupby("chidx").size(); K[v.index.astype(int),j]=v.values
site_key={(int(p),a):c for p,a,c in zip(sites.gpos,sites.galt,sites.cls)}
print("KMT2C GRCh37 CDS site-alt keys:",len(site_key))

# ---------------------------------------------------------------- cell 70
COLS=["sample","chrom","pos","ref","alt","filter","gene","type","effect"]
def load_win(p):
    d=pd.read_csv(p,sep="\t",names=COLS,dtype={"chrom":str,"pos":int},low_memory=False)
    return d
W560=load_win("wgs/icgc560_subs.window.tsv"); WSCB=load_win("wgs/scanb_subs.window.tsv")
for nm,d in [("ICGC-560",W560),("SCAN-B",WSCB)]:
    print(nm,"window subs:",len(d),"| PASS:",(d["filter"]=="PASS").sum(),"| samples:",d["sample"].nunique())
    print("   KMT2C-gene rows:",(d.gene=="KMT2C").sum(),"| effects:",d[d.gene=="KMT2C"].effect.value_counts().head(6).to_dict())

# ---------------------------------------------------------------- cell 71
print("ICGC-560 window gene labels:",W560.gene.value_counts().head(8).to_dict())
KMT2C_SPAN=(151832010,152133090)
def annotate(d):
    d=d[(d["filter"]=="PASS")&d.ref.isin(list("ACGT"))&d.alt.isin(list("ACGT"))].copy()
    d["cls"]=[site_key.get((p,a)) for p,a in zip(d.pos,d.alt)]
    return d
A560=annotate(W560); ASCB=annotate(WSCB)
for nm,d in [("ICGC-560",A560),("SCAN-B",ASCB)]:
    print(nm,"| coding KMT2C hits by class:",d.cls.value_counts(dropna=True).to_dict())
    inspan=d[(d.pos>=KMT2C_SPAN[0])&(d.pos<=KMT2C_SPAN[1])]
    print("   subs inside KMT2C gene span:",len(inspan),"| of which coding:",inspan.cls.notna().sum())
# cross-check against the cohorts' own annotation where present
x=ASCB[ASCB.cls.notna()]
print("\nSCAN-B concordance (my class vs file effect):")
print(pd.crosstab(x.cls,x.effect).to_string())

# ---------------------------------------------------------------- cell 72
def neutral_counts(d):
    dd=d[(d["filter"]=="PASS")&d.ref.isin(list("ACGT"))&d.alt.isin(list("ACGT"))]
    off=dd.pos.values-LO
    keep=(off>=0)&(off<len(mask))&(~mask[np.clip(off,0,len(mask)-1)])
    dd=dd[keep]
    ch=[chan_str(WIN[p-1-LO:p+2-LO],a) for p,a in zip(dd.pos,dd.alt)]
    v=pd.Series(ch).map(ch2idx)
    return np.bincount(v.dropna().astype(int),minlength=96), len(dd)
n560,t560=neutral_counts(W560); nscb,tscb=neutral_counts(WSCB)
q_pool=(n560+nscb)/ (n560.sum()+nscb.sum())
print("neutral subs used — ICGC-560:",t560," SCAN-B:",tscb)

def expected_local(nch,k=96.0):
    N=nch.sum(); spec=(nch+k*q_pool)/(N+k)
    r=np.divide(spec*N,S_neu.astype(float),out=np.zeros(96),where=S_neu>0)
    return r@K

def ratio_ci(ox,os_,Ex,Es,alpha=0.05):
    T=ox+os_
    if T==0 or Ex==0 or Es==0: return (np.nan,np.nan,np.nan)
    w=(ox/Ex)/(os_/Es) if os_>0 else np.inf
    lo_p=beta.ppf(alpha/2,ox,T-ox+1) if ox>0 else 0.0
    hi_p=beta.ppf(1-alpha/2,ox+1,T-ox) if ox<T else 1.0
    f=Es/Ex
    return w,(lo_p/(1-lo_p))*f if lo_p<1 else np.inf,(hi_p/(1-hi_p))*f if hi_p<1 else np.inf
def pois_ci(o): return (0.0 if o==0 else 0.5*chi2.ppf(0.025,2*o), 0.5*chi2.ppf(0.975,2*o+2))

out=[]
for nm,A,nch,nsamp in [("ICGC-560 breast WGS",A560,n560,546),("SCAN-B breast WGS",ASCB,nscb,222)]:
    E=expected_local(nch); obs={c:int((A.cls==c).sum()) for c in ["synonymous","missense","nonsense"]}
    print(f"\n{nm}: obs {obs} | expected syn/mis/non {np.round(E,2)}")
    lo,hi=pois_ci(obs["synonymous"])
    out.append((nm,"synonymous (calibration)",obs["synonymous"],E[0],obs["synonymous"]/E[0],lo/E[0],hi/E[0]))
    for j,cl in [(1,"missense"),(2,"nonsense")]:
        w,l,h=ratio_ci(obs[cl],obs["synonymous"],E[j],E[0]); out.append((nm,cl,obs[cl],E[j]*obs["synonymous"]/E[0],w,l,h))
pd.set_option("display.width",200)
print(pd.DataFrame(out,columns=["cohort","class","obs","exp","w","lo","hi"]).round(3).to_string(index=False))

# ---------------------------------------------------------------- cell 73
gs,ge=KMT2C_SPAN
intr=np.zeros(len(mask),bool); intr[gs-LO:ge-LO+1]=True
intr&=neutral          # gene span, non-coding, valid context
idxI=np.where(intr)[0]
S_intr=np.zeros(96,np.int64)
for alt in range(4):
    m=W[idxI]!=alt; ii=idxI[m]
    np.add.at(S_intr,channel_idx(W[ii-1],W[ii],W[ii+1],np.full(ii.shape,alt)),1)
print("KMT2C intronic positions:",len(idxI))

def intron_subs(d):
    dd=d[(d["filter"]=="PASS")&d.ref.isin(list("ACGT"))&d.alt.isin(list("ACGT"))]
    off=dd.pos.values-LO
    keep=(off>=0)&(off<len(mask))&intr[np.clip(off,0,len(mask)-1)]
    return int(keep.sum())
i560=intron_subs(W560); iscb=intron_subs(WSCB)
print("KMT2C intronic subs — ICGC-560:",i560," SCAN-B:",iscb)
print(f"rate ratio (KMT2C introns vs 4.3Mb window): "
      f"ICGC-560 {(i560/len(idxI))/(t560/len(idx)):.2f}, SCAN-B {(iscb/len(idxI))/(tscb/len(idx)):.2f}")

def expected_intron(nch,n_intr,k=96.0):
    N=nch.sum(); q=(nch+k*q_pool)/(N+k)
    R=n_intr/float((q*S_intr).sum())
    return (q*R)@K

res2=[]
for nm,A,nch,nin,nsamp in [("ICGC-560 breast WGS",A560,n560,i560,546),
                           ("SCAN-B breast WGS",ASCB,nscb,iscb,222)]:
    E=expected_intron(nch,nin); obs={c:int((A.cls==c).sum()) for c in ["synonymous","missense","nonsense"]}
    lo,hi=pois_ci(obs["synonymous"])
    res2.append((nm,nsamp,"synonymous (calibration)",obs["synonymous"],round(E[0],2),
                 round(obs["synonymous"]/E[0],3),round(lo/E[0],3),round(hi/E[0],3)))
    for j,cl in [(1,"missense"),(2,"nonsense")]:
        w,l,h=ratio_ci(obs[cl],obs["synonymous"],E[j],E[0])
        res2.append((nm,nsamp,cl+" (dN/dS)",obs[cl],round(E[j]*obs["synonymous"]/E[0],2),round(w,3),round(l,3),round(h,3)))
        oe=obs[cl]/E[j]; pl,ph=pois_ci(obs[cl])
        res2.append((nm,nsamp,cl+" [intron-normalised]",obs[cl],round(E[j],2),round(oe,3),round(pl/E[j],3),round(ph/E[j],3)))
print(pd.DataFrame(res2,columns=["cohort","n_samples","class","obs","exp","w","lo","hi"]).to_string(index=False))

# ---------------------------------------------------------------- cell 74
for nm,A,W_ in [("ICGC-560",A560,W560),("SCAN-B",ASCB,WSCB)]:
    cod=A[A.cls.notna()]
    pos_counts=cod.groupby("pos").size().sort_values(ascending=False)
    dd=W_[(W_.pos>=gs)&(W_.pos<=ge)]
    off=dd.pos.values-LO
    ino=dd[intr[np.clip(off,0,len(mask)-1)]]
    ipos=ino.groupby("pos").size()
    print(f"\n{nm}: coding subs {len(cod)} at {cod.pos.nunique()} distinct positions "
          f"(max recurrence {pos_counts.max() if len(pos_counts) else 0}); "
          f"intronic subs {len(ino)} at {ino.pos.nunique()} distinct positions (max recurrence {ipos.max() if len(ipos) else 0})")
    print("   recurrent coding positions:",{int(k):int(v) for k,v in pos_counts[pos_counts>1].items()})
    print("   coding subs per exon-codon region:",
          cod.assign(codon=cod.pos.map(dict(zip(sites.gpos,sites.codon)))).codon.describe()[["min","50%","max"]].round(0).to_dict())

# ---------------------------------------------------------------- cell 75
n_cod_bp=int(mask.sum()); n_non_bp=int(neutral.sum())
for nm,W_ in [("ICGC-560",W560),("SCAN-B",WSCB)]:
    dd=W_[(W_["filter"]=="PASS")&W_.ref.isin(list("ACGT"))&W_.alt.isin(list("ACGT"))]
    off=dd.pos.values-LO; off=np.clip(off,0,len(mask)-1)
    nc=int(mask[off].sum()); nn=int(neutral[off].sum())
    rc=nc/n_cod_bp; rn=nn/n_non_bp
    print(f"{nm}: coding-position subs {nc} over {n_cod_bp:,} bp = {rc*1e3:.3f} /kb | "
          f"non-coding {nn} over {n_non_bp:,} bp = {rn*1e3:.3f} /kb | coding/non-coding rate ratio {rc/rn:.2f}")

# ---------------------------------------------------------------- cell 76
asm=S.get(f"{E37}/info/assembly/homo_sapiens?",timeout=120).json()
chrlen={k["name"]:k["length"] for k in asm["top_level_region"] if k["coord_system"]=="chromosome"}
GENOME=sum(v for k,v in chrlen.items() if k in [str(i) for i in range(1,23)]+["X"])
print("GRCh37 chr1-22+X length:",f"{GENOME:,}","| chr7:",f"{chrlen['7']:,}")
cds_pos_set=set(int(p) for p in sites.gpos.unique())
SPAN=ge-gs+1
I560=pd.read_csv("wgs/icgc560_indels.window.tsv",sep="\t",names=COLS,dtype={"chrom":str,"pos":int})
ISCB=pd.read_csv("wgs/scanb_indels.window.tsv",sep="\t",names=COLS,dtype={"chrom":str,"pos":int})
def indel_stats(d):
    d=d[d["filter"]=="PASS"].copy()
    d["ilen"]=[abs(len(str(r))-len(str(a))) for r,a in zip(d.ref,d.alt)]
    d=d[d.ilen>0]
    cod=d[[p in cds_pos_set for p in d.pos]]
    off=np.clip(d.pos.values-LO,0,len(mask)-1)
    ino=d[intr[off]]
    return cod,ino
out3=[]
for nm,d in [("ICGC-560 breast WGS",I560),("SCAN-B breast WGS",ISCB)]:
    cod,ino=indel_stats(d)
    fs=int((cod.ilen%3!=0).sum()); inf=int((cod.ilen%3==0).sum())
    fs_frac_neu=float((ino.ilen%3!=0).mean()) if len(ino) else np.nan
    rate=len(ino)/len(idxI)
    e_tot=rate*KM_CDS if (KM_CDS:=14736) else 0
    e_fs=e_tot*fs_frac_neu; e_if=e_tot*(1-fs_frac_neu)
    for cls,o,e in [("frameshift indel",fs,e_fs),("in-frame indel",inf,e_if)]:
        pl,ph=pois_ci(o)
        out3.append((nm,cls,o,round(e,3),round(o/e,2) if e>0 else np.nan,
                     round(pl/e,2) if e>0 else np.nan,round(ph/e,2) if e>0 else np.nan))
    print(f"{nm}: KMT2C coding indels fs={fs} inframe={inf} | intronic indels {len(ino)} "
          f"(frameshift-length fraction {fs_frac_neu:.2f}) -> expected total {e_tot:.2f}")
print(pd.DataFrame(out3,columns=["cohort","class","obs","exp","w","lo","hi"]).to_string(index=False))

# --- SV breakpoints
bp560=pd.read_csv("wgs/icgc560_breakpoints.tsv",sep="\t",dtype={"chr":str})
SVSCB=pd.read_csv("{LOCAL}/Lund/calls/rearrangements/rearrangements.bulk.1639.simple.filtered.pub",
                  sep="\t",header=None,dtype={0:str,3:str})
bpscb=pd.concat([SVSCB[[0,1,7]].rename(columns={0:"chr",1:"position",7:"sample"}),
                 SVSCB[[3,4,7]].rename(columns={3:"chr",4:"position",7:"sample"})],ignore_index=True)
out4=[]
for nm,b,ns in [("ICGC-560 breast WGS",bp560,544),("SCAN-B breast WGS",bpscb,235)]:
    b=b[b.chr.isin([str(i) for i in range(1,23)]+["X"])]
    tot=len(b); o=int(((b.chr=="7")&(b.position>=gs)&(b.position<=ge)).sum())
    e=tot*SPAN/GENOME; pl,ph=pois_ci(o)
    nwin=GENOME//SPAN
    cnt=b.assign(w=(b.position//SPAN).astype(int)).groupby(["chr","w"]).size()
    pct=100*float((cnt<o).sum()+ (nwin-len(cnt)))/nwin
    out4.append((nm,ns,tot,o,round(e,2),round(o/e,2),round(pl/e,2),round(ph/e,2),round(pct,2)))
print(pd.DataFrame(out4,columns=["cohort","n_samples","total_bp","obs_KMT2C","exp","w","lo","hi","genome_pctile"]).to_string(index=False))

# ---------------------------------------------------------------- cell 77
synobs=pd.concat([A560[A560.cls=="synonymous"].assign(coh="ICGC-560"),
                  ASCB[ASCB.cls=="synonymous"].assign(coh="SCAN-B")])
synobs["channel"]=[chan_str(WIN[p-1-LO:p+2-LO],a) for p,a in zip(synobs.pos,synobs.alt)]
synobs["cpg"]=[c[1:3]=="CG" for c in synobs.channel]
print("observed KMT2C synonymous:",len(synobs),"| CpG-context:",int(synobs.cpg.sum()))
print(synobs.channel.value_counts().to_dict())
q=(n560+nscb)/(n560+nscb).sum()
R=(i560+iscb)/float((q*S_intr).sum()); r=q*R
Ks=K[:,0]
cpg_ch=np.array([c.split(">")[0][1:3]=="CG" for c in CH])
print(f"\nexpected synonymous: total {float(r@Ks):.2f} | CpG-context {float((r*cpg_ch)@Ks):.2f} "
      f"| non-CpG {float((r*~cpg_ch)@Ks):.2f}")
print(f"observed/expected — CpG {int(synobs.cpg.sum())}/{float((r*cpg_ch)@Ks):.2f}, "
      f"non-CpG {int((~synobs.cpg).sum())}/{float((r*~cpg_ch)@Ks):.2f}")

# ---------------------------------------------------------------- cell 78
def exc(w): return np.nan if (w is None or not np.isfinite(w)) else max(0.0,1-1/w)
ROWS=[]
def add(coh,ns,cls,obs,exp,w,lo,hi,method,note=""):
    ROWS.append({"cohort":coh,"n_samples":ns,"mutation_class":cls,"observed":obs,
                 "expected_neutral":round(exp,3) if np.isfinite(exp) else exp,
                 "ratio_w":round(w,3) if np.isfinite(w) else w,
                 "w_ci_lo":round(lo,3) if np.isfinite(lo) else lo,
                 "w_ci_hi":round(hi,3) if np.isfinite(hi) else hi,
                 "excess_fraction":round(exc(w),3),"excess_ci_lo":round(exc(lo),3),
                 "excess_ci_hi":round(exc(hi),3),"method":method,"note":note})
COH=[("ICGC-560 breast WGS",A560,n560,i560,546,I560,bp560,544),
     ("SCAN-B breast WGS",ASCB,nscb,iscb,222,ISCB,bpscb,235)]
for nm,A,nch,nin,ns,Id,b,nsv in COH:
    E=expected_intron(nch,nin); obs={c:int((A.cls==c).sum()) for c in ["synonymous","missense","nonsense"]}
    pl,ph=pois_ci(obs["synonymous"])
    add(nm,ns,"synonymous (calibration)",obs["synonymous"],E[0],obs["synonymous"]/E[0],pl/E[0],ph/E[0],
        "obs/exp vs KMT2C intronic rate","expect ~1; observed excess is unexplained (see report)")
    for j,cl in [(1,"missense"),(2,"nonsense")]:
        w,l,h=ratio_ci(obs[cl],obs["synonymous"],E[j],E[0])
        add(nm,ns,cl,obs[cl],E[j]*obs["synonymous"]/E[0],w,l,h,"dN/dS (normalised to KMT2C synonymous)")
        oe=obs[cl]/E[j]; pl,ph=pois_ci(obs[cl])
        add(nm,ns,cl+" [intron-normalised]",obs[cl],E[j],oe,pl/E[j],ph/E[j],"obs/exp vs KMT2C intronic rate")
    w,l,h=ratio_ci(obs["nonsense"],obs["missense"],E[2],E[1])
    add(nm,ns,"nonsense vs missense",obs["nonsense"],E[2]*obs["missense"]/E[1],w,l,h,
        "nonsense/missense ratio (synonymous-free)","immune to locus rate calibration")
    cod,ino=indel_stats(Id)
    fs=int((cod.ilen%3!=0).sum()); inf=int((cod.ilen%3==0).sum())
    ff=float((ino.ilen%3!=0).mean()) if len(ino) else np.nan
    et=len(ino)/len(idxI)*14736
    for cls,o,e in [("frameshift indel",fs,et*ff),("in-frame indel",inf,et*(1-ff))]:
        if e>0:
            pl,ph=pois_ci(o); add(nm,ns,cls,o,e,o/e,pl/e,ph/e,"obs/exp vs KMT2C intronic indel rate")
        else:
            add(nm,ns,cls,o,np.nan,np.nan,np.nan,np.nan,"obs/exp vs KMT2C intronic indel rate",
                "no in-frame-length indels in the intronic reference")
    bb=b[b.chr.isin([str(i) for i in range(1,23)]+["X"])]
    tot=len(bb); o=int(((bb.chr=="7")&(bb.position>=gs)&(bb.position<=ge)).sum())
    e=tot*SPAN/GENOME; pl,ph=pois_ci(o)
    add(nm,nsv,"SV breakpoint",o,e,o/e,pl/e,ph/e,"obs/exp vs genome-wide breakpoint density",
        f"{tot:,} breakpoints genome-wide; KMT2C span 301.7 kb")
wgs=pd.DataFrame(ROWS); wgs.to_csv(str(RESULTS / "kmt2c_selection_wgs_breast.csv"),index=False)
print(wgs[["cohort","mutation_class","observed","expected_neutral","ratio_w","w_ci_lo","w_ci_hi","excess_fraction"]].to_string(index=False))

# ---- hand state to later stages
save_state("06", {"wgs": wgs, "A560": A560, "ASCB": ASCB})
