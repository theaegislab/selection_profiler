"""Passenger background: 1,607 genes whose modal MAF transcript is the Ensembl canonical, their
CDS site-alt counts, and the 96-channel trinucleotide spectrum fitted per TCGA project.
Outputs: work/state_03.pkl, work/handoff/bg_gene_ids.csv.

Assembled from the interactive session, cells 27, 28, 32, 33, 35, 36, 37, 38.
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

# ---------------------------------------------------------------- cell 27
import json, random
panels=json.load(open("handoff/panels.json"))
cancer=set()
for v in panels.values(): cancer|=set(v)
cancer|={"KMT2A","KMT2B","KMT2C","KMT2D","KMT2E","KDM6A","CREBBP","EP300"}
gu=(maf[maf.Gene.notna()&maf.Hugo_Symbol.notna()][["Gene","Hugo_Symbol"]]
      .drop_duplicates("Gene"))
gu=gu[gu.Gene.str.startswith("ENSG")]
print("gene universe:",len(gu),"| cancer-gene list:",len(cancer))
pool=gu[~gu.Hugo_Symbol.isin(cancer)]
sel=pool.sample(n=2200,random_state=11)
sel.to_csv("handoff/bg_gene_ids.csv",index=False)
json.dump(sorted(cancer),open("handoff/cancer_genes.json","w"))
print("pool",len(pool),"selected",len(sel)); print(sel.head(3).to_dict("records"))

# ---------------------------------------------------------------- cell 28
import pandas as pd, requests, json
C=requests.Session(); B="https://www.cbioportal.org/api"
sv17=pd.read_csv("sv_msk_impact_2017.csv.gz",low_memory=False)
svmet=pd.read_csv("sv_msk_met_2021.csv.gz",low_memory=False)
print(sv17.shape, svmet.shape)
# retry the 502 cohorts, one study at a time
got={}
for s in ["breast_msk_2025","msk_chord_2024"]:
    try:
        r=C.post(B+"/structural-variant/fetch",json={"molecularProfileIds":[s+"_structural_variants"]},timeout=900)
        got[s]=r.status_code
        if r.status_code==200:
            pd.DataFrame(r.json()).to_csv(f"sv_{s}.csv.gz",index=False); got[s]=(200,len(r.json()))
    except Exception as e: got[s]=("ERR",str(e)[:100])
print(got)
print(sv17.svStatus.value_counts().to_dict(), sv17.dnaSupport.value_counts().to_dict())
print("KMT2C breakpoints msk_impact_2017:",
      ((sv17.site1HugoSymbol=="KMT2C").sum(), (sv17.site2HugoSymbol=="KMT2C").sum()))

# ---------------------------------------------------------------- cell 32
import requests, time, json
S=requests.Session(); S.headers.update({"Content-Type":"application/json","Accept":"application/json"})
E="https://rest.ensembl.org"
t=time.time()
r=S.post(f"{E}/lookup/id",json={"ids":["ENSG00000154451","ENSG00000163815"]},timeout=60)
print("lookup",r.status_code,round(time.time()-t,1),dict(list(r.headers.items())[:3]))
t=time.time()
r2=S.post(f"{E}/sequence/id",params={"type":"cds"},json={"ids":["ENST00000308733","ENST00000296130"]},timeout=120)
print("seq",r2.status_code,round(time.time()-t,1), r2.text[:120])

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

# ---------------------------------------------------------------- cell 35
import requests, pandas as pd, pickle, time, os, json
from concurrent.futures import ThreadPoolExecutor
E="https://rest.ensembl.org"
HDR={"Content-Type":"application/json","Accept":"application/json"}
os.makedirs("cdsparts",exist_ok=True)
sel=pd.read_csv("handoff/bg_gene_ids.csv"); ids=sel.Gene.tolist()
gb=[ids[i:i+50] for i in range(0,len(ids),50)]
def lk(k):
    f=f"cdsparts/lk_{k:03d}.json"
    if os.path.exists(f): return
    s=requests.Session(); s.headers.update(HDR)
    for a in range(4):
        try:
            r=s.post(f"{E}/lookup/id",json={"ids":gb[k]},timeout=120)
            if r.status_code==200:
                out={kk:v["canonical_transcript"].split(".")[0] for kk,v in r.json().items()
                     if v and v.get("canonical_transcript")}
                json.dump(out,open(f,"w")); return
        except Exception: pass
        time.sleep(3)
with ThreadPoolExecutor(6) as ex: list(ex.map(lk,range(len(gb))))
canon={}
for f in os.listdir("cdsparts"):
    if f.startswith("lk_"): canon.update(json.load(open("cdsparts/"+f)))
tx=sorted(set(canon.values())); tb=[tx[i:i+50] for i in range(0,len(tx),50)]
def sq(k):
    f=f"cdsparts/sq_{k:03d}.json"
    if os.path.exists(f): return
    s=requests.Session(); s.headers.update(HDR)
    for a in range(4):
        try:
            r=s.post(f"{E}/sequence/id",params={"type":"cds"},json={"ids":tb[k]},timeout=300)
            if r.status_code==200:
                json.dump({o["id"].split(".")[0]:o["seq"].upper() for o in r.json() if "seq" in o},open(f,"w")); return
        except Exception: pass
        time.sleep(3)
with ThreadPoolExecutor(6) as ex: list(ex.map(sq,range(len(tb))))
cds={}
for f in os.listdir("cdsparts"):
    if f.startswith("sq_"): cds.update(json.load(open("cdsparts/"+f)))
pickle.dump({"canon":canon,"cds":cds},open("background_cds.pkl","wb"))
print("canon",len(canon),"cds",len(cds),"bp",sum(len(v) for v in cds.values()))

# ---------------------------------------------------------------- cell 36
import pickle, numpy as np, pandas as pd
bg=pickle.load(open("background_cds.pkl","rb")); cds=bg["cds"]; canon=bg["canon"]
std={'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V','TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R','AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
B="ACGT"; b2i={b:i for i,b in enumerate(B)}; comp_i=np.array([3,2,1,0])
aa64=np.array([std[B[i//16]+B[(i//4)%4]+B[i%4]] for i in range(64)])
CH=[]  # canonical 96 channel labels, index = ((r*3+a)*4+f5)*4+f3
for r in "CT":
    for a in [x for x in B if x!=r]:
        for f5 in B:
            for f3 in B: CH.append((f5+r+f3)+">"+a)
CH=np.array(CH); ch2idx={c:i for i,c in enumerate(CH)}
def alt_rank(ref,alt): return [x for x in B if x!=ref].index(alt)

def channel_idx(f5,ref,f3,alt):   # integer arrays, ACGT-encoded; returns 96-channel index
    pur = (ref==0)|(ref==2)
    r  = np.where(pur, comp_i[ref], ref); a5=np.where(pur, comp_i[f3], f5); a3=np.where(pur, comp_i[f5], f3)
    al = np.where(pur, comp_i[alt], alt)
    rbin = (r==3).astype(int)                      # C->0, T->1
    rank = np.where(al<r, al, al-1)                # rank among the 3 non-ref bases
    return ((rbin*3+rank)*4+a5)*4+a3

def cds_site_counts(seq):
    L=len(seq)-(len(seq)%3)
    if L<9: return None
    b=np.frombuffer(seq[:L].encode(),dtype="S1").view(np.uint8)
    lut=np.full(256,-1,np.int8)
    for ch,i in b2i.items(): lut[ord(ch)]=i
    b=lut[b]
    if (b<0).any(): return None
    cod=(b[0::3]*16+b[1::3]*4+b[2::3])
    out=np.zeros((96,3),np.int64)   # syn, mis, non
    for p in range(3):
        idx=np.arange(p,L,3)
        keep=(idx>=1)&(idx<=L-2)
        idx=idx[keep]; ci=idx//3
        f5=b[idx-1]; ref=b[idx]; f3=b[idx+1]
        for alt in range(4):
            m=ref!=alt
            if not m.any(): continue
            ii=idx[m]; cc=ci[m]
            shift=(2-p)*2
            newc=(cod[cc] & ~(3<<shift)) | (alt<<shift)
            a0=aa64[cod[cc]]; a1=aa64[newc]
            cls=np.where(a0==a1,0,np.where(a1=='*',2,np.where(a0=='*',-1,1)))
            chi=channel_idx(b[ii-1],b[ii],b[ii+1],np.full(ii.shape,alt))
            ok=cls>=0
            np.add.at(out,(chi[ok],cls[ok]),1)
    return out

tot=np.zeros((96,3),np.int64); nseq=0
for t,s in cds.items():
    r=cds_site_counts(s)
    if r is not None: tot+=r; nseq+=1
print("background transcripts used:",nseq,"| site-alt combos:",tot.sum())
print("syn/mis/non sites:",tot.sum(0))
np.save("bg_site_counts.npy",tot)

# ---------------------------------------------------------------- cell 37
sel=pd.read_csv("handoff/bg_gene_ids.csv")
bgids=set(canon.keys())
m=maf[(maf.Gene.isin(bgids))&(maf.Variant_Type=="SNP")].copy()
m["canon_tx"]=m.Gene.map(canon)
print("bg SNP rows:",len(m),"| transcript match:",(m.Transcript_ID==m.canon_tx).mean().round(3))
m=m[m.Transcript_ID==m.canon_tx]
ctx=m.CONTEXT.astype(str)
m=m[ctx.str.len()==11]; ctx=m.CONTEXT.astype(str)
m["tri"]=ctx.str[4:7]
ok=(m.tri.str[1]==m.Reference_Allele)
print("CONTEXT centre matches ref:",ok.mean().round(4))
m=m[ok]
sil=m[m.Variant_Classification=="Silent"].copy()
print("background silent SNVs:",len(sil))
def chan_str(tri,alt):
    if tri[1] in "AG":
        c={'A':'T','T':'A','G':'C','C':'G'}
        tri="".join(c[b] for b in reversed(tri)); alt=c[alt]
    return tri+">"+alt
sil["channel"]=[chan_str(t,a) for t,a in zip(sil.tri,sil.Tumor_Seq_Allele2)]
bad=~sil.channel.isin(ch2idx); print("unmapped channels:",bad.sum())
sil=sil[~bad]
print(sil.groupby("project").size().sort_values(ascending=False).head(6).to_dict())
print("BRCA background silent:",(sil.project=="TCGA-BRCA").sum())
sil.to_pickle("bg_silent.pkl")

# ---------------------------------------------------------------- cell 38
mm=maf[(maf.Gene.isin(bgids))&(maf.Variant_Type=="SNP")].copy()
modal=mm.groupby("Gene").Transcript_ID.agg(lambda s:s.value_counts().idxmax())
keep_genes={g for g,t in modal.items() if canon.get(g)==t and canon.get(g) in cds}
print("background genes with MAF transcript == Ensembl canonical:",len(keep_genes),"of",len(modal))
# denominator restricted to the same genes
tot=np.zeros((96,3),np.int64); nseq=0; bp=0
for g in keep_genes:
    r=cds_site_counts(cds[canon[g]])
    if r is not None: tot+=r; nseq+=1; bp+=len(cds[canon[g]])
print("transcripts:",nseq,"CDS bp:",bp,"| syn/mis/non sites:",tot.sum(0))
mk=mm[mm.Gene.isin(keep_genes)].copy()
c=mk.CONTEXT.astype(str); mk=mk[c.str.len()==11]
mk["tri"]=mk.CONTEXT.astype(str).str[4:7]
mk=mk[mk.tri.str[1]==mk.Reference_Allele]
silk=mk[mk.Variant_Classification=="Silent"].copy()
silk["channel"]=[chan_str(t,a) for t,a in zip(silk.tri,silk.Tumor_Seq_Allele2)]
silk=silk[silk.channel.isin(ch2idx)]
print("background silent SNVs (consistent set):",len(silk),"| BRCA:",(silk.project=='TCGA-BRCA').sum())
np.save("bg_site_counts.npy",tot); silk.to_pickle("bg_silent.pkl")
import json; json.dump(sorted(keep_genes),open("handoff/bg_keep_genes.json","w"))

# ---- hand state to later stages
save_state("03", pick(["canon","cds","CH","ch2idx","keep_genes","silk","tot","bp"], globals()))
