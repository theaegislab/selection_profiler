"""KMT2C gene model: transcript coordinates (GRCh37 and GRCh38), CDS sequence, and the table
of all 44,208 possible coding SNVs with their consequence class.
Outputs: work/handoff/kmt2c_sites_grch38.pkl.

Assembled from the interactive session, cells 5, 6, 20.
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


# ---------------------------------------------------------------- cell 5
import requests, json, os
os.makedirs("handoff",exist_ok=True)
E37="https://grch37.rest.ensembl.org"
H={"Content-Type":"application/json","Accept":"application/json"}
S=requests.Session(); S.headers.update(H)

tx = S.get(f"{E37}/lookup/id/ENST00000262189?expand=1",timeout=60).json()
print(tx['id'], tx['seq_region_name'], tx['start'], tx['end'], tx['strand'], tx['biotype'])
print("n_exons",len(tx['Exon']))
print("translation", tx['Translation']['start'], tx['Translation']['end'], tx['Translation']['length'])

# ---------------------------------------------------------------- cell 6
g0,g1 = tx['start']-100, tx['end']+100
seqr = S.get(f"{E37}/sequence/region/human/7:{g0}..{g1}:1",timeout=120).json()
GEN = seqr['seq'].upper()
print(len(GEN), g1-g0+1, seqr['id'])
def base(pos):  # 1-based GRCh37 chr7 forward-strand base
    return GEN[pos-g0]

# build CDS exon blocks (forward coords), restricted to translated region
ts,te = tx['Translation']['start'], tx['Translation']['end']
blocks=[]
for ex in tx['Exon']:
    s,e = max(ex['start'],ts), min(ex['end'],te)
    if s<=e: blocks.append((s,e))
blocks.sort(key=lambda x:x[0], reverse=True)   # minus strand -> CDS 5'->3' is descending genomic
cds_pos=[]   # genomic forward position for each CDS index (0-based)
for s,e in blocks:
    cds_pos.extend(range(e,s-1,-1))
print("n_cds_blocks",len(blocks),"cds_len",len(cds_pos), len(cds_pos)%3)
comp={'A':'T','T':'A','G':'C','C':'G','N':'N'}
CDS="".join(comp[base(p)] for p in cds_pos)
print(CDS[:30], CDS[-6:])

# ---------------------------------------------------------------- cell 20
import requests, pandas as pd, json, pickle
E="https://rest.ensembl.org"; H={"Content-Type":"application/json","Accept":"application/json"}
S=requests.Session(); S.headers.update(H)
tx=S.get(f"{E}/lookup/id/ENST00000262189?expand=1",timeout=120).json()
g0,g1=tx['start']-100,tx['end']+100
GEN=S.get(f"{E}/sequence/region/human/7:{g0}..{g1}:1",timeout=180).json()['seq'].upper()
comp={'A':'T','T':'A','G':'C','C':'G','N':'N'}
def base(p): return GEN[p-g0]
ts,te=tx['Translation']['start'],tx['Translation']['end']
blocks=sorted([(max(e['start'],ts),min(e['end'],te)) for e in tx['Exon'] if max(e['start'],ts)<=min(e['end'],te)],reverse=True)
cds_pos=[]
for s,e in blocks: cds_pos.extend(range(e,s-1,-1))
CDS="".join(comp[base(p)] for p in cds_pos)
std={'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V','TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R','AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
prot="".join(std[CDS[i:i+3]] for i in range(0,len(CDS),3))
assert len(prot)-1==4911 and prot[-1]=='*' and prot[:-1].count('*')==0, (len(prot),prot[-1])
def rc(s): return "".join(comp[b] for b in reversed(s))
rows=[]
for i,p in enumerate(cds_pos):
    ci,pi=divmod(i,3); codon=CDS[ci*3:ci*3+3]; ref_c=CDS[i]; gref=base(p); ctx=GEN[p-1-g0:p+2-g0]
    for alt_c in "ACGT":
        if alt_c==ref_c: continue
        nc=codon[:pi]+alt_c+codon[pi+1:]; a0,a1=std[codon],std[nc]
        cls="synonymous" if a0==a1 else ("nonsense" if a1=='*' else ("stoploss" if a0=='*' else "missense"))
        galt=comp[alt_c]
        if gref in ('A','G'): cc,ca=rc(ctx),comp[galt]
        else: cc,ca=ctx,galt
        rows.append((i,ci+1,p,ref_c,alt_c,gref,galt,cc,ca,cls))
sites=pd.DataFrame(rows,columns=["cds_i","codon","gpos","ref_cds","alt_cds","gref","galt","ctx96","alt96","cls"])
sites["channel"]=sites.ctx96+">"+sites.alt96
sites.to_pickle("kmt2c_sites_grch38.pkl")
json.dump({"gene_start":tx['start'],"gene_end":tx['end'],"strand":tx['strand'],"cds_len":len(CDS),
           "n_exons":len(tx['Exon']),"prot_len":len(prot)-1,"counts":sites.cls.value_counts().to_dict()},
          open("handoff/kmt2c_model38.json","w"),indent=1)
print("sites",sites.shape, sites.cls.value_counts().to_dict())
