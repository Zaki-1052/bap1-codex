# research/reviews/opus_audit/rederive_me3_compartment/gene_def_check.py
"""Which gene-span definition reproduces Opus's quiet_genic/quiet_inter split (README: 30.4 / 39.5%)?
Only affects the genic/intergenic split of quiet chromatin; quiet total is unaffected."""
import gzip, numpy as np, pandas as pd, time, re
L = np.load("/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/labels.npz")
O = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
CH = [f"chr{i}" for i in range(1,20)]
rows=[]
with gzip.open("/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz","rt") as f:
    for line in f:
        if line[0]=="#": continue
        p=line.split("\t")
        if p[2]!="gene": continue
        gt=re.search('gene_type "([^"]+)"',p[8]).group(1)
        rows.append((p[0],int(p[3])-1,int(p[4]),gt))
g=pd.DataFrame(rows,columns=["c","s","e","gt"])
bed=pd.read_csv("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz",sep="\t")
bed=bed.rename(columns={"Chromosome":0,"Start":1,"End":2}); bed[0]="chr"+bed[0].astype(str)
print("biomodal genes bed", bed.shape, bed.head(2).to_string())
def paint(iv,nb):
    m=np.zeros(nb+1,np.int32); s=np.clip(iv[:,0]//50,0,nb); e=np.clip((iv[:,1]-1)//50+1,0,nb)
    np.add.at(m,s,1); np.add.at(m,e,-1); return np.cumsum(m[:nb])>0
defs={"protein_coding":g[g["gt"]=="protein_coding"], "all":g, "biomodal_bed":bed.rename(columns={0:"c",1:"s",2:"e"})}
for name,d in defs.items():
    agree=0; tot=0; gen=0
    for c in CH:
        cls=L[f"cls_std_{c}"]; nb=len(cls); q=(cls==6)|(cls==7)
        iv=d[d.c==c][["s","e"]].to_numpy(np.int64)
        mg=paint(iv,nb)
        mine=np.where(mg,1,0)[q]; op=(O[f"lab_{c}"][q]==1).astype(int)
        agree+=(mine==op).sum(); tot+=q.sum(); gen+=mine.sum()
    print(time.strftime("%H:%M:%SZ",time.gmtime()), name, "genic fraction of quiet", round(gen/tot,4), "agreement with opus genic flag", round(agree/tot,6))
