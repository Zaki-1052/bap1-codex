# investigations/contacts/code/trans_early.py
"""Retest trans association with partner definitions that use only P12 and annotation."""
from common import *
from trans_contacts import rep_file, score_matrix, OUTPUT, KEY, bins_for
from development import KAC
from concurrent.futures import ThreadPoolExecutor
import h5py
import bioframe as bf
import pyarrow as pa
import subprocess

pa.set_cpu_count(1);pa.set_io_thread_count(1)
def reference():
    # Build the reference from early data only. Do not use PC1, RNA or methylation.
    files=[rep_file('P13',s) for s in SAMPLES]
    common=None
    for src in files:
        with h5py.File(src,'r') as f:
            v=bins_for(f)
        median=v.loc[v.chrom.isin(AUTOS),'weight'].median()
        ok=v.weight.between(.2*median,5*median)&clear(v)&v.chrom.isin(AUTOS)
        if common is None: common=v.loc[ok].copy()
        else: common=common.merge(v.loc[ok,KEY],on=KEY,validate='one_to_one')
    ac=read_bed(KAC['P13'])
    genes=pd.read_csv(ABC/'reference/mm10_tss.bed',sep='\t').rename(columns={'#chr':'chrom'})
    tss=genes[genes.gene_type=='protein_coding']
    common['A']=~clear(common,ac)
    common['B']=~common.A
    common['active']=~clear(common,tss)
    common['depleted']=~common.active
    result=common[KEY+['A','B','active','depleted']]
    print('early partner reference',len(result),result[['A','B','active','depleted']].sum().to_dict())
    result.to_parquet(OUTPUT/'early_reference.parquet',index=False)
    tsv(result.rename(columns={'A':'K27ac','B':'no_K27ac','active':'coding_TSS','depleted':'no_coding_TSS'}),
        'early_partner_reference.tsv.gz')

def one(age,s):
    ref=pd.read_parquet(OUTPUT/'early_reference.parquet',use_threads=False)
    m=score_matrix(rep_file(age,s),ref,False)
    print('verified',age,s,len(m))
    m=m.rename(columns={c:c.replace('_AoverB','_early_ac').replace('_activeoverdepleted','_coding_tss') for c in m})
    use=KEY+[f'{tag}_{ref}' for tag in ['raw','balanced'] for ref in ['early_ac','coding_tss']]
    m[use].to_parquet(OUTPUT/f'early_{age}_{s}.parquet',index=False)
def child(args):
    subprocess.run([sys.executable,'-B','-u',__file__,*args],check=True)
def main():
    info()
    pairs=list((a,s) for a in AGES for s in SAMPLES)
    reference()
    with ThreadPoolExecutor(3) as pool: list(pool.map(child,pairs))
    wide=None
    for age,s in pairs:
        a=pd.read_parquet(OUTPUT/f'early_{age}_{s}.parquet')
        a=a.rename(columns={c:f'{age}_{s}_{c}' for c in a if c not in KEY})
        wide=a if wide is None else wide.merge(a,on=KEY,how='inner',validate='one_to_one')
    print('common targets',len(wide))
    wide.to_parquet(OUTPUT/'pure_early.parquet',index=False)
if __name__=='__main__':
    if len(sys.argv)==3: one(*sys.argv[1:])
    else: main()
