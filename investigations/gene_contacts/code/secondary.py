# investigations/gene_contacts/code/secondary.py
"""Measure a second external normal acetylation ranking on the same 5 kb intervals."""
import importlib.metadata
import numpy as np
import pandas as pd
import pyBigWig
from inputs import read, note, save, WORK, TARGET, ROOT, TRACK

def main():
    print('pyBigWig',importlib.metadata.version('pyBigWig'))
    files=read(ROOT/'investigations/polycomb/results/laas_original_files.tsv')
    previous=read(ROOT/'investigations/progression/results/independent_qc.tsv')
    sites=read(TARGET/'scale_input.parquet')[['chrom','start','gene']].copy()
    assert (sites.start%5000==0).all() and not sites.duplicated(['chrom','start']).any()
    checks=[]
    for row in files.itertuples():
        key=row.age+'_'+row.role
        path=note(WORK/'retained/polycomb/laas_bw'/(row.gsm+'.bw'))
        assert TRACK[-1][-1]==row.sha256
        val=np.full(len(sites),np.nan)
        old=previous.loc[previous.mark.eq(key)].set_index('chrom')
        assert len(old)==19 and old.input_sha.eq(row.sha256).all()
        with pyBigWig.open(str(path)) as bw:
            for chrom,chrom_sites in sites.groupby('chrom'):
                # Prior run verified complete mm10 per-base support on each autosome.
                limit=bw.chroms(chrom)
                assert limit==old.at[chrom,'genomic_coverage']
                for b,rows in chrom_sites.groupby(chrom_sites.start//5_000_000):
                    left=int(b)*5_000_000
                    right=min(limit,left+5_000_000)
                    x=bw.values(chrom,left,right,numpy=True)
                    assert np.isfinite(x).all() and x.min()>=0
                    means=x[:len(x)//5000*5000].reshape(-1,5000).mean(1,dtype='f8')
                    val[rows.index]=means[(rows.start-left)//5000]
                for i in np.linspace(0,len(chrom_sites)-1,9,dtype=int):
                    j=chrom_sites.index[i]
                    p=int(sites.start[j])
                    exact=bw.stats(chrom,p,p+5000,type='mean',exact=True)[0]
                    np.testing.assert_allclose(val[j],exact,atol=1e-8,rtol=1e-6)
                    checks.append([row.gsm,key,chrom,p,val[j],exact])
        assert np.isfinite(val).all()
        sites[key]=val
        print(row.gsm,key,len(val),np.quantile(val,[0,.25,.5,.75,1]),flush=True)
    assert set(sites.columns[3:])=={'P7_IP','P7_input','P21_IP','P21_input'}
    save(sites,'secondary.parquet')
    save(pd.DataFrame(checks,columns=['gsm','series','chrom','start','mean','direct']),'secondary_checks.tsv')
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'secondary_inputs.tsv')

if __name__=='__main__':
    main()
