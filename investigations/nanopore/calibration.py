# investigations/nanopore/calibration.py
"""Summarize the two unmodified WGA control tables already binned by Halliwell and colleagues."""
from data import TAB,DL,np,pd,verify,write

def main():
    records=[]
    for i in [1,2]:
        stem=f'publication_data_gc_controls_zymo_wga_unmodified_rep{i}.sorted.bedMethyl.percentGC.bed.gcBinned.txt'
        path=verify(DL/stem,TAB/'source_files.tsv')
        t=pd.read_table(path,header=None,names=['gc_upper','calls','m','h','fpr'])
        assert t.gc_upper.tolist()==list(range(5,101,5))
        np.testing.assert_allclose(t.fpr,(t.h+t.m)/t.calls,rtol=1e-10)
        t['standard']=f'ZU{i}'
        records.append(t.drop(columns='fpr'))
    z=pd.concat(records,ignore_index=True)
    combined=z[['gc_upper','calls','m','h']].groupby('gc_upper',as_index=False).sum().assign(standard='both')
    z=pd.concat([z,combined],ignore_index=True)
    high=z[z.gc_upper>70].groupby('standard',as_index=False)[['calls','m','h']].sum().assign(gc_upper='>70')
    low=z[z.gc_upper<=70].groupby('standard',as_index=False)[['calls','m','h']].sum().assign(gc_upper='≤70')
    avg=z.groupby('standard',as_index=False)[['calls','m','h']].sum().assign(gc_upper='all')
    out=pd.concat([z,high,low,avg],ignore_index=True)
    out['M_per_100']=100*out.m/out.calls
    out['H_per_100']=100*out.h/out.calls
    out['modified_per_100']=100*(out.m+out.h)/out.calls
    out['H_per_100_modified']=100*out.h/(out.m+out.h)
    write(out,TAB/'wga_controls.tsv')
    print(out.to_string(index=False))
if __name__=='__main__':main()
