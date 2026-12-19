# investigations/nanopore/check_counts.py
"""Independently compare transformed arrays with a systematic subset of original mm39 rows."""
import os
import subprocess
import tempfile
from data import (np,pd,read,write,verify,get_map,get_count,DL,TAB,TMP,AUTO,SAMPLES,COUNT_FIELDS)


def subset(file):
    # Select both members of CGs whose mm39 + position ends in 123, independent of all outcomes.
    # A direct two-program pipeline validates the whole gzip stream. Only a small extract enters pandas.
    pattern='^chr[1-9][0-9]?\t[0-9]+12[34]\t'
    with tempfile.TemporaryFile(dir=TMP) as f:
        with subprocess.Popen(['gzip','--decompress','--stdout',file],stdout=subprocess.PIPE) as stream:
            subprocess.run(['grep','--extended-regexp',pattern],stdin=stream.stdout,stdout=f,
                           env={**os.environ,'LC_ALL':'C'},check=True)
            stream.stdout.close()
            assert stream.wait()==0
        f.seek(0)
        df=pd.read_table(f,header=None)
    assert df.shape[1]==18 and df[5].isin(['+','-']).all()
    df['dyad']=df[1]-df[5].eq('-').astype(int)
    df=df[(df.dyad%1000)==123].copy()
    assert df[3].isin(['m','h']).all()
    return df


def run(sample):
    file=read(TAB/'samples.tsv').set_index('sample').at[sample,'name']
    df=subset(verify(DL/file,TAB/'downloads.tsv'))
    results=[]
    for c in AUTO:
        _,p,step,visible,_=get_map(c)
        ix=(p%1000==123)&(step!=0)
        raw=get_count(c,sample)[ix]
        test=df[df[0]==c]
        by=test.pivot(index=['dyad',5],columns=3,values=11)
        assert not by.isna().any().any()
        quality=test[test[3]=='m'].set_index(['dyad',5])
        direct=pd.concat([by[['h','m']],quality[[12,14,15,16,17]]],axis=1)
        assert len(direct)==len(test)//2
        needed=pd.MultiIndex.from_product([p[ix],['+','-']])
        expect=direct.reindex(needed,fill_value=0).values.reshape(raw.shape)
        rev=step[ix]==-1
        expect[rev]=expect[rev,::-1]
        np.testing.assert_array_equal(raw,expect)
        observed=np.any(raw!=0,axis=(1,2))
        assert not np.any(observed&~visible[ix])
        results.append(dict(sample=sample,chrom=c,dyads=ix.sum(),visible=visible[ix].sum(),observed=observed.sum(),
                            inverted=(rev&observed).sum(),validated_integers=raw.size,valid_calls=raw[:,:,:3].sum()))
    out=pd.DataFrame(results)
    print(sample,'matched',out.sum(numeric_only=True).to_dict(),flush=True)
    write(out,TAB/(sample+'_validated.tsv'))


if __name__=='__main__':
    import argparse
    arg=argparse.ArgumentParser()
    arg.add_argument('sample',choices=['all',*SAMPLES])
    mode=arg.parse_args().sample
    for sample in SAMPLES if mode=='all' else [mode]:
        run(sample)
