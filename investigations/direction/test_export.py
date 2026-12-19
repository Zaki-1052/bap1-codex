# investigations/direction/test_export.py
"""Exercise the portable script with synthetic genomic rows and all eight existing control exports.

This is a software test only. No artificial result enters a biological table.
"""
from common import *
import json,gzip,sys,subprocess,zipfile
from tempfile import TemporaryDirectory
from time import monotonic

BASE=Path(__file__).resolve().parent
HOME=BASE/'external_check'
SCRIPT=HOME/'extract.py'
sys.path.insert(0,str(HOME))
import extract

def fails(function,*args):
    try:function(*args)
    except ValueError as e:
        print('expected',e)
        return
    raise AssertionError('failed to reject malformed fixture')


def run():
    target=read(HOME/'sites.tsv.gz')
    spec=json.loads((HOME/'panel.json').read_text())
    assert spec['sites']==len(target)==211420
    ref=pd.read_parquet(BASE/'results/em_panel.parquet')
    np.testing.assert_array_equal(target.chrom,ref.chrom)
    np.testing.assert_array_equal(target.base,ref.pos0+1)
    with TemporaryDirectory(prefix='extract_test_',dir=W/'scratch') as folder:
        root=Path(folder)
        sample=target.iloc[np.unique(np.r_[0,np.random.default_rng(21834).choice(len(target),size=5000,replace=False),
                            np.arange(len(target)-3,len(target))])]
        records=read(R/'investigations/assay_qc/em_inputs.tsv').set_index('sample')
        expected={}
        for j,library in enumerate(spec['libraries']):
            label=library['sample']
            supplied=P/'new/puc19_cpg'/Path(records.at[label,'path']).name
            assert hash_file(supplied)==records.at[label,'sha256']
            dest=root/(library['prefix']+'_CpG.methylKit'+('.gz' if j%2==0 else ''))
            t=np.zeros((len(target),2,2),dtype=int)
            with (gzip.open if j%2==0 else open)(dest,'wt') as stream:
                stream.write(supplied.read_text().rstrip()+'\n')
                stream.write('chrY.101\tchrY\t101\tF\t30\t100.00\t0.00\n')
                for i,ch,p in sample.itertuples():
                    key=ch if j%3 else ch.removeprefix('chr')
                    for k in (0,1):
                        if (i+k)%7==2:continue
                        n=5+(i+j+k)%97
                        m=(3*i+5*j+9*k)%(n+1)
                        f=100*m/n
                        stream.write(f'{key}.{p+k}\t{key}\t{p+k}\t{"FR"[k]}\t{n}\t{f:6.2f}\t{100-f:6.2f}\n')
                        t[i,k,:]=n,round(float(f'{f:.2f}')*100)
            expected[label]=t
        output=root/'simulated.zip'
        cmd=[sys.executable,'-B',str(SCRIPT),'--source',str(root),'--out',str(output)]
        subprocess.run([*cmd,'--list'],check=True)
        assert not output.exists()
        subprocess.run(cmd,check=True)
        with zipfile.ZipFile(output) as z:
            assert z.testzip() is None
            log=json.loads(z.read('manifest.json'))
            assert log['targets']==len(target) and log['panel_sha256']==spec['sha256']
            assert log['script_sha256']==hash_file(SCRIPT)
            for row in log['libraries']:
                assert row['control_matches'] and row['control_rows']==346
                binary=z.read(row['sample']+'.bin')
                assert hashlib.sha256(binary).hexdigest()==row['records_sha256']
                vals=np.frombuffer(binary,dtype=[('n','<u4'),('percent','<u2')]).reshape(len(target),2)
                assert len(binary)==len(target)*12
                np.testing.assert_array_equal(expected[row['sample']],np.stack([vals['n'],vals['percent']],axis=-1))
        before=hash_file(output)
        attempt=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        assert attempt.returncode!=0 and 'already exists' in attempt.stderr and before==hash_file(output)
        print('8 samples, all site slots including zero depth and orientation, source control hashes, refusal to overwrite passed.')
        prop,lookup=extract.template()
        label=prop['libraries'][0]
        c,p=target.iloc[0]
        hit=f'{c}.{p}\t{c}\t{p}\tF\t31\t100.00\t0.00\n'
        for bad in [hit.replace('\tF\t','\tR\t'),hit+hit,hit.replace('100.00','100.20')]:
            path=root/'invalid.tsv'
            path.write_text('\t'.join(x.decode() for x in extract.HEADER)+'\n'+bad)
            fails(extract.collect,label,path,lookup,len(target))
    print('verified compact exporter',hash_file(SCRIPT),flush=True)


if __name__=='__main__':run()
