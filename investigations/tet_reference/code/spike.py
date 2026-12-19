# investigations/tet_reference/code/spike.py
"""Search R1 for CEGX sequencing controls. Only the reduced central 30-mer
chooses the identity and orientation. Assess each labeled control C separately.
"""
from panels import *
from public_sra import TMP
import gzip,re,subprocess,sys
from contextlib import contextmanager

@contextmanager
def fragments(run,count):
    if run not in ['SRR13665292','SRR13665298']:
        with gzip.open(U/f'{run}.prefix','rb') as handle:
            def rows():
                for i in range(1,count+1):
                    h,s,sep,q=next(handle),next(handle),next(handle),next(handle)
                    assert h.startswith(f'@{run}.{i} '.encode()) and sep.startswith(b'+') and len(s)==len(q)==77
                    yield s[:-1],q[:-1]
            yield rows()
    else:
        path=TMP/f'{run}.sra'
        assert path.is_file()
        env=dict(os.environ,TMPDIR=str(TMP),HOME=str(TMP),NCBI_SETTINGS=str(TMP/'ncbi_settings'))
        cmd=['/home/ubuntu/miniconda3/bin/conda','run','--no-capture-output','--prefix','/home/ubuntu/miniconda3/envs/te_analysis','vdb-dump',str(path),'-R',f'1-{count}','-T','SEQUENCE','-f','tab','-I','-C','READ,(INSDC:quality:text:phred_33)QUALITY','--output-buffer-size','8388608','--disable-multithreading']
        print(cmd,flush=True)
        with subprocess.Popen(cmd,cwd=TMP,env=env,stdout=subprocess.PIPE) as proc:
            def rows():
                for i in range(1,count+1):
                    h,s,q=next(proc.stdout).rstrip().split(b'\t')
                    assert int(h)==i and len(s)==len(q)==302
                    yield s[:76],q[:76]
            yield rows()
            assert not proc.stdout.read() and proc.wait()==0

def definitions():
    f=U/'oxBS_controls-v1.0.fa'
    seq={v.splitlines()[0]:v.splitlines()[1].strip('N') for v in f.read_text().split('>') if v}
    anno=read(U/'oxBS_controls-v1.0.txt')
    target={}
    for n,a in anno.groupby('sequence_name'):
        assert len(a)==len(seq[n])==60 and np.array_equal(a.base_position,np.arange(4,64))
        # SQfC control has an anomalous base_iupac field. Skip this entire
        # template, including both marker states at other positions.
        if n=='SQfC':continue
        assert ''.join(a.base_iupac).upper()==seq[n]
        for strand in ['+','-']:
            s=seq[n] if strand=='+' else seq[n].translate(str.maketrans('ACGT','TGCA'))[::-1]
            positions={}
            for _,r in a.dropna(subset=['short_description']).iterrows():
                field=r.short_description
                if field[-1]==strand:
                    idx=r.base_position-4
                    j=idx if strand=='+' else len(s)-idx-1
                    assert s[j]=='C'
                    positions[j]=(field[:-1],s[j:j+2]=='CG')
            assert len(positions)==s.count('C')
            key=s[15:45].replace('C','T').encode()
            assert key not in target
            target[key]=(n,strand,positions)
    return target

def one(run,count):
    table=definitions()
    pattern=re.compile(b'|'.join(table))
    stats={};freq={}
    with fragments(run,count) as reads:
        for i,(s,q) in enumerate(reads):
            h=pattern.search(s.replace(b'C',b'T'))
            if h is None:continue
            name,strand,sites=table[h.group()]
            shift=h.start()-15
            freq[(name,strand,shift)]=1+freq.get((name,strand,shift),0)
            for pos,(state,cg) in sites.items():
                j=pos+shift
                if j<0 or j>=len(s) or s[j] not in (67,84):continue
                key=(name,strand,pos,state,cg)
                if key not in stats:stats[key]=[0,0,0,0]
                z=stats[key]
                z[0]+=1;z[1]+=int(s[j]==67)
                if 6<=j<70 and q[j]>=53:
                    z[2]+=1;z[3]+=int(s[j]==67)
    assert i+1==count
    frame=pd.DataFrame([(*k,*v) for k,v in stats.items()],columns=['sequence','strand','offset','state','cg','n','C','n_high','C_high'])
    offsets=pd.DataFrame([(*k,v) for k,v in freq.items()],columns=['sequence','strand','start','reads'])
    print(run,count,offsets.groupby(['sequence','strand']).reads.sum(),offsets.groupby('start').reads.sum().nlargest(10),flush=True)
    print(frame.groupby('state')[['n','C','n_high','C_high']].sum())
    write(frame.assign(run=run),O/f'{run}_spikes.tsv')
    write(offsets.assign(run=run),O/f'{run}_offsets.tsv')
if __name__=='__main__':one(sys.argv[1],int(sys.argv[2]))
