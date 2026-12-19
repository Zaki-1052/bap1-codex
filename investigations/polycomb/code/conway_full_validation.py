# investigations/polycomb/code/conway_full_validation.py
"""Check the source-compatible and independent mappers on the same ESC pairs, under both references."""
import numpy as np
import pandas as pd
import subprocess

from conway_align import BASE_DIR, BIN, DT, PROFILE, REFS, TAB, align, cmdline, command, hash_file, write
from conway_verify import reference
from conway_read_comparison import from_sam
from helpers import read, SCRATCH


def run():
    assert PROFILE=='full'
    data=[]
    for panel, run_id in [('pilot','SRR13204623'),('pilot_second','SRR14552224')]:
        folder=BASE_DIR/panel
        folder.mkdir(exist_ok=True)
        original=SCRATCH/'conway'/panel
        mates=[original/f'mate{i}.fq' for i in [1,2]]
        proofs=read(TAB/'conway_probe_alignments.tsv')
        proof=proofs[proofs.run.eq(run_id)&proofs.species.eq('mouse')].iloc[0]
        assert hash_file(original/'mouse.sam')==proof.v1_sam_sha
        assert hash_file(original/'mouse.alt.sam')==proof.v2_sam_sha
        mapper1=folder/'mouse.sam'
        mapper2=folder/'mouse.alt.sam'
        with mapper1.open('wb') as out:
            subprocess.run(command(mates,'mouse',0,5000,1),cwd=folder,stdout=out,check=True)
        cmd=[BIN/'bowtie2','-p',1,'--very-sensitive','-I',10,'-X',1000,'--seed',1,
             '-x',REFS['mouse'],'-1',mates[0],'-2',mates[1]]
        with mapper2.open('wb') as out:
            subprocess.run(cmdline(cmd),cwd=folder,stdout=out,check=True)
        truth=reference(mapper1,'mouse')
        blocks=[]
        for start,length in [(0,1867),(1867,3133)]:
            align(mates,folder,'mouse',start,length,1)
            blocks.append(np.fromfile(folder/f'mouse_{start}.bin',dtype=DT))
        np.testing.assert_array_equal(truth,np.concatenate(blocks))
        groups={}
        for index,root in [('hard',original),('full',folder)]:
            for version,name in [('Bowtie1','mouse.sam'),('Bowtie2','mouse.alt.sam')]:
                hits=from_sam(root/name)
                assert len(hits)<=5000
                groups[index,version]={spot:r['locus'] for spot,r in hits.items()
                                        if r['proper'] and (version=='Bowtie1' or r['mq']>=30)}
        assert len(groups['hard','Bowtie1'])==proof.v1 and len(groups['hard','Bowtie2'])==proof.v2_HQ
        for first,second in [(('hard',k),('full',k)) for k in ('Bowtie1','Bowtie2')]+[
             (('full','Bowtie1'),('full','Bowtie2'))]:
            a,b=groups[first],groups[second]
            both=set(a)&set(b)
            equal=sum(a[i]==b[i] for i in both)
            data.append(dict(run=run_id,first='_'.join(first),second='_'.join(second),
                n=5000,accepted_first=len(a),accepted_second=len(b),only_first=len(a)-len(both),
                only_second=len(b)-len(both),both=len(both),same=equal,distinct=len(both)-equal,
                first_mate=hash_file(mates[0]),second_mate=hash_file(mates[1]),
                full_v1_sha=hash_file(mapper1),full_v2_sha=hash_file(mapper2)))
    df=pd.DataFrame(data)
    print(df.iloc[:,:11].to_string(index=False))
    write(df,TAB/'conway_full_probe.tsv')


if __name__=='__main__':
    run()
