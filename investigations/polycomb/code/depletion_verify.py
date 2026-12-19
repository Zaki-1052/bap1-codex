# investigations/polycomb/code/depletion_verify.py
"""Reconcile full-reference depleted-antigen products with every archived SRA and alignment range."""
import hashlib
import json

import numpy as np
import pandas as pd

from helpers import TAB,hash_file,read,write
from shipman_full import (BATCH,CACHE,FULL,DT,METRICS,PACK,STUDY,TARGET,route,selection,
                          verify_indices)


def recorded(file):
    with file.open() as f:
        return json.load(f)


def run(available=False):
    sources=read(TAB/'shipman_read_sources.tsv')
    assert len(sources)==6
    if available:
        sources=sources.iloc[:3].copy()
        assert sources.accession.tolist()==['SRR26115384','SRR26115387','SRR26115383']
        joined=pd.DataFrame([recorded(FULL/(key+'_pairs.json')) for key in sources.accession])
        joined=joined.set_index('accession',verify_integrity=True)
    else:
        joined=read(TAB/'shipman_full_mappings.tsv').set_index('accession',verify_integrity=True)
    assert len(sources)==len(joined)
    index=verify_indices()['full']
    sections=[];proofs=[];files=[]
    for r in sources.itertuples(index=False):
        location=CACHE/r.accession
        url,size,digest=route(r)
        header=recorded(location/'source.json')
        assert header['bytes']==size and header['uri']==url and header['md5']==digest
        keep,original=selection(r)
        measured=recorded(FULL/(r.accession+'_draw.json'))
        assert measured['files']==original['files'] and measured['pairs']==TARGET
        assert measured['mask_sha']==original['mask_sha']
        raw=recorded(FULL/(r.accession+'_pairs.json'))
        output=FULL/(r.accession+'_pairs.bin')
        assert raw['sha']==hash_file(output)==joined.at[r.accession,'sha']
        assert raw['gsm']==r.gsm and raw['rep']==r.rep and raw['mark']==r.mark
        total_bases=0;total_pairs=0
        for start in range(0,r.reads,BATCH):
            end=min(start+BATCH,r.reads)
            path=location/f'part_{start}.json'
            piece=recorded(path)
            assert piece['first']==start+1 and piece['last']==end
            assert piece['pairs']==keep[start:end].sum()
            total_bases+=piece['total']
            total_pairs+=piece['pairs']
            sections.append(dict(accession=r.accession,first=start+1,last=end,bases=piece['total'],
                            selected=piece['pairs'],sha_mate1=piece['sha'][0],sha_mate2=piece['sha'][1],
                            metadata_sha=hash_file(path)))
        assert total_bases==r.bases==measured['total'] and total_pairs==TARGET
        parts=sorted([f for f in location.glob('*.json') if f.stem.isdecimal()],key=lambda f:int(f.stem))
        offset=0;signals={key:0 for key in METRICS}
        with output.open('rb') as handle:
            for f in parts:
                check=recorded(f)
                n=check['all_pairs']
                assert int(f.stem)==offset==check['offset']
                assert n in (125000,375000) and n<=TARGET-offset
                assert check['reference']==str(index) and check['reader']==hash_file(PACK)
                length=check['autosomes']*DT.itemsize
                data=handle.read(length)
                assert len(data)==length and hashlib.sha256(data).hexdigest()==check['sha']
                pieces=np.frombuffer(data,dtype=DT)
                assert len(pieces)==check['autosomes']
                assert np.all((pieces['ch']>=1)&(pieces['ch']<=19))
                assert (pieces['mapq']>=30).sum()==check['mapq30']
                for key in METRICS:
                    signals[key]+=check[key]
                proofs.append(dict(accession=r.accession,metadata_sha=hash_file(f),**check))
                offset+=n
            assert offset==TARGET and not handle.read(1)
        assert all(signals[key]==raw[key]==joined.at[r.accession,key] for key in METRICS)
        files.append(dict(accession=r.accession,gsm=r.gsm,source=url,nbytes=size,md5=digest,
             selected=TARGET,sra_spots=r.reads,sha_mate1=measured['files'][0],sha_mate2=measured['files'][1],
             original_mask_sha=original['mask_sha'],final_sha=raw['sha'],segments=len(parts),**signals))
        print(r.accession,len(parts),'consecutive blocks',offset,'paired reads',raw['autosomes'],'autosomes',flush=True)
    prefix='depletion_subset_' if available else 'depletion_'
    write(pd.DataFrame(sections),TAB/(prefix+'original_ranges.tsv'))
    write(pd.DataFrame(proofs),TAB/(prefix+'alignment_checks.tsv'))
    write(pd.DataFrame(files),TAB/(prefix+'full_verification.tsv'))
    print(len(files),'full-reference products, original mates, selection and range digests agree.')


if __name__=='__main__':
    run()
