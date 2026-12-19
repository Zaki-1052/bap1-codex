# investigations/polycomb/code/conway_collection.py
"""Bound advance staging and alignment by the current, coherent public ESC collection."""
from datetime import datetime,timezone

from helpers import HERE,TAB,hash_file,read

LIMIT=HERE/'logs/conway_collection_limits.tsv'
# Numbers refer to counts of complete libraries. Indexing in the manifest starts at zero.
GROUPS={29:('E14_control_and_ko',{'vec_wt','vec_ko','wt','clone1','clone2'}),
        43:('E14_rescue',{'rescued','c91s'}),
        49:('E14_Aebp2_Jarid2',{'aj','ajb'}),
        61:('TCF_and_PCL',{'tcf','tcfb','pcl','pclb'})}


def authorized():
    x=read(LIMIT,dtype=str)
    assert list(x)==['recorded_utc','maximum_profiles','collection']
    assert 1<=len(x)<=len(GROUPS)
    assert x.maximum_profiles.tolist()==[str(k) for k in GROUPS][:len(x)]
    previous=None
    for r in x.itertuples(index=False):
        when=datetime.fromisoformat(r.recorded_utc)
        assert when.tzinfo==timezone.utc and when<=datetime.now(timezone.utc)
        if previous is not None:
            assert previous<when
        previous=when
        assert GROUPS[int(r.maximum_profiles)][0]==r.collection
    upper=int(x.maximum_profiles.iat[-1])
    closeout=HERE/'logs/closeout_limits.tsv'
    if closeout.exists():
        z=read(closeout)
        assert z.mask_terminal.iat[-1]=='SRR37101506'
        last=int(z.esc_maximum.iat[-1])
        assert last in [12,13,14]
        upper=min(upper,last)
    return upper


def operation(step,limit):
    assert limit in [12,13,14,*GROUPS] and 0<=step<61
    if step>=limit:
        return 'deferred'
    if step+1>=limit:
        return 'current_only'
    return 'eligible'


def main():
    x=read(TAB/'conway_libraries.tsv')
    assert x.step.tolist()==list(range(61))
    first=0
    for n,(name,cells) in GROUPS.items():
        group=x.iloc[first:n]
        assert set(group.cell)==cells and not set(x.iloc[n:].cell)&cells
        expected=x.iloc[:n]
        assert set(expected.input_gsm)<=set(expected.gsm)
        assert all(operation(step,n)=='eligible' for step in range(n-1))
        assert operation(n-1,n)=='current_only'
        assert all(operation(step,n)=='deferred' for step in range(n,61))
        print(name,'through',n,'last allowed',group.run_accession.iat[-1],
              'next excluded',x.run_accession.iat[n] if n<61 else 'none')
        first=n
    print('Maximum current profiles',authorized(),'decision file',hash_file(LIMIT))


if __name__=='__main__':
    main()
