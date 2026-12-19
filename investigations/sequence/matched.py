# investigations/sequence/matched.py
"""Block within each window by chemistry measured in the unused pools."""
from populations import *
import argparse

BASE=['ub_gain','ub_other','ac_loss','ac_gain','ring_gain','atac_loss','atac_gain','P20_high','P20_low']
NORMAL=['gain','loss','gain_both','loss_both','gain_neither','loss_neither','gain_ac','loss_ac','gain_ac_loss','loss_ac_loss']
BIAS=['P12_total','adult_total','both_total','adult_T_and_H','both_T_and_H','adult_C_and_Mut','young_and_adult_both_genotypes']


def bin_index(y,key,name):
    screen,held=age_indices(*map(int,key))
    y=y.reshape(len(y),16,5)
    # The extra mutant pools are used only in the two explicitly descriptive
    # analyses of response saturation. They also do not enter held-out outcomes.
    assert len(set(list(screen)+list(screen+4))&set(held.ravel()))==0
    def state(indices):
        return y[:,indices,0].mean(1),y[:,indices,2].mean(1)
    a,b=state(screen[:2])
    c,d=state(screen[2:])
    e,_=state(screen[:2]+4)
    f,_=state(screen[2:]+4)
    profiles={'P12_total':[a],'adult_total':[c],'both_total':[a,c],'adult_T_and_H':[c,d],
              'both_T_and_H':[a,b,c,d],'adult_C_and_Mut':[c,f],'young_and_adult_both_genotypes':[a,e,c,f]}
    z=profiles[name]
    levels={1:20,2:10,4:5}[len(z)]
    value=np.zeros(len(y),dtype='i4')
    for v in z:
        b=np.minimum(levels-1,(np.round(v,8)*levels/100.).astype('i4'))
        assert b.min()>=0 and b.max()<levels
        value=value*levels+b
    assert np.min(value)>=0 and np.max(value)<1000
    return value


def main():
    stage='match'
    output=KEEP/stage
    output.mkdir(exist_ok=True)
    checks=[]
    frames=regions()
    profile=pref.load()
    versions=[Path(__file__),Path(__file__).parent/'populations.py',Path(__file__).parent/'slopes.py',
               TAB/'grid.tsv',TAB/'profile_hash.tsv',tiles.TAB/'tiles.tsv',tiles.TAB/'panel_files.tsv']
    inputs={f.name:hash_file(f) for f in versions}
    for c in AUTO:
        record=output/f'{c}.json'
        if record.exists():
            meta=json.loads(record.read_text())
            assert meta['inputs']==inputs and hash_file(output/f'{c}.npz')==meta['results']['sha256']
            assert hash_file(output/f'{c}.parquet')==meta['results']['index_sha256']
            checks.append(meta['results'])
            print(c,'resumed',flush=True)
            continue
        start=monotonic()
        x,sets,pos,sub,region,code,shift,other=prepare(c,frames)
        take=np.any(np.stack([v for (g,k),v in sets.items() if g in BASE+NORMAL]),axis=0)[region]
        y=laboratory(pos,sub[take],c)
        # Reindexing the sites leaves their original region IDs and metadata intact.
        w=Save(output,c)
        for e,a in FOLDS:
            key=str(e)+str(a)
            masks={(g,key):sets[g,'00'] if g in BASE else sets[g,key] for g in BASE+NORMAL}
            for name in BIAS:
                chem={key:bin_index(y,key,name)}
                groups(x,masks,region[take],code[take],shift[take],y,False,profile,'primary','lab',name,w,chem=chem)
        result=w.complete()
        record.write_text(json.dumps(dict(inputs=inputs,results=result),indent=2)+'\n')
        checks.append(result)
        print(c,result,'elapsed',round(monotonic()-start,1),flush=True)
    write(pd.DataFrame(checks),TAB/(stage+'_files.tsv'))


if __name__=='__main__':main()
