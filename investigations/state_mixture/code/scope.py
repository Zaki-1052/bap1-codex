# investigations/state_mixture/code/scope.py
"""How broad are the ATAC changes among the elements that support the mixture checks?"""
from common import *
from effects import stat,chromosome_jackknife
from panels import read_panels,eligible
from model import PAIR_TARGETS
from audit import nearest

COMPARE = PAIR_TARGETS[:3]+[('RD_gain','RD_below'),('GD_both','GD_neither'),('LD_acloss','LD_rest')]


def location(x,r,mapping,split):
    flags = parquet(A/'windows.parquet',['ring_tested','ring_gain'])
    q = mapping[(mapping['source']=='tiles')&(mapping['split']==split)&mapping.kept&(mapping['mode']=='main')]
    active = np.zeros(len(x),bool)
    active[q.cre]=True
    yes = {}
    for k in flags:
        ok = np.zeros(len(x),bool)
        ok[q.cre.to_numpy()]=flags[k].to_numpy()[q.row]
        yes['outside_'+k] = active&~ok
    mask = r[['chrom','center']].drop_duplicates().reset_index(drop=True)
    yes['far_ring'] = nearest(x,mask)[1]>5000
    return yes


def moments(x,y,i,block=None):
    if block is None:
        return y[i].mean(0),len(i)
    code = (x.chrom.iloc[i].str[3:].astype(int).to_numpy()*10**9+x.center.to_numpy()[i]//block)
    labels,counts = np.unique(code,return_inverse=True)[1],np.unique(code,return_counts=True)[1]
    w = 1./counts[labels]
    return np.average(y[i],axis=0,weights=w),len(counts)


def effect(x,y,i,j,width=None):
    a,n = moments(x,y,i,width)
    b,m = moments(x,y,j,width)
    result = stat(np.log2(a/b))
    return dict(n1=len(i),n2=len(j),units_a=n,units_b=m,**result)


def single(x,y,raw,i,description):
    z = y[i]
    early,late = [z[:,BATCH==k] for k in [0,1]]
    shifts = np.stack([v[:,3:].mean(1)-v[:,:3].mean(1) for v in [early,late]],axis=1)
    counts = np.stack([raw[i][:,BATCH==k].sum(1) for k in [0,1]],axis=1)
    change = z[:,BULK].mean(1)-z[:,~BULK].mean(1)
    for threshold in [0,10]:
        ok = counts.min(1)>=threshold
        nr = int(ok.sum())
        twice = (shifts>0).all(1)
        neither = (shifts<0).all(1)
        d = shifts[ok]
        out = dict(**description,required=threshold,n_total=len(i),n=nr,
            both_up=int(twice[ok].sum()),both_down=int(neither[ok].sum()),
            discordant=int((d[:,0]*d[:,1]<0).sum()),zero_at_least_once=int((d==0).any(1).sum()),
            neither_collection_detected=int((counts[ok]==0).all(1).sum()),
            pooled_up=int((change[ok]>0).sum()),pooled_down=int((change[ok]<0).sum()),
            median_difference=float(np.median(change[ok])),
            mean_normal_control=float(z[ok][:,~BULK].mean()),mean_normal_mutant=float(z[ok][:,BULK].mean()))
        assert out['both_up']+out['both_down']+out['discordant']+out['zero_at_least_once']==nr
        yield out


def influences(y,i,j):
    a,b = y[i].sum(0),y[j].sum(0)
    inside = np.log2(((a-y[i])/(len(i)-1))/(b/len(j)))
    outside = np.log2((a/len(i))/((b-y[j])/(len(j)-1)))
    values = stat(np.vstack([inside,outside]),exact=False)['effect']
    return dict(omit_min=np.min(values),omit_max=np.max(values))


def primary():
    x = positions()
    data = bulk_counts()
    _,anchor = eligible(x,'main')
    y = data/data[anchor].mean(0)
    p = read_panels()
    _,r = tables()
    mapping = parquet(OUT/'source_mapping.parquet')
    rows=[]
    signs=[]
    for code in SPLITS:
        context = location(x,r,mapping,code)
        sub = p[(p['mode']=='main')&(p.split==code)]
        m = sub.set_index('name').ordered_ids.to_dict()
        for name,idx in m.items():
            signs.extend(single(x,y,data,idx,dict(split=code,group=name)))
        for first,second in COMPARE:
            a,b = m[first],m[second]
            for width in [None,25000,100000]:
                result = effect(x,y,a,b,width)
                if width is None:result.update(influences(y,a,b))
                rows.append(dict(split=code,group=first,comparison=second,subset='all',unit=width or 501,**result))
            if not first.startswith('R'):
                for name,mask in context.items():
                    aa,bb = a[mask[a]],b[mask[b]]
                    if len(aa)<2 or len(bb)<2:
                        raise ValueError((name,len(aa),len(bb)))
                    rows.append(dict(split=code,group=first,comparison=second,subset=name,unit=501,
                                **effect(x,y,aa,bb)))
    sensitivity = pd.DataFrame(rows)
    table = pd.DataFrame(signs)
    write(sensitivity,'regional_counts.tsv')
    write(table,'element_signs.tsv')
    old = readtab(OUT/'contrasts.tsv.gz',dtype={'split':str}).query("mode=='main' and assay=='end'")
    for item in sensitivity.query("subset=='all' and unit==501").itertuples():
        q = old[(old['name']==item.group+'__'+item.comparison)&(old.split==item.split)]
        np.testing.assert_allclose(item.effect,q.effect.item(),atol=1.e-9)
    print(sensitivity.query("split=='11'")[[
        'group','comparison','subset','unit','n1','n2','units_a','units_b','effect','lo','hi','omit_min','omit_max'
        ]].round(3).to_string(index=False))
    print(table.query("split=='11'")[[
        'group','required','n','both_up','both_down','discordant','zero_at_least_once']].to_string(index=False))


def source_ratios():
    q = readtab(OUT/'source_libraries.tsv.gz',dtype={'split':str})
    summ = []
    for cols,t in q.groupby(['table','assay','mode','split','subset']):
        x = t.set_index('name')
        for a,b in COMPARE:
            if not (a in x.index and b in x.index):continue
            assert x.index.is_unique
            values = x.loc[[a,b],NAMES].to_numpy(float)
            n,m = x.loc[[a,b],'n']
            if not np.all(values>0):
                raise ValueError((cols,a,b,n,m))
            fit = stat(np.log2((values[0]/n)/(values[1]/m)))
            summ.append(dict(table=cols[0],assay=cols[1],mode=cols[2],split=cols[3],
                        subset=cols[4],first=a,comparison=b,n1=n,n2=m,**fit))
    u = pd.DataFrame(summ)
    write(u,'source_ratios.tsv.gz')
    print(u.query("mode=='main' and assay=='end' and split=='11' and "
         "table in ['tiles','ring'] and subset in ['all','matched','unmatched']")[[
          'first','comparison','subset','n1','n2','effect','lo','hi','march','july']].round(3).to_string(index=False))


if __name__=='__main__':
    primary()
    source_ratios()
