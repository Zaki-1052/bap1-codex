# investigations/nuclear/extra_network.py
"""Use three additional public maps to challenge specificity of Bap1 trans comparisons."""
from network import *


def prepare(names):
    # Each file has its own finite KR mask in the closest published-score comparison.
    # A separate sensitivity uses identical masks across seven maps.
    step=25000
    rows=[]
    all_masks=[]
    for name in names:
        record=json.loads((TAB/f'{name}_25000.json').read_text())
        path=DATA/f'{name}.25000.cool'
        assert record['sha256']==hash_file(path)
        with h5py.File(path) as h:
            bins,w,div=load_bins(h,step,'KR')
            assert div and int(h.attrs['sum'])==record['total']
        ok=np.isfinite(w)&bins.chrom.isin(AUTO).to_numpy()
        if not rows:
            base=bins
            fractions=annotation(bins,getsets(),step)
        else:assert base.equals(bins)
        rows.append((name,path,ok))
        all_masks.append(ok&(w>=.2)&(w<=5))
    good=np.all(all_masks,axis=0)&clean(base).clean.to_numpy()&((base.end-base.start)==step).to_numpy()
    return base,fractions,good,rows


def run_extra(mode):
    names=IDS[4:7] if mode=='public_extended' else IDS[:7]
    base,fractions,good,rows=prepare(names)
    results=[]
    support=[]
    for name,path,valid in rows:
        mask=valid if mode=='public_extended' else good
        results.append(collect(mode,name,path,'KR',25000,base,fractions,mask))
        for k,panel in enumerate(SETS):
            support.append(dict(sample=name,panel=panel,bp=25000*fractions[:,k].sum(),
                                measured_bp=25000*fractions[mask,k].sum(),n_bins=mask.sum()))
    write(pd.DataFrame(results),TAB/(mode+'_depth.tsv'))
    write(pd.DataFrame(support),TAB/(mode+'_coverage.tsv'))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['public_extended','public_common'])
    run_extra(p.parse_args().mode)
