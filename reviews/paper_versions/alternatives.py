# reviews/paper_versions/alternatives.py
"""Distinguish September artwork, later validation, and proposed replacement."""
from pathlib import Path
import argparse
import subprocess

import pandas as pd
from PIL import Image
import PIL


def historical(runs, scratch, out):
    # Manually read labels and grid lines from the September Fig2 Illustrator PDF.
    # Sampling centers and corners tests color ordering and non-significance shading.
    subprocess.run(['pdftoppm', '-scale-to', '3200', '-singlefile', '-png',
                    str(scratch/'image2.pdf'), str(scratch/'grid')], check=True)
    im = Image.open(scratch/'grid.png').convert('RGB')
    assert im.size == (2490,3200)
    old = runs/'260720_Fig1_HM_in_structure'
    previous = pd.concat([pd.read_csv(old/name/(name+'_combined_results.csv'))
                          for name in ['Fig1_HM_in_loops', 'Fig1_loop_in_cmpt', 'Fig1_DEG_in_structure']])
    previous = previous.set_index(['QuerySet', 'TargetSet'])
    rows = [mark+'_'+sign for mark in ['DEG','ATAC','K27ac','K27me3','K119ub'] for sign in ['up','down']]
    rows += ['A_cmpt', 'B_cmpt', 'PC1_up', 'PC1_down']
    records = []
    for i, (r,y) in enumerate(zip(rows, [1697,1798,1900,2002,2103,2205,2307,2409,2510,2612,2744,2845,2947,3049], strict=True)):
        for col, x in zip(['loops_up','loops_down','loops_invariant'], [1137,1238,1340], strict=True):
            key = (r,col) if i < 10 else (col,r)
            bg = im.getpixel((x+8,y+8))
            assert bg in [(255,255,255),(244,204,204)]
            red, _, blue = im.getpixel((x+51,y+51))
            records.append(dict(query=key[0], target=key[1], red_minus_blue=red-blue,
                                old_pink=bg[0]==244, july_log2OR=previous.loc[key,'log2OR'],
                                july_padj=previous.loc[key,'padj']))
    hist = pd.DataFrame(records).merge(pd.read_table(out/'svg_matches.tsv').query("panel=='2E'"),
                                      on=['query','target'], validate='one_to_one')
    assert len(hist)==42
    print('September matrix pink cells',sum(hist.old_pink))
    for prefix in ['july_', '']:
        concordant = (hist[prefix+'padj']>=.05)==hist.old_pink
        print('vs', prefix or 'current', 'pink/unshaded match',sum(concordant),
              'red-blue vs log2OR rank correlation', hist.red_minus_blue.rank().corr(hist[prefix+'log2OR'].rank()))
    hist[['query','target','old_pink','red_minus_blue','july_padj','july_log2OR','padj','log2OR']].to_csv(
        out/'september_2H.tsv', sep='\t', index=False)


def verification(runs, earlier, out):
    v = pd.read_csv(runs/'261101_HM_in_loops/validation_permtest/permTest_validation.csv')
    v = v.rename(columns={'QuerySet':'query', 'TargetSet':'target'})
    p = pd.read_table(earlier/'prefix_checks/loops_fullpeak.tsv')
    d = pd.read_table(earlier/'replacement/estimates.tsv')
    saved = pd.read_table(out/'svg_matches.tsv')
    spatial = saved[saved.log2OE_perm.notna()]
    m = spatial.merge(d, on=['panel','query','target'], suffixes=('_svg','_new'), validate='one_to_one')
    m = m.merge(p, on=['query','target','archived_n','archived_hits'],validate='one_to_one')
    assert len(m)==24 and (m.observed==m.archived_hits).all() and (m.n_query==m.archived_n).all()
    assert (m.log2OR_svg-m.archived_log2OR).abs().max()<1e-10
    m['discordant_z']=m.archived_z*m.log2OR_svg<0
    m['changed_in_replacement']=m.log2OR_new*m.log2OR_svg<0
    print('z/dot discrepancies',sum(m.discordant_z),'replacement/dot sign changes',sum(m.changed_in_replacement),
          'intersection',sum(m.discordant_z & m.changed_in_replacement))
    m[['query','target','archived_z','log2OR_svg','log2OR_new','discordant_z','changed_in_replacement']].to_csv(
        out/'signs.tsv',sep='\t',index=False)
    v = v.merge(p,on=['query','target'],validate='one_to_one')
    assert len(v)==8 and (v.observed==v.archived_hits).all()
    v['difference_in_MC_SE']=(v.perm_mean-v.prefix_mean)*100/v.perm_sd
    print('Validation max absolute discrepancy in MC SE',v.difference_in_MC_SE.abs().max())
    v[['query','target','observed','perm_mean','perm_sd','prefix_mean','difference_in_MC_SE','archived_mean']].to_csv(
        out/'validation.tsv',sep='\t',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path('/data2/rs_256'))
    parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--earlier',type=Path,default=Path(__file__).resolve().parents[1]/'audit_contacts')
    parser.add_argument('--scratch',type=Path,required=True)
    args=parser.parse_args()
    print('Pillow',PIL.__version__,'pandas',pd.__version__)
    historical(args.root/'workdir/overlap/runs',args.scratch,args.out)
    verification(args.root/'workdir/overlap/runs',args.earlier,args.out)
