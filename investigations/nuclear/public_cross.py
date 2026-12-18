# investigations/nuclear/public_cross.py
"""Check published long-transcript score identity in three perturbations' aggregate Hi-C files."""
from validate_reference import locus_summary,corr
from contact_effects import *

MAPS=IDS[:7]
CHANGES=[('Etv1d8',0,1),('Brd4d8',0,4),('Top1_2bd8',0,5),('Etv1d14',2,3),('Brd4d14',2,6),('development',0,2)]


def matrix(tag,i):
    folder=TM/tag
    src=folder/(MAPS[i]+'.parquet')
    meta=json.loads((folder/(MAPS[i]+'.json')).read_text())
    assert hash_file(src)==meta['bins_sha']
    return pd.read_parquet(src,use_threads=False)


def main():
    q=read(TAB/'long_transcripts.tsv.gz')
    checks=[]
    changes=[]
    scores=[]
    for label in ['individual','common']:
        studies=['public_unmasked']*4+['public_extended']*3 if label=='individual' else ['public_common']*7
        raw=pd.concat([tables(k,s) for k,s in zip(studies,MAPS)])
        z=contrasts(raw.query("omit=='none'"))
        for key,k in z.groupby(['scale','metric','contrast']):
            t=k.set_index('sample').loc[MAPS]
            for pair,u,v in CHANGES:
                changes.append(dict(mask=label,scale=key[0],metric=key[1],contrast=key[2],comparison=pair,
                             reference=MAPS[u],numerator=MAPS[v],base=t.log2.iloc[u],after=t.log2.iloc[v],
                             change=t.log2.iloc[v]-t.log2.iloc[u]))
        for group,loci in q.groupby('group'):
            loci=loci.reset_index(drop=True)
            for day,u,v in [(8,0,4 if group=='brd4_loss' else 1),(14,2,6 if group=='brd4_loss' else 3)]:
                # Extended Data 9g provides only the day-14 contact comparisons.
                if group=='etv1_gain' and day==8:
                    assert loci[['ctrl8','kd8']].isna().all().all()
                    print('no day 8 reference in Extended Data 9g',flush=True)
                    continue
                c=matrix(studies[u],u);y=matrix(studies[v],v)
                if label=='common':assert c[COLUMNS].equals(y[COLUMNS])
                a=locus_summary(c,loci,25000)
                b=locus_summary(y,loci,25000)
                r=loci[f'ctrl{day}']
                s=loci[f'kd{day}']
                for method in ['balanced_oe_enh','balanced_preference_enh','raw_preference_enh','balanced_uniform_enh']:
                    x=a[method];z1=b[method]
                    ok=(x>0)&(z1>0)&(r>0)&(s>0)&(a.support>=.5)&(b.support>=.5)
                    for name,g,h in [('ctrl',r[ok],x[ok]),('KD',s[ok],z1[ok]),
                                     ('change',np.log2(s[ok]/r[ok]),np.log2(z1[ok]/x[ok]))]:
                        checks.append(dict(mask=label,group=group,day=day,score=method,quantity=name,
                                 reference=MAPS[u],knockdown=MAPS[v],**corr(g,h)))
                scores.append(loci[['tx','name']].assign(mask=label,group=group,day=day,reference=MAPS[u],knockdown=MAPS[v],
                              orig_ctrl=r,orig_KD=s,ctrl_oe=a.balanced_oe_enh,KD_oe=b.balanced_oe_enh,
                              ctrl_pref=a.balanced_preference_enh,KD_pref=b.balanced_preference_enh,
                              ctrl_support=a.support,KD_support=b.support))
                print(label,group,day,len(a),flush=True)
    h=pd.DataFrame(checks)
    j=pd.DataFrame(changes)
    write(h,TAB/'transcript_checks.tsv')
    write(j,TAB/'public_seven.tsv.gz')
    write(pd.concat(scores),TAB/'transcript_scores.tsv.gz',float_format='%.9g')
    print(h.query("mask=='individual' and score=='balanced_oe_enh'").pivot(index=['group','day'],columns='quantity',values='rho').round(3).to_string())
    chosen=['enh_to_enh','gene_to_gene','strong_vs_NC_to_enh','brd4_tx_loss_to_enh','etv1_tx_loss_to_enh','etv1_tx_gain_to_enh']
    print(j.query("mask=='common' and contrast in @chosen and scale=='balanced' and metric=='preference'").pivot(index='contrast',columns='comparison',values='change').round(4).to_string())

if __name__=='__main__':main()
