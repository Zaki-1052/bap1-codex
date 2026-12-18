# investigations/cohorts/assignment.py
"""Reconcile dated experimental workbooks, released sample names, and the four Bap1 WGBS pilots."""
from common import *
from track_catalog import tracks,path_for
import pyBigWig,openpyxl,re
from datetime import datetime

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
TAB.mkdir(exist_ok=True)
DIR=Path(os.environ.get('RECORDS',W/'downloads/lab_records'))
SRC={'F0AGU51MFU1':('C036QJ3CYPM','1771785629678969','K36 corrected preparation'),
     'F0AGK1KLUN9':('C0A7T48DQL8','1771878727491149','evoC planned pools'),
     'F0AGSQS8HLL':('C0A7T48DQL8','1771886120909309','evoC pooling sheet with masses'),
     'F0AKZLD75GS':('C0A7T48DQL8','1773248662266929','evoC final mix'),
     'F0ALCHP2J2D':('C0A7T48DQL8','1773248662266929','evoC submission'),
     'F0AK83QRCHL':('C036JNVRREF','1773014650690939','CJF33 mix'),
     'F0AKA8QB58T':('C036JNVRREF','1773081003396839','CJF33 submission')}
FILES={}

def sheet(file_id,tab=0,rows=150,cols=14):
    p=DIR/(file_id+'.xlsx')
    channel,ts,note=SRC[file_id]
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    data=list(w.worksheets[tab].iter_rows(max_row=rows,max_col=cols,values_only=True))
    FILES[file_id]=dict(file_id=file_id,description=note,sha256=hash_file(p),
               post='https://ferguson-lab-hq.slack.com/archives/'+channel+'/p'+ts)
    w.close()
    return pd.DataFrame(data,index=np.arange(1,len(data)+1),columns=range(1,cols+1))

def pools():
    sheet0=sheet('F0AGK1KLUN9',rows=32)
    calculation=sheet('F0AGSQS8HLL',rows=32)
    mix=sheet('F0AKZLD75GS',rows=11)
    names=sheet('F0ALCHP2J2D',rows=30)
    assert calculation.loc[2:6,1:4].equals(sheet0.loc[2:6,1:4])
    rename=(M/'biomodal/upstream/rename_batch2.sh')
    source=rename.read_text()
    q=qc_samples().query("stage=='adult'").copy()
    result=[]
    for j,(sex,gt) in enumerate([('M','ctrl'),('M','mut'),('F','ctrl'),('F','mut')],start=1):
        prefix=f'evoC-Bap1-{gt}-{sex}'
        alias=prefix+'-B2'
        raw=names.loc[26+j,1]
        assert names.loc[26+j,2]=='CJFevo3' and raw==mix.loc[6+j,3]
        assert raw.split()==['260311','evoC','Bap1',gt,sex]
        old=raw.replace(' ','_')
        for readnum in [1,2]:
            suffix=f'_S{j}_L004_R{readnum}_001.fastq.gz'
            k=source.index(old+suffix)
            assert alias+suffix in source[k:k+140]
        b1=q[q.sample_id.eq(prefix)].iloc[0]
        b2=q[q.sample_id.eq(alias)].iloc[0]
        assert b1.batch==1 and b2.batch==2 and b1.condition==b2.condition=={'ctrl':'control','mut':'mutant'}[gt]
        assert b1.sex==b2.sex and b1.sex.startswith(sex.lower())
        assert calculation.loc[3,j].lower().split('_')==['evoc',sex.lower(),gt]
        ids=calculation.loc[4:6,j].to_numpy(int)
        n=calculation.loc[10+j,5]
        assert n==len(ids)==3
        c=calculation.loc[10+j,7:9].to_numpy(float)
        v=calculation.loc[10+j,10:12].to_numpy(float)
        amount=c*v
        assert np.all(np.abs(amount-calculation.loc[10+j,6])<.1)
        for tag in map(int,b1.mice_pooled.split('-')):
            result.append(dict(tag=tag,condition=gt,sex=sex,sample=prefix,batch=1,source='evoC summary CSV'))
        for k,tag in enumerate(ids):
            row=calculation.loc[21:32]
            row=row[row[3]==tag]
            assert len(row)==1 and row.iloc[0][2].split()==[gt,sex] and row.iloc[0][1]==sex
            assert row.iloc[0][7]==c[k]
            result.append(dict(tag=int(tag),condition=gt,sex=sex,sample=alias,batch=2,
                 source='F0AGSQS8HLL',pool_column=j,pool_row=4+k,manifest='F0ALCHP2J2D',
                 manifest_row=26+j,raw_prefix=old,nominal_fraction=amount[k]/amount.sum()))
    df=pd.DataFrame(result)
    assert df.tag.is_unique and len(df)==24 and df.groupby('sample').size().eq(3).all()
    print('rename',rename,hash_file(rename))
    return df

def k36():
    k3=sheet('F0AGU51MFU1',0,175)
    k2=sheet('F0AGU51MFU1',1,62)
    manifest=sheet('F0AKA8QB58T',rows=52)
    mix=sheet('F0AK83QRCHL',rows=32)
    tr=tracks()
    a=[]
    for j in range(12):
        v=k3.loc[j+3,8:11].to_list()
        assert v==k3.loc[j+87,9:12].to_list()==k2.loc[j+3,10:13].to_list()
        sex,label,tag,born=v
        gt,rep=label.split()
        rep=int(rep)
        assert sex==('M' if rep<=3 else 'F') and gt==('ctrl' if j%2==0 else 'mut')
        for mark,sheetx,shift,prep,ir,ab in [('k36me2',k2,0,17,14,61),('k36me3',k3,13,101,1,171)]:
            row=27+shift+j
            assert sheetx.loc[ab,2]=='H3K36me'+mark[-1]+' (AM)'
            planned=sheetx.loc[prep+j,7]
            assert planned==f'260221 index {j+ir} Bap1 Math1 {gt}{rep} H3K36me{mark[-1]}'
            delivered=manifest.loc[row,1]
            assert delivered==mix.loc[row-20,2] and manifest.loc[row,2]=='CJF 33'
            track=tr.query("mark==@mark and condition==@gt and replicate==@rep").iloc[0]
            expect=delivered.replace(' ','_')+f'_S{row-26}_L003_'
            assert expect in track.relative,expect
            actual=delivered.split()[5]
            conflict=actual!=gt+str(rep)
            assert conflict==(mark=='k36me2' and gt=='mut' and rep==4)
            a.append(dict(tag=int(tag),sex=sex,condition=gt,rep=rep,dob=datetime.strptime(str(int(born)),'%y%m%d').date(),
                      mark=mark,prep_row=j+prep,prep_name=planned,assay_sheet='F0AGU51MFU1',reagent=sheetx.loc[ab,2],
                      reagent_row=ab,manifest='F0AKA8QB58T',manifest_row=row,submitted_label=delivered,
                      mismatch=conflict,track=track.track,role=track.role))
    return pd.DataFrame(a)

def identity(f):
    rows=[]
    ex=read(R/'investigations/rna/tables/bap1_exon_coverage.tsv').drop_duplicates(['exon','chrom','start','end'])
    assert len(ex)==17 and set(ex.chrom)=={'chr14'}
    intervals={'bap1_6_12':('chr14',31254032,31256791),'left':('chr14',31251449,31253575),
               'right':('chr14',31257288,31259944),'Atoh1':('chr6',64725000,64735000),
               'insertion':('chr8',49660000,49835000),'chrX':('chrX',12000000,13000000),
               'chrY':('chrY',2000000,5000000)}
    for key,ns in [('bap1_6_12',[6,12]),('left',[1,5]),('right',[13,17])]:
        z=ex[ex.exon.between(*ns)]
        assert (z.start.min(),z.end.max())==intervals[key][1:]
    for key in ['Atoh1','insertion']:
        assert tuple(blacklists()['cre'].iloc[['Atoh1','insertion'].index(key)])==intervals[key]
    write(pd.DataFrame([(k,*v) for k,v in intervals.items()],columns=['marker',*COLUMNS]),TAB/'marker_coordinates.tsv')
    for x in tracks().query("mark in ['k36me2','k36me3']").itertuples():
        with pyBigWig.open(str(path_for(x))) as h:
            v={k:h.stats(c,a,b,type='mean',exact=True)[0] for k,(c,a,b) in intervals.items()}
            ratio=v['bap1_6_12']*2/(v['left']+v['right'])
            values={k:h.stats(c,a,b,type='mean',exact=True)[0] for k,(c,a,b) in
                [('Atoh1_left',('chr6',64675000,64725000)),('Atoh1_right',('chr6',64735000,64785000))]}
            norm=2*v['Atoh1']/(values['Atoh1_left']+values['Atoh1_right'])
            rows.append(dict(track=x.track,**v,**values,bap1_ratio=ratio,Atoh1_ratio=norm))
    s=f[['track','condition','mark','rep','tag','sex','mismatch']].merge(pd.DataFrame(rows),on='track',validate='one_to_one')
    assert len(s)==24
    write(s,TAB/'k36_markers.tsv')
    print(s[['track','tag','mismatch','Atoh1','Atoh1_ratio','insertion','bap1_ratio','chrY']].round(3).to_string(index=False))

def main():
    df=pools()
    k=k36()
    m=k.merge(df[['tag','sample','sex','condition','batch']],on=['tag','sex','condition'],validate='many_to_one')
    assert len(m)==24 and m.batch.eq(2).all() and m.groupby('mark').tag.nunique().eq(12).all()
    assert m.mismatch.sum()==1
    write(m,TAB/'k36_to_pools.tsv')
    wg=read(OUT/'wgbs_samples.tsv')
    flags={int(s.split('_')[1]):s for s in wg.sample_id}
    df['pilot']=df.tag.map(flags)
    df['both_K36']=df.tag.isin(k.tag)
    assert df.pilot.notna().sum()==4
    for tag,label in flags.items():
        assert df.loc[df.tag.eq(tag),'condition'].item()==label.split('_')[0]
    write(df,TAB/'adult_evoC.tsv')
    write(pd.DataFrame(FILES.values()),TAB/'files.tsv')
    print(df[['sample','tag','nominal_fraction','both_K36','pilot']].to_string(index=False))
    identity(m)
if __name__=='__main__':main()

