# investigations/polycomb/code/k36_metadata.py
"""Reconcile corrected H3K36 metadata, plotting tracks and the DiffBind input table."""
from helpers import *
from k36counts import read_dba,COUNTS
from measure import binned_average,get_signal
from scipy.stats import spearmanr
import re,openpyxl,pyBigWig

LINK='https://ferguson-lab-hq.slack.com/archives/C036QJ3CYPM/p1771785629678969'
FILE=W/'downloads/lab_records/F0AGU51MFU1.xlsx'
SHEET=DPA/'samplesheets'
def laboratory():
    print('correction supplied by primary',LINK,'read-only',FILE,hash_file(FILE))
    assert hash_file(FILE)=='bd0278ce580407a9d2b9063f5f37f1ec4ddfd7e09a006988819fb2c3033cda3b'
    book=openpyxl.load_workbook(FILE,read_only=True,data_only=True)
    print('tabs',book.sheetnames,'openpyxl',openpyxl.__version__)
    data=[];manifest=[]
    assert len(book.worksheets)==2
    for idx,(mark,row0,col0,beg,ch) in enumerate([(3,87,9,101,171),(2,3,10,17,61)]):
        sheet=book.worksheets[idx]
        # The first tab label says H3K37me3. The experiment and sample rows consistently say H3K36me3.
        rows=list(sheet.iter_rows(max_col=13,max_row=ch+1,values_only=True))
        assay='H3K36me'+str(mark)
        ab=rows[ch-1][1]
        assert ab==assay+' (AM)' and rows[ch][1]=='H3K4me3 (CST)'
        assert rows[row0][2]=='C&R '+assay
        path=SHEET/f'260221_{assay}.csv'
        sheetdata=pd.read_csv(path)
        assert len(sheetdata)==12 and sheetdata.Factor.eq(assay).all()
        manifest.append([str(path),hash_file(path)])
        for i,r in enumerate(sheetdata.itertuples()):
            sex,label,tag,dob=rows[row0-1+i][col0-1:col0+3]
            index,experiment,identifier,description=rows[beg+i-1][2:6]
            assert description==assay and experiment=='Bap1 Math1'
            assert ''.join(label.split())==identifier==r.Condition+str(r.Replicate)
            assert r.Condition==['ctrl','mut'][i%2] and r.Replicate==i//2+1
            assert sex==('M' if i<6 else 'F')
            sample=i+(14 if mark==3 else 1)
            assert r.SampleID=='S'+str(sample)+identifier
            title=Path(r.bamReads).name
            rule=r'260221_index_(\d+)_Bap1_Math1_((?:ctrl|mut)\d+)_'+assay+r'_S(\d+)_L003_aligned_reads.bam'
            a=re.fullmatch(rule,title)
            assert a and int(a[3])==sample
            conflict=a[2]!=identifier
            assert conflict==(mark==2 and sample==8)
            track=f'adult_k36me{mark}_{r.Condition}_main_{r.Replicate}'
            t=LIB[LIB.track.eq(track)].iloc[0]
            assert t.relative=='sorted_'+title+'_norm_rnorm.bw'
            assert Path(t.path).is_file()
            # For K36me3 the corrected workbook and the delivered lane use distinct index offsets.
            offset=int(a[1])-int(index.split()[-1])
            assert offset==(0 if mark==2 else 36)
            data.append([assay,r.SampleID,sex,int(tag),int(dob),r.Condition,r.Replicate,idx+1,row0+i,beg+i,ab,
                         index,a[1],offset,a[2],conflict,track,t.relative,Path(r.bamReads).is_file(),Path(r.Peaks).is_file()])
    out=pd.DataFrame(data,columns=['mark','dba_id','sex','tag','birth_YYMMDD','condition','rep','sheet','tag_row','label_row','antibody_label','planned_index','delivered_index','offset','filename_label','filename_conflict','track','plot','BAM_present','original_SEACR_present'])
    k=['tag','sex','birth_YYMMDD','condition','rep']
    x=out[out.mark=='H3K36me2'][k]
    y=out[out.mark=='H3K36me3'][k]
    assert x.tag.is_unique and x.reset_index(drop=True).equals(y.reset_index(drop=True))
    assert out.groupby(['mark','rep']).birth_YYMMDD.nunique().eq(1).all()
    print(out.groupby(['mark','condition','sex']).size())
    print('filename conflict',out[out.filename_conflict].to_string(index=False))
    write(out,TAB/'k36_metadata.tsv')
    for path in sorted((Path('/data/rs_256/workdir/logs')).glob('260117*H3K36*.bowtie2')):
        manifest.append([str(path),hash_file(path)])
    for path in COUNTS.values():manifest.append([str(path),hash_file(path)])
    write(pd.DataFrame(manifest,columns=['path','sha256']),TAB/'k36_input_files.tsv')
    return out

def identify(samples):
    rows=[]
    for mark in ['k36me2','k36me3']:
        assay='H3K36me'+mark[-1]
        info=samples[samples.mark.eq(assay)]
        count=pd.read_csv(COUNTS[mark],index_col=0) if mark=='k36me2' else read(COUNTS[mark])
        if mark=='k36me2':
            count=count.rename(columns={'seqnames':'chrom'})
            count['start']-=1
            assert (count.end-count.start==count.width).all()
        assert count.columns[-12:].to_list()==info.dba_id.to_list()
        count=count[count.chrom.isin(AUTO)]
        # Several thousand short intervals on three autosomes establish library-specific fingerprints.
        q=count[count.chrom.isin(['chr1','chr9','chr13'])].reset_index(drop=True)
        q=q[clean(q).clean].reset_index(drop=True)
        assert len(q)>3000
        x=q[info.dba_id].to_numpy(float)/(q.end-q.start).to_numpy()[:,None]
        y=np.zeros_like(x)
        for j,track in enumerate(info.track):
            for chrom,k in q.groupby('chrom').indices.items():
                y[k,j]=binned_average(get_signal(chrom,track),q.start.to_numpy()[k],q.end.to_numpy()[k])
        # Regional mean adjustments remove shared peak height. The two inputs count different features.
        a=np.log2(1+x/np.median(x[x>0]))
        b=np.log2(1+y/np.median(y[y>0]))
        a-=a.mean(axis=1,keepdims=True)
        b-=b.mean(axis=1,keepdims=True)
        c=np.corrcoef(a.T,b.T)[:12,12:]
        print(mark,len(q),'best row track ids',c.argmax(axis=1),'min on-target',c.diagonal().min())
        print('off-diagonal max',c[~np.eye(12,dtype=bool)].max())
        for i,k in enumerate(info.dba_id):
            for j,v in enumerate(info.track):
                rows.append([mark,len(q),k,v,c[i,j],i==j,c[i].argmax()==j,c[:,j].argmax()==i])
    tab=pd.DataFrame(rows,columns=['mark','regions','dba_id','track','r','expected','row_best','column_best'])
    write(tab,TAB/'k36_fingerprints.tsv')
    assert tab.expected.eq(tab.row_best).all() and tab.expected.eq(tab.column_best).all()

if __name__=='__main__':identify(laboratory())
