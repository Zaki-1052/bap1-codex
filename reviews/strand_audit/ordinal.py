# reviews/strand_audit/ordinal.py
"""Sensitivity of the estimated A slope to alternative encodings of DNMT1."""
from collect import np,pd,D,W,tab,check
from models import X,comp,words,load,save,report,prepare
import openpyxl

def designs():
    print(openpyxl.__version__)
    row=tab(D/'sequence/results/dnmt1_tables.tsv').query('name.str.endswith("xlsx")',engine='python').iloc[0]
    f=W/'downloads/sequence'/row['name']
    check(f,row.sha256)
    vals=pd.read_excel(f,sheet_name='6c',skiprows=2)
    labels=[t.replace(' ','') for t in vals['Site']]
    assert len(set(labels))==len(labels)==256
    codes=np.array([labels.index(word[1:-1]) for word in words])
    groups=pd.factorize(vals.iloc[:,1],sort=False)[0][codes]
    g=groups-groups[comp]
    np.testing.assert_allclose(g/g.std(),X[:,3],atol=1e-10)
    r=codes-codes[comp]
    print('row-order vs ordinal',np.corrcoef(r,g)[0,1])
    yield 'ordinal',X
    yield 'row_order',np.column_stack([X[:,:3],r/r.std()])
    cat=groups*5+groups[comp]
    for j in [0,1]:
        if not j:
            yield 'groups',np.column_stack([X[:,:3],np.eye(25)[cat,1:]])
        else:
            nt=words.astype('S8').view('S1').reshape(-1,8)
            sides=np.column_stack([((nt[:,i]==base)*1.-(nt[comp,i]==base)) for i in range(3) for base in [b'A',b'C',b'G']])
            yield 'groups_bases',np.column_stack([X[:,:3],np.eye(25)[cat,1:],sides])

def resample(y,w,d):
    # Eliminate empty category columns by least squares on the observed table.
    z=np.column_stack([np.ones(len(d)),d])
    beta=[]
    for a,b in zip([0,*y],[0,*w]):
        ww=w.sum(0)-b
        q=ww>0
        sq=np.sqrt(ww[q])
        yy=(y.sum(0)-a)[q]/sq
        zz=z[q]*sq[:,None]
        val,_,rank,_=np.linalg.lstsq(zz,yy,rcond=None)
        assert rank==np.linalg.matrix_rank(zz[:,2:])+2
        beta.append(val[1]*100)
    return np.array(beta)

if __name__=='__main__':
    data=load()
    rows=[]
    for design,d in designs():
        for kind in ['both','single']:
            combined=[]
            for pair in [1,2]:
                first,second=[resample(y,w,d) for w,y in prepare(data[f'{pair}_gain'],kind)]
                if kind=='single':first,second=second,first
                rows.append(report(dict(design=design,pair=pair,kind=kind),second-first))
                combined.append(second-first)
            rows.append(report(dict(design=design,pair='mean',kind=kind),np.mean(combined,axis=0)))
    save('ordinal',rows)
