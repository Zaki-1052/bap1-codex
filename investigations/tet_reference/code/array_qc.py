# investigations/tet_reference/code/array_qc.py
"""Check processed labels and confounding against original MM285 IDAT fields.
Header, v3 offsets and IDs follow illuminaio R/readIDAT_nonenc.R.
"""
from panels import *
import gzip,struct,re
def decode(raw,addresses):
    magic,ver,nf=struct.unpack_from('<4sQI',raw)
    assert magic==b'IDAT' and ver==3
    ofs=dict(struct.unpack_from('<HQ',raw,16+i*10) for i in range(nf))
    def scalar(k):
        i=ofs[k];n=raw[i]
        assert n<128
        return raw[i+1:i+n+1].decode()
    num=struct.unpack_from('<I',raw,ofs[1000])[0]
    ids=np.frombuffer(raw,dtype='<u4',offset=ofs[102],count=num)
    values=np.frombuffer(raw,dtype='<u2',offset=ofs[104],count=num)
    assert np.all(ids[1:]>ids[:-1])
    ix=np.searchsorted(ids,addresses)
    assert np.array_equal(ids[ix],addresses)
    return (scalar(402),scalar(404)),values[ix].astype('f8')

def main():
    source=U/'idat.tar'
    print(source,source.stat().st_size,hash_file(source))
    a=pd.read_parquet(K/'mm285.parquet').query("type=='II'")
    address=read(U/'manifest.tsv.gz',usecols=['Probe_ID','address_A']).set_index('Probe_ID')
    address=address.loc[a.Probe_ID,'address_A'].to_numpy()
    assert np.all(address>0) and len(np.unique(address))==len(address)
    print('type II checks',len(address))
    samples=dict(re.findall(r'\^SAMPLE = (GSM\d+).*?!Sample_description = (\S+)',(U/'GSE271375_samples.soft').read_text(),re.S))
    assert len(samples)==48
    decoded=[]
    data={}
    with tarfile.open(source) as t:
        for elt in t:
            gsm=elt.name.split('_')[0]
            dye=elt.name.split('_')[-1].split('.')[0]
            assert dye in ['Red','Grn']
            tag=samples[gsm].replace('HxD','Hxd')
            (chip,position),y=decode(gzip.decompress(t.extractfile(elt).read()),address)
            decoded.append(dict(gsm=gsm,tag=tag,dye=dye,chip=chip,position=position))
            data[tag,dye]=y
    d=pd.DataFrame(decoded)
    assert len(d)==96 and (d.groupby('tag')[['chip','position']].nunique()==1).all().all()
    m=d.drop_duplicates('tag').drop(columns='dye').copy()
    assert not m.duplicated(['chip','position']).any()
    m['genotype']=m.tag.str.split('_').str[0].str[:-1]
    m['n']=m.tag.str.split('_').str[0].str[-1].astype(int)
    m['assay']=m.tag.str.split('_').str[1]
    print(m.to_string(index=False))
    print(pd.crosstab([m.chip,m.assay],m.genotype))
    m['mean']=m.tag.map(a[m.tag].mean())
    pairs=[]
    for name,g in m.groupby('assay'):
        green=np.array([data[tag,'Grn'] for tag in g.tag])
        red=np.array([data[tag,'Red'] for tag in g.tag])
        # First-order raw signal, not a replacement normalization.
        raw=green/(green+red+1)
        processed=a[g.tag].to_numpy().T
        for x in [raw,processed]:
            x-=x.mean(0)
            x-=x.mean(1,keepdims=True)
        z=np.corrcoef(raw,processed)[:len(g),len(g):]
        for i,t in enumerate(g.tag):
            for j,u in enumerate(g.tag):
                pairs.append(dict(raw=t,processed=u,centered_r=z[i,j]))
        print(name,'best pairing adequate',sum(z.argmax(1)==np.arange(len(g))),np.diag(z).min())
    write(pd.DataFrame(pairs),O/'array_label_check.tsv.gz')
    write(m,O/'array_design.tsv')
if __name__=='__main__':main()
