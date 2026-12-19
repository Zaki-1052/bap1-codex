# reviews/histone_overlap/resolution.py
"""Apply the same direct ATAC rate contrast to the retained full-peak and summit alternatives."""
from direct import *
out=Path(sys.argv[1])
x=input_table('GenoLate')
y=input_table('ATAC')
allres=[]
table=pd.read_table(out/'effects.tsv')
for k in ['cap','full','summit']:
    a=geometry(x,k)
    b=geometry(y,k)
    i,j=links(a,b)
    pair=a.iloc[i].reset_index(drop=True)
    pair['partner_label']=b.label.to_numpy()[j]
    pair['target']='ATAC';pair['query']='GenoLate';pair['series']='adult'
    pair['paired']=True;pair['measured']=True
    for s in sign:pair[s]=pair.partner_label.eq(s)
    for s in sign:
        group=pair[pair.label==s]
        for t in sign:
            q=table[(table['query']=='GenoLate')&(table.target=='ATAC')&(table.geometry==k)&(table.population=='reciprocal')&(table.direction==s)&(table.response==t)]
            assert q.n.item()==len(group) and q.hits.item()==sum(group.partner_label==t)
    r=pd.DataFrame(tests(pair))
    d=r[(r.measure=='pp_gain_vs_loss_query')&(r.population=='reciprocal')].assign(geometry=k)
    allres.append(d)
z=pd.concat(allres)
print(z.round(4).to_string(index=False))
z.to_csv(out/'ATAC_rates.tsv',sep='\t',index=False)
print('PASS')
