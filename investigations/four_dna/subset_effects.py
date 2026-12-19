# investigations/four_dna/subset_effects.py
"""Check spatial contrasts after refitting rather than subsetting weights."""
from effects import report, reveal, slopes, supports, result_weights
from inputs import np, pd, roster, read, save, T, digest
from match import measurements, data
from verify import source, independent, supported, CONTRAST

t,_,dna=measurements(roster('main'),['window','tile'])
isolated=data(t,'tile').isolated.to_numpy(dtype=bool)
assert isolated.sum()==2734 and len(t)==4738
results=[]; control=[]; support=[]; checks=[]; values={}
cohorts=source()
for name,inc in [('solo',isolated),('nearby',~isolated)]:
    frame=t[inc].copy()
    raw={k:v[inc] for k,v in dna.items()}
    q=supported(name+'_dna','dna')
    weights=result_weights(name,'dna',frame)
    out,typed=slopes(frame,raw,weights)
    values[name]=out
    header=dict(analysis=name,method='dna',sites=len(frame),typed=int(typed.sum()))
    report(results,header,out)
    reveal(control,frame,weights,raw,header)
    supports(frame,raw,weights,header,support)
    table=pd.DataFrame(results).set_index(['analysis','contrast','stage','band','form'])
    err=[]
    for band in raw:
        d=data(frame,band)
        for label,(j,k) in CONTRAST.items():
            actual=independent(frame,d,list(weights[::-1]),cohorts,j,k,band)
            for (stage,pool),scores in actual.items():
                for f,v in zip('TMH',scores):
                    err.append(abs(table.loc[(name,label,stage,band,f),pool]-v))
    assert max(err)<1e-8
    checks.append(dict(**header,**q,n_checked=len(err),max_error=max(err)))
delta={k:values['nearby'][k]-values['solo'][k] for k in out}
report(results,dict(analysis='nearby_minus_solo',method='dna',sites=len(t),
                    typed=sum(row['typed'] for row in checks)),delta)
out=pd.DataFrame(results)
small=out[(out.band=='tile_minus_window') & (out.stage=='adult') &
          out.contrast.isin(['discordant','concordant','K','me1']) & out.form.isin(['T','M','H'])]
print(small[['analysis','contrast','form','value','chr_lo','chr_hi','b1','b2']].round(4).to_string(index=False))
save(results,'subset_effects.tsv')
save(control,'subset_control.tsv')
save(support,'subset_support.tsv')
save(checks,'subset_verified.tsv')
save([dict(file=p.name,bytes=p.stat().st_size,sha256=digest(p))
      for p in sorted(T.iterdir()) if p.name not in ['full_inventory.tsv','inventory.tsv']],'full_inventory.tsv')
