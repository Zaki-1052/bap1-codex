# investigations/gene_contacts/code/scale_ipm.py
"""Run the full 5 kb joint-bound validation with the HiGHS interior point solver."""
from time import perf_counter
from scipy.optimize import linprog
import scale_joint as solver
from inputs import save


def check_ipm(*a,**kw):
    assert kw.pop('method')=='highs'
    t=perf_counter()
    fit=linprog(*a,**kw,method='highs-ipm',options={'time_limit':100.})
    print('interior point',fit.message,fit.nit,perf_counter()-t,flush=True)
    return fit

def new_table(x,name):
    save(x,name.replace('scale_joint','scale_ipm'))

if __name__=='__main__':
    solver.linprog=check_ipm
    solver.save=new_table
    solver.main()
