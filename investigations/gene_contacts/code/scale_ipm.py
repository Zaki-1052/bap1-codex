# investigations/gene_contacts/code/scale_ipm.py
"""Check the full data with the HiGHS interior point algorithm."""
from scale_joint import main

if __name__=='__main__':
    main(method='highs-ipm',prefix='scale_ipm')
