# investigations/four_dna/subset_fit.py
"""Refit original DNA constraints after restricting by neighboring landmarks."""
from match import fit
import os

if __name__=='__main__':
    fit('sides','dna',subset=os.environ['SUBSET'])
