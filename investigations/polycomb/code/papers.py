# investigations/polycomb/code/papers.py
"""Use the shared citation resolver with an isolated public materials directory."""
from pathlib import Path
import importlib.util
import os, sys
root=Path(os.environ['RESEARCH'])
f=root/'literature/get_papers.py'
os.environ['WORK']=os.environ['PCWORK']
spec=importlib.util.spec_from_file_location("resolve_citation",f)
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
mod.HERE=Path(os.environ['PC'])/'results'
mod.main()
