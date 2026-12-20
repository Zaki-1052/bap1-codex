# research/notebook/Catalog/Packaging/final_upload.py
"""Verify NotebookLM Final against the vault, or use --write to recreate an absent folder."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path

parser = ArgumentParser(description=__doc__)
parser.add_argument('--write', action='store_true')
args = parser.parse_args()
from opus_batch import root, batch, failed, out

target = root / 'NotebookLM Final'
files = {name:data for name,data in out.items() if name != failed}
assert len(files) == 183 and len(batch) == 84
files.update(batch)
assert len({name.casefold() for name in files}) == 267
assert len({sha256(data).digest() for data in files.values()}) == 267
if args.write:
    target.mkdir()
    for name, data in files.items():
        with (target / name).open('xb') as output:
            output.write(data)
assert {p.name for p in target.iterdir() if p.name != '.DS_Store'} == set(files)
for name, data in files.items():
    assert (target / name).read_bytes() == data, name
print('Verified 267 distinct files byte for byte. Failed Contacts collection excluded, replacement included.')
print(Counter(p.suffix for p in target.iterdir() if p.name in files))
