# investigations/polycomb/code/takei_probe.py
"""Inspect the first DNA-spot table in a verified public archive, without writing extracted files."""
import argparse
import csv
import io
import tarfile
import zipfile

from takei_archive import verified


def probe(name):
    source=verified(name)
    if name=='rna':
        with zipfile.ZipFile(source) as z:
            for f in z.infolist():
                print(f.filename,f.file_size,f.compress_size)
            print('first invalid ZIP member',z.testzip())
        return
    if name=='mean':
        with source.open() as h:
            for _ in range(3):
                print(h.readline().strip())
        return
    with tarfile.open(source,'r|gz',bufsize=2**20) as archive:
        for entry in archive:
            print(entry.name,entry.size)
            if not (entry.isfile() and entry.size>1000000):
                continue
            stream=archive.extractfile(entry)
            rows=[stream.readline().decode().strip() for _ in range(4)]
            for r in rows:
                print(r)
            q=list(csv.reader(rows))
            assert len(set(len(r) for r in q))==1
            print('fields',len(q[0]))
            return
    raise ValueError('No substantial data table found')


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('source',choices=['rep1','rep2','mean','rna'])
    probe(cli.parse_args().source)
