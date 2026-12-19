# investigations/acquisition/resume_normal.py
"""Resume four small normal cerebellum H3K4me3 libraries on both references."""
import normal_h3k4 as engine
import sys


def space():
    gb=engine.shutil.disk_usage(engine.W).free/2**30
    if gb<55:raise RuntimeError(f'Check capacity for a ≤10M-pair reference library at {gb:.2f} GiB')
    return gb


if __name__=='__main__':
    assert sys.argv[1:3]==['H3K4me3','--threads'] and len(sys.argv)==4
    runs=engine.panel('H3K4me3')
    assert runs.spots.max()<=10000000 and runs.bytes.max()<2**30
    assert len(runs)==4 and (runs.bases==202*runs.spots).all()
    engine.align.log('verified small run sizes',space(),engine.hash_file(engine.Path(engine.__file__)))
    engine.storage=space
    engine.main()
