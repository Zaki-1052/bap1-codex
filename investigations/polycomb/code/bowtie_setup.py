# investigations/polycomb/code/bowtie_setup.py
"""Stage just the portable, compiled Bowtie 1 tools inside the dedicated study directory.

No environment modification. Bowtie 1.2.3 is the first release supporting
the lab's .bt2 reference and is very close to Conway's 1.2.2. Use the
documented Bowtie mode and call the native small-index executables directly.
"""
from pathlib import Path
import os,json,tarfile,hashlib,requests,subprocess
base=Path(os.environ['PCWORK'])/'conway'
prefix=base/'tools'
prefix.mkdir(exist_ok=True)
name='linux-64/bowtie-1.2.3-py37h99015e2_1.tar.bz2'
meta=json.loads((base/'bowtie.json').read_text())
file,=[f for f in meta['files'] if f['basename']==name]
url='https://conda.anaconda.org/bioconda/'+name
assert file['download_url']=='//'+url.split('//')[1]
pkg=prefix/Path(name).name
if not pkg.exists():
    resp=requests.get(url,timeout=(30,90))
    print(url,resp.status_code,flush=True)
    resp.raise_for_status()
    pkg.write_bytes(resp.content)
assert pkg.stat().st_size==file['size']
assert hashlib.md5(pkg.read_bytes()).hexdigest()==file['md5']=='9d5ff258d3df5c95bb3287905e5857c6'
print('Package',url,pkg.stat().st_size,hashlib.sha256(pkg.read_bytes()).hexdigest())
with tarfile.open(pkg,'r:bz2') as z:
    listing=z.getnames()
    print('Available executables',[f for f in listing if f.startswith('bin/')])
    for f in ['bin/bowtie-align-s','bin/bowtie-inspect-s','info/index.json']:
        item=z.getmember(f)
        assert item.isfile()
        dest=prefix/Path(f).name
        dest.write_bytes(z.extractfile(item).read())
        if f.startswith('bin/'):dest.chmod(0o755)
        print(dest.name,hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)
print((prefix/'index.json').read_text())
for f in ['bowtie-align-s','bowtie-inspect-s']:
    cmd=prefix/f
    subprocess.run(['ldd',cmd],check=True)
    subprocess.run([cmd,'--version'],check=True)
