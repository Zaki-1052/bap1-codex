# dns-check.py
import datetime, os, pathlib, socket, subprocess, sys, time
P = pathlib.Path
print(datetime.datetime.now(datetime.timezone.utc).isoformat(), sys.executable, sys.version.split()[0])
for directory in ('/run', '/run/systemd', '/run/systemd/resolve'):
    try:
        print(directory, P(directory).stat().st_mode, 'traversal', os.access(directory, os.X_OK))
    except OSError as e:
        print(e)
print('/etc/resolv.conf symlink', os.path.islink('/etc/resolv.conf'), 'target', os.readlink('/etc/resolv.conf'))
for path in ('/etc/resolv.conf','/run/systemd/resolve/stub-resolv.conf','/run/systemd/resolve/resolv.conf'):
    try:
        with open(path,'rb') as f:
            print(path, 'open succeeded, nonempty', bool(f.read(1)))
    except OSError as e:
        print(e)
print('NSS', next(s.strip() for s in P('/etc/nsswitch.conf').read_text().splitlines() if s.startswith('hosts:')))
names=['pypi.org','api.anthropic.com']
for name in names:
    print(name,'literal hosts entry',any(name in s.partition('#')[0].split()[1:] for s in P('/etc/hosts').read_text().splitlines()))
print('Relevant mounts, target and filesystem type')
for line in P('/proc/self/mountinfo').read_text().splitlines():
    target=line.split()[4]
    if target in ['/','/etc','/etc/resolv.conf','/run'] or target.startswith('/run/systemd'):
        print(target,line.split(' - ')[1].split()[0])
print('Environment names only. No proxy values recorded.')
for k in sorted(os.environ):
    if 'PROXY' in k.upper() or k.upper() in ('RES_OPTIONS','LOCALDOMAIN','HOSTALIASES','CODEX_SANDBOX_NETWORK_DISABLED','CODEX_SANDBOX','CODEX_NETWORK_ENABLED'):
        print(k, 'set' if os.getenv(k) else 'empty')
print('Network interfaces',socket.if_nameindex())
print('IPv4 default route interfaces', [s.split()[0] for s in P('/proc/net/route').read_text().splitlines()[1:] if s.split()[1]=='00000000'])
for name in names:
    for db in ('hosts','ahosts'):
        start=time.monotonic()
        try:
            r=subprocess.run(['getent',db,name],capture_output=True,timeout=20,text=True)
            print('getent',db,name,'exit',r.returncode,'stdout',repr(r.stdout),'stderr',repr(r.stderr),'seconds',round(time.monotonic()-start,3))
        except subprocess.TimeoutExpired:
            print('getent',db,name,'timed out after 20 s')
    start=time.monotonic()
    try:
        print('getaddrinfo',name, socket.getaddrinfo(name,443,type=socket.SOCK_STREAM))
    except OSError as e:
        print('getaddrinfo',name,type(e).__name__,str(e),'seconds',round(time.monotonic()-start,3))
