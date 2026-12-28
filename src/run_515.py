"""Run the 0.515 paired calculation and package a checkable result."""
import argparse, contextlib, hashlib, io, json, os, platform, shutil
import subprocess, sys, time, zipfile
from pathlib import Path
from datetime import datetime, timezone
import check515 as checks

ROOT=Path(__file__).resolve().parent
BUILD=ROOT/'build'
BINS=('sieve515','audit515','check_tail515')
CPP=tuple(x+'.cpp' for x in BINS)
SOURCES=CPP+('build_msvc.cmd','run_515.py','check515.py','tail515.py','witness515.py')
assert SOURCES==checks.SOURCES
def exe(stem):
    return BUILD/(stem+('.exe' if os.name=='nt' else ''))
def digest(data):
    return hashlib.sha256(data).hexdigest()
def source_id():
    return digest(b''.join((ROOT/n).read_bytes().replace(b'\r\n',b'\n') for n in SOURCES))
def vs_script():
    inst=os.environ.get('VSINSTALLDIR')
    if inst:
        guess=Path(inst)/'Common7/Tools/VsDevCmd.bat'
        if guess.is_file():return guess
    where=Path(os.environ.get('ProgramFiles(x86)',r'C:\Program Files (x86)'))/'Microsoft Visual Studio/Installer/vswhere.exe'
    if where.is_file():
        s=subprocess.check_output([str(where),'-latest','-products','*','-requires',
                                  'Microsoft.VisualStudio.Component.VC.Tools.x86.x64',
                                  '-property','installationPath','-utf8'],encoding='utf-8-sig').strip()
        if s:
            candidate=Path(s)/'Common7/Tools/VsDevCmd.bat'
            if candidate.is_file():return candidate
    return None
def build():
    BUILD.mkdir(exist_ok=True)
    stamp=BUILD/'compiler.json'
    key=digest(b''.join((ROOT/n).read_bytes() for n in CPP+('build_msvc.cmd',)))
    if stamp.exists() and all(exe(n).is_file() for n in BINS):
        metadata=json.loads(stamp.read_text(encoding='utf8'))
        if (metadata.get('build_key')==key and
            all(metadata.get('binaries',{}).get(n)==digest(exe(n).read_bytes()) for n in BINS)):
            return metadata
    vs=vs_script() if os.name=='nt' else None
    if os.name=='nt' and (vs or shutil.which('cl.exe')):
        env=os.environ.copy()
        env.pop('SIEVE_VSDEVCMD',None)
        if vs:env['SIEVE_VSDEVCMD']=str(vs)
        print("Building with the Microsoft x64 C++ compiler.",flush=True)
        subprocess.run(['cmd.exe','/d','/c','build_msvc.cmd'],env=env,cwd=ROOT,check=True)
        compiler='MSVC x64, /O2 /std:c++17 /openmp /fp:strict'
    else:
        gcc=shutil.which('g++')
        if not gcc:
            raise RuntimeError('C++ compiler unavailable. Use Visual Studio Build Tools with Desktop development with C++ or a 64-bit g++ with OpenMP.')
        print('Building with g++ and OpenMP.',flush=True)
        compiler=subprocess.check_output([gcc,'--version'],text=True,errors='replace').splitlines()[0]
        for n in BINS:
            subprocess.run([gcc,'-O3','-std=c++17','-fopenmp','-ffp-contract=off',
                            n+'.cpp','-o',str(exe(n))],cwd=ROOT,check=True)
    meta={'build_key':key,'compiler':compiler,'binaries':{n:digest(exe(n).read_bytes()) for n in BINS}}
    stamp.write_text(json.dumps(meta,indent=2),encoding='utf8')
    return meta

def replace_file(tmp,file):
    # A Windows file indexer can briefly hold a just-written checkpoint.
    for delay in (0.03,0.06,0.12,0.25,0.5,1,2):
        try:
            tmp.replace(file)
            return
        except PermissionError:
            time.sleep(delay)
    tmp.replace(file)
def atomic(file,blob):
    tmp=file.with_suffix(file.suffix+'.tmp')
    tmp.write_bytes(blob)
    replace_file(tmp,file)
def payload(m,rows):
    d={'M':m,'theta':515000,'solver':digest((ROOT/'sieve515.cpp').read_bytes().replace(b'\r\n',b'\n')),
       'rows':[[a,b,c] for a,(b,c) in sorted(rows.items())]}
    return json.dumps(d,sort_keys=True,separators=(',',':')).encode('ascii')
def save(m,path,rows):
    data=payload(m,rows)
    atomic(path,data+b'\n'+digest(data).encode('ascii')+b'\n')
def restore(m,path):
    if not path.is_file():return {}
    raw,stamp=path.read_bytes().splitlines()
    if digest(raw).encode('ascii')!=stamp:
        raise RuntimeError('Checkpoint checksum mismatch. Keep it for inspection and use a new --out directory.')
    rows={a:(b,c) for a,b,c in json.loads(raw)['rows']}
    w,_=checks.params(m)
    assert all(type(x) is int for a,(b,c) in rows.items() for x in (a,b,c))
    if raw!=payload(m,rows) or not all(w<=a<m//2 and 0<=c<=b<=10**13 for a,(b,c) in rows.items()):
        raise RuntimeError('Incompatible checkpoint. Keep it for inspection and use a new --out directory.')
    return rows

def preflight(m,out):
    for prog,name in zip(BINS[1:],checks.files(m)[1:]):
        p=subprocess.run([str(exe(prog)),str(m)],cwd=out,check=True,stdout=subprocess.PIPE)
        atomic(out/name,p.stdout)
    return checks.auxiliary(out,m)
def compute(m,out,threads):
    w,header=checks.params(m)
    n=m//2-w
    chk=out/'progress.json'
    completed=restore(m,chk)
    starting=len(completed)
    log=out/checks.files(m)[0]
    if starting==n and log.is_file():
        print("Rechecking the completed run.",flush=True)
        return starting
    command=[str(exe(BINS[0])),'515000',str(m)]
    if starting:
        print(f"Restoring {starting}/{n} rows. The cache will be rebuilt.",flush=True)
        atomic(out/'resume.txt',''.join(f'{a} {b} {c}\n' for a,(b,c) in sorted(completed.items())).encode('ascii'))
        command.append('resume.txt')
    tmp=out/'in_progress.log'
    env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC='FALSE')
    t0=time.monotonic()
    last=t0
    seen=set()
    print(f"Running {n-starting} rows with {threads} thread(s). Each finished row is saved.",flush=True)
    with tmp.open('w',encoding='ascii',newline='\n') as dest:
        proc=subprocess.Popen(command,env=env,cwd=out,stdout=subprocess.PIPE,encoding='ascii')
        try:
            for ix,line in enumerate(proc.stdout):
                if ix==0 and line.strip()!=header:
                    raise RuntimeError("Unexpected grid or exponent from solver.")
                dest.write(line)
                if not line.startswith('done '):continue
                a,b,c=map(int,line.split()[1:4])
                assert w<=a<m//2 and 0<=c<=b<=10**13 and a not in seen
                seen.add(a)
                if a in completed:
                    assert completed[a]==(b,c)
                    continue
                completed[a]=(b,c)
                dest.flush()
                save(m,chk,completed)
                now=time.monotonic()
                if len(completed)==starting+1 or len(completed)%10==0 or now-last>=30 or len(completed)==n:
                    print(f"  {len(completed):3d}/{n} rows completed, {int(now-t0)} s this session",flush=True)
                    last=now
            code=proc.wait()
            if code!=0:
                raise RuntimeError(f"Solver exit code {code}. Check available memory and rerun the same command to resume.")
            assert len(seen)==n
        finally:
            if proc.poll() is None:
                proc.terminate()
                proc.wait()
            proc.stdout.close()
    replace_file(tmp,log)
    return starting

def main():
    parser=argparse.ArgumentParser(description='Test theta = 0.515. Give the grid explicitly (936 for Theorem 1).')
    parser.add_argument('mesh',type=int)
    parser.add_argument('--threads',type=int,default=max(1,min(7,(os.cpu_count() or 2)-1)))
    parser.add_argument('--out',type=Path,default=ROOT/'results',help='Results directory, including per-grid checkpoints')
    parser.add_argument('--preflight',action='store_true',help='Build and check the auxiliary estimates only')
    parser.add_argument('--plan',action='store_true',help='Show the parameters and memory requirement, then exit')
    args=parser.parse_args()
    if args.threads<1:parser.error('use at least one thread')
    m=args.mesh
    w,header=checks.params(m)
    byte_count=checks.memory(m)
    print(f"theta = 0.515, M = {m}, W = {w}, paired rows = {m//2-w}.",flush=True)
    print(f"Cache: {byte_count:,} bytes ({byte_count/(2**30):.2f} GiB) plus working memory.")
    print("Expected header:",header,flush=True)
    if args.plan:return
    out=args.out.resolve()/f'M{m}'
    out.mkdir(parents=True,exist_ok=True)
    target=out.parent/f'Results_515_M{m}.zip'
    if target.exists() and not args.preflight:
        print(f"Checking previously completed result {target}")
        checks.check_zip(target,m,source_id())
        return
    meta=build()
    print("Checking trilinear regions, sample witnesses and terminal charges.",flush=True)
    aux=preflight(m,out)
    if args.preflight:
        print("Preflight passed. No complete loss has been calculated.")
        return
    starting=compute(m,out,args.threads)
    summary=io.StringIO()
    with contextlib.redirect_stdout(summary):
        totals=checks.check(out,m)
    print(summary.getvalue(),flush=True)
    atomic(out/'summary.txt',summary.getvalue().encode('ascii'))
    metadata=dict(theta='103/200',M=m,W=w,cache_bytes=byte_count,
                  basic=totals[0],refined=totals[1],adjusted=totals[2],
                  margin=checks.ONE-totals[2],unit=checks.ONE,threads=args.threads,
                  resumed_rows=starting,source_id=source_id(),build=meta,
                  os=platform.system(),machine=platform.machine(),python=platform.python_version(),
                  finished_utc=datetime.now(timezone.utc).isoformat())
    atomic(out/'run.json',json.dumps(metadata,indent=2).encode('utf8'))
    tmp=target.with_suffix('.tmp')
    entries={p:(out/p).read_bytes() for p in checks.files(m)+['summary.txt','run.json']}
    entries.update({'source/'+p:(ROOT/p).read_bytes() for p in SOURCES})
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for n,data in entries.items():z.writestr(n,data)
        z.writestr('SHA256SUMS.txt',''.join(f'{digest(data)}  {n}\n' for n,data in entries.items()))
    with zipfile.ZipFile(tmp) as z:
        assert z.testzip() is None
    with contextlib.redirect_stdout(io.StringIO()):
        assert checks.check_zip(tmp,m,metadata['source_id'])==totals
    replace_file(tmp,target)
    print(f"Result archive checked and ready to share:\n{target}")

if __name__=='__main__':
    try:main()
    except KeyboardInterrupt:
        print("\nInterrupted. Run the same command again to resume completed rows.",file=sys.stderr)
        sys.exit(130)
    except (ValueError,OSError,RuntimeError,subprocess.CalledProcessError) as e:
        print(f"Run stopped: {e}",file=sys.stderr)
        sys.exit(1)
