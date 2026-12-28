"""Run the alternate signed tree on selected rows; compare after evaluation."""
import argparse, csv, hashlib, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COLUMNS = 'index,basic,reversals,late_reversals,g_checks,triangle_checks,hits,misses,seconds'
ORIGINAL = 'c9544d081ed1888c9c4f040aa6f85a1716cf69000346eaf490e2e261732f0f9f'


def compile_solver(build,differential=False,branches=False):
    src = (ROOT/'src/sieve515.cpp').read_bytes()
    if hashlib.sha256(src).hexdigest()!=ORIGINAL:
        raise ValueError("Proposal source is not the original sieve515.cpp.")
    prefix = src.decode('ascii').split('#include <atomic>')[0]
    if 'struct LP' not in prefix or 'classify(' in prefix:
        raise ValueError("Cannot isolate proposal code.")
    (build/'proposals.cpp').write_text(prefix+'\n'+(HERE/'proposer.inc').read_text(), encoding='ascii')
    for f in ('driver.cpp','tree.hpp','rules.hpp','dense.hpp'):
        shutil.copyfile(HERE/f,build/f)
    if branches:
        # Both classifiers evaluate real lists. Skip only the large allocation
        # for the original cache. Neither implementation reads any row totals.
        original=src.decode('ascii')
        assert original.count('n<=5 || (n==6 && d>=4)')==1
        original=original.replace('n<=5 || (n==6 && d>=4)','n<=5')
        (build/'production_nodes.cpp').write_text(original,encoding='ascii')
        shutil.copyfile(HERE/'proposer.inc',build/'proposer.inc')
        driver=(HERE/'driver.cpp').read_text().split('int main(')[0]
        (build/'driver.cpp').write_text(driver+(HERE/'branches.cpp').read_text(),encoding='ascii')
        (build/'proposals.cpp').write_text('// Single translation unit for node checks.\n',encoding='ascii')
    if differential:
        # Only the test build replaces transfer decisions by synthetic ones.
        # Both signed recursions receive the identical decision for each list.
        production=src.decode('ascii')
        begin=production.index('  int deficit=M;',production.index('inline bool transfer('))
        end=production.index('\n}',begin)
        production=production[:begin]+'  return independent::covered(k,a);'+production[end:]
        (build/'production_for_test.cpp').write_text(production,encoding='ascii')
        shutil.copyfile(HERE/'differential.cpp',build/'driver.cpp')
        (build/'proposals.cpp').write_text('// No LP in synthetic comparison.\n',encoding='ascii')
    exe=build/('alternative.exe' if os.name=='nt' else 'alternative')
    if os.name=='nt':
        sys.path.insert(0,str(ROOT/'src'))
        from run_515 import vs_script
        vs=vs_script()
        if vs or shutil.which("cl.exe"):
            env=os.environ.copy()
            lines=['@echo off','setlocal']
            if vs:
                env['ALT_VS']=str(vs)
                lines.extend(['call "%ALT_VS%" -arch=x64 -host_arch=x64 -no_logo',
                              'if errorlevel 1 exit /b 1'])
            lines.extend(['cl /nologo /O2 /std:c++17 /EHsc /fp:strict /openmp driver.cpp proposals.cpp /Fe:alternative.exe',
                          'exit /b %errorlevel%'])
            (build/'make.cmd').write_bytes(('\r\n'.join(lines)+'\r\n').encode('ascii'))
            subprocess.run(['cmd.exe','/d','/c','make.cmd'],cwd=build,env=env,check=True)
            return exe
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','-fopenmp',
                    'driver.cpp','proposals.cpp','-o',str(exe)],cwd=build,check=True)
    return exe


def compare(log,requested=None):
    with (ROOT/'data/rows936.csv').open(encoding='ascii',newline='') as inf:
        reference={int(r['a']):int(r['basic']) for r in csv.DictReader(inf)}
    if set(reference)!=set(range(28,468)) or sum(reference.values())!=9987290555:
        raise ValueError("Invalid comparison table")
    data=csv.reader(log.splitlines())
    if next(data,None)!=COLUMNS.split(','):
        raise ValueError("Invalid header")
    seen=set()
    total=0
    counts=[0]*6
    for r in data:
        if len(r)!=9 or not re.fullmatch(r"[0-9]+\.[0-9]{3}",r[-1]):
            raise ValueError("Truncated or malformed record")
        i,c,*values=map(int,r[:-1])
        if i in seen:raise ValueError(f"Duplicate row index {i}")
        if i not in reference or c!=reference[i] or min(values)<0:
            raise ValueError(f"Discrepancy or invalid row at {i}: {c}, expected {reference.get(i)}")
        seen.add(i)
        total+=c
        counts=[x+y for x,y in zip(counts,values)]
    if not seen or (requested is not None and seen!=set(requested)):
        raise ValueError("Missing or unexpected row indices")
    print(f"Matched {len(seen)} rows. Subtotal {total} / 9987290555 ({total/99872905.55:.5f}% of basic loss).")
    print("Reversals, later reversals, G checks, trilinear acceptances, cache hits and misses:",*counts)
    return seen,total,counts


def saved(files,requested=None):
    merged=[COLUMNS]
    for filename in files:
        records=filename.read_text(encoding='ascii').splitlines()
        if len(records)<2 or records[0]!=COLUMNS:
            raise ValueError(f'Bad header or empty CSV in {filename}')
        merged.extend(records[1:])
    return compare('\n'.join(merged),requested)[0]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    scope=p.add_mutually_exclusive_group()
    scope.add_argument('--rows',nargs='+',type=int)
    scope.add_argument('--range',nargs=2,type=int,metavar=('LO','HI'))
    scope.add_argument('--full',action='store_true')
    scope.add_argument('--differential',action='store_true',help='test tables and synthetic branch routing only')
    scope.add_argument('--branches',action='store_true',help='compare five real negative triples and all terminal pairs in both trees')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--bits',type=int,choices=[0]+list(range(10,30)),default=24,
                   help='cache log2 number of eight-byte entries, 0 disables')
    p.add_argument('--out',type=Path)
    p.add_argument('--progress',action='store_true',help='report partial row progress to stderr')
    p.add_argument('--dense',action='store_true',help='add an exact 245 MiB cache for 3 to 5 blocks')
    p.add_argument('--check',type=Path,nargs='+',help='check disjoint saved CSVs without rebuilding')
    p.add_argument('--resume-from',type=Path,nargs='+',
                   help='validate previous disjoint logs, then write only missing rows to a new --out file')
    args=p.parse_args()
    if args.differential or args.branches:
        if args.check or args.out or args.resume_from: p.error('Branch tests do not write or validate row logs.')
        with tempfile.TemporaryDirectory() as temp:
            build=Path(temp)
            subprocess.run([str(compile_solver(build,args.differential,args.branches))],cwd=build,check=True)
        return
    rows=args.rows
    if args.range:
        lo,hi=args.range
        if not 28<=lo<=hi<=467:p.error('Require 28 <= LO <= HI <= 467')
        rows=list(range(lo,hi+1))
    if args.full:rows=list(range(28,468))
    if rows and (min(rows)<28 or max(rows)>467 or len(set(rows))!=len(rows)):
        p.error('Supply distinct rows in 28..467')
    if args.check:
        if args.out or args.resume_from:p.error('--check is read only')
        saved(args.check,rows)
        return
    if not rows or args.threads<1:p.error('Choose rows and a positive thread count')
    scope_rows=rows
    if args.resume_from:
        if not args.out:p.error('--resume-from requires a new --out file')
        done=saved(args.resume_from)
        if not done.issubset(rows):p.error('Previous logs include rows outside this scope')
        rows=[i for i in rows if i not in done]
        if not rows:
            print("Every requested row is present. No new file written.")
            return
    if args.out and args.out.exists():p.error('Choose a new --out file')
    with tempfile.TemporaryDirectory() as temp:
        build=Path(temp)
        exe=compile_solver(build)
        env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_NUM_THREADS=str(args.threads))
        for name, enabled in [('ROSS515_PROGRESS',args.progress),('ROSS515_DENSE',args.dense)]:
            env.pop(name,None)
            if enabled: env[name]='1'
        out=args.out or build/'partial.csv'
        out.parent.mkdir(exist_ok=True,parents=True)
        print('Starting',len(rows),'rows on',args.threads,'threads.',flush=True)
        with out.open('x',encoding='ascii',newline='') as log:
            log.write(COLUMNS+'\n')
            with subprocess.Popen([str(exe),str(args.bits),*map(str,rows)],cwd=build,
                     env=env,stdout=subprocess.PIPE,encoding='ascii') as proc:
                try:
                    for line in proc.stdout:
                        log.write(line)
                        log.flush()
                        print(line.rstrip(),flush=True)
                    if proc.wait():raise RuntimeError('Computation failed')
                finally:
                    if proc.poll() is None:proc.terminate()
        compare(out.read_text(encoding='ascii'),rows)
        if args.resume_from:
            print("Checking combined coverage including the earlier logs.")
            saved([*args.resume_from,out],scope_rows)


if __name__=='__main__':
    main()

