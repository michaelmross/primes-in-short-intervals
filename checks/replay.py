"""Compile the basic-only solver, run it, and compare its rows with the archive."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Use Python without -O.")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from run_515 import vs_script


def build(folder):
    shutil.copyfile(ROOT / "checks/basic936.cpp", folder / "basic936.cpp")
    exe = folder / ("basic936.exe" if os.name == "nt" else "basic936")
    vs = vs_script() if os.name == "nt" else None
    if os.name == "nt" and (vs or shutil.which("cl.exe")):
        env = os.environ.copy()
        steps = ["@echo off", "setlocal"]
        if vs:
            env["REPLAY_VSDEVCMD"] = str(vs)
            steps += ['call "%REPLAY_VSDEVCMD%" -arch=x64 -host_arch=x64 -no_logo',
                      "if errorlevel 1 exit /b 1"]
        steps += ["cl /nologo /O2 /std:c++17 /EHsc /openmp /fp:strict basic936.cpp",
                  "exit /b %errorlevel%"]
        (folder / "compile.cmd").write_bytes(("\r\n".join(steps)+"\r\n").encode("ascii"))
        subprocess.run(["cmd.exe", "/d", "/c", "compile.cmd"], cwd=folder, check=True, env=env)
    else:
        gcc = shutil.which("g++")
        if not gcc:
            raise SystemExit("Install a 64-bit C++17 compiler with OpenMP (MSVC or g++).")
        subprocess.run([gcc, "-O3", "-std=c++17", "-fopenmp", "-ffp-contract=off",
                        "basic936.cpp", "-o", str(exe)], cwd=folder, check=True)
    return exe


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--sample", action="store_true", help="replay rows 28 to 93")
    group.add_argument("--full", action="store_true", help="replay all 440 rows without checkpoints")
    group.add_argument("--range", nargs=2, type=int, metavar=("LO", "HI"),
                       help="replay indices LO through HI inclusive (28 to 467)")
    parser.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--out", type=Path, help="save the replay log to a new file")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    if args.out and args.out.exists():
        parser.error("choose a new filename for --out")
    lo, hi = args.range or ((28, 467) if args.full else (28, 93))
    if not 28 <= lo <= hi <= 467:
        parser.error("expected 28 <= LO <= HI <= 467")
    count = hi - lo + 1
    mode = (["--range", str(lo), str(hi)] if args.range else
            ["--full" if args.full else "--sample"])
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        log = args.out.resolve() if args.out else folder / "replay.log"
        log.parent.mkdir(exist_ok=True, parents=True)
        exe = build(folder)
        env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE")
        print("Running", *mode, "with", args.threads, "threads.", flush=True)
        with log.open("x", encoding="ascii", newline="\n") as out:
            child = subprocess.Popen([str(exe), *mode], cwd=folder, env=env,
                                     stdout=subprocess.PIPE, encoding="ascii")
            done = 0
            try:
                for line in child.stdout:
                    out.write(line)
                    out.flush()
                    if line.startswith("basic "):
                        done += 1
                        if done == 1 or done % 20 == 0 or done == count:
                            print(f"Completed {done} of {count} rows.", flush=True)
                if child.wait():
                    raise RuntimeError(f"Basic solver exited with code {child.returncode}")
            finally:
                if child.poll() is None:
                    child.terminate()
                    child.wait()
                child.stdout.close()
        if args.out:
            print(f"Saved {log}", flush=True)
        subprocess.run([sys.executable, "-B", str(ROOT / "verify.py"), "--replay", str(log),
                        "--range", str(lo), str(hi)], check=True)


if __name__ == "__main__":
    main()
