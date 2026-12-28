"""Check the archived calculation at 103/200. No compiler or packages needed."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import zipfile
from fractions import Fraction as Q
from pathlib import Path

from checks.exact_levels import verify as check_levels
from checks.bounds import check_bounds
from checks.example import check as check_examples
from checks.optimize import optimize
from checks.score import check as check_score
from independent.run import compare as compare_alternate

if not __debug__:
    raise RuntimeError("Assertions are required. Disable -O and PYTHONOPTIMIZE.")

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SRC = ROOT / "src"
SCALE = 10**10
ARCHIVE = {
    870: "b8a57cc03e52835e14fb125e84d208d14d8fa4e65ad22c0f3c5813e8bc75f871",
    936: "d4638912f31a14f268747ca539d049291ae2edde5b602c919969f88d6ccd7167",
}
NAMES = ("sieve515.cpp", "audit515.cpp", "check_tail515.cpp", "build_msvc.cmd",
         "run_515.py", "check515.py", "tail515.py", "witness515.py")


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def lines(blob):
    return blob.decode("utf-8-sig").splitlines()


def read_run(path, m, archived=True):
    """Read members as data. Never execute a member of a result archive."""
    if archived:
        assert digest(path.read_bytes()) == ARCHIVE[m], f"Unexpected archive digest for {path}"
    names = {"run.json", "summary.txt", "tail515.log", "audit515.log",
             f"theta515_{m}.log", "SHA256SUMS.txt"} | {"source/" + n for n in NAMES}
    with zipfile.ZipFile(path) as z:
        assert len(z.namelist()) == len(names) and set(z.namelist()) == names
        assert sum(t.file_size for t in z.infolist()) <= 8_000_000
        data = {n: z.read(n) for n in names}
    manifest = lines(data.pop("SHA256SUMS.txt"))
    assert sorted(manifest) == sorted(digest(b) + "  " + n for n, b in data.items())
    sources = [data["source/" + n] for n in NAMES]
    for name, blob in zip(NAMES, sources):
        expected = blob
        if name == "run_515.py" and archived:
            # The two immutable results predate the required mesh argument.
            # Verify that the live runner differs only in these two edits.
            expected = blob.replace(b"The default grid is 870.",
                        b"Give the grid explicitly (936 for Theorem 1).").replace(
                        b",nargs='?',default=870", b"")
        assert expected == (SRC / name).read_bytes(), f"Source mismatch for {name}"
    meta = json.loads(data["run.json"])
    assert meta["source_id"] == digest(b"".join(b.replace(b"\r\n", b"\n") for b in sources))
    assert meta["build"]["build_key"] == digest(b"".join(sources[:4]))
    w = 3*m // 100
    assert (meta["theta"], meta["M"], meta["W"], meta["unit"]) == ("103/200", m, w, SCALE)
    if archived:
        assert meta["resumed_rows"] == 0
    records = lines(data[f"theta515_{m}.log"])
    n = m//2 - w
    header = f"theta {515*m} X {1000*m} W {w} mode 2 gammaLower {187*m//3} kUpper 8"
    assert len(records) == 2*n + 2 and records[0] == header
    completed = []
    for row in records[1:n+1]:
        tag, a, b, c, clock = row.split()
        assert tag == "done" and Q(clock) >= 0
        completed.append((int(a), int(b), int(c)))
    rows = {}
    for i, row in enumerate(records[n+1:-1], w):
        tag, a, b, c = row.split()
        assert tag == "row" and int(a) == i and int(b) >= int(c) >= 0
        rows[i] = (int(b), int(c))
    assert sorted(completed) == [(i, *v) for i, v in rows.items()]
    b, c = map(sum, zip(*rows.values()))
    assert (b, c) == (meta["basic"], meta["refined"])
    assert re.fullmatch(fr"millionths 515000 M {m} W {w} basic {b} refined {c} joint \d+ runtime \d+\.\d+", records[-1])
    return rows, data, meta


def upward(q):
    return -(-q.numerator // q.denominator)


def optional_integral(m, rows, data, replacement):
    """Reconstruct the terminal deduction and enclose the integral by a series."""
    j0 = 103*m // 400
    weight = lambda i: Q(100, 100*i+47)
    deductions = {}
    count = pairwise = 0
    for i, (_, c) in rows.items():
        internal = original = 0
        for j in range(j0, i+1):
            if 2*j+i >= m:
                break
            count += 1
            rho = max(Q(1, max(m-i-j-2, j)), Q(71, 125*j))
            fee = upward(weight(j)*upward(SCALE*m*rho)/(1+(i == j)))
            internal += fee
            original += upward(weight(i)*fee)
        if internal:
            deductions[i] = int(weight(i)*internal)
            assert deductions[i] <= original <= c
            pairwise += original
    old = sum(deductions.values())
    header = lines(data[f"theta515_{m}.log"])[0]
    expected = [header] + [f"deduct {m} {i} {v}" for i, v in deductions.items()]
    assert lines(data["tail515.log"]) == expected + [f"mesh {m} pairs {count} deduction {old}"]
    r = Q(m-3*j0, m-j0)
    assert 0 < r < Q(1, 3)
    low = odd = Q(0)
    for k in range(1, 41):
        if k % 2:
            odd += Q(1, k)
        low += 4*odd*r**(k+1)/(k+1)
    # At most (k+1)/2 odd summands, each bounded above by 1.
    high = low + 2*r**42/(1-r)
    assert upward(SCALE*low) == upward(SCALE*high) <= replacement
    if m == 936:
        assert (r, upward(SCALE*low)) == (Q(213, 695), 2420421430)
        assert (j0, count, len(deductions), old, pairwise) == (241, 7668, 213, 2452193474, 2452197357)
    return old - replacement


def crosscheck_rows(rows, data):
    raw, stamp = (DATA / "progress.json").read_bytes().splitlines()
    assert digest(raw).encode() == stamp
    checkpoint = json.loads(raw)
    assert (checkpoint["theta"], checkpoint["M"]) == (515000, 936)
    assert checkpoint["solver"] == digest(data["source/sieve515.cpp"].replace(b"\r\n", b"\n"))
    table = [[i, *v] for i, v in rows.items()]
    assert checkpoint["rows"] == table
    with (DATA / "rows936.csv").open(newline="", encoding="ascii") as f:
        reader = csv.reader(f)
        assert next(reader) == ["a", "basic", "common_level"]
        assert [list(map(int, row)) for row in reader] == table
    assert sum(b > c for b, c in rows.values()) == 385
    print("Indices       Basic    Common level")
    for lo, hi in [(28, 93), (94, 187), (188, 280), (281, 374), (375, 467)]:
        b, c = map(sum, zip(*(rows[i] for i in range(lo, hi+1))))
        print(f"{lo:3}-{hi:3}  {b:10}  {c:12}")


def replay(path, rows, expected_range=None):
    records = lines(path.read_bytes())
    assert len(records) >= 4, f"Incomplete replay in {path}"
    assert records[0] == "theta 482040 X 936000 W 28 mode 2 gammaLower 58320 kUpper 8"
    footer = records[-1]
    if footer.startswith("full "):
        lo, hi = 28, 467
        expected = "full 440 numerator {total} margin {margin}"
    elif footer.startswith("sample "):
        lo, hi = 28, 93
        expected = "sample 66 subtotal {total}"
    else:
        scope = re.fullmatch(r"range (\d+) (\d+) subtotal \d+", footer)
        assert scope, f"Missing replay footer in {path}"
        lo, hi = int(scope[1]), int(scope[2])
        assert 28 <= lo <= hi <= 467, f"Invalid replay range in {path}"
        expected = "range {lo} {hi} subtotal {total}"
    if expected_range is not None:
        assert (lo, hi) == tuple(expected_range), f"Unexpected coverage in {path}: {lo} to {hi}"
    indices = range(lo, hi+1)
    assert sorted(records[1:-2]) == sorted(f"basic {i} {rows[i][0]}" for i in indices), \
        f"Missing, repeated or mismatched replay row in {path}"
    stats = re.fullmatch(r"checked (\d+) unequal (\d+) minMargin (\d+)", records[-2])
    assert stats and int(stats[1]) >= int(stats[2]) and int(stats[3]) > 0
    # A short range can require no LP checks. In that case the minimum
    # margin retains the solver's initial sentinel value.
    assert (int(stats[1]) == 0) == (int(stats[3]) == 9_000_000_000_000_000_000)
    if lo == 28 and hi >= 93:
        assert int(stats[2]) > 0
    total = sum(rows[i][0] for i in indices)
    assert footer == expected.format(lo=lo, hi=hi, total=total, margin=SCALE-total)
    print(f"Basic replay {path.name} matches {len(indices)} rows ({lo} to {hi}), total {total}.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay", type=Path, help="check a basic936 sample, full or range replay")
    p.add_argument("--range", nargs=2, type=int, metavar=("LO", "HI"),
                   help="require --replay to cover exactly these indices, inclusive")
    p.add_argument("--compare", type=Path, help="compare a new paired M936 run against all archived rows")
    args = p.parse_args()
    if args.range and (not args.replay or not 28 <= args.range[0] <= args.range[1] <= 467):
        p.error("--range requires --replay and 28 <= LO <= HI <= 467")
    runs = {m: read_run(DATA / f"Results_515_M{m}.zip", m) for m in ARCHIVE}
    assert runs[870][2]["build"] == runs[936][2]["build"]
    rows, data, meta = runs[936]
    crosscheck_rows(rows, data)
    basic = sum(b for b, c in rows.values())
    assert basic == 9987290555 < SCALE
    print(f"Basic M936: {basic} / {SCALE}. Margin: {SCALE-basic} / {SCALE}.")
    check_bounds(meta["cache_bytes"])
    check_examples()
    check_score()
    cases = [
        ((106,188,226,480), True, Q(196,99), Q(688,347)),
        ((106,188,226,480), False, Q(539693773,267835590), Q(8905,4408)),
        ((68,451,481), False, Q(274066225,137132387), Q(7745,3871)),
    ]
    for lens, grouped, expected, joint in cases:
        _, uniform, pieces = optimize([Q(x,1000) for x in lens],Q(97,200),grouped)
        assert uniform[0] == expected and min(t[0] for t in pieces) == joint
        print(lens, 'grouped' if grouped else 'unrestricted', 'uniform', expected,
              'common level', joint)
    replay(DATA / "basic936.log", rows, (28, 93))
    # The pilot and completion logs must independently match the archived basic
    # charges, cover their respective scopes exactly, and partition 28..467.
    first = set(range(28, 95)) | {454}
    all_indices = set(range(28, 468))
    batches = [
        ("alternate936.csv", first, 54441117,
         "abe76482ae104a372cf9cc44992028f26929b98e31e3f2d40e2d71746a66e628"),
        ("alternate936_rest.csv", all_indices - first, 9932849438,
         "372ae1fc5ecf3557d1f6323b950af2d70ce96f0b002ff0631e2c1420de3bf643"),
    ]
    seen = {}
    counters = [0]*6
    for filename, indices, expected, checksum in batches:
        # Ignore checkout-specific line endings only.
        blob = (DATA / filename).read_bytes().replace(b"\r\n", b"\n")
        assert digest(blob) == checksum, f"Unexpected digest for {filename}"
        contents = blob.decode("ascii")
        _, subtotal, counts = compare_alternate(contents, indices)
        assert subtotal == expected
        counters = [a+b for a,b in zip(counters, counts)]
        for rec in csv.DictReader(contents.splitlines()):
            i = int(rec["index"])
            assert i not in seen and i in indices, f"Repeated or misplaced row {i}"
            seen[i] = int(rec["basic"])
            assert seen[i] == rows[i][0], f"Basic charge at {i} differs from archive"
    assert set(seen) == all_indices and sum(seen.values()) == basic
    assert counters == [2212066, 390029999, 60431666, 50329580, 1039650627321, 74999357881]
    print(f"Second implementation: {len(seen)} of {len(rows)} basic rows agree exactly. "
          f"Total {sum(seen.values())}, margin {SCALE-sum(seen.values())}.")
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, "-B", str(ROOT / "checks/prepare_basic.py"), str(SRC)],
                       cwd=tmp, check=True)
        assert (Path(tmp) / "basic936.cpp").read_bytes() == (ROOT / "checks/basic936.cpp").read_bytes()
    for m, expected, replacement in [(870, (10114933783, 10080813818, 9950200090, 9916080125), 2420909605),
                                       (936, (9987290555, 9955518517, 9821447093, 9789675055), 2420421436)]:
        rr, dd, mm = runs[m]
        net = optional_integral(m, rr, dd, replacement)
        b, c = map(sum, zip(*rr.values()))
        assert (b, b-net, c, c-net) == expected
        assert (mm["adjusted"], mm["margin"]) == (c-net, SCALE-c+net)
        print(f"M{m} ({len(rr)} rows) basic, integral only, common level only, both:", *expected)
    witnesses = [s for s in lines(data["audit515.log"]) if s.startswith("witness ")]
    assert check_levels("Common-level sample", witnesses) == (180, 180, 51)
    if args.replay:
        replay(args.replay, rows, args.range)
    if args.compare:
        new, _, info = read_run(args.compare, 936, archived=False)
        for i in rows:
            assert new[i] == rows[i], f"Mismatch at {i} (new, archived): {new[i]}, {rows[i]}"
        print("All 440 paired rows match. Rows restored in final session:", info["resumed_rows"])
    print("Finite checks passed. The stored logs do not replay the full sieve or prove the analytic estimates.")


if __name__ == "__main__":
    main()
