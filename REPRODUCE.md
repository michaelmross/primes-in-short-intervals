# Reproducing the calculation at 103/200

The proposed lower bound uses the **basic** column for grid 936. Its 440 integer charges sum to **9,987,290,555**, with a strict threshold of 10,000,000,000. The difference is 12,709,445. The optional common-level calculation and the replacement of a terminal sum by an integral are recorded for comparison.

Run the commands from the repository root in a writable directory. Use 64-bit Python 3.9 or newer with assertions enabled. All Python dependencies are in the standard library. On systems where the interpreter is called `python3`, use that command in place of `python`.

## Check the saved numbers

~~~sh
python verify.py
~~~

No compiler is needed. The checker reads the two ZIP files in [data](data/) without unpacking them. It checks their SHA-256 digests, internal manifests and agreement with the eight [source files](src/), allowing exactly the two documented command-line edits to the runner in this revision. It compares completion records with final rows, checks the 936 checkpoint and [CSV table](data/rows936.csv), and adds every charge as an integer. A temporary directory is used to regenerate the [basic-only source](checks/basic936.cpp) from the production solver and compare it byte for byte.

The second implementation has reproduced all 440 basic rows. The verifier checks the two saved CSV digests after normalizing CRLF line endings, enforces the expected indices in each batch and compares each integer charge directly with its archived counterpart. It also verifies the two subtotals (54,441,117 and 9,932,849,438), their sum (9,987,290,555) and the combined counters. The digests and counters identify these particular logs. A fresh run can have different timing and cache statistics.

Supplementary checks cover the grid endpoints, the seventh-power cutoff, the partition counts used for cache sizing, the archived partial replay, 180 sampled common-level witnesses, and a series enclosure for the optional terminal integral. The original production checker uses a second quadrature for the integral and checks the archived summaries.

~~~sh
python src/check515.py data/Results_515_M936.zip
python src/check515.py data/Results_515_M870.zip
~~~

The logs record row totals and selected witnesses. They omit the detailed decisions at the individual sieve nodes. A successful check verifies the saved arithmetic. Recomputing the sieve requires one of the C++ runs below. The mathematical validity of the transfer criteria and the signed decomposition requires separate review.

## Check the optimization examples

[example.py](checks/example.py) tests the displayed witnesses in Sections 3 and 9 using fractions. [optimize.py](checks/optimize.py) solves the two linear programs from scratch on individual lists of lower lengths. Use integer numerators with a common denominator. The default height exponent is 97/200. The optional flags select ordinary powers of subsets, print the rational witnesses, or change the height exponent.

~~~sh
python checks/example.py
python checks/optimize.py 106 188 226 480 --den 1000 --grouped
python checks/optimize.py 106 188 226 480 --den 1000
python checks/optimize.py 68 451 481 --den 1000 --tau 97/200 --show
~~~

| Numerators | Monomials | Uniform optimum | Minimum at a common level |
| --- | --- | ---: | ---: |
| 106, 188, 226, 480 | Ordinary grouped powers | 196/99 | 688/347 |
| 106, 188, 226, 480 | All | 539693773/267835590 | 8905/4408 |
| 68, 451, 481 | All | 274066225/137132387 | 7745/3871 |

The simple four-monomial witness in the paper was chosen for clarity. Optimizing over all columns gives a slightly larger value. For the common-level test, the solver computes each change of slope of the clipped score, solves the two-endpoint program on each resulting interval and verifies the primal and dual constraints with equal objective values. It checks the last constant ray too. The solver enumerates columns and uses exact fractions, so use small examples first. All three rows are checked in the default verification.

The common-level routine in the production program uses candidate weights and a correction for the unused length in a bin. The exact optimizer in Section 9 treats the given lower lengths without this correction. It is a separate demonstration of the method. Neither optional calculation enters the basic column in Theorem 1.

## Compare the separate score bounds

[score.py](checks/score.py) checks Lemma 4 by evaluating line intersections at every grid length up to saturation. It verifies both dual and primal values on four lists with and without the improved price. It also checks the Guth–Maynard version of the example, which has score $2590992811/1289956752>2$. This last calculation applies to the example alone.

~~~sh
python checks/score.py
python checks/optimize.py 106 188 226 480 --den 1000 --sharp
~~~

## Run the second implementation

For a quick check of the two saved batches against the row table, use

~~~sh
python independent/run.py --full --check data/alternate936.csv data/alternate936_rest.csv
~~~

For a new, complete evaluation of all 440 rows, use an unused output path. This is a lengthy computation and requires a C++17 compiler with OpenMP.

~~~sh
python independent/run.py --full --threads 7 --dense --bits 27 --progress --out runs/new_full.csv
python independent/run.py --full --check runs/new_full.csv
~~~

The [separate guide](independent/README.md) describes the independent signed recursion, the shared proposal search, and checks of arbitrary sets of row indices. The second executable takes no archived row charges as input. The script compares these after computation. It can also validate disjoint CSV files together. The following short command compares both programs on five genuine negative triples and 7,668 terminal pairs.

~~~sh
python independent/run.py --branches
~~~

The terminal-pair subtotal of 2,452,197,357 uses individual upward roundings at both outer primes. For the optional integral replacement the conservative deduction is 2,452,193,474. These quantities differ by 3,883 units because the deduction groups the inner charges by row before rounding the outer weight down. The basic result uses no such deduction.

For a long run, [resume from the saved rows](independent/README.md#continue-from-saved-rows). Each new output is checked together with all earlier inputs.

## Recompute the basic column

Use a 64-bit C++17 compiler with OpenMP. On Windows the scripts look for Visual Studio Build Tools with Desktop development with C++ or an active x64 compiler prompt. They also support a 64-bit GNU g++ with OpenMP on the command path. The builds keep C++ assertions enabled and use `/fp:strict` or `-ffp-contract=off`.

To try the short replay, run

~~~sh
python checks/replay.py --sample --threads 4
~~~

The script builds in a temporary directory, recomputes indices 28 through 93 with a 256 MiB cache, and compares each result with the production run. The expected subtotal is **41,696,262**, approximately 0.4175% of the basic loss. This initial segment is a convenient test of the implementation. Its size precludes extrapolation to the remaining charges.

The new range mode includes both endpoints. These commands recompute a small range and then check the saved log again. Change the indices together in the two commands. Ranges ending at 93 or earlier use the sample cache. Later ranges use the full 2.48 GiB cache.

~~~sh
python checks/replay.py --range 28 50 --threads 4 --out runs/first.log
python verify.py --replay runs/first.log --range 28 50
~~~

For all 440 rows, use

~~~sh
python checks/replay.py --full --threads 7 --out runs/basic936.log
~~~

This version uses a 2.48 GiB cache plus working memory and has no checkpoints. Its full running time is unknown. The optional `--out` argument retains the log and requires a new filename. To check a saved replay later, run

~~~sh
python verify.py --replay runs/basic936.log
~~~

The [generator](checks/prepare_basic.py) removes the optional common-level search, uses the smaller cutoff 58,320 and adds a second integer check on every newly accepted G witness. The production cutoff 58,344 admits exactly the same tested values on this grid since each comparison is strict and its left side is a multiple of 200. Both versions share the signed recursion and floating-point search. The replay checks the proposed weights with a different rounding formula. The counters include repeated evaluations, so thread scheduling can change the counts without changing the charges.

## Recompute the original paired run

Use the explicit mesh argument `936` throughout. The current runner requires a mesh. The runner inside the two archived ZIPs defaulted to 870. The only edits are deletion of the default and the corresponding help text update. The verifier applies precisely these two substitutions when comparing the archived runner to the live one. The C++ sources are byte-identical. Start with the following two short commands.

~~~sh
python src/run_515.py 936 --plan
python src/run_515.py 936 --preflight --out runs
~~~

The second command builds the programs and checks the trilinear tests, sampled common-level witnesses and terminal charges. On grid 936 it examines 1,591,606 squares, 426,433 table entries and 40,000 sampled grouping lookups. The full calculation starts with the next command.

~~~sh
python src/run_515.py 936 --threads 7 --out runs
python verify.py --compare runs/Results_515_M936.zip
~~~

The archived run used seven threads on Windows x64 with MSVC and took about 5 hours 26 minutes. The shared cache occupies 2,659,714,995 bytes, in addition to other working memory. The comparison checks both charges for each index. Runtime, completion order and cache counters can vary. Investigate any disagreement in the integer charges before using a fresh run.

Interrupt with Ctrl+C and rerun the same command to resume from `runs/M936/progress.json`. Keep the source files and checkpoint unchanged. A completed ZIP in the specified directory is reused. Choose a new `--out` directory to start a fresh run, and avoid simultaneous runs in the same build or output directories. To reproduce the earlier control, substitute `870` for `936` in the runner and use the original checker on its output.

## Reading the files

| File | Contents |
| --- | --- |
| [sieve515.cpp](src/sieve515.cpp) | Uniform score in `makePrice`, power search in `LP::solve`, integer acceptance in `LP::check`, optional common-level test in `LP::joint` |
| [sieve515.cpp](src/sieve515.cpp) | Trilinear tests in `tiny`, `initLi`, `byLi`. Grouping and caching in `classify`. Fixed-cutoff assignments in `fit` and `baseOK`. Signed recursion from `refine` through `evaluate` |
| [audit515.cpp](src/audit515.cpp) | Separate corner calculations and grouping checks using the production tables |
| [check_tail515.cpp](src/check_tail515.cpp) and [tail515.py](src/tail515.py) | Optional deduction and rational integral bound |
| [Results_515_M936.zip](data/Results_515_M936.zip) | Original row log `theta515_936.log`, auxiliary logs, summary, build metadata, sources and manifest |
| [Results_515_M870.zip](data/Results_515_M870.zip) | Control run with the same source and executable digests |
| [alternate936.csv](data/alternate936.csv) | First 68 rows from the second implementation |
| [alternate936_rest.csv](data/alternate936_rest.csv) | Remaining 372 rows in completion order |
| [basic936.log](data/basic936.log) | Saved 66-row basic replay |

In each production log, `row a b c` gives first-prime index `a`, basic charge `b` and common-level charge `c`, before any integral adjustment. Divide charges by $10^{10}$. The historical label “Section 4” in program output denotes the optional common-level test. It refers to the original experiment notes. The production summary's final “margin” uses **both** options. The basic margin is obtained directly from the middle column of the CSV.

| Mesh | Presieve index | Rows | Basic | Integral only | Common level only | Both |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 870 | 26 | 409 | 1.0114933783 | 1.0080813818 | 0.9950200090 | 0.9916080125 |
| 936 | 28 | 440 | 0.9987290555 | 0.9955518517 | 0.9821447093 | 0.9789675055 |

The two grids use different presieve cutoffs. These values alone do not imply that increasing the mesh size always reduces the loss.
