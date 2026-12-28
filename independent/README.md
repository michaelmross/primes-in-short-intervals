# A second implementation of the basic upper sum

This directory tests the fixed case $M=936$, $W=28$, $\theta=103/200$. The target is the basic sum in Theorem 1. The optional common-level test and the replacement of a terminal sum by an integral are disabled.

## Scope of independence

The signed recursion and the transfer rules were written separately from the manuscript. The order of upward rounding at the two reversals and at the outer pair was specified during integration and is now in Section 7.2. These are additional implementations by the same AI system. They provide a check for coding discrepancies and leave the analytic argument open to review.

| Component | How it is checked |
| --- | --- |
| [tree.hpp](tree.hpp) | Independent decomposition and rounded charges. Test D uses sorted integer assignments, necessary capacity bounds and downward closure. It keeps distinct continuations for the two reversals. |
| [rules.hpp](rules.hpp) | Independent calculation of the trilinear squares and all groupings. The first failing diagonal determines which triangles pass. A separate table of rational floors checks every proposed basic G inequality. |
| [driver.cpp](driver.cpp) | Clamps and sorts lower coordinates, tries pair merges, and caches whole tuples of at most six positive ten-bit coordinates. An atomic slot stores all coordinates and one decision bit. Collisions cause recomputation. The seven-factor stage is uncached. |
| [proposer.inc](proposer.inc) | Shared candidate search. The builder takes the LP portion of the original C++ file after checking its digest. It passes only proposed integer powers and weights back to the decision code. Rejection costs an opportunity for a saving. A proposed success must also pass the separate integer check. |
| [run.py](run.py) | Builds in a temporary directory. The normal C++ run reads no archived charges. The Python step compares the completed results to [the row table](../data/rows936.csv). |

The original program and this implementation share the candidate selection policy. A matching result cannot rule out a mistake in the underlying mathematical criterion. Run [the original verifier](../verify.py) as well to authenticate the comparison table against the archives.

## Run on Windows or Linux

Use a 64-bit C++17 compiler, OpenMP and Python 3.9 or later. All commands below start at the **repository root**. Use an unused path for each output. The original full paired run time is not a timing estimate for this implementation.

~~~sh
python verify.py
python independent/run.py --range 28 93 --threads 4 --out runs/early.csv
python independent/run.py --rows 235 406 420 --threads 3 --progress --out runs/selected.csv
python independent/run.py --full --threads 7 --dense --bits 27 --progress --out runs/all.csv
~~~

The full command is a long computation. The direct cache takes $8\cdot2^b$ bytes at `--bits b`. The default of 24 uses 128 MiB. A value of 27 uses 1 GiB. More threads sharing a small table can cause frequent evictions. Use `--bits 0` to disable caching for a small diagnostic case. The `--progress` option reports the current second-prime index within a row on standard error.

For long runs add `--dense` to reserve a further 245 MiB for all sorted triples, quadruples and quintuples of deficit 0 through 6. This option keeps the smaller tuples in a separate table. The hash table then mainly serves the six-factor lists. Use `--bits 0` without `--dense` for a completely uncached test.

[dense.hpp](dense.hpp) indexes the smaller lists by conditioning on the least remaining coordinate. Let $p(k,s)$ count sorted nonnegative lists of length $k$ and total $s$. Splitting according to whether the first entry is zero gives $p(k,s)=p(k-1,s)+p(k,s-k)$. If $k$ entries remain with sum $S$ and lower bound $l$, the number of lists whose first entry is smaller than $b$ is $p(k,S-kl)-p(k,S-kb)$. Thus the index is a lexicographic rank. Different lengths and deficits have disjoint ranges. This cache has 1,025,860,269 entries with two bits per entry.

Each finished row is flushed to the output file. For long runs it is convenient to compute disjoint ranges. The following commands show how to check coverage without repeating the calculation.

~~~sh
python independent/run.py --check runs/early.csv --range 28 93
python independent/run.py --check runs/selected.csv --rows 235 406 420
python independent/run.py --check runs/part1.csv runs/part2.csv --full
~~~

The last command requires all 440 indices exactly once across the supplied files. Without a requested scope, only the rows present are checked. An interrupted run can be checked for its completed rows and the missing rows run separately. Duplicate indices, missing requested indices, wrong charges and truncated records are rejected. The log check verifies numbers already written and cannot establish how a file was produced.

The CSV contains the index, charge in units of $10^{-10}$, first and late reversal counts, fresh G and trilinear successes, cache hits and misses, and elapsed seconds. A reversal count records entry into a branch, including attempts that do not improve the final minimum. Counters and elapsed time may change with the cache and thread scheduling.

## Continue from saved rows

To compute just the remaining rows, start at the repository root. The full run can be lengthy. For a fresh recomputation of every row, omit the `--resume-from` option and its filenames.

~~~sh
python verify.py
python independent/run.py --full --resume-from data/alternate936.csv --threads 7 --dense --bits 27 --progress --out runs/rest.csv
python independent/run.py --full --check data/alternate936.csv runs/rest.csv
~~~

If the long calculation stops after writing complete rows, check the partial output and resume into a **new** file.

~~~sh
python independent/run.py --check data/alternate936.csv runs/rest.csv
python independent/run.py --full --resume-from data/alternate936.csv runs/rest.csv --threads 7 --dense --bits 27 --progress --out runs/rest2.csv
python independent/run.py --full --check data/alternate936.csv runs/rest.csv runs/rest2.csv
~~~

Each input must have at least one complete row, with no truncated records or overlapping indices. The Python driver checks each saved charge before passing only the missing **indices** to the new executable. It verifies the combined scope at the end. Each output contains just the rows computed in that invocation. A request for an already complete set of indices creates no file.

## Testing the two reversals with genuine decisions

~~~sh
python independent/run.py --branches
~~~

[branches.cpp](branches.cpp) evaluates five specified negative triples in both implementations. The first two columns below give the grid indices and the charge before the outer prime integrations. The last two columns count entries into the first and later reversal in the separate code. Each program makes its own transfer decisions with the basic G criterion. To reduce memory use this test omits the original six-factor cache. The programs still share the LP proposal search.

| Triple | Charge | First | Later |
| --- | ---: | ---: | ---: |
| (380, 234, 29) | 484,004,038 | 1 | 3 |
| (351, 199, 146) | 34,326,224,923 | 1 | 0 |
| (307, 183, 66) | 132,914,912 | 1 | 0 |
| (267, 229, 79) | 243,266,448 | 1 | 574 |
| (289, 128, 120) | 15,824,192,874 | 0 | 204 |

The examples were selected for nonzero charges and reversal coverage. The test enters each node directly. A full evaluation could reach a cap at a parent or choose a different branch. None of these five charges counts towards the subtotal of completed rows.

For the terminal part the same command loops over $241\le b\le a$ with $a+2b<936$. It evaluates each initial pair with the two programs, checks that it survives the transfer test, and compares the rounded charges before summing. There are 7,668 pairs in rows 241 through 453. A separate Python calculation from the rational weights in [verify.py](../verify.py) checks the same total. No output from a full row is read in the C++ test.

## Testing the signs and rounding

~~~sh
python independent/run.py --differential
~~~

The two branch tests load the original recursion in addition to the separate implementation. [differential.cpp](differential.cpp) checks all 426,433 trilinear table entries and 937 length prices, along with the density and terminal estimates and 400,000 assignment tests. The driver then substitutes the same three deterministic artificial transfer policies into both recursions. Each covers all 440 possible first indices and must exercise both reversal branches. This is a stress test of the recursions. No synthetic charge enters Theorem 1.

## Saved comparison

The [completed rows](../data/alternate936.csv) are 28–94 and 454. These 68 rows account for 54,441,117 of 9,987,290,555 units (0.5451% of the basic loss). Row 454 visits the first reversal 1,536 times and the later reversal 250 times. Five [negative triples](../independent/branches.cpp) with genuine transfer decisions also agree, including cases of both reversals. Both programs also give the same charge on each of the 7,668 terminal pairs with $b\ge241$. Their subtotal of 2,452,197,357 units is 24.5532% of the basic loss. The archives record row totals, so this is a comparison between programs at the level of pairs. These checks add no complete rows.

The CSV retains one completed record per index, sorted by the first prime. Duplicate computations were compared before inclusion. These tests were run on Windows with MSVC. The direct cache was used for rows 28–94. Row 454 used one thread with the dense cache and a 25-bit direct table. Its charge includes the cost of both reversal decisions where required by the signed decomposition. The counts include branches which were tried and then discarded in taking a minimum.

To reproduce that particular row use the following command.

~~~sh
python independent/run.py --rows 454 --threads 1 --dense --bits 25 --progress --out runs/row454.csv
~~~

The saved comparison already includes this row. Keep the new result separate when checking disjoint files.

~~~sh
python independent/run.py --check data/alternate936.csv
~~~

The top-level verifier also checks the digest, the expected indices and the exact subtotal. The timing column depends on other work on the same machine.
