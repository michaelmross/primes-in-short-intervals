# Primes in Intervals of Length $x^{0.515}$ via Unequal Powers of Dirichlet Polynomials

**Michael M. Ross** · Research preprint · Draft for review · Version 2 · December 28, 2026

[Paper (PDF, 19 pages)](./primes_in_short_intervals_v2.pdf) · [LaTeX source](./primes_in_short_intervals_v2.tex) · [Numerical checks](#numerical-checks) · [Reproduction guide](./REPRODUCE.md)

How short an interval can we take and still guarantee a positive proportion of the expected number of primes for every sufficiently large starting point?

**Theorem 1** gives the proposed lower bound

$$
\liminf_{X\to\infty}
\frac{\log X}{X^{0.515}}\,
\#\bigl(\mathbb P\cap[X-X^{0.515},X)\bigr)
\ge 0.0012709445.
$$

In particular, the interval contains at least $0.001\,X^{0.515}/\log X$ primes for all sufficiently large $X$.

**Review status.** The theorem is a proposed computer-assisted result. All 440 archived row totals have been checked. Independent review of the proof and recomputation of all the rows remain outstanding.

## What has been checked

- A Linux replay reported by Claude reproduced the original code's charges on rows 28–187 and 458–467. It checked the same algorithm under a different compiler.
- The [second implementation](./independent/README.md) recomputes the signed tree, fixed-cutoff assignments, trilinear decisions, integer acceptance and rounded sums. It shares the original candidate search. The [completed rows](./data/alternate936.csv) are 28–94 and 454. These 68 rows account for 54,441,117 of 9,987,290,555 units (0.5451% of the basic loss). Row 454 visits the first reversal 1,536 times and the later reversal 250 times. Five [negative triples](./independent/branches.cpp) with genuine transfer decisions also agree, including cases of both reversals. Both programs also give the same charge on each of the 7,668 terminal pairs with $b\ge241$. Their subtotal of 2,452,197,357 units is 24.5532% of the basic loss. The archives record row totals, so this is a comparison between programs at the level of pairs. These checks add no complete rows.
- The [comparison tests](./independent/differential.cpp) cover all 426,433 trilinear entries and 400,000 fixed-cutoff inputs. Three synthetic tests compare the two recursions on every first-prime index and exercise both types of role reversal. Only runs with genuine transfer decisions count towards the recomputed loss.

## Why unequal powers help

On a set of ordinates where each Dirichlet polynomial has a prescribed size, an estimate for $F_1F_2^2$ gives twice as much weight to the loss in $F_2$ as to the loss in $F_1$. Four copies of this inequality and one for $F_1^4$ give both losses weight eight. This lets the proof use a product of a particularly useful length without discarding the remaining contribution of the first factor.

For the four exponents $(0.106,0.188,0.226,0.480)$, Section 3 gives a configuration in which every ordinary grouped power falls short, even when groups may overlap. The following four inequalities suffice.

| Monomial | Weight | Length exponent |
| --- | ---: | ---: |
| $F_1F_2^2$ | 4 | 0.482 |
| $F_1^4$ | 1 | 0.424 |
| $F_3^2$ | 4 | 0.452 |
| $F_4$ | 8 | 0.480 |

The resulting score is $2.0136733\ldots$, exceeding the required value of two. This is a comparison within the large value criterion. It does not measure how much of the final saving comes from this particular example.

## Two finite optimization problems

**Proposition 3** gives a degree bound for the search over all monomials. If all block exponents are at least $a>0$, degree $\lceil(1-\theta)/a\rceil$ suffices. On the main grid this is 17. With five blocks there are at most 26,333 candidates and an optimal solution uses at most five.

**Lemma 4** gives the exact infimum of the score of a single monomial. For $1/2 < q < 5/8$ it rises from $q/(2-q)$ to $2q/(5-4q)$. This leaves the exact uniform optimum unchanged. Doubling the monomial and halving its weight already obtains $1/2$ at the original load. The archived score is retained for reproducibility.

**Proposition 8** retains the common size of the level set when combining the inequalities. The calculation reduces to finitely many linear programs with rational coefficients. For $(0.068,0.451,0.481)$ the respective optima are

$$
P(\beta)=\frac{274066225}{137132387}<2,
\qquad
P_*(\beta)=\frac{7745}{3871}>2.
$$

The [exact solver](./checks/optimize.py) checks both primal and dual certificates for individual configurations. The main sieve uses a faster search with integer acceptance. The proof of Theorem 1 ends in Section 8.

## The sieve calculation

A positive term discarded in the signed Buchstab decomposition is charged an upper bound for its long interval mass. The total charge must be strictly less than one. The basic calculation includes the unequal-power, trilinear and fixed-cutoff tests.

| Grid $M$ | Presieve index $W$ | Basic loss | $1-\text{loss}$ |
| ---: | ---: | ---: | ---: |
| 870 | 26 | 1.0114933783 | −0.0114933783 |
| 936 | 28 | 0.9987290555 | 0.0012709445 |

The proof uses the **basic column at 936**. The [row table](./data/rows936.csv) gives each charge in units of $10^{-10}$. The exact difference from the threshold is $10,000,000,000-9,987,290,555=12,709,445$ units. The optional calculations in the original logs are unnecessary for this comparison.

## Numerical checks

Run these commands from the repository root with Python 3.9 or later. The Python checks use the standard library.

~~~sh
python verify.py
python checks/example.py
python checks/optimize.py 106 188 226 480 --den 1000 --grouped
python checks/optimize.py 106 188 226 480 --den 1000
python checks/optimize.py 68 451 481 --den 1000 --show
~~~

The first command verifies the stored arithmetic and both worked examples. It does not reconstruct the decisions inside every row. To recompute the sieve with a C++17 compiler and OpenMP, choose the sample or the full run.

~~~sh
python checks/replay.py --sample --threads 4
python checks/replay.py --full --threads 7 --out runs/basic936.log
~~~

For a specific inclusive range, or for a second implementation of a set of rows, use

~~~sh
python checks/replay.py --range 28 40 --threads 2
python independent/run.py --range 28 93 --threads 4 --out runs/alternative.csv
python independent/run.py --branches
python independent/run.py --differential
~~~

The sample covers indices 28 through 93, about 0.42% of the total loss. The [reproduction guide](./REPRODUCE.md) explains the cache requirements, the original paired calculation, checkpoint handling and the scope of each check.

## Reading the proof

| Sections | Question | Files |
| --- | --- | --- |
| 1–3 | How do estimates for several monomials apply to the same level set? | [Four-factor example](./checks/example.py) |
| 4–5 | When do the trilinear and fixed-cutoff tests give transfer? | [Corner checks](./src/audit515.cpp) · [Endpoint checks](./checks/bounds.py) |
| 6–7 | How are negative terms expanded and positive terms charged? | [Signed recursion](./src/sieve515.cpp) |
| 8 | How does the finite calculation give the stated exponent? | [Basic replay](./checks/basic936.cpp) · [Second implementation](./independent/README.md) · [Original output](./data/Results_515_M936.zip) |
| 9 | How can the search and the grid be refined? | [Rational linear programs](./checks/optimize.py) |

The LaTeX source is self-contained. Compile twice with pdfLaTeX or run Tectonic. The optional local metadata package has a fallback in the source.

## Related work

- L. Guth and J. Maynard, [New large value estimates for Dirichlet polynomials](https://doi.org/10.4007/annals.2026.203.2.6).
- B. Chen, V. Gupta and Y. C. Li, [Large value estimates for Dirichlet polynomials with characters and zero density of Dirichlet L-functions](https://arxiv.org/abs/2507.08296v2).
- R. C. Baker, G. Harman and J. Pintz, [The difference between consecutive primes, II](https://doi.org/10.1112/plms/83.3.532).
- R. Li, [The number of primes in short intervals and numerical calculations for Harman’s sieve](https://arxiv.org/abs/2308.04458v8).
- K. Matomäki, M. Pandey, J. Pliego, J. Teräväinen and M. Wang, [Higher order uniformity of the primes and cancellation of the Möbius function in shorter intervals](https://arxiv.org/abs/2610.09567v1).
- R. Li, [Large value estimates for Dirichlet polynomials and trilinear sums over short intervals](https://arxiv.org/abs/2610.18923v2).

The acknowledgments in the paper describe the use of ChatGPT in developing the argument, programs and manuscript, and Claude’s review of earlier work.

