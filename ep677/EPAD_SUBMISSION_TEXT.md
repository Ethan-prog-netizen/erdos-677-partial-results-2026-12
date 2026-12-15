# Erdős problem 677: partial results and verification summary

**Scope: PARTIAL, general problem OPEN.** The accompanying manuscript gives explicit exclusion ranges, including a computer-assisted argument through \(n=2^{176\,000\,000}\) at length seven with no separate bound on \(m\), but does not rule out arbitrarily large starts.

Prepared 12 December 2026 for review. This is a draft, not a record of submission, acceptance or independent mathematical refereeing.

## Statement and main result

For \(k,n\ge1,\ m\ge n+k\), let \(L_k(x)=\operatorname{lcm}(x+1,\ldots,x+k)\). Call \(L_k(n)=L_k(m)\) a collision, as in [Erdős problem 677](https://www.erdosproblems.com/677). All logarithms are natural unless a base is specified. The search variable \(x=2n+k+1\) is a doubled center; it is not the later start \(m\).

The most concrete advance is at **length seven**. The [Julsgaard preprint, version 3](https://doi.org/10.6084/m9.figshare.35163202) reports an exclusion through \(2^{134\,217\,728}\) for the earlier start. Setting \(X = x/2 = n + (k+1)/2\), the argument in §§1, 4, 5, 6 and 8.3 of the attached manuscript is independent of that long continued-fraction run and partitions the range \(1 \le n \le 2^{176\,000\,000}\) tool-by-tool with zero gaps: (i) \(x < 2^{43}\) (\(X < 2^{42}\)) via Theorem C (`verify/strip.cpp`, `verify/rows.cpp`); (ii) \(2^{42} \le X < 2^{65\,536}\) via direct convergent-box and inverse-dyad searches (`verify/medium.cpp`, `verify/medium_alt.cpp`); (iii) \(65\,536 \le \lfloor \log_2 X \rfloor \le 499\,999\) via 109-factor positive unimodular matrix chains (`verify/chain.cpp`, `verify/path.py`, \(E=151\,000\,000\)) fed by eq. (54) row 3 (\(b_0 = 65\,536, \gamma = 0.06\)); (iv) \(500\,000 \le \lfloor \log_2 X \rfloor \le 133\,000\,000\) via the same chains fed by eq. (54) row 4 (\(b_0 = 500\,000, \gamma = 0.12\)); and (v) \(133\,000\,000 \le \log_2 X < 176\,000\,001\) (covering all \(n \le 2^{176\,000\,000}\)) via two exact integer linear forms (`verify/seven.cpp`, `verify/forms.py`, `verify/path.py`) fed by eq. (54) row 5 (\(b_0 = 133\,000\,000, \gamma = 0.1421\))—giving the **Theorem G range \(n \le 2^{176\,000\,000}\)**. Both the endpoint and overlaps are included. No enumeration of \(2^{176\,000\,000}\) separate starts is claimed.

The same strategy at **length five** (across all 7 ratios, \(E = 16\,800\,000\)) partitions \(1 \le n \le 2^{20\,800\,000}\) via: (i) \(x < 2^{43}\) (\(X < 2^{42}\)) via Theorem C (`strip`, `rows`); (ii) \(2^{43} \le x < 2^{65\,537}\) (\(2^{42} \le X < 2^{65\,536}\)) via `outer` and `outer_alt`; (iii) \(65\,536 \le \lfloor \log_2 X \rfloor \le 1\,999\,999\) via 81-factor matrix chains (`chain.cpp`, `path.py`) with eq. (54) row 1 (\(b_0 = 65\,536, \gamma = 0.15\)); (iv) \(2\,000\,000 \le \lfloor \log_2 X \rfloor \le 15\,000\,000\) via the chains with eq. (54) row 2 (\(b_0 = 2\,000\,000, \gamma = 0.195\)); and (v) \(15\,000\,000 \le \log_2 X < 20\,800\,001\) via two exact linear forms (`forms.py`, `path.py`) with eq. (54) row 2—giving **Theorem G range \(n \le 2^{20\,800\,000}\)** (all details in `THEOREM_G_GCD_GRID_NOTE.md`; eq. (54) checked by `verify/verify_eq54_gcd_grid.py`). A standalone helper `regenerate_theorem_g_k7.sh` regenerates both `< 2^65536` searches and matrix-chain certificates (`--k5`: 204 s for all 7 ratios; `--one 5 6`: 422 s including all 22 `k=7` `< 2^65536` searches). A separate audit checks two inputs to a much stronger external argument at five; the Theorem G finite bound does not use that argument or any lower bound on abelian logarithms.

## Wall-by-wall accounting

Here OPEN refers to the full requested component, not to every subrange. “Exact Verified Bound” identifies the precise extent of the written argument and the associated arithmetic or computation checked here. The proofs in prose are for review, not theorems independently reconstructed in Lean. Set \(L=\log k,\ \beta_-=1926839/565178,\ \beta_+=4+4\sqrt6/3\).

| Component | Status | Exact Verified Bound | Remaining Obstruction |
|---|---|---|---|
| Wall 1: analytic exclusion | OPEN | Theorem A: no collision with \(m\le k^6\) for \(L\ge22\,000\), \(m\le k^{6.68}\) for \(L\ge44\,000\), or \(m\le k^{7.29}\) for \(L\ge80\,000\). The last exponent exceeds \(\beta_+\). Theorem B: \(m\le k^B\) excluded for \(B\ge8,\ L\ge10^9 B^2\log(2B)\). | No estimate here reaches the requested logarithmic floors. For fixed \(k\) the admissible \(B\) is bounded. |
| Wall 2B: intermediate and finite ranges | OPEN | \(5\le k\le46,\ x<2^{43}\) with unrestricted \(m\), hence through \(m\le k^{\beta_+}\) there. For \(47\le k\le513\), \(m\le5k^4\). Including the published record-gap input, the contiguous exclusions from \(k=5\) reach \(k=55\,711\) at \(m\le k^{17/4}\), and \(k=2\,533\,310\) at \(m\le k^{3.41}\). | For \(25\le k\le43\,800\) the common \(17/4\) exponent does not cover the entire upper band. There are missing heights above the individual caps and missing lengths before the analytic bounds apply. |
| Wall 3: large irreducible points | OPEN | Theorem F: for \(k\ge5,\ n\ge k^{6k}\), no ratio that is a rational \(d\)-th power with \(d>1,\ d\mid k\). At \(n\ge k^{2k^4}\) all \(k^2\) excess cells exceed one. At \(n\ge k^{10k^4}\) equation (42) gives two-sided gcd control. Theorem H, (61), gives a count only. | A full grid of pairwise coprime excess factors is not a contradiction. No effective maximum start for the irreducible case follows from the number of possible points. |
| Small k (1..7) | OPEN | \(1,2\) proved in §1; \(3,4\) external, \(6\) externally reviewed. Local ranges: \(k=5,\ n\le2^{20\,800\,000}\); \(k=7,\ n\le2^{176\,000\,000}\); \(k=6,8,9,10,\ x<2^{65537}\). | Unrestricted length seven remains beyond the method. At five the global proof in the literature has not been fully independently checked in this package. |
| Lean 4 Assembly | OPEN | 28 named theorems checked by Lean and replayed by Lean4Lean, all printed axiom lists contained in `[propext, Classical.choice, Quot.sound]`. The combined theorem is `EP677.necessary`. | Necessary conditions and local implications only. No proof in Lean of the global assertion, analytic arguments, polynomial construction or search exhaustiveness. |
| Overall #677 | OPEN | Union of the exclusions above, with individual caps in (39) and the seam table in §9.1. No counterexample found in the tested ranges. | Even one collision beyond the last certified interval would suffice. No uniform argument excludes it. |

The length-three and length-four reference is [Danesh and Bianchetti, Theorems 20 and 21](https://ijmttjournal.org/public/assets/volume-72/issue-9/IJMTT-V72I9P101.pdf). The distinction between an external length-six verification and the remaining independent checks at five is from the [EPAD review of Julsgaard, including its 6 December update](https://erdosproblemaday.com/submission/63rdn6). Neither result is needed to prove the local finite exclusions.

### Exact seams and failed tests

- **Comparison with the supplied brief:** taking \(242\,000\) and \(1\,440\,000\) as the supplied benchmarks for \(\log k\), the thresholds here are \(22\,000\) through exponent 6 and \(80\,000\) through \(\beta_+\). The old values are comparison points from the brief, not published inputs or assumptions of the proof.
- **Analytic seam:** the proof uses rough integers in \((2k,2.002k]\), with one possible exceptional direction treated collectively. It does not assume cancellation on each resonant Fourier mode. The endpoint check in §2 gives margin \(0.000034994\,k/\log k\) after the stated allowances. This is a margin within the proved hypotheses only.
- **Requested floors:** the last term of (27) at \(r=8\) is \(240L\exp(-0.11L/256)\). Its integer parts at \(L=10.69,123.88,696.7273,696.73\) are respectively 2,553; 28,190; 123,953; 123,953, against a total target below \(10^{-7}\). This diagnoses failure of the sufficient bound, not a lower bound on the actual sum. The tests include \(k=5,6,7,25\).
- **Finite seam:** \(\beta_-<3.41\), so the lower comparison exponent is covered on the finite side through \(2\,533\,310\) and separately for \(L\ge22\,000\). The full upper comparison exponent is covered on the contiguous finite side through 46 and separately for \(L\ge80\,000\). No interpolation between these endpoints is assumed.
- **Conditional calculation, not counted:** §6.6 would extend the seven bound to \(2^{187\,730\,000}\) if the specified dyadic denominator and partial-quotient tests from [Julsgaard's length-seven search](https://github.com/T-Julsgaard/Erdos677) are adopted. Those 22 external continued fractions were not regenerated here. This is distinct from the 22 matrix pairs and chains actually generated and checked for Theorem G.

## Independent checks and trust boundary

| Computation | Comparison and result |
|---|---|
| Elementary and analytic arithmetic | Exact integers, rational comparisons and 100-decimal-digit mpmath intervals in `verify/audit.py`; separate GP formulas at 120 digits in `verify/cross.gp`. GP real-number tests are not interval enclosures. Example ranks, lifted fibers and small moment counts test the formulas, not the general proofs. |
| Thin strips | First-return enumeration versus determinant rows, different slope rounding, modular filters and final tests. All 42 per-length counts agree for ratios, thin candidates, dyadic survivors and zero collisions. Totals: 48,957,666 ratios; 1,566,094,946 thin candidates; 170,957,462 dyadic survivors. |
| Prime gaps | primesieve plus intersection of candidate intervals versus an odd segmented sieve plus prime anchors. Main run: 13,565,187,457 primes through 346,289,612,805; 412,839 relevant gaps and 6,471,538 starts. Both compressed lists in the archive represent byte-for-byte agreement between independent runs, one list per parameter pair. |
| Intermediate heights | All 114 ratios across \(k=5,\ldots,10\), checked by direct convergent boxes and inverse-slope dyads. Trial counts differ by design. Both reject every surviving case by exact integer evaluation. Section 6.2 gives per-length counts. |
| Terminal and intermediate matrices | Seven quintic and 22 septic pairs, with 81 and 109 positive factors per chain respectively. C++ directed power bounds versus Python repeated-floor powers; factor splits versus a balanced exact product and an interval-union proof. All 22 septic paths also passed a second replay. The 58 original binary SHA-256 digests match the checker logs. |
| Nonic field at ratio \(4/3\) | GP principal ideals checked by Hermite normal form versus polynomial resultants, a change between two power bases, local integrality and Frobenius gcd coverage. All 15,425 prime ideals of norm at most 170,000 were certified principal: 15,349, 64, 8, 4 of degrees 1 through 4 respectively. The cutoff here is rounded up from the bound used in the [EPAD update](https://erdosproblemaday.com/submission/63rdn6). No GRH assumption is used in the witness check. |
| Length-five logarithms | Vertical arcs, weighted moments and differential-residual bounds versus the original direct integration code. All 62 full-precision scaled coordinates matched, with no orientation changes. Both paths use FLINT ball arithmetic. The five matrices were reduced separately in FLINT and PARI/GP, with exact Gram determinant checks. |
| Original-code replay only | The selected rank, local, dyadic and height scripts from the [Julsgaard repository](https://github.com/T-Julsgaard/Erdos677) ran successfully. This is not a new derivation of the Flynn identities, height constants, full \(4/3\) descent or global abelian-logarithm argument. No Gaudron constant is an input to a local exclusion. |

### Lattice detail

Each entry in the last column is an exponent \(l\) such that every nonzero vector of the displayed integer lattice has length at least \(2^l\). It is not a lower bound for a height or for the earlier start.

| Ratio \(b/a\) | Scaled coordinates compared | Precision in bits | Dimension | \(l\), FLINT and PARI |
|---|---:|---:|---:|---:|
| 2 | 10 | 10,000 | 7 | 2,856 |
| 3/2 | 12 | 15,424 | 8 | 3,855 |
| 4 | 12 | 15,104 | 8 | 3,775 |
| 6 | 14 | 21,664 | 9 | 4,814 |
| 12 | 14 | 22,464 | 9 | 4,991 |

### Formal verification

Lean 4.14.0 (commit `410fab728470`), Lake 5.0.0, `import Init` only. A clean build, direct `lean -t0 Grid.lean`, and replay by [Lean4Lean](https://github.com/digama0/lean4lean) revision `9787817957f50eafb47702f4d23a482f2d6783c2` passed. The checker toolchain and Batteries pin were set to 4.14.0 as documented in `README.md`. No placeholders, local axioms or extra axiom dependencies are used in `Grid.lean`.

```text
#print axioms EP677.necessary
'EP677.necessary' depends on axioms: [propext, Classical.choice, Quot.sound]
```

The other 27 lists use this same set or subsets; the full output is in `logs/lean.log`. In particular, `necessary` assumes a collision and derives the baseline, shift divisibility and unique prime-power transport. It does not derive False.

## Published-constant and dependency audit

The publication locators and matching formulas identify the actual inputs. References marked contextual or conditional are not used to claim a local unconditional search cutoff.

| Author and year | URL | Theorem, page or line matched | Use in the note |
|---|---|---|---|
| Cully-Hugill and Johnston, 2026 revision | [arXiv 2402.04272v3](https://arxiv.org/html/2402.04272v3) | Theorem 1.4: a prime between consecutive 90th powers for each positive integer. | §2.1, before (11): take \(\lceil m^{1/90}\rceil\). The two-step rounding allowance \(181m^{89/90}\) is derived, not quoted. |
| Dusart, 2010 | [Estimates of some functions over primes without R.H.](https://arxiv.org/pdf/1002.0442) | Theorem 5.2, p. 4: column \(j=2,\eta_j=0.2,x_j=3\,594\,641\). | (12) and the prime supply in §3.2. At \(L=22\,000\) the relative errors are below \(10^{-8}\) above \(k^{5/16}\) and \(2\cdot10^{-6}\) above \(k^{1/50}\). |
| Oliveira e Silva, Herzog and Pardi, 2014 | [Mathematics of Computation 83, 2033 to 2060](https://www.ams.org/journals/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf) | Table 8, p. 2050, record values through \(4\cdot10^{18}\). Last pair: left prime 1,425,172,824,437,699,411 and gap 1,476. | §4.6, (39). All 63 rows from gap 52 onward match the table. Both implementations check jumps, and separately the terminal prime 3,999,999,999,999,999,887. Published exhaustiveness beyond the local sieves was not rerun. |
| Evertse and Ferretti, 2013 | [Annals of Mathematics 177, 513 to 590](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf) | Theorem 3.1, pp. 523 to 524, hypotheses (3.1) to (3.7), height threshold (3.9), count (3.10). | §8 only. Dimension 4, \(R=4,\ D=k,\ \varepsilon=1/5\), giving \(10^9 2^8 4^{14}125\log(60k)\log(5\log(12k))\) subspaces at most. Never used for a maximum height. |
| Danesh and Bianchetti, 2026 | [Prime-Power Transport and a Three-Site Reduction](https://ijmttjournal.org/public/assets/volume-72/issue-9/IJMTT-V72I9P101.pdf) | §6, Theorems 20 and 21 for lengths 3 and 4. | Context in §9.2 only, not rerun or formalized here. |
| Julsgaard, 2026, version 3 | [Figshare preprint](https://doi.org/10.6084/m9.figshare.35163202), [verification code](https://github.com/T-Julsgaard/Erdos677) | Sections “The ratios two, three halves, four, six and twelve”, “The ratio four thirds”, and “Approximation from two symmetric positions”; verification appendix for length seven. | §7 audits selected inputs. In §6.6 the reported maximal quotient 20,820,542,277 and lower denominator tests are explicitly conditional. Neither enters Theorem G. |

## Tools and recorded times

Recorded platform: Ubuntu 26.04.1 x86-64, g++ 15.2.0, GMP/GMPXX 6.3.0, primesieve 12.12, PARI/GP 2.17.3, CPython 3.14.8, mpmath 1.3.0, SymPy 1.14.0, python-flint 0.9.0 with FLINT 3.6.0, gmpy2 2.3.2 installed. Lean versions are specified above. Typesetting used pdfTeX 1.40.28 and qpdf 12.3.2.

Times are **measured wall seconds**, not estimates. Multiple runs in a cell are listed in order or explicitly summed. Processes overlapped; summing them does not give elapsed session time. No timing is asserted for a single end-to-end invocation of the final `--full` wrapper.

| Recorded task | Seconds | Evidence under `logs/` |
|---|---:|---|
| Python endpoint/identity tests; separate GP; strip log comparison | 4.48; 1.08; 0.90 | `audit.log`, `cross.log`, `counts.log` |
| Strip / rows, lengths 5 to 42 and 43 to 46 | 198.34 + 896.35 / 91.14 + 297.77 | `strip.log`, `rows.log` |
| Interval sieve / anchors, control and main runs | 30.48 / 209.49; 289.13 / 1,083.42 | `gapcover.log`, `gapanchors.log`, `cover-large.log`, `anchors-large.log` |
| Direct / inverse box search, seven; other five lengths | 12.37 / 31.66; 218.17 / 364.82 | `medium*.log`, `outer*.log` |
| Quintic pairs, independent check, chains, independent paths, summed by stage | 126.89; 26.48; 136.02; 24.52 | `five.log` |
| Septic pairs, independent check, chains, independent paths, summed by stage | 3,611.00; 923.80; 4,342.27; 573.56 | `run-*.log`, `check[1-4].log`, `chain1.log`, `path1.log`, `dual-*.log` |
| Second replay of all 22 septic paths, summed | 367.66 | `path-replay.log` |
| Nonic witness generation; independent check | 57.74; 3.02 | `nonic-gp.log`, `nonic-check.log` |
| Independent integrations, ratio order 2, 3/2, 4, 6, 12 | 2.88; 9.04; 9.21; 11.93; 23.49 | `j5/*-ind.log` |
| Strict all-five rerun at the reported Gram bounds | 37.78 | `j5/strict.log` |
| Original integrations with their centered searches, same order | 61.99; 106.43; 104.67; 117.82; 123.36 | `j5/{two,three_halves,four,six,twelve}.log` |
| GP lattice checks on independent / original matrices, summed; full comparison | 2.08 / 2.99; 0.21 | `j5/*-alt-gp.log`, `j5/*-lll.log`, `j5/full.log` |
| Selected original GP scripts, replay only | 114.86 | `j5/heights.log` |
| Clean Lake build; direct Lean; Lean4Lean replay | 10.11; 10.50; 5.22 | `lean.log`, `lean4lean.log` |
| Separate pre-packaging driver tests: quick, smoke, Lean replay, PDF, nonic, periods | 12.84; 33.44; 15.50; 2.16; 20.29; 40.64 | `driver/*.txt` |

## Reproduction and decision

Unzip the archive, enter `ep677/` and run `sha256sum -c --strict --quiet SHA256SUMS` followed by `./run_audit.sh`. This checks the evidence, not the full searches. Use `--search`, `--forms`, `--periods`, `--reference`, `--nonic` and `--lean-replay` to rerun individual stages. See `README.md` for exact commands, trust dependencies and the private-GMP generator caveat.

All 58 large files were rehashed against `logs/large-matrices.sha256` before packaging. The ZIP omits their 4,299,550,669 bytes of binary data. The `--forms` mode regenerates one pair and chain at a time, checks the mathematical conditions and compares the bytes by SHA-256. A hash match alone does not certify a mathematical argument.

The appropriate review category is **partial result**, not a proposed solution of the general problem. The decisive missing implication is a contradiction for an arbitrarily high irreducible point, rather than another numerical enlargement of a finite search.
