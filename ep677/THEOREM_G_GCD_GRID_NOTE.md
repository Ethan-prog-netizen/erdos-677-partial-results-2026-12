# Standalone Proof Note: Section 6 → Section 8.3 Central-GCD Grid Bound for Theorem G

This note gives a self-contained proof of the §6 `gcd`-grid bound (`g = gcd(X, Y) >= X^gamma` for `log_2 X >= b_0`) used in §8.3 (and §8.4) of `Erdos_677_Partial_Results.pdf` for Theorem G (`k in {5, 7}`). All integer inequalities in eq. (54) are checked independently by `verify/verify_eq54_gcd_grid.py` (stdlib-only, zero floating point).

---

## 1. Setup and Irreducibility of the Centered Equation

For `k in {5, 7}` and a disjoint collision `L_k(m) = L_k(n)` (`m >= n + k`), set `X = x/2 = n + (k+1)/2` and `Y = y/2 = m + (k+1)/2`, so `1 <= X < Y <= 2X` (since `A = 2` for `X >= 2^{65536}`). The centered product equation is:
$$F(X, Y) := a F_k(Y) - b F_k(X) = 0, \qquad F_k(T) = T \prod_{j=1}^{(k-1)/2} (T^2 - j^2),$$
where `a, b | M_k / k` are coprime (`1 < b/a < 2^k`).

- **Irreducibility:** The top homogeneous part `a Y^k - b X^k` is irreducible over `Q` because `k` is prime (`5` or `7`) and `b/a` is not a `k`-th power in `Q` (if `b/a = (p/q)^k`, then `q^k | a` and `p^k | b`, impossible since `M_5/5 = 12` and `M_7/7 = 60` are `5`-th/`7`-th power-free). Any factorization of `F(X, Y)` over `Q[X, Y]` would factor its top homogeneous form, so `F` is irreducible over `Q`.
- **Order at `(0, 0)`:** Since `F_k(T)` has a simple zero at `T = 0`, `F(Z, W)` has order `ell = 1` at `(0, 0)`.
- **Norm `H = ||F||_1`:**
  - `k = 5`: `||F_5||_1 = 1 + 5 + 4 = 10`, `a + b <= 1 + 12 = 13`, so `H <= 130 < 2^8` (`h = 8`).
  - `k = 7`: `||F_7||_1 = 1 + 14 + 49 + 36 = 100`, `a + b <= 1 + 60 = 61`, so `H <= 6100 < 2^{13}` (`h = 13`).

---

## 2. Two Elementary Lemmas

### Lemma 1 (Box Count / Siegel's Lemma)
Suppose `m_0` integer unknowns obey `r_0` homogeneous integer linear equations whose row `L_1`-norms are at most `H`, with `Delta = m_0 - r_0 > 0`. If `B >= 1` is an integer satisfying
$$B^{\Delta} \ge (2H + 1)^{r_0},$$
then there exists a nonzero integral solution with every coordinate in `[-B, B]`.

*Proof.* On `[0, B]^{m_0} \cap Z^{m_0}` (`(B + 1)^{m_0}` inputs), each linear form takes integer values in `[-HB, HB]` (`2HB + 1` possibilities). Since `B >= 1` and `B^\Delta >= (2H + 1)^{r_0}`, we have `2HB + 1 <= (2H + 1)B` and therefore
$$(2HB + 1)^{r_0} \le (2H + 1)^{r_0} B^{r_0} \le B^{\Delta + r_0} = B^{m_0} < (B + 1)^{m_0}.$$
By the pigeonhole principle, two distinct inputs give the same output; their difference is nonzero with coordinates in `[-B, B]`. $\square$

### Lemma 2 (Elimination Bound, eq. (44))
Let `F in Z[Z, W]` be irreducible over `Q` of total degree and `W`-degree `k`, with constant nonzero `W`-leading coefficient and `||F||_1 <= H`. Let `P in Z[Z, W]` have `W`-degree `e <= N`, `||P||_1 <= C`, and `F \nmid P`. Then `P(Z, W) != 0` at every zero `(Z, W)` of `F` with
$$|Z| > 1 + H^N C^k.$$

*Proof.* Over `Q(Z)`, `F` and `P` are coprime in `Q(Z)[W]` (if they shared a nonconstant factor in `Q(Z)[W]`, clearing `Q[Z]`-denominators and taking primitive parts would factor `F` in `Q[Z, W]`, impossible since `F` is irreducible and `W`-monic up to a constant). Thus the Sylvester-type linear map `(U, V) -> U F + V P` (`deg_W U < e`, `deg_W V < k`) is an injective square `Q(Z)`-linear map of dimension `k + e`. Its determinant `R(Z) in Z[Z]` is a nonzero polynomial (whose `Z`-norm is at most `H^e C^k <= H^N C^k`, since `||cdot||_1` is submultiplicative and each column of the matrix has norm at most `H` or `C`). At any common zero `(Z, W)`, `R(Z) = 0`. For `|Z| > 1 + ||R||_1`, the leading term of `R(Z)` strictly dominates the tail, so `R(Z) != 0`. $\square$

---

## 3. Truncated Product and Central-GCD Lower Bound

Fix integers `s >= 1` and `N >= k + s`. Seek a nonzero polynomial `T(Z, W)` supported on
$$0 \le i, j < N, \qquad N - \ell \le i + j \le 2N - s - k$$
such that all coefficients of `F T` inside the square `0 <= i, j < N` vanish. Because `F` has order `ell` at `(0, 0)`, every monomial in `F T` already has total degree `>= N`, so only rows of total degree `N` through `2N - s` inside the square need to be imposed. The number of unknowns `m_0`, rows `r_0`, and excess `Delta = m_0 - r_0` are (eq. (45)):
$$m_0 = N^2 - \binom{N - \ell + 1}{2} - \binom{k + s - 1}{2}, \qquad r_0 = \binom{N}{2} - \binom{s - 1}{2}, \qquad \Delta = \ell N - \binom{\ell}{2} - k s - \frac{k(k-3)}{2}.$$
With `H <= 2^h`, we have `2H + 1 <= 2^{h+1}`, so `B = 2^{d_0}` with `d_0 = ceil((h + 1) r_0 / Delta)` satisfies `B^\Delta >= (2H + 1)^{r_0}`. By Lemma 1, a nonzero `T` exists with `||T||_\infty <= B`.

Since `deg(F T) <= 2N - s < 2N`, no monomial of `F T` has both `i >= N` and `j >= N`. Hence (eq. (46)):
$$F T = W^N P - Z^N Q, \qquad \deg P, \deg Q \le N - s, \qquad ||P||_1, ||Q||_1 \le C := N^2 B H.$$
If `F | P`, then `F | Q` (as `F \nmid Z`), so `F | (W^N P - Z^N Q)` implies `T in (W^N, Z^N)`, contradicting `T != 0` supported in `0 <= i, j < N`. Thus `F \nmid P`.

Now let `(Z, W) = (X, Y)` be a positive integer zero of `F` with `W <= A Z` (`A >= 1`), `log_2 Z >= b_0`, and `g = gcd(Z, W)`.
1. **Nonvanishing:** Set `c_0 = d_0 + h + floor(log_2(N^2)) + 1`, so `C = N^2 B H < 2^{c_0}`. The first inequality of eq. (54),
   $$1 + h N + k c_0 < b_0,$$
   implies `1 + H^N C^k < 2^{1 + h N + k c_0} <= 2^{b_0} <= Z`, so `P(Z, W) != 0` by Lemma 2.
2. **GCD Extraction & Lower Bound:** Reducing `W^N P(Z, W) = Z^N Q(Z, W)` modulo `(Z/g)^N` and using `gcd(Z/g, W/g) = 1` forces `(Z/g)^N | P(Z, W)`. Since `P(Z, W) != 0` and `deg P <= N - s`,
   $$(Z/g)^N \le |P(Z, W)| \le C (A Z)^{N - s} \implies g^N \ge \frac{Z^s}{C A^{N - s}} \ge \frac{Z^s}{C A^N}.$$
   With `A <= 8` (`2^3`, which covers both `A = 2` in §8.3 and `A = 4` in §8.4), `C A^N < 2^{c_0 + 3N}`. Thus the second inequality of eq. (54),
   $$(s - \gamma N) b_0 > c_0 + 3 N,$$
   gives `s log_2 Z - (c_0 + 3N) > gamma N log_2 Z` for all `log_2 Z >= b_0`, i.e. `g^N >= Z^{\gamma N}` and hence
   $$g = \gcd(X, Y) \ge X^\gamma.$$
Writing `u/v = X/Y` in lowest terms, `v = Y/g <= 2 X / X^\gamma = 2 X^{1 - \gamma}`, which is eq. (55). $\square$

### 3.1 Hand-Worked Example of Eqs. (45)–(47) at Row 1 ($k = 5, b_0 = 65{,}536, \gamma = 0.15$)

Every constant in the proof above can be checked by hand at Row 1 ($k = 5, \ell = 1, N = 100, s = 16, b_0 = 65{,}536, \gamma = 0.15$):

1. **Polynomial norm $H$:** $F_5(T) = T(T^2-1)(T^2-4) = T^5 - 5T^3 + 4T$ has $\|F_5\|_1 = 1 + 5 + 4 = 10$. For any reduced quintic ratio $b/a$ ($a, b \mid M_5/5 = 12$, $\gcd(a,b)=1$), $a + b \le 1 + 12 = 13$, so
   $$H = \|a F_5(W) - b F_5(Z)\|_1 \le 13 \cdot 10 = 130 < 2^8 \quad (h = 8), \qquad 2H + 1 \le 261 < 2^9 = 2^{h+1}.$$
2. **Exact box-count dimensions (eq. (45)):**
   $$m_0 = 100^2 - \binom{100}{2} - \binom{20}{2} = 10{,}000 - 4{,}950 - 190 = 4{,}860,$$
   $$r_0 = \binom{100}{2} - \binom{15}{2} = 4{,}950 - 105 = 4{,}845,$$
   $$\Delta = m_0 - r_0 = 4{,}860 - 4{,}845 = 15 \quad \Bigl(= 1\cdot 100 - 0 - 5\cdot 16 - \tfrac{5\cdot 2}{2}\Bigr).$$
3. **Siegel height $B$ (Lemma 1):** $(h+1) r_0 / \Delta = 9 \cdot 4{,}845 / 15 = 9 \cdot 323 = 2{,}907$ (exact integer), so $d_0 = 2{,}907$ and $B = 2^{2{,}907}$ satisfies $B^{15} = 2^{43{,}605} = (2^9)^{4{,}845} > 261^{4{,}845} \ge (2H+1)^{r_0}$. Thus a nonzero $T$ exists with $\|T\|_\infty \le 2^{2{,}907}$.
4. **Norm of $P$ (eq. (46)):** $C = N^2 B H = 10{,}000 \cdot 2^{2{,}907} \cdot H$. Since $10{,}000 < 2^{14}$ ($\lfloor \log_2 10{,}000\rfloor + 1 = 14$) and $H < 2^8$,
   $$C < 2^{2{,}907 + 8 + 14} = 2^{2{,}929} \qquad (c_0 = 2{,}929).$$
5. **Nonvanishing $P(X, Y) \neq 0$ (eq. (44) / first inequality of eq. (54)):**
   $$1 + H^N C^k = 1 + H^{100} C^5 < 2^{1 + 8\cdot 100 + 5\cdot 2{,}929} = 2^{15{,}446} < 2^{65{,}536} \le X \qquad (\text{margin } 50{,}090\text{ bits}).$$
   Hence $P(X, Y) \neq 0$ by Lemma 2.
6. **GCD lower bound $g \ge X^{0.15}$ (eq. (47) / second inequality of eq. (54)):** Since $Y \le A X$ with $A = 2 < 2^3$, we have $C A^{100} < 2^{2{,}929 + 300} = 2^{3{,}229}$ (and even $2^{3{,}029}$ with $A = 2$). From $(X/g)^{100} \le |P(X, Y)| \le C (A X)^{84}$ we get $g^{100} \ge X^{16} / (C A^{100})$. For every $\log_2 X \ge b_0 = 65{,}536$,
   $$(s - \gamma N)\log_2 X = (16 - 0.15\cdot 100)\log_2 X = \log_2 X \ge 65{,}536 > 3{,}229 = c_0 + 3N \qquad (\text{margin } 62{,}307\text{ bits}),$$
   so $16\log_2 X - (c_0 + 3N) > 15\log_2 X$, i.e.\ $g^{100} > X^{15}$ and therefore $g = \gcd(X, Y) \ge X^{0.15}$. $\square$

---

## 4. Standalone Regeneration Script (`regenerate_theorem_g_k7.sh`) and Threshold vs. Range Convention

To make the `< 2^65536` searches and matrix-chain certificates behind **Theorem G** independently regenerable in a single command (starting with `k = 7` or fast single-ratio / `k = 5` checks), the package provides [`regenerate_theorem_g_k7.sh`](./regenerate_theorem_g_k7.sh):

| Invocation | Scope Regenerated | Measured Timing | Notes |
|---|---|---|---|
| `./regenerate_theorem_g_k7.sh --k5 --strict-sha` | All 6 eq. (54) checks + all 7 $k=5$ (`E = 16,800,000`) matrix pairs & chains | **204 s** (1 core) | 14/14 binary SHA-256 hashes match `logs/large-matrices.sha256` |
| `./regenerate_theorem_g_k7.sh --one 5 6 --strict-sha` | All 6 eq. (54) checks + both $k=7$ `< 2^65536` searches (`medium`, `medium_alt`, all 22 ratios) + $k=7$ `6/5` pair & chain (`E = 151,000,000`) | **422 s** (39 s searches + 383 s `6/5` pair/chain) | Exact `medium`/`medium_alt` log match; `6/5` hashes match `logs/large-matrices.sha256` |
| `./regenerate_theorem_g_k7.sh -j 4` | Full $k=7$ suite (`medium`, `medium_alt`, all 22 pairs & chains at `E = 151,000,000`, `forms.py`, `path.py`) | **~2.3 h** (1 core) / **~35 min** (`-j 4`) | Pass `--include-outer` to also rerun `outer` / `outer_alt`; pass `--strict-sha` to enforce exact `logs/large-matrices.sha256` equality |

### Exact Interval Partition and $b_0$ Thresholds vs.\ Final Theorem G Exclusion Ranges

Write $x = 2n + k + 1$ and $X = x/2 = n + (k+1)/2$ (so $X = n+3$ at $k=5$ and $X = n+4$ at $k=7$). In §8.3 and eq. (54), $b_0$ denotes the lower threshold on $\log_2 X$ ($X \ge 2^{b_0}$) at which the gcd-grid inequality (`1 + h N + k c_0 < b_0` and `(s - gamma N) b_0 > c_0 + 3 N`) guarantees $g = \gcd(X, Y) \ge X^\gamma$ and hence $v < 2 X^{1-\gamma}$. Different tools close consecutive bit intervals that abut cleanly (overlapping only at the integer boundary $b_1$) from $n = 1$ up to the final Theorem G endpoint ($n \le 2^{20{,}800{,}000}$ at $k=5$; $n \le 2^{176{,}000{,}000}$ at $k=7$):

#### Length $k = 5$ (quintic, all $7$ ratios, final exclusion $n \le 2^{20{,}800{,}000}$)
| Interval covered | Tool / certificate | Eq. (54) gcd-grid input | Role in Theorem G |
|---|---|---|---|
| $x < 2^{43}$ ($X < 2^{42}$) | Theorem C (`verify/strip.cpp`, `verify/rows.cpp`) | None needed | Direct modular strip elimination |
| $2^{43} \le x < 2^{65{,}537}$ ($2^{42} \le X < 2^{65{,}536}$) | `verify/outer.cpp`, `verify/outer_alt.cpp` (§6.2, eqs. (52)--(53)) | None needed | Direct convergent-box & inverse-dyad search |
| $65{,}536 \le \lfloor\log_2 X\rfloor \le 1{,}999{,}999$ | 81-factor matrix chains `verify/chain.cpp`, `verify/path.py` ($E = 16{,}800{,}000$, eq. (58)) | Row 1 ($b_0 = 65{,}536$, $\gamma = 0.15$) | Intermediate positive unimodular matrix prefixes |
| $2{,}000{,}000 \le \lfloor\log_2 X\rfloor \le 15{,}000{,}000$ | 81-factor matrix chains `verify/chain.cpp`, `verify/path.py` ($E = 16{,}800{,}000$, eq. (58)) | Row 2 ($b_0 = 2{,}000{,}000$, $\gamma = 0.195$) | Intermediate positive unimodular matrix prefixes |
| $15{,}000{,}000 \le \log_2 X < 20{,}800{,}001$ (covers all $n \le 2^{20{,}800{,}000}$) | Two exact integer linear forms `verify/seven.cpp` (`-DQUINTIC`), `verify/forms.py`, `verify/path.py` ($E = 16{,}800{,}000$, $b_1 = 15{,}000{,}000$, $b_2 = 20{,}800{,}000$, eqs. (56)--(57)) | Row 2 ($b_0 = 2{,}000{,}000$, $\gamma = 0.195$, valid for all $\log_2 X \ge 2{,}000{,}000$) | Closes the final top range up to $n \le 2^{20{,}800{,}000}$ |

#### Length $k = 7$ (septic, all $22$ ratios, final exclusion $n \le 2^{176{,}000{,}000}$)
| Interval covered | Tool / certificate | Eq. (54) gcd-grid input | Role in Theorem G |
|---|---|---|---|
| $x < 2^{43}$ ($X < 2^{42}$) | Theorem C (`verify/strip.cpp`, `verify/rows.cpp`) | None needed | Direct modular strip elimination |
| $2^{42} \le X < 2^{65{,}536}$ ($2^{43} \le x < 2^{65{,}537}$) | `verify/medium.cpp`, `verify/medium_alt.cpp` (§6.2, eqs. (52)--(53)) | None needed | Direct convergent-box & inverse-dyad search |
| $65{,}536 \le \lfloor\log_2 X\rfloor \le 499{,}999$ | 109-factor matrix chains `verify/chain.cpp`, `verify/path.py` ($E = 151{,}000{,}000$, eq. (58)) | Row 3 ($b_0 = 65{,}536$, $\gamma = 0.06$) | Intermediate positive unimodular matrix prefixes |
| $500{,}000 \le \lfloor\log_2 X\rfloor \le 133{,}000{,}000$ | 109-factor matrix chains `verify/chain.cpp`, `verify/path.py` ($E = 151{,}000{,}000$, eq. (58)) | Row 4 ($b_0 = 500{,}000$, $\gamma = 0.12$) | Intermediate positive unimodular matrix prefixes |
| $133{,}000{,}000 \le \log_2 X < 176{,}000{,}001$ (covers all $n \le 2^{176{,}000{,}000}$) | Two exact integer linear forms `verify/seven.cpp`, `verify/forms.py`, `verify/path.py` ($E = 151{,}000{,}000$, $b_1 = 133{,}000{,}000$, $b_2 = 176{,}000{,}000$, eqs. (56)--(57)) | Row 5 ($b_0 = 133{,}000{,}000$, $\gamma = 0.1421$, valid for all $\log_2 X \ge 133{,}000{,}000$) | Closes the final top range up to $n \le 2^{176{,}000{,}000}$ |

Because adjacent intervals abut cleanly at $2^{42}$, $2^{65{,}536}$, and $2^{2{,}000{,}000}$ / $2^{500{,}000}$ and overlap at $b_1$, they tile $1 \le n \le 2^{20{,}800{,}000}$ ($k=5$) and $1 \le n \le 2^{176{,}000{,}000}$ ($k=7$) with zero gap.

