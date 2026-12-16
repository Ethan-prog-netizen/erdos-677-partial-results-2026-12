# Ready-to-Paste EPAD Submission — Erdős #677 Partial Results (`v1.4`, responds to `vkp9dq`)

**Target URL:** https://erdosproblemaday.com/submit

## Form Fields

- **Erdős problem number:** `677`
- **What is this?:** `A verified partial result (a case, a bound, an exact value)`
- **Links (one per line):**
  - `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12/releases/tag/v1.4`
  - `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12`
- **Your name (optional):** `Ethan Cheung Wang`
- **Email:** `cheungethan59@gmail.com`
- **Publish consent:** Checked (`Yes`)

### The write-up, or the gist

Partial unconditional results and computational certificates for Erdos Problem #677 (superseding `vkp9dq`; the general problem remains open; all files live in `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12/releases/tag/v1.4`, specifically `ep677/Erdos_677_Partial_Results.pdf`, `ep677/THEOREM_G_GCD_GRID_NOTE.md`, `ep677/verify/verify_eq54_gcd_grid.py`, and `ep677/regenerate_theorem_g_k7.sh`).

Main results:
- Wall 1 (Theorems A-B): Rough-integer exclusion through m <= k^7.29 for log k >= 80,000 (and m <= k^6 for log k >= 22,000), plus explicit Vinogradov-Korobov refinement.
- Wall 2B (Theorems C-E): Finite-k exclusions using published prime-gap tables: 5 <= k <= 46 to 2^43; 47 <= k <= 513 to 5k^4; 5 <= k <= 55,711 to k^(17/4); and 5 <= k <= 2,533,310 to k^3.41.
- Wall 3 (Theorems F, H): Explicit full coprime grid for n >= k^(2k^4), two-sided gcd control at n >= k^(10k^4), and Evertse-Ferretti finiteness count (no general contradiction yet).
- Fixed-k exclusions (Theorem G): Computer-assisted exclusion for k = 7 through n <= 2^{176,000,000} and k = 5 through n <= 2^{20,800,000} (unrestricted m), plus k = 6, 8, 9, 10 through x = 2n+k+1 < 2^{65,537}. Writing X = x/2 = n + (k+1)/2, the adjacent intervals abut cleanly at 2^{42}, 2^{65,536}, and 2^{2,000,000}/2^{500,000} and overlap at b_1, tiling both ranges with zero gap:
  * k = 5 (7 ratios, E = 16,800,000): x < 2^{43} (X < 2^{42}) by Theorem C (`strip`, `rows`); 2^{43} <= x < 2^{65,537} (2^{42} <= X < 2^{65,536}) by convergent-box searches `outer` & `outer_alt`; 65,536 <= floor(log_2 X) <= 1,999,999 by 81-factor matrix chains `chain.cpp`/`path.py` with eq. (54) row 1 (b_0 = 65,536, gamma = 0.15); 2,000,000 <= floor(log_2 X) <= 15,000,000 by `chain.cpp`/`path.py` with eq. (54) row 2 (b_0 = 2,000,000, gamma = 0.195); and 15,000,000 <= log_2 X < 20,800,001 (covering all n <= 2^{20,800,000}) by two exact linear forms `forms.py`/`path.py` with eq. (54) row 2 (gamma = 0.195).
  * k = 7 (22 ratios, E = 151,000,000): x < 2^{43} (X < 2^{42}) by Theorem C (`strip`, `rows`); 2^{42} <= X < 2^{65,536} by convergent-box searches `medium` & `medium_alt`; 65,536 <= floor(log_2 X) <= 499,999 by 109-factor matrix chains `chain.cpp`/`path.py` with eq. (54) row 3 (b_0 = 65,536, gamma = 0.06); 500,000 <= floor(log_2 X) <= 133,000,000 by `chain.cpp`/`path.py` with eq. (54) row 4 (b_0 = 500,000, gamma = 0.12); and 133,000,000 <= log_2 X < 176,000,001 (covering all n <= 2^{176,000,000}) by two exact linear forms `forms.py`/`path.py` with eq. (54) row 5 (b_0 = 133,000,000, gamma = 0.1421).
- Section 7 independent k = 5 audit: Unconditional nonic class-number-1 check (15,425 prime ideals, no GRH) and 62/62 FLINT/PARI real-period lattice match.
- Lean 4.14.0 (`lean/Grid.lean`): 28 theorems checked with standard axioms only and independently replayed by Lean4Lean.

Updates in Release `v1.4` (responding directly to `vkp9dq`):
1. Corrected the interval-tiling sentence in `ep677/THEOREM_G_GCD_GRID_NOTE.md` and `EPAD_SUBMISSION_READY.md` to state that adjacent intervals abut cleanly (overlapping only at `b_1`).
2. Added **Section 3.1** to `ep677/THEOREM_G_GCD_GRID_NOTE.md`: a complete hand-worked numerical derivation of the `g >= X^gamma` step and eqs. (45)–(47) at Row 1 (`k = 5, l = 1, N = 100, s = 16, b_0 = 65,536, gamma = 0.15`: `H <= 130 < 2^8`, `m_0 = 4860`, `r_0 = 4845`, `Delta = 15`, `d_0 = 9*4845/15 = 2907`, `c_0 = 2929`, `1+800+5*2929 = 15446 < 65536`, `(16-15)*65536 > 3229 => g >= X^{0.15}`).

### Which AI did what (model and version), and what you checked yourself

- Perplexity Computer / Astra 6.3: Derived Theorems A-H, ran the initial C++ fixed-k searches, FLINT/PARI audits, and Lean 4.14.0 + Lean4Lean proofs, and packaged the 49-page PDF, LaTeX source, and verification archive.
- Gemini / Antigravity: Independently verified `SHA256SUMS` and executed `./run_audit.sh --quick`, `./run_audit.sh --lean`, and `./run_audit.sh --smoke`; authored and verified `verify/verify_eq54_gcd_grid.py` (6/6 exact integer checks), `THEOREM_G_GCD_GRID_NOTE.md` (including the `v1.4` Section 3.1 hand-worked eqs. (45)–(47) derivation and abut wording fix), and `regenerate_theorem_g_k7.sh`; and published Release `v1.4`.
- Human author (Ethan Cheung Wang): Prompted and directed the research, reviewed the honest partial-result scope, and authorized public submission.
