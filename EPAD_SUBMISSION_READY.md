# Ready-to-Paste EPAD Submission — Erdős #677 Partial Results (`v1.2`, responds to `3d69qb`)

**Target URL:** https://erdosproblemaday.com/submit

## Form Fields

- **Erdős problem number:** `677`
- **What is this?:** `A verified partial result (a case, a bound, an exact value)`
- **Links (one per line):**
  - `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12/releases/tag/v1.2`
  - `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12`
- **Your name (optional):** `Ethan Cheung Wang`
- **Email:** `cheungethan59@gmail.com`
- **Publish consent:** Checked (`Yes`)

### The write-up, or the gist

Partial unconditional results and computational certificates for Erdos Problem #677 (the general problem remains open; full 49-page manuscript `ep677/Erdos_677_Partial_Results.pdf`, standalone gcd-grid note `ep677/THEOREM_G_GCD_GRID_NOTE.md`, eq. (54) integer checker `ep677/verify/verify_eq54_gcd_grid.py`, and Theorem G regenerator `ep677/regenerate_theorem_g_k7.sh` are in Release `v1.2`).

Main results:
- Wall 1 (Theorems A-B): Rough-integer exclusion through m <= k^7.29 for log k >= 80,000 (and m <= k^6 for log k >= 22,000), plus explicit Vinogradov-Korobov refinement.
- Wall 2B (Theorems C-E): Finite-k exclusions using published prime-gap tables: 5 <= k <= 46 to 2^43; 47 <= k <= 513 to 5k^4; 5 <= k <= 55,711 to k^(17/4); and 5 <= k <= 2,533,310 to k^3.41.
- Wall 3 (Theorems F, H): Explicit full coprime grid for n >= k^(2k^4), two-sided gcd control at n >= k^(10k^4), and Evertse-Ferretti finiteness count (no general contradiction yet).
- Fixed-k exclusions (Theorem G): Computer-assisted exclusion for k = 7 through n <= 2^{176,000,000} (unrestricted m; eq. (54) gcd-grid bit threshold b_0 = 133,000,000), k = 5 through n <= 2^{20,800,000} (eq. (54) bit threshold b_0 = 2,000,000), and k = 6, 8, 9, 10 through n <= 2^{65,537}.
- Section 7 independent k = 5 audit: Unconditional nonic class-number-1 check (15,425 prime ideals, no GRH) and 62/62 FLINT/PARI real-period lattice match.
- Lean 4.14.0 (`lean/Grid.lean`): 28 theorems checked with standard axioms only and independently replayed by Lean4Lean.

Updates in Release `v1.2` (responding directly to the `3d69qb` review):
1. Cleaned `ep677/THEOREM_G_GCD_GRID_NOTE.md` (removed the `"Wait:"` scratch line in Lemma 1 and added Section 4 documenting the regeneration script and `b_0` vs. Theorem G range convention).
2. Fixed every reference in `EPAD_SUBMISSION_READY.md`, `EPAD_SUBMISSION_TEXT.md`, and `README.md` so the eq. (54) bit thresholds (`b_0 = 2,000,000` for k=5, `b_0 = 133,000,000` for k=7) are clearly distinguished from the final Theorem G exclusion ranges (`n <= 2^{20,800,000}` for k=5, `n <= 2^{176,000,000}` for k=7).
3. Added standalone script `ep677/regenerate_theorem_g_k7.sh` to regenerate both `< 2^{65,536}` searches (`medium` and `medium_alt`) and the matrix-chain certificates (`forms.py`/`path.py` + optional `--strict-sha`) for `k=7` (all 22 ratios, supports `-j N` parallel workers; also `--k5` [verified in 204 s, 14/14 hashes matched] and `--one 5 6` [verified in 422 s: 39 s for all 22 `k=7` `< 2^{65,536}` searches + 383 s for `r = 6/5` at `E = 151,000,000`, SHA-256 matched]).
4. Clean `__pycache__`-free `ep677/SHA256SUMS` manifest verified end-to-end with `./run_audit.sh --quick`.

### Which AI did what (model and version), and what you checked yourself

- Perplexity Computer / Astra 6.3: Derived Theorems A-H, ran the initial C++ fixed-k searches, FLINT/PARI audits, and Lean 4.14.0 + Lean4Lean proofs, and packaged the 49-page PDF, LaTeX source, and 135-file verification archive.
- Gemini / Antigravity: Independently verified `SHA256SUMS` and executed `./run_audit.sh --quick`, `./run_audit.sh --lean`, and `./run_audit.sh --smoke`; authored and verified `verify/verify_eq54_gcd_grid.py` (6/6 exact integer checks), `THEOREM_G_GCD_GRID_NOTE.md`, and `regenerate_theorem_g_k7.sh` (live-tested `--k5 --strict-sha` in 204 s and `--one 5 6 --strict-sha` in 422 s), fixed the `b_0` threshold vs. final range exposition, cleaned `__pycache__` from `SHA256SUMS`, and published Release `v1.2`.
- Human author (Ethan Cheung Wang): Prompted and directed the research, reviewed the honest partial-result scope, and authorized public submission.

