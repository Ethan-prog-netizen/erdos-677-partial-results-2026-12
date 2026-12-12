# Ready-to-Paste EPAD Submission — Erdős #677 Partial Results (Astra 6.3 / Perplexity Computer)

**Target URL:** https://erdosproblemaday.com/submit

## Antigravity GitHub Upload Commands

```bash
rm -rf /tmp/ep677_repo && mkdir -p /tmp/ep677_repo
unzip -oq erdos677_astra_partial_results_v1_audited.zip -d /tmp/ep677_repo
cd /tmp/ep677_repo/ep677 && sha256sum -c SHA256SUMS | grep -vc ": OK"

cd /tmp/ep677_repo
git init -b main && git add -A
git commit -qm "Erdos #677 partial results (Theorems A-H, k=7 to 2^176M, 28 Lean 4.14.0 theorems)"
gh repo create Ethan-prog-netizen/erdos-677-partial-results-2026-12 --public --source=. --remote=origin --push
git tag v1.0 && git push -q origin v1.0
gh release create v1.0 \
  erdos677_astra_partial_results_v1_audited.zip \
  Erdos_677_Partial_Results.pdf \
  -R Ethan-prog-netizen/erdos-677-partial-results-2026-12 \
  --title "Erdos #677 Partial Results v1.0 (Theorems A-H, k=7 to 2^176M, Lean 4)" \
  --notes "Explicit partial results on Erdos Problem #677 (general problem remains open): Wall 1 rough-integer exclusion (log k >= 80,000 for m <= k^7.29), Wall 2B finite-k bands (k <= 55,711 to k^(17/4)), Wall 3 coprime-grid & two-sided gcd bounds, k=7 exclusion to n <= 2^176,000,000 (unrestricted m), k=5 independent nonic class-number-1 & 62/62 lattice audit, and 28 Lean 4.14.0 theorems replayed by Lean4Lean. 135/135 SHA-256 checksums verified."
```

## Form Fields

- **Erdős problem number:** `677`
- **What is this?:** `A verified partial result (a case, a bound, an exact value)`
- **Links (one per line):**
  - `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12/releases/tag/v1.0`
  - `https://github.com/Ethan-prog-netizen/erdos-677-partial-results-2026-12`
- **Your name (optional):** `Ethan Cheung Wang`
- **Email:** `cheungethan59@gmail.com`
- **Publish consent:** Checked (`Yes`)

### The write-up, or the gist

Partial unconditional results and computational certificates for Erdos Problem #677 (the general problem remains open; full 49-page manuscript Erdos_677_Partial_Results.pdf and 135-file verification archive attached on the release).

Main results:
- Wall 1 (Theorems A-B): Rough-integer exclusion through m <= k^7.29 for log k >= 80,000 (and m <= k^6 for log k >= 22,000), plus explicit Vinogradov-Korobov refinement.
- Wall 2B (Theorems C-E): Finite-k exclusions using published prime-gap tables: 5 <= k <= 46 to 2^43; 47 <= k <= 513 to 5k^4; 5 <= k <= 55,711 to k^(17/4); and 5 <= k <= 2,533,310 to k^3.41.
- Wall 3 (Theorems F, H): Explicit full coprime grid for n >= k^(2k^4), two-sided gcd control at n >= k^(10k^4), and Evertse-Ferretti finiteness count (no general contradiction yet).
- Fixed-k exclusions (Theorem G): Computer-assisted exclusion for k = 7 through n <= 2^176,000,000 (unrestricted m), k = 5 through n <= 2^20,800,000, and k = 6, 8, 9, 10 through n <= 2^65537.
- Section 7 independent k = 5 audit: Unconditional nonic class-number-1 check (15,425 prime ideals, no GRH) and 62/62 FLINT/PARI real-period lattice match.
- Lean 4.14.0 (Grid.lean): 28 theorems checked with standard axioms only and independently replayed by Lean4Lean.

Note on reproducibility: 135/135 SHA-256 checksums and all three audit modes — `--quick` (including python-flint `verify/audit.py`, `verify/nonic.py`, `verify/compare_periods.py`, PARI/GP `verify/cross.gp`, `verify/logs.py`, and 5 GP lattice checks), `--lean` (Lean 4.14.0 clean build of `Grid.lean`, 28 declarations, standard axioms only), and `--smoke` (C++20 builds, fresh strip/row runs for k=5,6,7,25, two prime-gap sieves to 47^4, and fresh quintic k=5 ratio 4/3 matrix pair & chain matching archived SHA-256) — pass cleanly from extraction. Full multi-hour C++ search batches (`--search`, `--forms`) and full-precision `--periods`/`--nonic` regenerations are bundled with source and original logs for independent re-execution.

### Which AI did what (model and version), and what you checked yourself

- Perplexity Computer / Astra 6.3: Derived Theorems A-H, ran the C++ fixed-k searches, FLINT/PARI audits, and Lean 4.14.0 + Lean4Lean proofs, and packaged the 49-page PDF, LaTeX source, and 135-file verification archive.
- Gemini (Google): Independently verified 135/135 SHA-256 checksums and executed verify/cross.gp (PARI/GP) and verify/logs.py live (100% pass); did not re-run verify/audit.py or verify/nonic.py (requires python-flint) or the heavy C++ search batches.
- Antigravity: Independently verified 135/135 SHA-256 checksums, ran `./run_audit.sh --quick` (21.8 s, including `python-flint` `audit.py`/`nonic.py`/`compare_periods.py` and PARI/GP lattice checks), `./run_audit.sh --lean` (14.9 s, Lean 4.14.0 `Grid.lean`, 28 theorems, standard axioms only), and `./run_audit.sh --smoke` (46.4 s, C++20 builds + strip/gap/quintic-4/3 regeneration), and published the public GitHub repository and v1.0 release. Did not re-run full `--search`/`--forms`/`--periods` or referee the 49-page PDF prose line by line.
- Human author (Ethan Cheung Wang): Prompted and directed the research, reviewed the honest partial-result scope, and authorized public submission.
