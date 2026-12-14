# Erdős problem 677: verification archive

This is a partial-results package, not an unconditional solution. Start with `EPAD_SUBMISSION_TEXT.md` for the scope and the wall table, then read the PDF or build it from `Erdos_677_Partial_Results.tex`. The package includes the programs and hashes for regenerating the large matrices rather than shipping four GiB of temporary files or machine-specific executables.

## First run

From the unpacked directory, use a 64-bit Linux system with Bash, GNU coreutils, gzip, diff, awk, Python, PARI/GP and the Python modules listed below. No Lean, C++ compiler or network is needed for the default audit once those dependencies are present.

```bash
sha256sum -c --strict --quiet SHA256SUMS
./run_audit.sh
```

If a ZIP extractor removed the execute bit, use `bash run_audit.sh`. A successful default run ends with `PASS: --quick` followed by a scope note. It reads the stored long-search transcripts. It does not recreate the long searches. A failing check gives a nonzero exit; never use a last-line string alone to judge success.

The default run checks every file listed in the manifest, the exact and interval endpoint tests, both strip logs, both compressed gap lists, all recorded ratio sets, bit lengths and matrix hash records, both Lean transcripts, all 15,425 nonic witnesses, and all full-size lattice pairs. It also does fresh 256-bit reference integrations and runs GP lattice calculations on the five stored independent matrices. The supplied GP routines print some conclusions specific to the reference paper. Their output is not a local proof of the height or descent hypotheses behind those conclusions.

## Reproduction modes

Use one mode per invocation. Each mode first verifies the manifest and uses a private directory under `TMPDIR` (default `/tmp`). Only this new temporary directory is removed at exit. To keep a fresh run transcript, use a path outside the archive and enable `set -o pipefail` before piping to `tee`.

| Command | Work actually done |
|---|---|
| `./run_audit.sh --quick` | Default checks described above. |
| `./run_audit.sh --smoke` | Compiles all C++ variants. Recomputes both complete strips at 5, 6, 7, 25; compares two smaller gap lists through \(47^4\); regenerates and independently verifies the full quintic \(4/3\) pair and chain. |
| `./run_audit.sh --search` | Two C++ strip enumerations for 5 through 46, two prime-gap algorithms at both parameter pairs, and all direct/inverse intermediate ranges for lengths 5 through 10. Checks the newly generated rows and gap lists against the archive. |
| `./run_audit.sh --forms` | All seven quintic and 22 septic matrix pairs and positive chains, one ratio at a time. Independent Python checkers verify the mathematics, then SHA-256 checks byte identity with the originals. |
| `./regenerate_theorem_g_k7.sh` | Standalone Theorem G regenerator for \(k=7\): checks all 6 eq. (54) gcd-grid inequalities, reruns both independent \(< 2^{65536}\) searches (`medium`, `medium_alt`, ~39 s), and regenerates + certifies all 22 matrix pairs & chains at \(E=151{,}000{,}000\) (supports `-j N`, `--one a b` [422 s for `5 6`], `--k5` [204 s], `--strict-sha`). |
| `./run_audit.sh --nonic` | Regenerates the principal-ideal witnesses in GP and checks them with integer polynomial arithmetic. Valid generators need not be unique. |
| `./run_audit.sh --periods` | Integrates all five period/logarithm systems from scratch with the residual method, checks exact FLINT Gram determinants, compares every floor against the recorded reference matrices and runs GP on the fresh matrices. |
| `./run_audit.sh --reference` | Runs only the selected original Julsgaard GP and Python verifiers included here, with full-size integrations and the original finite centered checks. It does not run the complete \(4/3\) descent, the global length-six proof or the external length-seven continued fraction search. |
| `./run_audit.sh --lean` | Clean Lake build and direct Lean check with the axiom whitelist. |
| `./run_audit.sh --lean-replay` | Also runs the independent Lean4Lean checker on `Grid`. Requires `LEAN4LEAN` as described below. |
| `./run_audit.sh --pdf` | Three pdfLaTeX passes and a qpdf check for 49 pages. The newly built PDF is temporary, not expected to be byte-identical. |
| `./run_audit.sh --full` | Runs the substantive modes in sequence, including clean Lean replay and PDF build. Requires every dependency. This is a long computation: see the measured per-process times in the summary, not an estimate. |

The original full-size work was run in separate batches, not as one invocation of the final `--full` driver. The folder `logs/driver/` contains six separate pre-packaging tests of the wrapper: quick, smoke, Lean replay, PDF, periods and nonic. The manifest and PDF in those early tests predate the final editorial changes and the addition of the driver transcripts. The stored runs do not attest to their own hashes. Review the other files in `logs/` for the research computations. Repeated runs can have different timings, basis choices or build messages.

## Environment

The recorded machine was Ubuntu 26.04.1, x86-64. Set `PYTHON` and `CXX` to executable paths if the defaults `python3` and `g++` do not select the intended versions. Do not disable assertions. The code is intended for public mathematical data only.

- **Python:** CPython 3.14.8, mpmath 1.3.0, SymPy 1.14.0, python-flint 0.9.0 with FLINT 3.6.0; gmpy2 2.3.2 was installed. In an isolated Python environment, `python3 -m pip install -r requirements.txt` installs the pinned Python modules. The Python module is imported as `flint`.
- **PARI/GP:** 2.17.3, 64-bit with GMP 6.3.0. The driver uses enlarged GP stacks for the reference checks and treats unexpected stderr diagnostics as failures. Our inputs and the included reference scripts set `recover=0`.
- **C++:** g++ 15.2.0, `-std=c++20 -O3 -UNDEBUG`, GMP and GMPXX 6.3.0, primesieve 12.12 with headers. On Debian-family systems the development packages are commonly named `libgmp-dev` and `libprimesieve-dev`. The code assumes 64-bit unsigned long and GNU 128-bit integers.
- **Matrix generation:** `seven.cpp` and `chain.cpp` use private 64-bit GMP half-gcd interfaces to propose witnesses. Use the recorded GMP version and architecture; private symbols or layouts can differ on other systems. A different build can generate different valid witnesses or fail a hash check. Neither `forms.py` nor `path.py` relies on these private calls. They perform their own read, determinant, residual, product and interval checks. Both routes ultimately use multiprecision arithmetic; they are different algorithms, not disjoint hardware trust bases.
- **Resources:** The largest recorded individual peak in the matrix checks was 777,096 KiB. Allow working space for a compiler, the Python environment and temporary files. The driver keeps at most one large pair and its path at once, not all ratios at once. The 58 raw files for all 29 ratios totaled 4,299,550,669 bytes.
- **Typesetting:** pdfTeX 3.141592653-2.6-1.40.28 (TeX Live 2025/Debian), qpdf 12.3.2. The TeX source uses Latin Modern, Palatino, common AMS, layout and cross-reference packages, with no external figures. For a permanent copy, run `pdflatex -halt-on-error Erdos_677_Partial_Results.tex` three times in a working copy.

### Lean

Install Lean 4.14.0 (commit `410fab728470`, Lake 5.0.0). The proof file imports only `Init`. From `lean/`, the non-replay commands are `lake build` and `lean -t0 Grid.lean`. The final statement `EP677.necessary` is a necessary condition, not the conjecture. There are 28 named theorems with individual axiom reports.

For the second checker, build [Lean4Lean](https://github.com/digama0/lean4lean) at `9787817957f50eafb47702f4d23a482f2d6783c2` in a separate directory. This snapshot originally targets 4.16.0. The two version references were changed to 4.14.0, with no edits to checker sources; `lake update` then selected [Batteries](https://github.com/leanprover-community/batteries) revision `8d6c853f11a5172efa0e96b9f2be1a83d861cdd9`. In a fresh checkout of that revision of Lean4Lean:

```bash
sed -i 's/v4\.16\.0/v4.14.0/g' lakefile.lean lean-toolchain
lake update
lake build lean4lean
export LEAN4LEAN="$PWD/.lake/build/bin/lean4lean"
```

Return to the archive directory and run `./run_audit.sh --lean-replay`. The independent command inside a clean proof directory is `lake env "$LEAN4LEAN" --verbose Grid`. The archive does not ship a platform-specific native checker. Initial installation and dependency resolution can require the network.

## Evidence map

| Manuscript | Inputs, programs and evidence |
|---|---|
| §§1 to 3 and §8 | `verify/audit.py`, `verify/cross.gp`, `logs/audit.log`, `logs/cross.log`. Interval checks use 100 decimal digits; the distinct 120-digit GP checks are not interval arithmetic. The finite examples are not a proof of the analytic lemmas. |
| §4, strips | `verify/strip.cpp`, `verify/rows.cpp`, `logs/strip.log`, `logs/rows.log`, `logs/counts.log`. Start and end are inclusive lengths. Column definitions are the headers. Each recorded log concatenates the 5 to 42 and 43 to 46 runs. |
| §4, gaps | `verify/gapcover.cpp`, `verify/gapanchors.cpp`, `logs/{gapcover,gapanchors,cover-large,anchors-large}.log`, `logs/gaps-*.txt.gz`. A decompressed line contains the consecutive primes and the minimum length \(K\). Both lists were produced twice and matched. `verify/gaps.csv` is the separate published record table from gap 52 onward, not the locally regenerated list. |
| §5 and §6 | `verify/medium*.cpp` at seven; `verify/outer*.cpp` at 5, 6, 8, 9, 10. The corresponding logs include every ratio. `seven.cpp` and `chain.cpp` build the witnesses; `forms.py` and `path.py` check them. At five both C++ programs use `-DQUINTIC`. |
| §6, matrix evidence | `logs/five.log`; `logs/run-{1,2}.log` and `logs/check{1,2,3,4}.log`; `logs/{chain1,path1,dual-0,dual-1,path-replay}.log`. `logs/large-matrices.sha256` contains 58 hashes of the regenerated intermediate files, not files missing from `SHA256SUMS`. In this sub-manifest the initial directory is the degree. |
| §7, nonic | `verify/nonic.gp`, `verify/nonic.py`, `logs/nonic.witness`, `logs/nonic-{gp,check}.log`. Each line gives the rational prime, residue degree and nine numerator coefficients; the common denominator is 40912. The last line records the count and maximum absolute coefficient. |
| §7, periods | `verify/periods.py`, `verify/compare_periods.py`, `logs/j5/`. Names ending `-real.gp` are the independent matrices; `NAME.gp` is the stored reference output. `-ind.log` and `strict.log` record residual-method runs, `-alt-gp.log` and `-lll.log` the GP checks, `prefix.log` the 256-bit comparisons, `full.log` the all-digit comparisons, `heights.log` the selected original-code replay only. |
| §9 | `lean/Grid.lean`, `logs/lean.log`, `logs/lean4lean.log`, `logs/checkbuild.log`. `verify/logs.py` checks coverage of recorded ratios, counts, digests, axiom sets and replay names. `logs/transcripts.txt` records that audit. |

### Reproducing one large ratio

For the first quintic example, using \(a=3,b=4\) and the convention \(R=b/a\), the following is the essential sequence. Run from the package root with an empty output directory. Substitute the values printed by `python3 -B verify/forms.py --list --five` to cover all quintic ratios.

```bash
set -euo pipefail
out=$(mktemp -d)
for f in seven chain; do
  g++ -O3 -std=c++20 -UNDEBUG -DQUINTIC "verify/$f.cpp" -o "$out/$f" -lgmpxx -lgmp
done
"$out/seven" 3 4 16800000 "$out/pair.bin"
python3 -B verify/forms.py "$out/pair.bin" --one 3 4 16800000 --five
"$out/chain" 3 4 "$out/pair.bin" "$out/path.bin"
python3 -B verify/path.py 3 4 "$out/pair.bin" "$out/path.bin" --five
sha256sum "$out/pair.bin" "$out/path.bin"
```

For degree seven omit `-DQUINTIC` and both `--five` flags, set the exponent to 151000000 and use the 22 pairs from `python3 -B verify/forms.py --list`. The endpoint proof needs both programs: checking only a terminal matrix would leave the intermediate interval unproved.

## Provenance and limits

The files under `vendor/julsgaard/` are an unmodified subset of [Thomas Julsgaard's verification code](https://github.com/T-Julsgaard/Erdos677) from `src/verification/` at commit `a81ae3e2cba9c05200dad6be2e576f235a57fd03`, with its MIT license. The corresponding [preprint](https://doi.org/10.6084/m9.figshare.35163202) and the [EPAD review](https://erdosproblemaday.com/submission/63rdn6) distinguish the mathematical argument from replay of individual scripts. The original integrations and the new path algorithm both use python-flint for ball arithmetic.

The external prime-gap input is [Oliveira e Silva, Herzog and Pardi, Table 8, p. 2050](https://www.ams.org/journals/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf). The local tests check the stated jumps, not the entire range of that publication. Neither the optional hypothesis in §6.6 nor a global height bound from abelian logarithms is used for the new finite exclusions. The SHA-256 manifest authenticates a comparison with these files, not the mathematical conclusions, authorship or an external timestamp. No submission was made.
