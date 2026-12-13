#!/usr/bin/env bash
# Run against the included research note and transcripts. Never writes
# to the evidence directory. No automatic installations or network steps.
set -Eeuo pipefail
export LC_ALL=C.UTF-8 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cd -- "$(dirname -- "$0")"
root=$PWD
ref="$root/vendor/julsgaard"
py=("${PYTHON:-python3}" -B)
compiler=${CXX:-g++}
ratios=(two three_halves four six twelve)
mode=${1:---quick}
if (( $# > 1 )); then echo "One mode per invocation" >&2; exit 2; fi
case "$mode" in
    --quick|--smoke|--lean|--lean-replay|--search|--forms|--nonic|--periods|--reference|--pdf|--full) ;;
    *) echo "See README.md for --quick, --smoke, --lean, --lean-replay, --search, --forms, --nonic, --periods, --reference, --pdf or --full." >&2; exit 2 ;;
esac
tmp=$(mktemp -d "${TMPDIR:-/tmp}/ep677.XXXXXXXX")
tmp=$(cd "$tmp" && pwd -P)
trap 'rm -rf -- "$tmp"' EXIT
section() { printf '\n== %s ==\n' "$*"; }
die() { echo "$*" >&2; exit 1; }
section "Archive integrity"
sha256sum -c --strict --quiet SHA256SUMS
echo "All file hashes match"

gp_run() {
    # Vendor files and our own GP scripts set recover=0. Also reject
    # diagnostics independently of exit status; allow only stack notices.
    local err
    err=$(mktemp "$tmp/gp-err.XXXXXX")
    if ! gp -q -f "$@" </dev/null 2>"$err"; then
        cat "$err" >&2; return 1
    fi
    if grep -Ev '^[[:space:]]*(\*\*\*[[:space:]]+Warning: new stack size = .*)?$' "$err" >&2; then
        echo "Unexpected GP diagnostic" >&2; return 1
    fi
}
gp_lattice() {
    local file=$1 name=$2
    (cd "$ref" && gp_run -s 300000000 "$file" "cusp_bounds/verify_677_ratio_${name}_lattice.gp") |
        tee "$tmp/$name-lattice.out"
    diff -u <(sed '/^wall /d' "logs/j5/$name-alt-gp.log") "$tmp/$name-lattice.out"
}
quick() {
    section "Endpoint inequalities, reduction samples, recorded-run checks"
    "${py[@]}" verify/audit.py
    "${py[@]}" verify/audit.py logs/strip.log logs/rows.log
    "${py[@]}" verify/verify_eq54_gcd_grid.py
    gp_run verify/cross.gp | tee "$tmp/cross"
    grep -qx 'PASS' "$tmp/cross"
    "${py[@]}" verify/logs.py
    section "All nonic generators; full matrix comparisons and 256-bit direct integrations"
    "${py[@]}" verify/nonic.py logs/nonic.witness
    "${py[@]}" verify/compare_periods.py --full logs/j5
    "${py[@]}" verify/compare_periods.py
    section "Exact GP lattice calculations from the stored independent matrices"
    for name in "${ratios[@]}"; do gp_lattice "$root/logs/j5/$name-real.gp" "$name"; done
    echo "Quick checks do not regenerate the long searches, full-precision integrals or Lean build."
}
lean_check() {
    section "Lean 4.14.0, clean build and axiom whitelist"
    local extra=()
    if [[ "$1" == replay ]]; then
        [[ -n "${LEAN4LEAN:-}" && "$LEAN4LEAN" == /* && -x "$LEAN4LEAN" ]] ||
            die "Set LEAN4LEAN to the absolute executable path as described in README.md"
    fi
    mkdir -p "$tmp/proof"
    cp lean/{Grid.lean,lake-manifest.json,lakefile.toml,lean-toolchain} "$tmp/proof/"
    (cd "$tmp/proof"
        lean --version | tee "$tmp/lean.version"
        grep -q 'version 4\.14\.0,' "$tmp/lean.version"
        lake build
        lean -t0 Grid.lean | tee "$tmp/lean.out"
        if [[ "$1" == replay ]]; then
            lake env "$LEAN4LEAN" --verbose Grid 2>&1 | tee "$tmp/replay.out"
        fi)
    if [[ "$1" == replay ]]; then extra=(--replay "$tmp/replay.out"); fi
    "${py[@]}" verify/logs.py --lean-only "$tmp/lean.out" "${extra[@]}"
}
build() {
    local name=$1 out=$2
    shift 2
    "$compiler" -std=c++20 -O3 -UNDEBUG "verify/$name.cpp" -o "$tmp/$out" "$@" -lgmpxx -lgmp
}
make_search() {
    section "Compile strip, gap and convergent-window enumerators"
    for src in strip rows gapanchors medium medium_alt outer outer_alt; do build "$src" "$src"; done
    build gapcover gapcover -lprimesieve
}
search_all() {
    make_search
    for src in strip rows; do
        section "$src lengths 5 through 46"
        { "$tmp/$src" 5 42; "$tmp/$src" 43 46; } | tee "$tmp/$src.log"
        diff -u <(sed '/^runtime=/d' "logs/$src.log") "$tmp/$src.log"
    done
    "${py[@]}" verify/audit.py "$tmp/strip.log" "$tmp/rows.log"
    for c in 1 5; do
        if [[ "$c" == 1 ]]; then
            top=463; first=gapcover; second=gapanchors
        else
            top=513; first=cover-large; second=anchors-large
        fi
        section "Gap sieve c=$c top=$top"
        "$tmp/gapcover" "$c" "$top" "$tmp/g1" | tee "$tmp/A"
        "$tmp/gapanchors" "$c" "$top" "$tmp/g2" | tee "$tmp/B"
        diff -u <(sed '/^wall /d' "logs/$first.log") "$tmp/A"
        diff -u <(sed '/^wall /d' "logs/$second.log") "$tmp/B"
        cmp "$tmp/g1" "$tmp/g2"
        gzip -dc "logs/gaps-$c-$top.txt.gz" | cmp "$tmp/g1" -
    done
    for src in medium medium_alt outer outer_alt; do
        section "$src convergent windows"
        "$tmp/$src" | tee "$tmp/$src.log"
        diff -u <(sed '/^wall /d' "logs/$src.log") "$tmp/$src.log"
    done
}
make_forms() {
    section "Compile degree-five and degree-seven matrix generators"
    mkdir -p "$tmp/5" "$tmp/7"
    for src in seven chain; do
        build "$src" "5/$src" -DQUINTIC
        build "$src" "7/$src"
    done
}
one_form() {
    local k=$1 a=$2 b=$3 E=151000000 flag=()
    local pair="$k/pair-$a-$b.bin" path="$k/path-$a-$b.bin"
    if [[ "$k" == 5 ]]; then E=16800000; flag=(--five); fi
    section "k=$k ratio $b/$a"
    "$tmp/$k/seven" "$a" "$b" "$E" "$tmp/$pair"
    "${py[@]}" verify/forms.py "$tmp/$pair" --one "$a" "$b" "$E" "${flag[@]}"
    "$tmp/$k/chain" "$a" "$b" "$tmp/$pair" "$tmp/$path"
    "${py[@]}" verify/path.py "$a" "$b" "$tmp/$pair" "$tmp/$path" "${flag[@]}"
    awk -v p="$pair" -v q="$path" '$2==p || $2==q {print; ++n} END {if(n!=2)exit 1}' \
        logs/large-matrices.sha256 > "$tmp/pair.sums"
    (cd "$tmp" && sha256sum -c --strict pair.sums)
    rm -- "$tmp/$pair" "$tmp/$path"
}
forms_all() {
    make_forms
    for k in 5 7; do
        flag=(); count=22
        if [[ "$k" == 5 ]]; then flag=(--five); count=7; fi
        "${py[@]}" verify/forms.py --list "${flag[@]}" > "$tmp/ratios"
        [[ $(wc -l < "$tmp/ratios") == "$count" ]]
        while read -r a b; do one_form "$k" "$a" "$b"; done < "$tmp/ratios"
    done
}
smoke() {
    make_search
    for src in strip rows; do
        { "$tmp/$src" 5 7; "$tmp/$src" 25 25; } | tee "$tmp/$src.smoke"
        diff -u <(awk '$1==5 || $1==6 || $1==7 || $1==25' "logs/$src.log") \
            <(grep -E '^[0-9]' "$tmp/$src.smoke")
    done
    for src in gapcover gapanchors; do "$tmp/$src" 1 47 "$tmp/$src.list"; done
    cmp "$tmp/gapcover.list" "$tmp/gapanchors.list"
    make_forms
    one_form 5 3 4
}
nonic() {
    section "Generate and check a fresh nonic certificate"
    gp_run -s 128000000 verify/nonic.gp > "$tmp/nonic.witness"
    grep -q '^PASS 15425 ' "$tmp/nonic.witness"
    "${py[@]}" verify/nonic.py "$tmp/nonic.witness"
}
periods() {
    section "Independent integration at full precision and two lattice calculations"
    "${py[@]}" verify/periods.py --out "$tmp"
    "${py[@]}" verify/compare_periods.py --folder "$tmp" --full logs/j5
    for name in "${ratios[@]}"; do
        cmp "$tmp/$name-real.gp" "logs/j5/$name-real.gp"
        gp_lattice "$tmp/$name-real.gp" "$name"
    done
}
reference() {
    section "Third-party replay only: selected rank, local, dyadic and height scripts"
    (cd "$ref" && gp_run -s 500000000 \
        genus_two_ranks/verify_677_genus2_{ranks,collision_classes}.gp \
        ratio_three/verify_677_ratio_three_{local,dyadic}.gp \
        cusp_bounds/verify_677_ratio_{two_height,three_halves_height,four_local,four_height,six_height,twelve_local,twelve_height}.gp) |
        tee "$tmp/heights"
    diff -u <(sed '/^wall /d' logs/j5/heights.log) "$tmp/heights"
    section "Reference integrations, original centered checks and exact matrix comparisons"
    for name in "${ratios[@]}"; do
        (cd "$ref" && "${py[@]}" "cusp_bounds/verify_677_ratio_${name}_lattice.py" \
            --workers 1 --matrix-out "$tmp/$name.gp")
        cmp "$tmp/$name.gp" "logs/j5/$name.gp"
        gp_lattice "$tmp/$name.gp" "$name"
    done
    local fresh=logs/j5
    if [[ -s "$tmp/two-real.gp" ]]; then fresh="$tmp"; fi
    "${py[@]}" verify/compare_periods.py --folder "$fresh" --full "$tmp"
}
pdf() {
    section "Build the research note"
    local name=Erdos_677_Partial_Results
    for i in 1 2 3; do
        pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$tmp" "$name.tex" | tail -n 4
    done
    if grep -E 'Overfull|undefined references|LaTeX Warning:|Rerun to get' "$tmp/$name.log"; then
        die "Resolve typesetting warnings"
    fi
    qpdf --check "$tmp/$name.pdf"
    [[ $(qpdf --show-npages "$tmp/$name.pdf") == 49 ]]
}

case "$mode" in
    --quick) quick ;;
    --smoke) smoke ;;
    --lean) lean_check ordinary ;;
    --lean-replay) lean_check replay ;;
    --search) search_all ;;
    --forms) forms_all ;;
    --nonic) nonic ;;
    --periods) periods ;;
    --reference) reference ;;
    --pdf) pdf ;;
    --full)
        lean_check replay
        quick
        pdf
        nonic
        periods
        reference
        search_all
        forms_all ;;
esac
echo "PASS: $mode. This checks the specified evidence, not the general conjecture."
