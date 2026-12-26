#!/bin/bash
# Run from the root of a fresh release copy.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=${1:-tables}
workers=${WORKERS:-4}
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
sha256sum --quiet -c SHA256SUMS
cd applications
check_output() {
    local script=$1 answer=$2
    shift 2
    nice python3 -B "$script.py" "$@" > "$work/$script.txt"
    diff -u "$answer.txt" "$work/$script.txt"
    printf 'Matched %s.txt\n' "$answer"
}
case "$mode" in
    tables)
        python3 -B audit_tables.py
        python3 -B kernel2/compare_receipts.py
        ;;
    exact)
        python3 -B bareiss23.py
        check_output deletions23 deletions23
        check_output degrees checks
        check_output orbits orbits
        check_output independent second
        check_output diagonal diagonal
        check_output degree21 degree21 --jobs "$workers"
        ;;
    orbit|ledger)
        cd kernel2
        sha256sum --quiet -c zen63/inputs.sha256
        nice python3 -B plan.py 63
        nice python3 -B crosscheck_cover.py
        nice python3 -B zen63/checks/cover.py
        nice bash zen63/build.sh
        if [[ $mode == ledger ]]; then
            (cd zen63 && sha256sum --quiet -c evidence/build.sha256)
            nice python3 -B zen63/checks/ledger.py --read snapshot.json.gz --final > "$work/checked"
            diff -u status.txt "$work/checked"
            cat "$work/checked"
        else
            out=${RESULTS:-fresh}
            if [[ -e "$out" ]]; then echo 'Choose a new RESULTS directory for a fresh run.' >&2; exit 1; fi
            nice python3 -B zen63/solve.py --workers "$workers" --mode orbit --output "$out"
            nice python3 -B zen63/checks/ledger.py "$out" --snapshot "$out/receipts.json.gz" --final
        fi
        ;;
    reference22)
        nice python3 -B forge22.py --workers "$workers"
        nice python3 -B forge_optimize.py --replay --account --workers "$workers"
        nice python3 -B forge_tight.py --replay --workers "$workers"
        for word in 31 59 63; do
            nice python3 -B forge_centre.py --replay forge_centre-work --prefix --mask "$word" --workers "$workers"
        done
        ;;
    *) echo 'Usage: bash verify.sh {tables|exact|ledger|orbit|reference22}' >&2; exit 2 ;;
esac

