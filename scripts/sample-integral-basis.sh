#!/bin/sh
# From the repository root on macOS:
#   ./scripts/sample-integral-basis.sh [--root FUNCTION] [iterations [coefficients...]]
#   ./scripts/sample-integral-basis.sh [--root FUNCTION] --report FILE
# FUNCTION is a full demangled name or its last :: component.
set -eu
root=
report=
while [ "$#" -gt 0 ]; do
    case "$1" in
        --root) root=${2:?missing function name}; shift 2 ;;
        --report) report=${2:?missing sample report}; shift 2 ;;
        *) break ;;
    esac
done

if [ -z "$report" ]; then
    if [ "$#" -eq 0 ]; then
        set -- 160 11 10 9 8 7 6 5 4 3 2 1
    fi
    cargo build --release --locked -p number-theory-fields --example bench_integral_basis
    dir=${CARGO_TARGET_DIR:-target}/release/examples
    report=$(mktemp "$dir/integral-basis.sample.XXXXXX")
    "$dir/bench_integral_basis" "$@" &
    pid=$!
    sample "$pid" 3 1 -file "$report" || { wait "$pid"; exit 1; }
    wait "$pid"
elif [ "$#" -gt 0 ]; then
    echo "Benchmark arguments cannot be combined with --report." >&2
    exit 1
fi
printf 'Full call graph: %s\n' "$report"

# sample lists a separate frame for each call site. The column of the
# sample count gives its depth. Count only the outermost occurrence of
# each function on a path, so recursive calls never inflate its share.
rows=$(c++filt < "$report" | awk -v root="$root" '
/^Call graph:/ { graph=1; next }
/^Total number in stack|^Sort by top of stack|^Binary images/ { exit }
graph && match($0, /[0-9]+ /) {
    column = RSTART
    count = substr($0, column, RLENGTH) + 0
    while (depth && columns[depth] >= column) {
        delete active[stack[depth]]
        depth--
    }
    if (!index($0, "(in bench_integral_basis)")) next
    name = substr($0, column + RLENGTH)
    sub(/[[:space:]]+\(in bench_integral_basis\).*/, "", name)
    if (!depth) {
        short_name = name
        sub(/^.*::/, "", short_name)
        if (root && name != root && short_name != root) next
        total += count
    }
    if (name in active) next
    active[name] = 1
    stack[++depth] = name
    columns[depth] = column
    samples[name] += count
}
END {
    if (!total) {
        print "No matching benchmark samples. Check the report, root or iteration count." > "/dev/stderr"
        exit 1
    }
    for (name in samples)
        printf "%8d  %6.2f%%  %s\n", samples[name], 100*samples[name]/total, name
}')
printf 'Inclusive samples (overlapping), relative to %s\n' "${root:-all stacks containing the benchmark executable}"
printf ' Samples    Share  Function\n'
printf '%s\n' "$rows" | LC_ALL=C sort -k1,1nr -k3
