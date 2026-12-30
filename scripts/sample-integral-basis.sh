#!/bin/sh
# From the repository root on macOS. Optional arguments are the iteration
# count and coefficients in ascending order, as in bench_integral_basis.
set -eu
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
printf 'Full call graph: %s\n' "$report"
# Sum across call sites, including time spent in callees. These selected
# functions are non-recursive. Percentages overlap and must not be added.
awk '
/^Call graph:/ { graph=1; next }
/^Total number in stack/ { graph=0 }
graph && /\(in bench_integral_basis\)/ {
    if (!match($0, /[0-9]+ /)) next
    n=substr($0, RSTART, RLENGTH)+0
    if (/find_integral_basis/) total+=n
    if (/one_step/) step+=n
    if (/solve_linear_system/) solve+=n
    if (/solve_in_basis/) triangular+=n
    if (/mul_mod_p/) mul+=n
    if (/pow_mod_p/) power+=n
}
function show(name, count) {
    if (count) printf "%-26s %6d  %5.1f%%\n", name, count, 100*count/total
}
END {
    if (!total) { print "No find_integral_basis samples. Check symbols and iteration count."; exit 1 }
    print "Inclusive samples (overlapping)"
    show("find_integral_basis", total)
    show("  one_step", step)
    show("    solve_linear_system", solve)
    show("    solve_in_basis", triangular)
    show("    pow_mod_p", power)
    show("    mul_mod_p", mul)
}' "$report"
