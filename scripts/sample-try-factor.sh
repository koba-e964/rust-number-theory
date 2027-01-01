#!/bin/sh
# From the repository root on macOS:
#   ./scripts/sample-try-factor.sh [early|repeated|late|outside|mixed]
#   ./scripts/sample-try-factor.sh --report FILE
set -eu

if [ "$#" -eq 2 ] && [ "$1" = --report ]; then
    report=$2
else
    workload=${1-outside}
    case "$#:$workload" in
        0:outside|1:early|1:repeated|1:late|1:outside|1:mixed) ;;
        *) echo "Expected one workload (early, repeated, late, outside, mixed) or --report FILE" >&2; exit 2 ;;
    esac
    # Cargo reports the exact hashed executable path, including custom target dirs.
    artifacts=$(CARGO_PROFILE_RELEASE_WITH_SYMBOLS_DEBUG=line-tables-only cargo bench --profile release-with-symbols --locked -p number-theory-elementary \
        --bench try_factor --no-run --message-format=json-render-diagnostics)
    bench=$(printf '%s\n' "$artifacts" | python3 -c '
import json, sys
print(next(r["executable"] for r in map(json.loads, sys.stdin)
           if r.get("executable") and r["target"]["name"] == "try_factor"))
')
    report=$(mktemp "$(dirname "$bench")/try-factor-$workload.sample.XXXXXX")
    "$bench" "--profile-case=$workload" &
    pid=$!
    sample "$pid" 3 1 -file "$report" || { wait "$pid"; exit 1; }
    wait "$pid"
fi
printf 'Full call graph: %s\n' "$report"
# Attribute each sample to the first call below try_factor, or to its own
# frame (including inlined code). Deeper allocator frames are counted once.
test -r "$report" || { echo "Cannot read $report" >&2; exit 1; }
rows=$(c++filt < "$report" | awk '
/^Call graph:/ { graph=1; next }
/^Total number in stack|^Sort by top of stack|^Binary [Ii]mages/ { exit }
graph && match($0, /[0-9]+ /) {
    depth = RSTART
    count = substr($0, depth, RLENGTH) + 0
    name = substr($0, depth + RLENGTH)
    sub(/[[:space:]]+\(in .*/, "", name)
    if (depth <= root) root = 0
    if (name ~ /RationalFactorBase>?::try_factor$/) {
        total += count
        root = depth
    } else if (root && depth == root + 2) {
        calls[name] += count
        children += count
    }
}
END {
    if (!total) {
        print "No try_factor samples in the report" > "/dev/stderr"
        exit 1
    }
    calls["try_factor (self, including inlined code)"] = total - children
    for (name in calls)
        printf "%7d  %6.2f%%  %s\n", calls[name], 100 * calls[name] / total, name
}')
printf 'Samples    Share  Direct callee within try_factor\n'
printf '%s\n' "$rows" | LC_ALL=C sort -nr
