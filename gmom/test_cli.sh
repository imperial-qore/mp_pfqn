#!/usr/bin/env bash
# Regression checks for the rational GMoM command line.
set -euo pipefail
cd "$(dirname "$0")/.."
solver=./bin/gmom
model=models/21_mixed_think.qn
singular=models/test_singular3.qn
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

reject() {
    if "$solver" "$@" > "$tmp/out" 2> "$tmp/err"; then
        echo "Unexpected success: $*" >&2
        exit 1
    fi
    test ! -s "$tmp/out"
}

printf '29273\n2\n' > "$tmp/expected"
"$solver" -e "$model" > "$tmp/out" 2> "$tmp/err"
cmp "$tmp/expected" "$tmp/out"
test ! -s "$tmp/err"
reject "$model" -p -e
reject "$model" -p -1
reject "$model" -p
reject -e -p 3 "$model"
grep -q -- '--force-perturb' "$tmp/err"
reject "$model" -p 3 --ex
grep -q -- '--force-perturb' "$tmp/err"
"$solver" -p 3 --force-perturb -e "$model" > "$tmp/out" 2> "$tmp/err"
grep -qi 'perturbed model' "$tmp/err"
printf '7334661224823699\n500000000000\n' > "$tmp/perturbed"
cmp "$tmp/perturbed" "$tmp/out"
"$solver" -p 3 --validate "$model" > "$tmp/out" 2> "$tmp/err"
grep -q 'match exact convolution' "$tmp/out"
grep -q 'perturbed model' "$tmp/err"

# At digit 1 the default seed gives equal perturbed demands in each
# column for at least two queues. The solver must stop before factorization.
cat > "$tmp/collision.qn" <<'MODEL'
2
1 1
1 1
11
1 1 1
1 2 1
1 1 1
1 1 1
1 2 2
1 1 1
1 1 1
1 1 1
1 1 1
1 1 2
1 1 1
MODEL
reject -e --force-perturb -p 1 "$tmp/collision.qn"
grep -q 'still singular' "$tmp/err"
"$solver" -b -p 3 "$model" > "$tmp/out"
grep -q 'relhw=' "$tmp/out"
# With all demands equal to one, a lower endpoint of 1 - 12/10
# is inadmissible, although the positive perturbation is regular.
sed '5,$s/.*/1 1 1/' "$tmp/collision.qn" > "$tmp/negative.qn"
reject -b -p 1 "$tmp/negative.qn"
grep -q 'negative demand' "$tmp/err"
reject -e "$singular"
grep -q 'singular' "$tmp/err"
reject -X -e "$singular"
grep -q 'singular' "$tmp/err"
"$solver" -e --force-perturb "$singular" > "$tmp/out" 2> "$tmp/err"
grep -qi 'perturbed model' "$tmp/err"
"$solver" --bmax 2 "$model" > "$tmp/out"
grep -q 'Bmax=2' "$tmp/out"
"$solver" --bmax 2 -X -e "$model" > "$tmp/out"
cmp "$tmp/expected" "$tmp/out"
"$solver" --bmax 2 -X --validate "$model" | grep -q 'match exact convolution'
echo 'GMoM CLI checks passed'
