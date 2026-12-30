#!/bin/sh
# Run the combined review from a flat extraction or a separate supplement folder.
set -eu
py=${1:-python3}
"$py" -B -c 'import sys
if not __debug__:
    sys.exit("Assertions required. Run without -O, -OO or PYTHONOPTIMIZE.")
import sympy, mpmath
print("Python", sys.version.split()[0], "SymPy", sympy.__version__, "mpmath", mpmath.__version__)'

supplement=$(CDPATH= cd "$(dirname "$0")" && pwd -P)
cd "$supplement"
if [ ! -f quartic881-review/SHA256SUMS ]; then
    cd ..
fi
if [ ! -f quartic881-review/SHA256SUMS ]; then
    echo "Extract both ZIPs together. Expected quartic881-review/ beside the supplement." >&2
    exit 1
fi

check_manifest() {
    if command -v shasum >/dev/null 2>&1; then
        shasum -a 256 -c "$1"
    else
        sha256sum -c "$1"
    fi
}
(cd "$supplement" && check_manifest REFEREE-SHA256SUMS)
(cd quartic881-review && check_manifest SHA256SUMS)

"$py" -B "$supplement/test_assertion_guards.py"
output=$(mktemp -d)
output=$(cd "$output" && pwd -P)
(
    cd quartic881-review
    for script in checks/verify checks/images alternate/replay alternate/cross; do
        name=${script##*/}
        "$py" -B "$script.py" > "$output/$name.txt"
        diff -u "expected/$name.txt" "$output/$name.txt"
        echo "$script.py matched its reference transcript."
    done
)

for script in independent lower_table cochain_check diagonal_check; do
    echo "Running $script.py"
    "$py" -B "$supplement/$script.py" > "$output/$script.txt"
    cat "$output/$script.txt"
done
printf 'All eight programs and the assertion guard tests passed. Outputs are in %s\n' "$output"
