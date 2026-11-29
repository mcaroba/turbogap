#!/usr/bin/env bash
#
# Validation of the MBD-NL module, src/mbd_nl.f90.
#
#   1. EXACT LIMIT. When every cluster holds the whole molecule at full weight, the centre energies add up to the
#      plain MBD energy. The sum is compared with an independent numpy evaluation of that energy (exact_reference.py).
#      Needs numpy; skipped with a message without it.
#   2. CLUSTER GRADIENTS, by an h-scan against central differences: positions, alpha, C6, R_vdw and weights.
#   3. SYSTEM GRADIENTS, the same for mbd_nl_energies_and_forces plus mbd_nl_tail on a periodic cell: forces,
#      dE/da, dE/dc and the virial (homogeneous strain), with the switches and the periodic images in play.
#
# A gradient passes when the error falls by about 4 for each halving of h (ratio between 3.5 and 4.5 at least once
# before round-off), so a gradient off by a constant factor fails.
#
# Usage:  ./run.sh [path/to/turbogap_root]

set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "${1:-$HERE/../..}" && pwd)"
SRC="$ROOT/src"
BUILD="$HERE/build"

FC=${FC:-gfortran}
FFLAGS=${FFLAGS:--O2 -g}
LIBS=${LIBS:--lopenblas}
PY=${PY:-${TURBOGAP_PYTHON:-python3}}

mkdir -p "$BUILD"
cd "$BUILD"

echo "==> building mbdnlverify"
$FC $FFLAGS -o mbdnlverify "$SRC/kinds.f90" "$SRC/mbd_nl.f90" "$HERE/mbdnlverify.f90" $LIBS

fail=0

# pass if some successive error ratio lies in [3.5, 4.5]
scan_ok() {
    awk -v label="$1" '
        $0 == label { on = 1; next }
        on && /^  h/ { for (i = 1; i <= NF; i++) if ($i == "ratio" && $(i + 1) >= 3.5 && $(i + 1) <= 4.5) ok = 1; next }
        on { on = 0 }
        END { exit ok ? 0 : 1 }'
}

echo; echo "---- 1. exact limit against numpy ----"
if $PY -c "import numpy" 2>/dev/null; then
    ref=$($PY "$HERE/exact_reference.py" molecule.dat | awk '{print $2}')
    got=$(./mbdnlverify exact molecule.dat | awk '{print $2}')
    echo "numpy   $ref Ha"
    echo "fortran $got Ha"
    if $PY -c "import sys; r, g = float('$ref'), float('$got'); sys.exit(0 if abs(r - g) < 1e-10 * abs(r) else 1)"; then
        echo "PASS exact limit"
    else
        echo "FAIL exact limit"; fail=1
    fi
else
    echo "SKIP exact limit: $PY has no numpy (set TURBOGAP_PYTHON)"
fi

echo; echo "---- 2. cluster gradients ----"
./mbdnlverify hscan | tee hscan.log
for label in "positions (Ha/bohr)" "alpha (relative step, error times alpha)" "C6 (relative step, error times C6)" \
             "R_vdw (relative step, error times R_vdw)" "weights (relative step, error times w)"; do
    if scan_ok "$label" < hscan.log; then echo "PASS $label"; else echo "FAIL $label"; fail=1; fi
done

echo; echo "---- 3. system gradients ----"
./mbdnlverify system | tee system.log
for label in "forces (eV/A)" "dE/da (eV)" "dE/dc (eV)" "virial (eV)"; do
    if scan_ok "$label" < system.log; then echo "PASS $label"; else echo "FAIL $label"; fail=1; fi
done

echo
if [ $fail -eq 0 ]; then echo "mbd_nl: all checks passed"; else echo "mbd_nl: FAILED"; fi
exit $fail
