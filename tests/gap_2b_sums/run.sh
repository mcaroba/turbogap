#!/usr/bin/env bash
#
# src/gap_2b_sums.f90 on its own: the exact sums against a direct sum with
# libm's exp, dG/dr = -H/sigma**2 by an h-scan, and the interpolation tables
# against the exact sums, including a descriptor too narrow to tabulate.
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

FC=${FC:-gfortran}
FFLAGS=${FFLAGS:--O2 -fopenmp-simd}

echo "--- building gap_2b_sums_verify ---"
(cd "$work" && $FC $FFLAGS -o gap_2b_sums_verify \
    "$repo/src/kinds.f90" "$repo/src/gap_2b_sums.f90" "$here/gap_2b_sums_verify.f90")
"$work/gap_2b_sums_verify"
