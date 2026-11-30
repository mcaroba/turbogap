#!/usr/bin/env bash
#
# Do the MBD-NL forces and virial agree with a finite difference of the MBD-NL energy?
#
# The term is isolated by running every geometry with vdw_type = mbd-nl and with vdw_type = none and differencing
# (fd_gradient.py --family vdw); the GAP that predicts the polarizability ratios is the same in both and cancels.
# The forces include the terms through the ratios' position derivatives, which are summed over ranks before use,
# so the check runs at one rank and at three.
#
# The system is a 9-atom Ge2Sb2Te5 cell; its periodic images fill clusters of radius 8 A and a pairwise tail out
# to 12 A. The ratio models are small fits to FHI-aims MBD-NL data (GST_mbd_nl in the test data).
#
# Environment:
#   TURBOGAP_BIN        binary under test (default: <repo>/bin/turbogap)
#   TURBOGAP_DATA_ROOT  directory holding the test systems (see ../data_root.sh)
#   TURBOGAP_PYTHON     interpreter for the reference; needs numpy
#   TURBOGAP_KEEP       keep the staging directory for inspection
#
# Usage: run.sh [leg ...]      (no argument runs all of them)

set -u

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)

BIN=${TURBOGAP_BIN:-$repo/bin/turbogap}
PYTHON=${TURBOGAP_PYTHON:-python3}
# shellcheck source=../data_root.sh
. "$here/../data_root.sh"
DATA=$DATA_ROOT/GST_mbd_nl
WORK=${TMPDIR:-/tmp}/turbogap_mbd_nl_fd.$$

FD=$here/../xrd_debye/fd_gradient.py

# Forces here are ~0.01 eV/A and the energy is printed to 8 decimals: h = 5e-3 resolves them to ~1e-4 relative.
H=5e-3
STRAIN=1e-3
TOL=1e-3

die() {
  printf 'ERROR: %s\n' "$*" >&2
  exit 2
}

[ -x "$BIN" ] || die "binary under test not found or not executable: $BIN"
command -v "$PYTHON" >/dev/null || die "python interpreter not found: $PYTHON"
"$PYTHON" -c 'import numpy' 2>/dev/null ||
  die "$PYTHON has no numpy, which the reference needs (set TURBOGAP_PYTHON)"

if [ ! -e "$DATA/gap_files/soap_turbo_pot_v8_3_mbd_nl.gap" ]; then
  printf 'SKIP: missing test data %s\n' "$DATA/gap_files/soap_turbo_pot_v8_3_mbd_nl.gap"
  exit 0
fi

mkdir -p "$WORK"
if [ -z "${TURBOGAP_KEEP:-}" ]; then
  trap 'rm -rf "$WORK"' EXIT
else
  trap 'printf "staging kept in %s\n" "$WORK"' EXIT
fi

pass=0
fail=0

# leg <name> <ranks> [extra input line]
leg() {
  local name=$1 ranks=$2 extra=${3:-}
  local dir=$WORK/$name
  printf '== %s ==\n' "$name"

  mkdir -p "$dir"
  ln -sf "$DATA/gap_files" "$dir/gap_files"
  cp "$DATA/atoms.xyz" "$dir/atoms.xyz"
  cat >"$dir/input" <<DECK
atoms_file = 'atoms.xyz'
pot_file = 'gap_files/soap_turbo_pot_v8_3_mbd_nl.gap'
n_species = 3
species = Ge Sb Te
vdw_type = mbd-nl
vdw_nl_rcut = 8.0
vdw_nl_buffer = 1.5
vdw_nl_rcut_2b = 12.0
vdw_nl_buffer_2b = 2.0
$extra
DECK

  if "$PYTHON" "$FD" "$dir" --bin "$BIN" --family vdw --scale 1.0 --ranks "$ranks" \
       --h "$H" --strain "$STRAIN" --tol "$TOL" --atoms-to-check 3; then
    printf '    PASS\n'
    pass=$((pass + 1))
  else
    printf '    FAIL\n'
    fail=$((fail + 1))
  fi
}

run_leg() {
  case $1 in
  serial) leg serial 1 ;;
  mpi3) leg mpi3 3 ;;
  device) leg device 1 "$DEVICE_ALL" ;;
  device_mpi3) leg device_mpi3 3 "$DEVICE_ALL" ;;
  *) die "no such leg: $1 (have serial mpi3 device device_mpi3)" ;;
  esac
}

# every cluster on the device in a GPU build; a CPU build reads the keyword and solves on the host
DEVICE_ALL="vdw_nl_device_share = 1.0"

legs=${*:-serial mpi3 device device_mpi3}
for l in $legs; do
  run_leg "$l"
done

printf '\npassed: %d   failed: %d\n' "$pass" "$fail"
[ "$fail" -eq 0 ]
