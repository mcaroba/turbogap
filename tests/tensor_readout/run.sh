#!/usr/bin/env bash
#
# Tensor readout test: dipole and polarisability models (tensor_readout and
# site_bond blocks, src/tensor_methods.f90 and src/turbogap_tensor.f90) against
# an independent evaluation of the same formulas in Python.
#
# No trained model or downloaded data is needed. gen.py writes a 12-atom C/O
# cell and two models with RANDOM sparse sets and weights; the numbers mean
# nothing physically, but every term of the model contributes. ref.py evaluates
# the formulas with numpy, taking the SOAP vectors from an ordinary energy run
# of the same descriptor (write_soap), so the test also checks that the tensor
# code path builds the same SOAP vectors as the energy code path.
#
# Before that, tensor_test.f90 (unit checks of each routine against
# hand-computed numbers) is built against lib/libturbogap.a and run. After it,
# a series of broken models must each be refused with its own message.
#
# Environment:
#   TURBOGAP_BIN      binary under test (default: <repo>/bin/turbogap)
#   TURBOGAP_PYTHON   python with numpy (default: python3)
#   TURBOGAP_RANKS    MPI ranks for the tensor runs (default: 3)
#   TURBOGAP_TENSOR_TOL  relative tolerance (default: 1e-10)
#   TURBOGAP_KEEP     keep the staging directory for inspection
#   LIBDIR, INCDIR    library and modules tensor_test is built against
#                     (default: <repo>/lib, <repo>/include)
#   MPIFC, FFLAGS, LIBS   compiler, flags and libraries for tensor_test
#
# Usage: run.sh

set -u

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)

BIN=${TURBOGAP_BIN:-$repo/bin/turbogap}
PY=${TURBOGAP_PYTHON:-python3}
RANKS=${TURBOGAP_RANKS:-3}
TOL=${TURBOGAP_TENSOR_TOL:-1e-10}
# LIBDIR/INCDIR let another object tree (lib-dbg, ...) be tested
LIBDIR=${LIBDIR:-$repo/lib}
INCDIR=${INCDIR:-$repo/include}
MPIFC=${MPIFC:-mpif90}
FFLAGS=${FFLAGS:--O2 -g}
LIBS=${LIBS:--llapack -lblas}
WORK=${TMPDIR:-/tmp}/turbogap_tensor_readout.$$
# shellcheck source=../mpi_oversubscribe.sh
. "$here/../mpi_oversubscribe.sh"

die() {
  printf 'ERROR: %s\n' "$*" >&2
  exit 2
}

[ -x "$BIN" ] || die "binary under test not found or not executable: $BIN"
"$PY" -c 'import numpy' 2>/dev/null || die "$PY has no numpy"

mkdir -p "$WORK" || die "cannot create $WORK"
[ -n "${TURBOGAP_KEEP:-}" ] || trap 'rm -rf "$WORK"' EXIT
cd "$WORK" || die "cannot enter $WORK"

# Unit checks first: tensor_test.f90, linked against the library the build
# made, so the routines under test are the ones that ship
[ -f "$LIBDIR/libturbogap.a" ] || die "$LIBDIR/libturbogap.a is missing; run make in $repo first"
$MPIFC $FFLAGS -I"$INCDIR" -o tensor_test "$here/tensor_test.f90" "$LIBDIR/libturbogap.a" $LIBS -fopenmp ||
  die "building tensor_test failed"
status=0
./tensor_test || status=1
"$PY" "$here/gen.py" || die "gen.py failed"

# run <tag> <ranks>: one single-point run in its own directory
run() {
  mkdir "run_$1" && cp "input_$1" "run_$1/input" && ln -s ../atoms.xyz ../gap "run_$1/" || die "staging $1"
  (cd "run_$1" && OMP_NUM_THREADS=1 mpirun ${MPI_OVERSUBSCRIBE:-} -np "$2" "$BIN" predict > log 2>&1) ||
    die "turbogap failed for $1, see $WORK/run_$1/log (set TURBOGAP_KEEP=1)"
}

# SOAP vectors from the energy code path. Serial: write_soap is serial only.
run energy 1
cp run_energy/soap_1.dat run_energy/soap_2.dat . || die "the energy run wrote no SOAP vectors"

for tag in dip pol pol0; do
  run "$tag" "$RANKS"
  "$PY" "$here/ref.py" "$tag" > "ref_$tag" || die "ref.py failed for $tag"
  "$PY" - "$tag" "$TOL" <<'PYEOF' || status=1
import re, sys
import numpy as np
tag, tol = sys.argv[1], float(sys.argv[2])
header = open(f'run_{tag}/trajectory_out.xyz').read().split('\n')[1]
key = 'dipole' if tag == 'dip' else 'pol'
m = re.search(key + r'="([^"]*)"', header)
if m is None:
    print(f'FAIL {tag}: no {key}="..." in the header of trajectory_out.xyz'); sys.exit(1)
got = np.array(m.group(1).split(), dtype=float)
want = np.loadtxt(f'ref_{tag}')
err = np.max(np.abs(got - want)) / np.max(np.abs(want))
print(f'{"PASS" if err < tol else "FAIL"} {tag}: max relative difference {err:.2e} (tolerance {tol:.0e})')
sys.exit(0 if err < tol else 1)
PYEOF
done

# which_atom is reset to all atoms: the dipole must come out unchanged
cp input_dip input_dip_which && printf 'which_atom = 3\n' >> input_dip_which || die "staging dip_which"
run dip_which "$RANKS"
if [ "$(sed -n 2p run_dip_which/trajectory_out.xyz)" = "$(sed -n 2p run_dip/trajectory_out.xyz)" ]; then
  printf 'PASS which_atom: dipole unchanged\n'
else
  printf 'FAIL which_atom: dipole differs from the run without it (see %s)\n' "$WORK/run_dip_which"
  status=1
fi

# refuse <name> <model> <input line> <old> <new> <message> [mode]: the model
# with one edit (old -> new in its .gap file, plus an extra input line if
# given), run in the given mode (default predict), must stop with exit status 1
# and print the message, not run on to an answer.
# old = @soap_first moves the first soap_turbo block before tensor_readout;
# new = no_n_columns then also takes that block's n_columns line out.
refuse() {
  local dir="refuse_$1"
  mkdir "$dir" && cp -r gap "$dir/" && cp "input_$2" "$dir/input" && ln -s ../atoms.xyz "$dir/" || die "staging $dir"
  [ -z "$3" ] || printf '%s\n' "$3" >> "$dir/input"
  "$PY" - "$dir/gap/$2.gap" "$4" "$5" <<'PYEOF' || die "cannot edit the model for $1"
import sys
path, old, new = sys.argv[1:]
s = open(path).read()
if old == '@soap_first':
    blocks = s.split('gap_beg ')
    blocks[1], blocks[2] = blocks[2], blocks[1]
    if new == 'no_n_columns':
        blocks[1] = '\n'.join(l for l in blocks[1].split('\n') if not l.startswith('n_columns'))
    s = 'gap_beg '.join(blocks)
elif old:
    if old not in s:
        sys.exit(f'{old!r} is not in {path}')
    s = s.replace(old, new, 1)
open(path, 'w').write(s)
PYEOF
  (cd "$dir" && OMP_NUM_THREADS=1 mpirun ${MPI_OVERSUBSCRIBE:-} -np 1 "$BIN" "${7:-predict}" > log 2>&1)
  local rc=$?
  if [ "$rc" -eq 1 ] && grep -aqF "$6" "$dir/log"; then
    printf 'PASS refused: %s\n' "$1"
  else
    printf 'FAIL refused: %s (exit status %s, expected 1 and "%s"; see %s/log)\n' "$1" "$rc" "$6" "$WORK/$dir"
    status=1
  fi
}

refuse block_species_order dip "" $'species = C O\ncentral_species = 1' $'species = O C\ncentral_species = 2' \
  "must list the species of the input file"
refuse bond_rcut_missing dip "" $'rcut = 4.5\n' "" "site_bond needs rcut > 0 and delta > 0"
refuse bond_delta_missing dip "" $'delta = 0.3\n' "" "site_bond needs rcut > 0 and delta > 0"
refuse bond_zeta_fraction dip "" $'zeta = 2\ndelta = 0.3' $'zeta = 2.5\ndelta = 0.3' "site_bond zeta must be a whole number"
refuse soap_zeta_fraction dip "" $'zeta = 2\ndelta = 0.7' $'zeta = 2.5\ndelta = 0.7' "must be a whole number >= 1"
refuse central_species_twice dip "" "central_species = 2" "central_species = 1" "needs its own central_species"
refuse n_channels_not_integer dip "" "n_channels = 3" "n_channels = 3.5" "could not read the value of n_channels"
refuse use_bond_not_logical dip "" "use_bond = .true." "use_bond = yes" "could not read the value of use_bond"
refuse species_pairs_false dip "" "species_pairs = .true." "species_pairs = .false." "species_pairs = false is not implemented"
refuse cross_channels_too_many pol "" "cross_channels = 2" "cross_channels = 4" "exceeds n_channels"
refuse no_gap_end dip "" "_4.dat'"$'\ngap_end' "_4.dat'" "a site_bond block has no gap_end"
refuse soap_block_before_readout dip "" @soap_first "" "no tensor_readout block came before it"
refuse energy_block_in_tensor_model dip "" @soap_first no_n_columns "each after the tensor_readout block"
refuse write_soap dip "write_soap = .true." "" "" "write_soap and write_derivatives"
refuse readout_twice dip "" "gap_beg soap_turbo" $'gap_beg tensor_readout\ntarget = dipole\ngap_end\ngap_beg soap_turbo' \
  "only one tensor_readout block"
# A distance_2b block with files it can load, so only the tensor check stops it
printf '1.0\n2.0\n' > gap/q2b.dat && printf '1.0 1.0\n1.0 1.0\n' > gap/a2b.dat || die "staging q2b/a2b"
refuse distance_2b_block dip "" "gap_beg soap_turbo" \
  $'gap_beg distance_2b\nspecies1 = C\nspecies2 = O\ndelta = 1.0\nsigma = 1.0\nrcut = 3.0\ndesc_sparse = \'gap/q2b.dat\'\nalphas_sparse = \'gap/a2b.dat\'\ngap_end\ngap_beg soap_turbo' \
  "cannot have distance_2b, angle_3b or core_pot blocks"

# tensor_readout block (tensor_io.f90)
refuse target_unknown dip "" "target = dipole" "target = quadrupole" "target must be dipole or polarisability"
refuse target_missing dip "" $'target = dipole\n' "" "has no target keyword"
refuse readout_species_order dip "" "species_pairs = .true." $'species_pairs = .true.\nspecies = O C' \
  "tensor_readout species must match the input file species"
refuse radial_other dip "" "species_pairs = .true." $'species_pairs = .true.\nradial = gaussian' \
  "radial must be chebyshev_warped"
refuse cutoff_function_other dip "" "species_pairs = .true." $'species_pairs = .true.\ncutoff_function = cosine' \
  "cutoff_function must be cosine2"
refuse unit_vector_false dip "" "species_pairs = .true." $'species_pairs = .true.\nunit_vector = .false.' \
  "unit_vector must be true"
refuse readout_rcut_zero dip "" "rcut = 3.0" "rcut = 0.0" "needs rcut > 0, n_channels >= 1 and cross_channels >= 0"
refuse flag_missing dip "" $'use_2b = .false.\n' "" "needs all of use_soap, use_2b, use_3b and use_bond"
refuse use_3b_true dip "" "use_3b = .false." "use_3b = .true." "the 2b and 3b site models are not implemented"
refuse use_soap_false dip "" "use_soap = .true." "use_soap = .false." "use_soap must be true"
refuse bond_channels_zero dip "" "bond_channels = 2" "bond_channels = 0" "use_bond needs bond_channels >= 1 and bond_l_max >= 0"
refuse bond_l_max_negative dip "" "bond_l_max = 2" "bond_l_max = -1" "use_bond needs bond_channels >= 1 and bond_l_max >= 0"
refuse dipole_cross_channels dip "" "cross_channels = 0" "cross_channels = 1" "the dipole cross group is not implemented"
# site_bond blocks (tensor_io.f90)
refuse site_bond_before_readout dip "" "gap_beg tensor_readout" $'gap_beg site_bond\ngap_end\n\ngap_beg tensor_readout' \
  "needs a tensor_readout block before it"
refuse site_bond_without_use_bond dip "" "use_bond = .true." "use_bond = .false." "whose tensor_readout has use_bond = .false."
refuse bond_type_range dip "" "bond_type = 1" "bond_type = 5" "bond_type must be between 1 and n_species**2"
refuse bond_type_order dip "" "bond_type = 1" "bond_type = 2" "must come in bond_type order"
refuse n_bond_wrong dip "" "n_bond = 24" "n_bond = 12" "site_bond n_bond ="
refuse bond_n_columns dip "" $'n_columns = 1\n' $'n_columns = 2\n' "n_columns must be 1 for a dipole and 2 for a polarisability"
refuse bond_files_missing dip "" "desc_sparse = 'gap/bond_dip_1.dat'"$'\n' "" "needs desc_sparse and alphas_sparse"
refuse bond_sparse_layout dip "" "gap/bond_dip_1.dat" "gap/bond_alphas_dip_1.dat" "does not hold [bond | SOAP_i | SOAP_j]"
refuse bond_soap_length_differs dip "" "gap/bond_dip_1.dat" "gap/bond_dip_3.dat" "share one SOAP length and one rcut"
refuse bond_line_counts dip "" "gap/bond_dip_1.dat" "gap/bond_alphas_dip_3.dat" "line counts do not match"
# soap_turbo and site_bond blocks against each other (read_files.f90, tensor_setup)
refuse soap_local_properties dip "" "n_columns = 6" $'n_columns = 6\nhas_local_properties = .true.' \
  "cannot have local properties"
refuse soap_width_mismatch dip "" "l_max = 3" "l_max = 2" "desc_sparse has descriptor width"
refuse site_bond_missing dip "" $'gap_beg site_bond\nbond_type = 4' $'gap_beg unused\nbond_type = 4' \
  "use_bond needs one site_bond block per bond type"
refuse bond_rcut_differs dip "" "rcut = 4.5" "rcut = 4.0" "share one SOAP length and one rcut"
refuse dipole_soap_block dip "" "n_columns = 6" $'n_columns = 6\ndipole_model = .true.' \
  "cannot be combined with a soap_turbo dipole block"
# run settings a tensor model does not implement (tensor_setup)
refuse md_mode dip "" "" "" "cannot be used for MD, MC or i-PI" md
refuse mc_mode dip "" "" "" "cannot be used for MD, MC or i-PI" mc
refuse nested_sampling dip "n_nested = 2" "" "" "nested sampling is not implemented"
refuse do_ir dip "do_ir = .true." "" "" "experimental, IR and XPS terms are not implemented"
refuse vdw_type dip "vdw_type = ts" "" "" "vdw_type and estat_method must be none"
refuse dd_type dip "dd_type = legacy" "" "" "needs dd_type = none"
exit $status
