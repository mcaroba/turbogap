# Known issues

Findings from building the refactor baseline and from the driver work that
followed. Issues 1 and 4 are genuine defects and are fixed on this branch.
Issue 2 was reported as a defect, fixed, and then the fix was reverted: the
original behaviour is correct. Issue 3 is open and cosmetic. Issue 5 is a
latent trap that the current call structure makes harmless.

---

## 1. `vdw_type = ts+mbd` segfaulted outside MD — FIXED

**Found** 2026-08-04 on `e6eb1aa` with `-fcheck=bounds`; **fixed** the same day.

`turbogap predict` and `turbogap mc` with `vdw_type = ts+mbd` died with:

```
At line 2364 of file src/turbogap.f90
Fortran runtime error: Array bound mismatch for dimension 1 of
array 'this_energies_vdw_corr' (1/108)
```

**Cause.** The ts+mbd scheme runs full MBD every `mbd_correction_freq` steps
and, in between, reuses a stored correction on top of a cheap TS evaluation.
Which half of that cycle a call takes was decided by
`modulo(md_istep, mbd_correction_freq) == 0`, written out at **six** separate
sites that all had to agree.

`md_istep` starts at `-1` and is only incremented under `if( params%do_md )`,
so in `predict` and `mc` it stays `-1`. With the default
`mbd_correction_freq = 100`, `modulo(-1, 100)` is `99`. Every one of the six
sites therefore chose the *reuse* half — including the site that allocates the
correction buffers, which is only reached on the *recompute* half. The consumer
then read buffers that had never been allocated. A second, quieter instance of
the same mistake: `mbd_ts_scaling` is initialised under `md_istep == 0`, so in
`predict` and `mc` it was read uninitialised.

**Fix.** The reuse half only means anything during MD, where there was a
previous step to have stored something. Outside MD there is no cycle, so every
call recomputes. The predicate is now computed once, named, and shared:

```fortran
is_correction_step = ( md_istep < 0 ) .or. &
                     ( modulo(md_istep, params%mbd_correction_freq) == 0 )
```

and the initialisation guard became `md_istep <= 0`. For `md_istep >= 0` both
are exactly the old expressions, so **the MD path is unchanged** — verified by
`vdw_tsmbd_md` and `vdw_tsmbd_md_mpi2` remaining bit-identical to the baseline.

Naming the predicate once is part of the fix, not tidying: the bug was six
copies of one condition disagreeing about whether the buffers existed.

**Coverage.** `vdw_tsmbd_predict`, `vdw_tsmbd_predict_mpi2` and `vdw_tsmbd_mc`.
These use `REFERENCE=golden` because the baseline cannot produce a reference —
it crashes. 1 and 2 ranks agree exactly on energy and to ~1e-8 on forces, the
latter being ordinary reduction-order non-associativity, which is why the
expected outputs are stored per rank count.

---

## 2. `ts+mbd` corrects energies but not forces — NOT A DEFECT

**Resolved 2026-08-04 by the owner of the vdW code: the uncorrected forces are
correct, and the force correction must stay disabled.**

This was reported as a defect and fixed in `113d0b6`; that commit has been
reverted. Do not re-enable the commented-out force lines. The description below
is kept because the observation itself is real and will be noticed again — what
was wrong was the conclusion drawn from it, not the measurement.

Note for anyone revisiting this: `113d0b6` justified enabling the correction by
measuring against `mbd_correction_freq = 1` and finding the corrected forces
~200x closer to it. That agreement is not evidence of correctness — whatever
makes the uncorrected forces right also makes `freq = 1` the wrong reference to
score them against. Re-deriving that measurement is not a reason to reopen this.

With the revert in place `vdw_tsmbd_md` and `vdw_tsmbd_md_mpi2` are back to
`REFERENCE=baseline` and are bit-identical to the pre-refactor binary, so this
path has stronger coverage than it did while the fix was applied.

---

### Original report (retained for context)

On a recompute step the correction is applied to energies and to the virial,
but the corresponding force lines are commented out in the source:

```fortran
!  this_forces_vdw = this_forces_vdw + state%this_forces_vdw_corr
```

The result is that `ts+mbd` returns **MBD energies with TS-scaled forces**.
Confirmed by running the P4 dimer under `mbd` and under `ts+mbd`: energies match
to every printed digit, forces do not (e.g. 0.0867 vs 0.0800 on atom 1).

This is pre-existing and not a consequence of the issue-1 fix — MD has always
behaved this way, and the MD cases are bit-identical across that fix. It is
flagged because inconsistent energies and forces will not conserve energy in
MD, so anyone using `ts+mbd` for dynamics should know. The surrounding
`! REMOVE EVERYTHING UNDER THIS WHEN YOU ARE DONE MERGING MBD` comment suggests
the MBD merge was simply never finished.

Deciding whether to enable the force correction is a question for whoever owns
the vdW code. It would change every `ts+mbd` result, so it cannot be done on
this branch.

*(That decision has since been made — see the resolution at the top of this
section. The correction stays off.)*

---

## 3. The timing report did not account for the run — FIXED

Originally: the end-of-run summary printed e.g. `Miscellaneous: -3.252
seconds`, because that bucket is total minus the sum of the measured buckets
and some buckets were double-counted. `sum_times` in `src/timing.f90` fixed the
double-counting by making one place own the list of parent buckets.

**Reopened and closed properly 2026-08-12.** The sign was right by then but the
report still did not add up: every run reported about **0.42 s** of
Miscellaneous, whatever it was doing. A 1.6 s prediction and a 31.8 s Monte
Carlo walk both reported 0.42 s — a constant, and therefore a setup cost, but
not one any bucket named.

Two things were wrong.

1. **Everything before the main loop but outside `read_input` was unmeasured** —
   `gpu_memory_budget_init`, the option printout, the pre-loop allocation. A new
   `setup` parent now spans `time3` to the top of the loop, with `read_input`
   demoted to a child reported under it. On the 512-atom prediction that is
   0.900 s total against 0.501 s of input and potential files: the other 0.4 s
   was the whole of the old Miscellaneous.

2. **`time%mpi` was used both nested and standalone.** The three broadcasts in
   `read_input_and_gap_files` charged the same bucket as the per-step
   communication, so they sat inside `read_input` *and* were summed as a
   parent — counted twice. They now have their own `mpi_setup`, a child of
   setup.

After both:

| | Miscellaneous before | after |
| --- | --- | --- |
| `xps_predict` | 0.418 s | **0.004 s** |
| `xps_predict_mpi4` | 0.317 s | **0.004 s** |
| `xrd_mad` | 0.430 s | **0.023 s** |
| `gcmc_xps` | 0.436 s | **0.027 s** |

The report also now prints an `Accounted for` line beside `Miscellaneous` and
`Total time`, so the arithmetic is visible rather than something a reader has
to add up; `Electrostatics`, which `sum_times` has always included, is printed
at last; and `vdw` is printed as the parent it is instead of indented under GAP
as though it were one of the GAP children.

Timings are printed and never written to any file `tests/regression/run.sh`
compares, so none of this can move a result.

**Found alongside it: a stray `fort.90`.** Every run wrote one, from a leftover
debug loop in the cleanup section that dumped `forces_vdw` to unit 90 with no
`open` — a copy of the `print_vdw_forces` block above it that escaped when that
block was made conditional. Unguarded and unconditional, and it read
`forces_vdw` without checking it was allocated. Removed.

---

## 4. `mpi_reduce` read uninitialised memory for exp-spectra forces — FIXED

**Found** 2026-08-04 while reading the reduce block for the `contrib_on` change.
Not introduced by it, and not fixed by it.

A contribution family owns a slot in `all_forces` if its *slot* predicate holds:

```fortran
contrib_on(C_PDF) = allocated(this_energies_pdf) .and. params%valid_pdf
```

but its forces are written into that slot under a **stricter** predicate:

```fortran
if( params%do_forces .and. params%exp_forces )then
   all_forces(1:3, 1:n_sites, counter2) = this_forces_pdf(1:3, 1:n_sites)
```

So with `do_forces` set and `exp_forces` unset, a valid `pdf`, `sf`, `xrd` or
`nd` family claims a slice of `all_forces` that is **never written** before

```fortran
call mpi_reduce(all_forces, all_this_forces, 3*n_sites*counter2, ...)
```

`all_forces` is `allocate`d and never zeroed, so that slice is whatever was on
the heap. It is reduced across ranks and unpacked, though under the same
stricter predicate, so the garbage is not read back into `forces_pdf`. The
observable risk is therefore not a wrong force but a trap: a signalling NaN or
a denormal in that slice would fault or stall inside `mpi_reduce`, in a spot
with no obvious connection to the exp-spectra code.

**Why it has not bitten.** Until 2026-08-04 no regression case exercised
`pdf`, `sf`, `xrd` or `nd` at all. The `xrd_predict` case now pins exactly this
configuration — `do_forces` on, `exp_forces` off, all three families valid — so
the slot bookkeeping is protected even though the uninitialised values
themselves are not observable in the compared outputs.

**Fix.** The pack loop now clears the slot of any family that owns one but
contributes no forces:

```fortran
if( contrib(i_contrib)%forces )then
   all_forces(1:3, 1:n_sites, i_contrib) = contrib(i_contrib)%f_src(1:3, 1:n_sites)
   all_virial(1:3, 1:3, i_contrib) = contrib(i_contrib)%v_src(1:3, 1:3)
else if( params%do_forces )then
   all_forces(1:3, 1:n_sites, i_contrib) = 0.d0
   all_virial(1:3, 1:3, i_contrib) = 0.d0
end if
```

Clearing only the affected slots rather than zeroing the whole array keeps the
cost off the slots that are about to be overwritten anyway.

This section previously claimed the fix could not ride on a bit-exact commit
because it changes what `mpi_reduce` sees. That was wrong, and the suite says
so: all 18 cases pass **unchanged**. Each slot reduces independently, and the
garbage was never unpacked, so replacing it with zeros moves nothing that is
read. The defect was a trap, not a wrong number — which is exactly why it
needed fixing and exactly why no test could have caught it.


---

## 5. `mpi_reduce` leaves the receive buffer undefined on non-root ranks — OPEN, by design

Noticed while fixing #4; recorded so it is not mistaken for a new defect.

`mpi_reduce` writes its receive buffer **only on the root rank**. The unpack
loop is not rank-guarded, so on every non-root rank

```fortran
contrib(i_contrib)%e_dst(1:n_sites) = all_this_energies(1:n_sites, i_contrib)
```

copies undefined heap into `energies_soap`, `energies_2b` and the rest.

This is harmless as the code stands: rank 0 owns the MD integration and
broadcasts positions and velocities back out (`turbogap.f90`, the
`mpi_bcast(positions, ...)` calls), so nothing downstream reads a non-root
rank's copy. It is recorded because the same trap as #4 applies -- a
signalling NaN or denormal landing in those arrays could fault in the "Add up
all the energy terms" arithmetic that follows, on a rank whose answer nobody
wants. `mpi_allreduce`, or guarding the unpack with `rank == 0`, would both
close it; which one is right depends on whether any future consumer needs
these per-rank, so it is left to whoever changes that.
---

## 6. `read_options_exp` read an uninitialised substring bound — FIXED

**Found** 2026-08-12 while `turbogap mc` hung on a two-line GCMC deck; fixed
the same day.

Any keyword no earlier family claimed reaches `read_options_exp`, which
dispatches the per-observable keywords on the *tail* of the name:

```fortran
else if (keyword_notrim(i2 - 4:i2) == "range" .or. &
         keyword_notrim(i2 - 8:i2) == "file_data" .or. &
         keyword_notrim(i2 - 8:i2) == "n_samples") then
```

`keyword_notrim` is the name right-justified in a 64-character buffer and `i2`
its last index. When this family was split out of `read_input_file`, both were
left behind in the parent and **re-declared in the child without ever being
assigned**. The substring bounds were whatever the stack held.

**Symptom.** The branch is entered at random. Its body opens with
`backspace(unit)` and then loops `do nw = 1, params%n_exp`, which for a deck
with no experimental data does nothing at all — so the record is un-read and
the routine still reports `keyword_found`. The caller's
`do while (iostatus == 0)` then reads the *same line* again, for ever.

Which keywords reach this family decides whether a deck hangs, and
`max_Gbytes_per_process` — appended by `run.sh` to every case, and handled by
`read_options_gpu`, which is offered the line *after* `read_options_exp` — is
one of them. That is why the existing suite passed: on the baseline binary the
stack happened to hold a value that made the comparison fail. Under
`-finit-integer` the same code segfaults outright, which is how it was found.

**Fix.** Three parts, because assigning the two variables is necessary but on
its own makes things worse:

1. Recompute both from `keyword`, exactly as `read_input_file` does:

   ```fortran
   keyword_notrim = keyword
   keyword_notrim = adjustr(keyword_notrim)
   i2 = len(keyword_notrim)
   ```

2. Move the branch to the **end** of the family's `if` chain. Five keywords —
   `nd_n_samples`, `pair_distribution_n_samples`, `structure_factor_n_samples`,
   `xrd_n_samples` and `exp_n_samples` — end in one of the three suffixes and
   have branches of their own further down, which set the global sample counts
   rather than one observable's. With the suffix test working and placed first,
   it swallowed all of them and the `xrd_*` and `mad_*` cases hung. Last in the
   chain, the dedicated branches keep them and this catches the rest.

3. Claim the line only when the stem names an observable the deck declared. A
   suffix match with no matching label reaches the `backspace(unit)` and does
   nothing, which is the hang again, one keyword away.

**Coverage.** Every new `mc_*` and `relax_*` case; they hang on the baseline,
which is why they are `REFERENCE=golden`. The `xrd_*` and `mad_*` cases, whose
decks carry the keywords this branch dispatches, stay bit-identical — which is
what says the repaired dispatch routes them the same way the accidental one
did, and it is what caught part 2 above when it did not.

---

## 7. `randomize_velocities` accumulated the kinetic energy — FIXED

**Found** 2026-08-12 by an `mc_hamiltonian` run reporting trial energies of
`+105385 eV` on a 55-atom cluster; fixed the same day.

The routine draws velocities from a uniform distribution, computes their
kinetic energy to get an instantaneous temperature, rescales to `t_beg`, then
recomputes the kinetic energy of the rescaled velocities:

```fortran
do i = 1, n_sites
   E_kinetic = E_kinetic + 0.5d0*masses(i)*dot_product(...)
end do
```

with no `E_kinetic = 0.d0` first. The pre-rescaling draw is an absurdly hot
configuration — thousands of eV — so `E_kinetic` came back too large by that
much.

Nothing noticed under plain MD, because `compute_md` recomputes `E_kinetic`
from the velocities on the next step. Under `mc_hamiltonian` the Metropolis
test is on `energy + E_kinetic` and reads this value directly, so **every
`md` move and every relaxation move was rejected**, on any system, always.
The walk still ran; it just never went anywhere.

**Fix.** Zero it first, and recompute `instant_temp` from the rescaled
velocities too, so the reported temperature is the one the configuration
actually has.

**Coverage.** `mc_hybrid_md`.

**Still open, and not fixed here.** The draw itself is uniform on [0,1) per
component, not Maxwell-Boltzmann. Rescaling fixes the mean kinetic energy but
not the distribution, and hybrid MC/MD needs the momenta drawn from the correct
distribution for detailed balance. Changing it would move every existing
`randomize_velocities` MD trajectory, so it is recorded rather than done.

---

## 8. Monte Carlo keyword handling: four defects — FIXED

**Found** 2026-08-12 by driving the whole `mc_*` keyword surface; all fixed
the same day.

1. **`mc_acceptance` and `mc_mu_acceptance` normalised with an integer
   accumulator.** `integer :: k`, summing real weights, uninitialised. Every
   partial sum was truncated: `mc_acceptance = 0.3 0.7` summed to zero and the
   normalisation divided by it. Integer weights survived because their partial
   sums are exact, which is every deck anyone had written. Now `real(dp)`, and
   zeroed before each sum.

2. **`mc_mu_acceptance` read `n_mc_types` values into an `n_mc_mu` array.** Out
   of bounds for any deck with more move types than exchangeable species —
   which is most of them, since a grand-canonical run typically has one species
   and four move types.

3. **`mc_swaps_id` indexed by species instead of by swap slot.**
   `count_swap_species` reads `mc_swaps_id(idx)` for `idx` in
   `1:2*n_mc_swaps`, meaning "the species in slot idx", but the parser wrote
   `mc_swaps_id(i) = i` at the *species* index. With `mc_swaps = "Pd" "Au"` and
   `species = Pd Au H` the two agree by coincidence; `mc_swaps = "Pd" "H"`
   writes past the end of a length-2 array and leaves slot 2 undefined.

4. **The volume move read an undefined particle count.** `get_mc_acceptance`
   sets its local `n_mc_species` only `if (allocated(mc_id))`, then passes it
   to `monte_carlo_volume` as the `N` of the `(N+1)ln(V'/V)` term. A volume
   move needs no chemical potential, and with none configured `mc_id` is
   unallocated and the value undefined. It is also the wrong quantity: the `N`
   in the NPT acceptance ratio is the total particle count. Now `n_sites`.

Two hardening changes went in alongside them, neither of which alters a
currently-working deck:

- `get_mc_move` refuses a `swap` when `n_mc_swaps` is unset instead of
  indexing the unallocated `mc_swaps_id`, and gives up after 1000 rejected
  draws with `mc_move = "none"` rather than spinning for ever on a deck whose
  every enabled move is momentarily impossible.
- The relaxation convergence tests compare `maxval(abs(forces))`, not
  `maxval(forces)`. Three of the four sites had the unsigned form, so a
  configuration whose force components were all negative passed the test
  trivially.

**Coverage.** `mc_moves_relax`, `mc_moves_relax_mpi2`, `mc_volume`,
`mc_planes`, `mc_hybrid_md`.

---

## 9. A successful insertion left `fix_atom` undefined — FIXED

**Found** 2026-08-12, as a seeded `mc_moves_relax` that gave three different
`mc.log` files in three runs; fixed the same day.

`perform_mc_step` reallocates `positions`, `velocities`, `forces`, `energies`,
`species`, `xyz_species` and `fix_atom` whenever the move changes `n_sites`,
then fills them. The first three are zeroed and the next three are written by
`mc_insert_site`. `fix_atom` is written on the removal path and on the
insertion-failed path — and **not on the path where the insertion succeeds**.

Every consumer of `fix_atom` is an `if (.not. fix_atom(j, i))` guard in
`velocity_verlet`, `gradient_descent` and the variable-cell optimizer, so a
relaxation or an MD burst following an accepted insertion held an arbitrary
subset of the atoms fixed: whichever ones the freed heap happened to spell
`.true.`. Nothing crashed and nothing looked wrong — the walk simply relaxed a
different, silently constrained system each time.

Why it went unseen: `fix_atom` is not written to the trajectory, so it leaves
no trace in any output, and the one existing MC case (`gcmc_xps`) sets no
`mc_relax` and no `md` move, so nothing there ever reads it. It takes an
insertion *and* a subsequent integrator step to matter.

**Fix.** Copy the incumbent flags and leave the new atom free:

```fortran
fix_atom(1:3, 1:n_sites - 1) = im_fix_atom(1:3, 1:n_sites - 1)
fix_atom(1:3, n_sites) = .false.
```

**Coverage.** `mc_moves_relax` and `mc_moves_relax_mpi2`, which insert and then
relax. Verified by four concurrent runs of the case agreeing exactly, where
before the fix three sequential runs gave two different answers.

---

## 10. `gd-box` never moved the box — FIXED by replacement

**Found** 2026-08-12; replaced the same day.

`optimize = "gd-box"` alternated: relax the positions until
`|dE| < e_tol*n_sites` and `max|F| < f_tol`, then flip `gd_box_do_pos` and
relax the cell until `|dE| < e_tol*n_sites` and `|dP| < p_tol`, then flip back.

On a 512-atom amorphous carbon cell the position half never reaches its
tolerance, so the flip never happens and **the cell never moves**. `gd-box`
and `gd` produce bit-identical trajectories: 80 steps, final pressure
-3834 bar either way. When the flip does happen, each half then undoes part of
the other's work, and the two halves share `gradient_descent`'s module-level
`initialized`/`gamma_back0`, so the step length one tuned is handed to the
other.

**Fix.** `gradient_descent_positions_and_lattice` relaxes both blocks at once
in the preconditioned variables of Gubler, Finkler, Schaefer and Goedecker,
*Efficient variable cell shape geometry optimization* (2023):

    q_i = A_0 A^-1 x_i          positions in the reference cell, so a lattice
                                step moves the structure affinely and leaves
                                them alone
    A~  = w sqrt(N) A D_0^-1    lattice on the atoms' scale, so one step length
                                serves both blocks

with Barzilai-Borwein steps under an Armijo-Goldstein line search over the
concatenated vector. `w` is the new `gd_box_weight` keyword, default 2.
`gradient_descent_box` and `max_opt_step_eps` are gone; the keyword is still
accepted and ignored so old decks run.

Same system, same 80 steps:

| | old | new |
| --- | --- | --- |
| `gd-box` energy | -4321.801 eV | **-4321.967 eV** |
| `gd-box` pressure | -950 bar | **-23 bar** |
| `gd-box-ortho` energy | -4321.600 eV | **-4321.641 eV** |
| `gd-box-ortho` pressure | -2142 bar | **-32 bar** |

**Coverage.** `relax_gd_box`, `relax_gd_box_ortho`, `relax_gd_box_sheared`,
and `relax_gd` for the unchanged position-only path.

**Caveat.** `fix_atom` now constrains `q`, not `x`. Under a moving cell "this
atom does not move" has no frame-independent meaning; holding `q` fixed holds
the atom at fixed fractional coordinates so that it rides the cell. A deck that
wants an atom pinned in the laboratory frame and a relaxing cell is not
expressible.

---

## 11. The Monte Carlo trial was one integrator step ahead of its own energy — FIXED

**Found** 2026-08-12 by `tests/mc_mpi_neighbors`, which predicts each frame the
walk wrote and compares; fixed the same day.

After an `md` move, or a relaxation following any other move, the main loop
leaves `positions` one integrator step **past** the last force evaluation.
`compute_md` advances them after the energy was computed and stashes the
configuration it was computed at in `positions_prev` — `md.f90` says so in as
many words, "velocities and positions_prev are synchronous, positions is dt
ahead of velocities", and `compute_md` writes `positions_prev` to the
trajectory for exactly this reason.

The Monte Carlo block stored `positions`. So the walk

- accepted or rejected `x_(n+1)` on the strength of `E(x_n)`, and
- wrote frames to `mc_all.xyz` whose `energy=` was not the energy of their own
  coordinates.

On 512 atoms after a 0.5 fs velocity-Verlet burst the second one is about
**1 eV**, which is how it was noticed: a fresh prediction on the frame the walk
had just written disagreed with the walk by that much, while frames from moves
with no integrator behind them — `insertion`, `removal`, `volume` — agreed
exactly.

**Fix.** Rewind by the one step before storing, which also pairs the stored
positions with the stored velocities:

```fortran
if (trial_came_from_md) positions(1:3, 1:n_sites) = positions_prev(1:3, 1:n_sites)
```

**Coverage.** `tests/mc_mpi_neighbors` legs `r1`, `r2`, `r4` are what found it,
and `mc_hybrid_md` and `mc_moves_relax` pin the walk it changes.

**Not fixed.** With `mc_relax_opt = "gd-box"` the *cell* is still one step
ahead, because the variable-cell optimizer advances `a_box` in place and there
is no `a_box_prev` to rewind to. Nothing pins that combination either; see the
coverage gaps in `README.md`.

---

## 12. The soap energy has a kink at one atom of the test cell — OPEN

**Found** 2026-08-12 by `tests/fd_gap`, which is what that suite is for.

On `xps_opt/atoms.xyz` with a soap_turbo-only potential, the x component of the
force on **atom 326** disagrees with a central difference of the energy by
0.5%:

```
 atom dim        analytic     finite diff        rel
  326   0      0.31672675      0.28331000   4.65e-03
  326   1      2.48504288      2.48506000   2.38e-06
  326   2     -1.60710395     -1.60707000   4.72e-06
```

Everything else about that measurement is clean, which is what makes it worth
recording rather than dismissing:

- **It is not the forces in general.** 24 components on 8 other atoms agree to
  ≤ 5e-6. Only this one component of this one atom deviates.
- **It is not noise.** The same geometry gives the same `energy_soap` to all
  eight printed decimals on repeated runs.
- **It is not the step size.** Scanning `E(x)` at ±1, 2, 3 mÅ, the second
  differences are constant to four figures everywhere except across the
  reference point, where they are redistributed between the two neighbouring
  intervals. The energy is smooth either side and kinked at x0.
- **The analytic force sits between the two one-sided slopes** (+0.339 from the
  left, +0.228 from the right) rather than matching either.

Atom 326 has a neighbour 7 mÅ inside the soap_turbo hard cutoff
(`rcut + buffer = 5.0 Å`), which is the obvious suspect, but 7 mÅ is not
crossed by a 1 mÅ displacement, so that is a lead and not an explanation.

**What was done.** Nothing to the code. `tests/fd_gap` excludes atom 326 from
its force check by name, with a comment pointing here, so the leg stays a
working gate on the other 511 atoms rather than a permanent red. Remove the
exclusion when picking this up:

```sh
tests/fd_gap/run.sh soap        # then edit out --exclude-atoms 326
```

**Why it may matter.** A kinked energy is a discontinuous force. Nothing in the
regression suite would see it — every case there computes energies at fixed
geometries — but a relaxation or an MD trajectory passing through such a point
gets a force that does not integrate the energy it is supposed to.

---

## 13. Electrostatics: six defects found by the first run — FIXED

**Found** 2026-09-11, on the first run of `estat_gsf` against a device build.

`estat_gsf` is the only case that reaches the electrostatics path at all: the
CCLi GAP is the only potential in the test data declaring an `atomic_charge`
local property. It is also the only one that compresses from a file. Running it
turned up three separate things.

### a. Compression indices unallocated from a file — FIXED

`src/soap_turbo_gpu` takes the SOAP compression as one index per kept component,
`src/soap_turbo` as the sparse `compress_P` triple. `read_files` filled the index
array only on the `compress_mode` path, so a potential naming a compression FILE
left `compress_soap_indices` unallocated and the hypers broadcast in
`turbogap_setup.f90` indexed it. In the backwards-compatible file form the file
is exactly that list, read into `compress_P_j` with a unit element and a running
row index, so the fix is a copy rather than a second parse. A general
`P_transformation` file has no such list, and a device build now says so and
stops rather than compressing differently from the host.

### b. Negative local properties truncated at zero — FIXED, and it was wrong on BOTH builds

`local_property_predict` clamped every predicted local property at zero:

```fortran
!   Make sure all V are >= 0
    do i = 1, size(V)
       if (V(i) < 0.d0) V(i) = 0.d0
    end do
```

That is right for a Hirshfeld volume and wrong for an atomic charge, which is
negative for half the atoms in any polar system. The host build's charges were
therefore positive-definite before neutralisation, and the electrostatic energy
computed from them was wrong: **-0.085 eV against -11.628 eV**. The device path
never had the clamp, which is why the two builds disagreed, but the host was the
one in error.

The GPU branch had already found this and added `zero_trunc` to the
local-property model for it -- *"This is important -- no truncating the charges;
it doesn't make sense here!"* -- but nothing on the host side ever read the flag.
It is read now: absent means clamp, `hirshfeld_v` is set `.true.` explicitly so
the van der Waals path is unchanged bit for bit, and everything else keeps the
type's default of `.false.`.

With this fixed the two builds agree on the charges to 1e-8, which is the
resolution the output carries.

### c. The batched device electrostatics kernel was wrong — FIXED

Four defects, and none of them the arithmetic:

* `kernel_get_electrostatics_nk` did not advance its index into the global pair
  array when a pair failed the cutoff, so it stuck on the first long pair of
  each site and lost every pair after it -- 2,223 pairs against the host's
  626,282.
* `inclusiveScan` never wrote its last element, because the wrapper turns the
  kernel's exclusive scan into an inclusive one by copying back shifted by one
  and the last value would need the total. The energy kernel had a special case
  for the last site compensating for it.
* The charge-gradient virial used a position vector it never loaded for the
  pair it was working on.
* `compress_P_*` was broadcast and allocated on a device build that never fills
  it, which crashed every multi-rank case.

`estat_gsf` now agrees with the host on every printed digit of the
electrostatic energy, no site differing by more than 1e-9, and the virial to
1.8e-9 relative. The `estat_gpu_batched` keyword that had disabled the kernel is
gone with it.

### d. The device suite's numeric failures — TRACED

Eleven cases failed `--gpu` on numbers alone: the four relaxations,
`neighbors_skin` and the six `xrd_*mad*`. Frame 0 agrees with the host to the
digits the output carries (forces 4e-8, energy 5e-10 relative), and every later
frame drifts further. A host-only control tells round-off from a defect: shift
every input position by 1e-9 A and compare the host with itself.

| case | device needs | 1e-9 A shift needs | tolerance set |
|---|---|---|---|
| `relax_gd` | 3e-5 (1e-5 before issue 22) | 5e-5 | 5e-5 |
| `relax_gd_box` | 1e-5 | 2e-5 | 2e-5 |
| `relax_gd_box_ortho` | 5e-5 | 1e-4 | 1e-4 |
| `relax_gd_box_sheared` | 5e-5 | 5e-5 | 1e-4 |
| `neighbors_skin`, `xrd_mad`, `xrd_mad_mpi2` | 5e-6 | 5e-4 | 2e-5 |
| `xrd_mad_weights` | 5e-6 | 2e-3 | 2e-5 |
| `xrd_mad_data_weights`, `xrd_debye_mad` | 1e-5 | 1e-3 to 2e-3 | 5e-5 |
| `xrd_debye_mad_mpi2` | 2e-6 | 1e-3 | 2e-5 |

"Needs" is the smallest rtol = atol at which every output passes
`compare_tol.py`; for the device, the worst of three runs (two for mpi2). The
MAD cases reach 3e5 K in a step, where a 1e-9 A shift moves frame-0 forces by
1e-5; the relaxations' Barzilai-Borwein step divides differences of gradients.
Each `case.conf` carries its `GPU_RTOL`/`GPU_ATOL` with these numbers.

The relaxations are the weak ones: their tolerance is no tighter than a 1e-9 A
shift, so on the device they catch only what moves a result by more than about
1e-4. Frame 0 of `relax_gd*` on `atoms.xyz` is still checked at the default by
`xps_predict`.

`mad_sf_matrix` and its mpi2 variant were device out-of-memory aborts, not code
faults: unbatched, the matrix route allocates three n_samples x n_pairs buffers,
~8.4 GB, on a 5.6 GB card, and budgeting was opt-in. It is on by default now
(issue 21); in three batches the device agrees with the host at the default
tolerance.

`gcmc_xps`, `gcmc_xps_mpi2` and `vdw_tsmbd_mc` failed on master's device build on
two virial components the host writes as zero: issue 18.

---

## 14. The frozen baseline was stale: 14 cases, one cause — RESOLVED by re-baselining

**Measured** 2026-09-11, by triaging every failing case rather than reading the
diffs.

Every case whose `case.conf` says `REFERENCE=baseline` fails, and every case
that says `REFERENCE=golden` passes. That is **14 of 14** against **24 of 24**.
So this is not fourteen problems; it is one, and it is the reference.

**What differs.** Only `energy_soap`, and only in the last digit it prints:

```
baseline e6eb1aa   energy_soap=-8173.42514464
current            energy_soap=-8173.42514465
```

1.2e-12 relative. `energy_2b`, `energy_3b` and `energy_core_pot` are bit-identical,
and so is every derived file a case writes -- for `xrd_predict`, all four pair
distributions, all four structure factors, the xrd prediction and both exp files
are identical, and only `trajectory_out.xyz` differs, by 5e-8 absolute.

**What the size of the failure tracks** is how much the case amplifies that
round-off, not how wrong it is:

| case | kind | worst absolute |
|---|---|---|
| `xrd_predict` | single-point predict | 5e-8 |
| `co_predict` | single-point predict | 1.5e-6 |
| `co_md` | molecular dynamics | 4.3e-5 |
| `relax_gd` | gradient-descent relaxation | 7.2e-2 |

A relaxation follows a path, and two paths that start 1e-12 apart separate.

**It is not the batch decomposition**, which is the explanation this file used
to give. Running `co_predict` against the
baseline binary at `max_Gbytes_per_process = 1.0` and at `64.0` -- many batches
and one -- gives the *same* worst deviation, 2.5e-7, to every digit. Regrouping
the partial sums does not produce this and does not remove it.

**It is not `soap_radial_legacy_filter` either.** That switch defaults to
`.true.` and is doing its job: turning it off moves `energy_soap` by 2.5e-4,
which is four orders larger and plainly a different approximation, while leaving
it on reproduces the baseline to 1e-8. What remains is an implementation
difference in the SOAP path itself -- master takes its soap_turbo from a
submodule whose compression API is not the one `e6eb1aa` was built against, and
a different implementation of the same arithmetic differs in the last bits.

**So there is nothing to fix in the code.** The bit-exact contract these 14
cases encode -- "the driver refactor must not move a digit" -- was met and is
now finished: master is 165 commits past `e6eb1aa` and has deliberately changed
the SOAP path since. The cost of leaving it is that the suite can never be
green, and a suite that is always red cannot show a new regression.

**Resolved 2026-09-11 by re-baselining**, at the GPU merge commit. The
alternatives were to convert the 14 cases to golden, which would have dropped
the bit-exact comparison they are good at, or to leave them red and read the
suite as "14 known, 0 new", which works only for as long as everyone remembers
the 14. What they assert now is what the other 24 already did: that behaviour
does not drift from here.

`run.sh` no longer hard-codes the reference binary's name. It reads
`baseline/COMMIT`, so the next re-baseline is a one-line change to that file and
cannot leave the suite quietly comparing against the previous binary.

Re-baselining is not a way to green a failing suite and should not become one.
What made it right here is that the difference had been measured and explained
first, and the contract being retired had demonstrably been met.

---

## 15. `gd-box-ortho` did not converge — FIXED

**Measured** 2026-09-12 by `tests/relaxation/`, which drives each relaxation
mode to convergence rather than stopping it after fifteen steps.

`optimize = "gd-box"` relaxes a 512-atom cell to `max|F| < 0.002` in 149
frames. `optimize = "gd-box-ortho"` on the same structure, the same tolerances
and the same energy criterion **never gets there**: it runs to the 800-step cap
with `max|F| = 0.0065`, three times its tolerance and thirty times what the
unconstrained relaxation reaches.

It is not the constraint being violated, and not the energy going the wrong
way. The test checks both:

* the six off-diagonal lattice components move by **0.0** over the whole run,
  so the orthorhombic constraint is exactly honoured;
* the energies come out in the order the degrees of freedom demand,
  `gd` -4321.5890 → `gd-box-ortho` -4321.6415 → `gd-box` -4321.9728, each mode
  reaching no higher than the one with less freedom.

So the constrained minimisation is finding a lower energy than position-only
relaxation, in the right subspace, and then failing to settle the atoms in it.
The convergence test in `turbogap_md.f90` is the same expression for both modes
(`|dE| < e_tol*N`, `|dP| < p_tol`, `max|F| < f_tol`), so the difference is in
the step the optimiser takes, not in when it agrees to stop.

**What it was.** The backtracking line search had no bound. Armijo accepts a
step when the energy falls by at least `gamma*0.5*|g|^2`, and each rejection
halves `gamma` -- which halves the decrease being demanded. But the decrease
actually available near a minimum is second order in `gamma`, so below some step
size the demand sits under the energy's own numerical resolution and can never
be met again. The search then halves for ever, the step reaches zero, and a zero
step means the forces never change, so nothing can recover. 115 of 120
iterations were spent backtracking.

`gd-box` escaped it only by luck: its off-diagonal lattice components keep the
Barzilai-Borwein history varied enough to land on a workable step.

**The fix.** A search that has halved ten times has cut the step a
thousandfold and is not going to succeed. What is stale at that point is the BB
history, not the point, so it restarts: a fresh steepest-descent step of
`max_opt_step` in the largest gradient component, exactly as the first
iteration takes.

`gd-box-ortho` now converges in 146 frames at `max|F| = 0.00184`, and reaches
**-4321.6445** where it used to stop at -4321.6415 -- it was stuck, not
converged. The four relaxation regression cases are unchanged: they run fifteen
steps, and the restart needs ten consecutive rejections, so it never fires
there.

---

## 16. Electrostatic forces and virial were not the gradient of the energy — FIXED

**Found** 2026-09-22 by `tests/estat_fd`: a central difference of the
electrostatic energy (method on minus `estat_method = "none"`) on a nine-atom C/Li
cluster, at one rank and at three. Every method failed at one rank; `gsf` forces
were off by O(1) eV/A and its virial by up to 70%. Seven defects:

* **The neutralisation was not differentiated** (all methods, both builds).
  `compute_estat` subtracts the mean charge, so each charge depends on every
  atom, but the forces used the raw charge gradients. The missing term is
  (1/N) sum_i dE/dq_i times each charge gradient. `add_neutral_charge_gradients`
  adds it, once `comm_sum_all` has made the sum global.
* **The pair virial was counted twice** (all methods, both builds). Each pair is
  visited from both ends and each visit added the whole pair's virial. The 2b
  term halves at the end; these now halve per visit.
* **`gsf` read a slice with a global index**: `charges(neigh_id)`, `charges`
  being this rank's slice. Rank 0 read the right charges by accident; every other
  rank read them shifted by `i_beg - 1`, or past the end: 57 eV/A on the test
  cluster at three ranks. It reads `neighbor_charges` now.
* **The `gsf` self-energy force** used the centre's last neighbour pair instead
  of the SOAP pair, and the wrong sign. The self term is now part of dE/dq_i.
* **`direct` and `dsf` dropped q_i q_j k from the pair force**; their energy and
  inner-damping term carry it.
* **`direct` and `dsf` added the pair force at the slice index** `center_i` in a
  full-width array: wrong on every rank with `i_beg > 1`.
* **`der_damping_function_cosine` was missing a factor pi**, so every pair in
  the inner-cutoff transition had the wrong force (`direct`, `dsf`).

The device kernel had the first two. It halves the pair virial and returns its
sum of dE/dq_i, and the host adds the same correction.

`estat_gsf` is re-blessed: its energy is unchanged, its forces move by up to 0.10 eV/A and its virial by up to 11.7 eV (xx 2141.22 to 2135.94).

---

## 17. Nested sampling picked walkers from a clock-seeded generator — FIXED

The walker to clone came from `irand()`, seeded by `srand(int(time1*1000))` with
`time1` the seconds since boot. `random_seed` does not reach it, and past 24.86
days of uptime the `int` overflowed to a constant, which is why runs looked
reproducible until alt rebooted. It is `random_number` now, which `random_seed`
seeds. The seed differs by rank; only root's pick matters, because the cloned
state is broadcast from root at the end of the step. `nested_sampling` pins the
path, which had no case.

---

## 18. A frame that computed no forces wrote an unset virial — FIXED

`results_prepare` zeroed the total virial only under `do_forces`, so an MC
evaluation without forces wrote, and MC's instantaneous pressure read, whatever
the array held. The host held zero. Master's device build wrote -1.42e-6 and
6.97e-6 into components 3 and 7, the same numbers on two unrelated systems
(`gcmc_xps`, `vdw_tsmbd_mc`). It is zeroed for every frame now.

---

## 19. Dispersion forces: two defects — FIXED

**Found** 2026-09-22 by `tests/vdw_fd`, a central difference of the dispersion
energy (method on minus `vdw_type = none`) on the P4 dimer.

* **TS dropped each atom's own volume gradient.** The Hirshfeld term was applied
  only to pairs inside the TS window, `vdw_rcut_inner < r < vdw_rcut`, which
  leaves out the centre at r = 0. Forces were off by 1-2%; they now agree to the
  difference's resolution.
* **The MBD two-call path kept only the second call's forces.** With
  `vdw_2b_rcut > vdw_mbd_rcut` and `vdw_mbd_norder > 2` the driver calls MBD for
  the two-body part at the long cutoff and again for the many-body part at the
  short one, into the same arrays. The routine accumulated energies but zeroed
  forces, virial and local virial on entry, so the energy was the sum and the
  forces were the many-body part alone, 17 times too small on the dimer. It
  accumulates all four now. Every caller zeroes them first, so a single call is
  unchanged bit for bit, and the split's forces now exceed the old ones by the
  forces of a lone `vdw_mbd_norder = 2` call to 1e-8. `vdw_mbd_split` pins the
  path.

---

## 20. MBD forces are not the gradient of the MBD energy — OPEN

On the P4 dimer, single-call MBD forces disagree with a central difference of
the MBD energy by 3%, and the virial by 1.8%. No switch removes it:

| variant | worst force error |
|---|---|
| defaults | 3.0% |
| `vdw_mbd_cent_appr = .false.` | 3.2% |
| `vdw_hirsh_grad = .false.` | 1.0% |
| every volume held at `vdw_v0` (zero volume model) | 4.2% |
| volumes held, SCS and local cutoffs at 4 A, clear of every pair | 6.2% |

TS forces, from the same volumes in the same harness, agree to 1e-4, and holding
the volumes fixed does not remove the MBD error, so neither the volume
derivatives nor the harness is the cause: it is in the force assembly of
`get_mbd_energies_and_forces`. Reproduce with `tests/vdw_fd/run.sh mbd`.

---

## 21. Device memory sizing was opt-in — CHANGED

`gpu_mem_fraction` defaulted to 0, so a device run sized nothing from the card
unless asked, and `mad_sf_matrix` aborted out of memory with defaults. It
defaults to 0.8 now, as `mem_fraction` does on the host. The device path also
overwrote an explicit `max_Gbytes_per_process`, which the keyword's own
documentation says it does not do; an explicit value is kept now, as on the host.

---

## 22. The frozen baseline was stale again: master's own changes, then the CPU speedups — RESOLVED by re-baselining

**Measured** 2026-12-23 from a fresh clone on alt. Master `5229af6` already
fails all 13 `REFERENCE=baseline` cases against `85b3a33`. Three of its commits
account for that, found by running `co_predict`, `xps_predict`, `vdw_mbd`,
`co_md` and `relax_gd` along the first-parent line and comparing every per-atom
number and energy field:

| commit | what changed | effect against `85b3a33` |
|---|---|---|
| `41db6d8` 2026-10-01 | virial and stress written `1X,F15.7`, was `F16.8` | every case writing them; single points differ in nothing else, by the 5e-8 of rounding to seven decimals |
| `a601443` 2026-10-30 | `energy_xps` (squared_diff) shared over the spectrum's sites; each site used to carry all of it | `xps_mad_*` E_exp 1081.28 -> 2.11 eV over 512 sites, E_pot with it, forces and positions to 6e-8 over all frames; `gcmc_xps` accepts a different move at step 3 |
| `fd0b2f6` 2026-11-19, merge `8581780` | SOAP forces contracted against the expansion | single points byte-identical; trajectories drift, `co_md` 1e-6, `relax_gd` 8.6e-6 |

By `fd0b2f6`'s own message, `bc2407a` (force families summed before the
replicated reduce) also moves `xps_mad_diamond_mpi2`. `xps_mad_diamond`'s
`case.conf` still describes E_exp as n_sites gamma D^2 / 2, from before
`a601443`.

The CPU speedups (perf/cpu-gpu-speedups) move the host further, each commit by
reordering a sum. Every commit's host build against its parent's: of the 36 that
change code, three move the single points and five the `co_md` and `relax_gd`
trajectories; the other 31 are bit-identical on all four.

| commit | what moves | `co_predict` worst | `xps_predict` worst | trajectories |
|---|---|---|---|---|
| `4ad858f` 2b Gaussian sums vectorised, exp written out | `energy_2b` 3.6e-12 relative | 2e-7 (virial) | 1e-7 | both |
| `94ba15f` 3b pol sums vectorised over triplets | full precision only | identical | identical | both |
| `e941fac` force dgemm without the sparse points' zeros | forces | 1e-8 | identical | `co_md` |
| `7148ac4` soap_turbo radial, angular and contraction | full precision only | identical | identical | both |
| `66a6970` pair angles' sines and cosines from the pair vector | `energy_soap`, forces | 1e-8 | 1e-8 | both |

The whole branch against master: single points 2e-7 at most, `co_md` 1.9e-5
and `xps_mad_diamond` 1.1e-4 (both the pressure), `relax_gd` 5.9e-2 (pressure,
1.6e-5 relative at step 13). At frame 0 the differences are round-off (`co_md`
pressure 6e-12 relative, `relax_gd` 5e-11). `relax_gd`'s 1.6e-5 stays inside
the 5e-5 its `case.conf` records for a 1e-9 A shift of the input positions on
the host alone.

On the device, `relax_gd` needs 3e-5 against the host in each of three runs,
where master's device build needs 1e-5; the 1e-9 A control needs 5e-5 on both
host builds. Its `GPU_RTOL` and `GPU_ATOL` go from 2e-5 to 5e-5, one step above
the device's worst as 13d sets them.

**Resolved 2026-12-23 by re-baselining** at the branch tip `dad5f1a`, soap_turbo
`e0b8072`. It retires a format change, an energy fix that `tests/xps_fd` checks
against finite differences, and reordered sums measured to the commit. The
golden cases are not touched here: master already fails them, before the
branch, on both machines checked.
