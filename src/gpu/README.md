# `src/gpu` — the device backend

Everything TurboGAP runs on a GPU lives here. It used to live in three files in
`src/`: `cuda_wrappers.cu` (2684 lines), `gpu_exp.cu` (1709) and `3b_final.cc`
(886). The split is by **what is computed**, in three groups.

| prefix | what it is | who calls it |
| --- | --- | --- |
| `gpu_*` | infrastructure — memory, BLAS, scan primitives | both groups below |
| `gap_*` | the interatomic potential: 2b, 3b, soap_turbo | `gap_backend_gpu.f90`, `gap_interface.f90` |
| `mad_*` | the experimental-data path: pdf, structure factor, electrostatics | `exp_interface.f90`, `turbogap_exp.f90`, `electrostatics.f90` |

## The files

**Infrastructure**

- `gpu_common.h` — the HIP/CUDA includes, `gpuErrchk`, `TG_CHECK_LAUNCH`.
  Included by every `.cu` here and nothing else.
- `gpu_memory.cu` / `.h` — the device memory ledger and its OOM report, the
  `hipMallocAsync`/free/memcpy wrappers, the pinned host allocator, device
  enumeration and selection, `gpu_meminfo`, the debug pointer printers.
- `gpu_blas.cu` / `.h` — hipBLAS handle lifetime and the dense products
  (`mmul_t_n`, `mvmul_n`, `mmul_n_t`, `dgemm_n_n`).
- `gpu_scan.cu` / `.h` — block reduction, recursive reduction, and the
  integer scan: tile totals, one block's scan of them, then each tile offset
  by its total. The MAD neighbour lists, the scatter and the device-built
  lists and batches use it.

**GAP** (declarations in `gap_gpu.h`)

- `gap_predict.cu` — kernel power `k^zeta`, the `e0` offset, and the two
  mat-vec products over the sparse set.
- `gap_2b.cu` — the two-body descriptor and the core repulsive potential, each
  in one launch over every descriptor: a thread per pair, then a thread per
  site sums its pairs in list order. With `interpolation_tables` a 2b
  descriptor whose host table passed its check (`tab2b_get` in `gap_2b_sums.f90`)
  interpolates that table instead of summing its sparse points. The core
  potential's cubic spline, `gpu_spline`/`gpu_spline_der`, lives here.
- `gap_neighbors.cu` — the orthorhombic neighbour list built on the device,
  entry for entry as `build_neighbors_list` builds it, for runs where only the
  device reads the list; checked against the host's on a schedule.
- `gap_pair_geometry.cu` — the pair distances and vectors of the neighbour
  list, formed from the positions by the host's orthorhombic minimum image,
  bit for bit, so a kept list needs only the positions uploaded.
- `gap_3b.cc` — the three-body descriptor. **Stays `.cc`** so the Makefile
  compiles it with `$(CC)`, which passes `-std=c++20`; it needs `<numbers>` and
  `<bit>`. One warp per site (`kernel_3b`): the lanes compact the site's
  in-range neighbours into shared memory with a ballot, then take each triplet
  together, splitting its sparse points and summing four scalars from which
  the energy, forces and virial follow, as `get_3b_energy_and_forces` in
  `gap.f90` does.
- `gap_soap_radial.cu` — the poly3 and poly3gauss radial expansions and their
  derivatives, plus the global scaling. Two ~200-line kernels; on a GH200 this
  is where `ncu` measures 5.5% achieved occupancy. With `interpolation_tables`
  the non-central poly3gauss pairs come off a table in r cached on the device,
  built by the exact routine and checked at every interval midpoint; rejected
  intervals stay exact. That kernel also applies the global scaling.
- `gap_soap_angular.cu` — associated Legendre arrays, the `exp(i m phi)`
  coefficients and their derivatives, and the `cnk` contraction. For
  `gpu_soap_pair_contract` (`gpu_get_exp_coeff_contract`) only the
  coefficients and a small per-pair record are formed; the contraction forms
  the derivatives from the coefficients themselves.
- `gap_soap_batch.cu` — a SOAP batch built from the neighbour list the device
  keeps, array for array as `prepare_gap_soap_batch` builds it on the host;
  `compute_soap` checks the first batch of each list against the host's.
- `gap_soap_descriptor.cu` — the power spectrum from `cnk`, its normalisation,
  the radial/azimuthal/polar derivatives and their conversion to Cartesian, and
  the transposes those need. Also `gpu_soap_pair_contract`, which forces and
  local-property gradients use instead: dE/dq taken back through the
  normalisation and the power spectrum to one vector per site and expansion
  coefficient, so the pairs x n_soap derivatives are never formed. Only a dipole
  model and `write_derivatives` still build them.
- `gap_soap_forces.cu` — contraction of the Cartesian derivatives into forces
  and the virial, and the same for local properties; with no derivatives, the
  per-pair gradients come from `gpu_soap_pair_contract`.
- `gap_mbd.cu` — many-body dispersion (`vdw_type = mbd`, central
  approximation, `vdw_mbd_device`): for one site, every pair's values as a
  3 x 3 block (each frequency's matrix is the first scaled per atom, so only
  the first is formed), the energy series as four products of the block
  matrix with 3 x n_freq columns, and the 2b force pass over the pairs that
  move with the central atom. Each host thread hands its own sites over on
  its own stream and device allocation (`mbd_gpu_site`, `mbd_gpu_force`);
  the pair list, the SCS solves and the frequency integrals stay on the
  host, and so do sites with fewer than `vdw_mbd_device_min_pairs` pairs.

**MAD** (declarations in `mad_gpu.h`)

- `mad_pdf.cu` — the pair distribution function: pair counting inside the pdf
  cutoff, compaction into `k`-indexed buffers, the kernel density estimate of
  `g(r)` and its derivative, and the reduction over pairs. The batched route
  uses the windowed kernels at the end of the file: every pair tagged with its
  species pair and compacted once, then each sample summed over the pairs whose
  9 sigma window holds it (the samples the host evaluates), in a fixed order:
  a block's pairs are bucketed by their window's first sample, so a sample
  visits only the pairs that can reach it. No `n_pairs x n_samples` array.
  In an orthorhombic cell at least three pdf cutoffs wide, the pairs
  themselves are built here too (`gpu_pdf_cells_*`): sites binned in cells of
  rc/2 or more, a warp per site over the +-2 stencil, hits placed by ballot and
  popc so the list has a fixed order in the host's layout; a count pass sizes
  the batches before the fill. The host list then stops at the potential's
  cutoff (`gpu_pdf_neighbors`, `pdf_list_rcut` in `turbogap_setup.f90`).
- `mad_xrd.cu` — the structure factor forces: each pair's force as one sum of
  the pdf derivative against w = S^T (residual x scattering factor), and their
  collection into forces and the virial. On the batched route each pair
  rebuilds its kernel over its window, by recurrence from its nearest sample,
  and contracts it with its channel's w (`gpu_xrd_window_forces`), with nothing
  stored between the pdf and the forces but the compacted pairs. A pair's
  reverse has the opposite force, so each site sums its own pairs' (and their
  virial) in list order rather than scattering them onto neighbours.
- `mad_electrostatics.cu` — shifted-force Coulomb (GSF). Grouped here rather
  than with GAP because it is reached from the same experimental-prediction
  driver and shares the pair compaction, but it is a separate physical model
  from pdf and xrd.

`orthonormalization_kernels.cc` is disabled in the Makefile, not dead; it is
kept for possible reintegration.

## Things the split had to decide, and why

**Kernel launches cannot cross a translation unit.** Without `-rdc=true` a
`<<<>>>` needs the kernel's definition in the same object file. Only one kernel
was launched from two places that are now separate files —
`kernel_multiply_flags`, from the pdf and electrostatics pair counters — so it
gained a host launcher, `gpu_multiply_flags` in `gpu_scan.cu`, computing the
geometry both call sites computed inline. Every `__device__` helper turned out
to be used by exactly one of the new files and simply moved with its callers.
If a future kernel is needed from two files, add a launcher; do not turn on
`-rdc=true` for it, which costs register pressure everywhere.

**`tpb` is per-file and deliberately not unified.** `cuda_wrappers.cu` used 64
and `gpu_exp.cu` used 512, and every kernel was tuned against its own file's
value. Each new file carries the value of the file its code came from. A single
shared `tpb` would silently retune a dozen kernels at once.

**The two `gpuAssert`s had drifted** — the `cuda_wrappers.cu` copy dumped a host
backtrace, the `gpu_exp.cu` copy did not. `gpu_common.h` keeps the backtrace
version, because behind a thin C shim the wrapper's own file and line name the
shim, and only the backtrace lets `addr2line` name the Fortran call site.

**The headers were generated from the definitions** when the sources were
split, not typed. Their only job is to fail the build when a signature drifts,
which a hand-written copy would not reliably do.

Dropped in the move, both dead: a file-scope `int counter = 0` that no
uncommented line read, and a commented-out `atomicDoubleAdd` superseded by the
native double `atomicAdd`.

## Adding a kernel

1. Put it in the file named after the physics. If it needs a new group, add a
   `gap_`/`mad_`-prefixed file and a line in `SRC_CUDA` in the Makefile.
2. If it is reachable from Fortran, add the `extern "C"` entry point and
   declare it in `gap_gpu.h` or `mad_gpu.h`, matching the definition exactly.
3. The Makefile lists `src/gpu/*.h` as a prerequisite of every object here, so
   a header edit rebuilds all of them. Nothing else needs touching.
