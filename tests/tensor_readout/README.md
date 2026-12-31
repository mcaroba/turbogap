# Tensor readout test

Checks the dipole and polarisability models (`tensor_readout` and `site_bond`
blocks of a `.gap` file) against an independent evaluation of the same formulas.

```sh
make
tests/tensor_readout/run.sh
```

Non-zero exit means the program and the reference disagree by more than the
tolerance. Nothing is downloaded and no trained model is needed.

| variable              | meaning                                          |
| --------------------- | ------------------------------------------------ |
| `TURBOGAP_BIN`        | binary under test (default `bin/turbogap`)       |
| `TURBOGAP_PYTHON`     | python with numpy (default `python3`)            |
| `TURBOGAP_RANKS`      | MPI ranks for the tensor runs (default 3)        |
| `TURBOGAP_TENSOR_TOL` | relative tolerance (default `1e-10`)             |
| `TURBOGAP_KEEP`       | keep the staging directory                       |
| `LIBDIR`, `INCDIR`    | library and modules `tensor_test` is built against (default `lib`, `include`) |
| `MPIFC`, `FFLAGS`, `LIBS` | compiler, flags and libraries for `tensor_test` |

## Unit checks

`tensor_test.f90` checks each routine of the tensor path (the kernels in
`src/tensor_methods.f90`, `get_readout_sizes` and `add_bond_blocks`) against
numbers worked out by hand, one labelled check per feature. `run.sh` builds it
against `lib/libturbogap.a` from `make` and runs it first.

## What is being compared

`gen.py` writes a 12-atom C/O periodic cell and three models, each with two
soap_turbo blocks and four site_bond blocks: a dipole model (`bond_l_max = 2`),
a polarisability model with the cross group (`cross_channels = 2`,
`bond_l_max = 3`) and one without it (`pol0`, `cross_channels = 0`). The
sparse sets and weights are random numbers: the predictions mean nothing
physically, but every term of the model contributes to them.

`ref.py` evaluates the model with numpy: neighbours by brute force over
periodic images, the readout geometry, the site scalars, the bond descriptors
(as a plain double loop over bonds) and the two-ended bond kernel. The one thing
it does not compute itself is the SOAP descriptor. It takes the SOAP vectors
that an ordinary energy run of the same descriptor writes with `write_soap`.

So the test covers the parsing of the model files, the readout and bond maths,
the sum over MPI ranks and the output, and it shows that the tensor code path
(`get_tensor_soap`) builds the same SOAP vectors as the energy code path
(`get_gap_soap`). It does not show that a model trained in Python is
reproduced: that needs a trained model and its Python predictions, which are
not part of the repository. A third run checks that `which_atom` is reset to
all atoms.

## Refusals

After the comparison, `run.sh` breaks the model or its run one way at a time
and requires each run to stop with exit status 1 and its own error message,
rather than run on to an answer. The cases cover the `tensor_readout` block
(target, species, radial basis, cutoff function, flags, channels and orders),
the `site_bond` blocks (order, sizes, files, layout of the sparse file, shared
rcut and SOAP length), the `soap_turbo` blocks of a tensor model, blocks a
tensor model cannot hold, keyword values of the wrong type, and the run
settings the tensor path does not implement (MD and MC modes, nested sampling,
IR, vdW, domain decomposition, `write_soap`). Not covered: the GPU build
refusal, i-PI mode (the same check as MD) and corrupted values inside a data
file.
