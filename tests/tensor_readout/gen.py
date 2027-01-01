#!/usr/bin/env python3
"""Synthetic two-species tensor models (random sparse sets and alphas) for an end-to-end check.

gen.py          model files under gap/, as run.sh stages them
gen.py --flat   every file in the current directory, as a regression case's
                files/ directory holds them (tests/regression/cases/tensor_*)
--small         fewer sparse points and a shorter SOAP vector: the same terms
                and code paths in a tenth of the lines (the regression cases)

The random numbers are drawn in a fixed order from one seed, so the files are
the same on every run.
"""
import os
import sys

import numpy as np

FLAT = '--flat' in sys.argv[1:]
SMALL = '--small' in sys.argv[1:]
G = '' if FLAT else 'gap/'           # where the model files go, as the .gap file names them

N_SP = 2                             # species C, O
N_MAX, L_MAX = (2, 2) if SMALL else (3, 3)
N_SOAP = (N_SP * N_MAX) * (N_SP * N_MAX + 1) // 2 * (L_MAX + 1)
RC_SOAP, RC_READ, RC_BOND = 3.5, 3.0, 4.5
N_CH, N_CROSS_CH, N_BOND_CH = 3, 2, 2
N_SPARSE = 3 if SMALL else 9
BOX = 6.0
N_ATOMS = 12


def unit_columns(a):
    return a / np.linalg.norm(a, axis=0)


def dump(name, a):
    """One value per line, column after column."""
    np.savetxt(G + name, a.T.reshape(-1), fmt='%.17e')


def soap_block(central, extra):
    return f"""gap_beg soap_turbo
n_species = 2
species = C O
central_species = {central}
rcut = {RC_SOAP} {RC_SOAP}
buffer = 0.5 0.5
atom_sigma_r = 0.5 0.5
atom_sigma_t = 0.5 0.5
atom_sigma_r_scaling = 0. 0.
atom_sigma_t_scaling = 0. 0.
amplitude_scaling = 1. 1.
n_max = {N_MAX} {N_MAX}
l_max = {L_MAX}
nf = 4. 4.
central_weight = 1. 1.
scaling_mode = polynomial
basis = "poly3"
radial_enhancement = 0
zeta = 2
delta = 0.7
{extra}gap_end

"""


def main():
    rng = np.random.default_rng(7)

    # structure: random positions at least 1 A apart in a periodic cube
    pos = []
    while len(pos) < N_ATOMS:
        p = rng.random(3) * BOX
        if all(np.linalg.norm((p - q + BOX / 2) % BOX - BOX / 2) > 1.0 for q in pos):
            pos.append(p)
    species = ['C' if i % 3 else 'O' for i in range(N_ATOMS)]
    with open('atoms.xyz', 'w') as f:
        f.write(f'{N_ATOMS}\nLattice="{BOX} 0 0 0 {BOX} 0 0 0 {BOX}" Properties=species:S:1:pos:R:3 pbc="T T T"\n')
        for s, p in zip(species, pos):
            f.write(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n')
    if G:
        os.makedirs(G, exist_ok=True)

    qs = [unit_columns(rng.random((N_SOAP, N_SPARSE))) for _ in range(N_SP)]
    for cs in range(N_SP):
        dump(f'Qs_{cs + 1}.dat', qs[cs])

    # energy model, only used to make turbogap write its SOAP vectors
    with open(f'{G}energy.gap', 'w') as f:
        for cs in range(N_SP):
            np.savetxt(f'{G}alphas_e_{cs + 1}.dat', rng.random(N_SPARSE) - 0.5, fmt='%.17e')
            f.write(soap_block(cs + 1, f"desc_sparse = '{G}Qs_{cs + 1}.dat'\n"
                                       f"alphas_sparse = '{G}alphas_e_{cs + 1}.dat'\n"))

    n_k1 = N_CROSS_CH * N_SP
    models = [('dip', 'dipole', 3, 0, N_CH * N_SP),
              ('pol', 'polarisability', 6, N_CROSS_CH, 2 * N_CH * N_SP + n_k1 * (n_k1 + 1) // 2)]
    if not SMALL:
        # a polarisability model without the cross group
        models.append(('pol0', 'polarisability', 6, 0, 2 * N_CH * N_SP))
    for tag, target, dim, n_cross_ch, n_cols in models:
        n_cols_bond = dim // 3
        # bond_l_max 2, except 3 for the full-size polarisability model, so the
        # end-to-end test covers an order other than 2 (the --small regression
        # models keep 2)
        bond_l_max = 3 if tag == 'pol' and not SMALL else 2
        n_bond = N_BOND_CH * N_BOND_CH * N_SP * (bond_l_max + 1)
        with open(f'{G}{tag}.gap', 'w') as f:
            f.write(f"gap_beg tensor_readout\ntarget = {target}\nrcut = {RC_READ}\nn_channels = {N_CH}\n"
                    f"cross_channels = {n_cross_ch}\nspecies_pairs = .true.\n"
                    f"use_soap = .true.\nuse_2b = .false.\nuse_3b = .false.\nuse_bond = .true.\n"
                    f"bond_channels = {N_BOND_CH}\nbond_l_max = {bond_l_max}\ngap_end\n\n")
            for cs in range(N_SP):
                np.savetxt(f'{G}alphas_{tag}_{cs + 1}.dat', rng.random((N_SPARSE, n_cols)) - 0.5, fmt='%.17e')
                f.write(soap_block(cs + 1, f"n_columns = {n_cols}\ndesc_sparse = '{G}Qs_{cs + 1}.dat'\n"
                                           f"alphas_sparse = '{G}alphas_{tag}_{cs + 1}.dat'\n"))
            for bt in range(1, N_SP * N_SP + 1):
                m = 1 + (bt + 1) // 2 if SMALL else 5 + bt   # blocks of different sizes
                q = np.vstack([unit_columns(rng.random((n_bond, m)) - 0.5),
                               unit_columns(rng.random((N_SOAP, m))),
                               unit_columns(rng.random((N_SOAP, m)))])
                dump(f'bond_{tag}_{bt}.dat', q)
                np.savetxt(f'{G}bond_alphas_{tag}_{bt}.dat', rng.random((m, n_cols_bond)) - 0.5, fmt='%.17e')
                f.write(f"gap_beg site_bond\nbond_type = {bt}\nrcut = {RC_BOND}\nn_bond = {n_bond}\n"
                        f"zeta = 2\ndelta = 0.3\nn_columns = {n_cols_bond}\n"
                        f"desc_sparse = '{G}bond_{tag}_{bt}.dat'\n"
                        f"alphas_sparse = '{G}bond_alphas_{tag}_{bt}.dat'\ngap_end\n\n")

    for tag in ['energy'] + [m[0] for m in models]:
        with open(f'input_{tag}', 'w') as f:
            f.write(f"atoms_file = 'atoms.xyz'\npot_file = '{G}{tag}.gap'\nn_species = 2\n"
                    f"species = C O\nmasses = 12.01 15.99\n")
            if tag == 'energy':
                f.write("write_soap = .true.\n")


if __name__ == '__main__':
    main()
