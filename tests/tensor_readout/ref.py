#!/usr/bin/env python3
"""Independent reference for the tensor models: the frame total from the formulas.

Usage: ref.py dip|pol, run in the directory run.sh stages. The model is read
from gap/<tag>.gap and the files it names; the cell from atoms.xyz. The one
thing not computed here is the SOAP descriptor: the vectors are the ones the
energy code path wrote (soap_1.dat, soap_2.dat).
"""
import itertools
import re
import sys

import numpy as np


def read_gap(path):
    """The blocks of a .gap file as (block type, {keyword: value string})."""
    blocks = []
    for line in open(path):
        words = line.split()
        if not words:
            continue
        if words[0] == 'gap_beg':
            blocks.append((words[1], {}))
        elif words[0] != 'gap_end' and len(words) > 2 and words[1] == '=':
            blocks[-1][1][words[0]] = ' '.join(words[2:]).strip("'\"")
    return blocks


def read_atoms(path):
    lines = open(path).read().split('\n')
    n = int(lines[0])
    lattice = np.array(re.search(r'Lattice="([^"]*)"', lines[1]).group(1).split(), dtype=float).reshape(3, 3)
    species = [line.split()[0] for line in lines[2:2 + n]]
    positions = np.array([[float(x) for x in line.split()[1:4]] for line in lines[2:2 + n]])
    return lattice, species, positions


def read_soap(path):
    with open(path) as f:
        n_sites, n_soap = map(int, f.readline().split())
        return np.loadtxt(f).reshape(n_sites, n_soap).T


def columns(path, n_rows):
    """A sparse file, one value per line, one sparse point after another."""
    return np.loadtxt(path).reshape(-1, n_rows).T


def cutoff(r, rcut):
    return (0.5 * (1 + np.cos(np.pi * r / rcut))) ** 2


def radial(r, rcut, n_channels):
    x = 2 * (r / rcut - 1) ** 2 - 1
    chebyshev = [1.0, x]
    for _ in range(n_channels):
        chebyshev.append(2 * x * chebyshev[-1] - chebyshev[-2])
    return np.array(chebyshev[:n_channels]) * cutoff(r, rcut)


def voigt(s):
    return np.array([s[0, 0], s[1, 1], s[2, 2], s[0, 1], s[1, 2], s[0, 2]])


def traceless(a, b):
    s = 0.5 * (np.outer(a, b) + np.outer(b, a))
    return voigt(s - np.eye(3) * np.trace(s) / 3)


ISOTROPIC = np.array([1, 1, 1, 0, 0, 0.0])


def main():
    tag = sys.argv[1]
    blocks = read_gap(f'gap/{tag}.gap')
    readout = next(kw for name, kw in blocks if name == 'tensor_readout')
    soap_blocks = [kw for name, kw in blocks if name == 'soap_turbo']
    bond_blocks = [kw for name, kw in blocks if name == 'site_bond']

    dim = 3 if readout['target'] == 'dipole' else 6
    rc_read = float(readout['rcut'])
    n_ch = int(readout['n_channels'])
    n_cross_ch = int(readout['cross_channels'])
    n_bond_ch = int(readout.get('bond_channels', 0))
    bond_l_max = int(readout.get('bond_l_max', 0))

    lattice, species, pos = read_atoms('atoms.xyz')
    names = soap_blocks[0]['species'].split()
    spec = np.array([names.index(s) for s in species])
    n_sp = len(names)
    n = len(spec)
    # each file has zero columns for the atoms of the other species
    soap = read_soap('soap_1.dat') + read_soap('soap_2.dat')
    n_soap = soap.shape[0]

    def neighbours(i, rcut):
        out = []
        for j in range(n):
            for shift in itertools.product(range(-2, 3), repeat=3):
                v = pos[j] + np.array(shift) @ lattice - pos[i]
                r = np.linalg.norm(v)
                if 1e-9 < r < rcut:
                    out.append((j, v / r, r))
        return out

    n_k1 = n_cross_ch * n_sp
    n_cols = n_ch * n_sp if dim == 3 else 2 * n_ch * n_sp + n_k1 * (n_k1 + 1) // 2
    tensor = np.zeros(dim)
    for i in range(n):
        # readout geometry
        v = np.zeros((dim, n_cols))
        cross = np.zeros((3, n_k1))
        for j, u, r in neighbours(i, rc_read):
            rad = radial(r, rc_read, n_ch)
            for c in range(n_ch):
                col = c * n_sp + spec[j]
                if dim == 3:
                    v[:, col] += rad[c] * u
                else:
                    v[:, col] += rad[c] * ISOTROPIC
                    v[:, n_ch * n_sp + col] += rad[c] * traceless(u, u)
            if dim == 6:
                for c in range(n_cross_ch):
                    cross[:, c * n_sp + spec[j]] += rad[c] * u
        if dim == 6:
            pair = 0
            for p in range(n_k1):
                for q in range(p, n_k1):
                    v[:, 2 * n_ch * n_sp + pair] = traceless(cross[:, p], cross[:, q])
                    pair += 1

        # site scalars of the atom's soap_turbo block
        blk = next(b for b in soap_blocks if int(b['central_species']) == spec[i] + 1)
        qs = columns(blk['desc_sparse'], n_soap)
        alphas = np.loadtxt(blk['alphas_sparse'])   # [M, K]
        tensor += v @ (float(blk['delta']) ** 2 * ((soap[:, i] @ qs) ** float(blk['zeta'])) @ alphas)

        # bond blocks: bond descriptor as the plain double loop over bonds
        if not bond_blocks:
            continue
        rc_bond = float(bond_blocks[0]['rcut'])
        n_bond = n_bond_ch * n_bond_ch * n_sp * (bond_l_max + 1)
        bonds = neighbours(i, rc_bond)
        for jb, (j, uj, rj) in enumerate(bonds):
            a = np.zeros((n_bond_ch, n_sp, bond_l_max + 1))
            for kb, (k, uk, rk) in enumerate(bonds):
                if kb == jb:
                    continue
                x = np.clip(uj @ uk, -1, 1)
                a[:, spec[k], :] += np.outer(radial(rk, rc_bond, n_bond_ch),
                                                np.polynomial.legendre.legvander(x, bond_l_max))
            b = np.outer(radial(rj, rc_bond, n_bond_ch), a.reshape(-1)).reshape(-1)
            norm = np.linalg.norm(b)
            if norm > 0:
                b /= norm
            blk = next(bb for bb in bond_blocks if int(bb['bond_type']) == spec[i] * n_sp + spec[j] + 1)
            q = columns(blk['desc_sparse'], n_bond + 2 * n_soap)
            alphas = np.loadtxt(blk['alphas_sparse']).reshape(q.shape[1], -1)
            qb, qi, qj = q[:n_bond], q[n_bond:n_bond + n_soap], q[n_bond + n_soap:]
            kernel = (b @ qb) * (soap[:, i] @ qi) * (soap[:, j] @ qj)
            t = float(blk['delta']) ** 2 * (kernel ** float(blk['zeta'])) @ alphas
            f = cutoff(rj, rc_bond)
            if dim == 3:
                tensor += f * uj * t[0]
            else:
                tensor += f * (ISOTROPIC * t[0] + traceless(uj, uj) * t[1])

    print(' '.join(f'{x:.15e}' for x in tensor))


if __name__ == '__main__':
    main()
