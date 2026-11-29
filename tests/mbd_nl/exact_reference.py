#!/usr/bin/env python3
"""Writes a random molecule for mbdnlverify's exact mode and prints its plain MBD energy computed here with numpy:
E = 1/2 sum sqrt(eig(C)) - 3/2 sum omega, C_jj = omega_j^2, C_jk = omega_j omega_k sqrt(alpha_j alpha_k) f_jk T_jk.

Usage:  exact_reference.py <molecule file to write>
"""
import sys

import numpy as np

N = 10
BETA = 0.81
A_DAMP = 6.0
SEED = 3


def molecule(rng):
    x = []
    while len(x) < N:
        u = rng.uniform(0, 14, 3)
        if all(np.linalg.norm(u - v) > 4.5 for v in x):
            x.append(u)
    alpha = rng.uniform(20, 35, N)
    c6 = rng.uniform(150, 300, N)
    r_vdw = rng.uniform(3.0, 3.8, N)
    return np.array(x), alpha, c6, r_vdw


def mbd_energy(x, alpha, c6, r_vdw):
    omega = 4 * c6 / (3 * alpha ** 2)
    c = np.diag(np.repeat(omega ** 2, 3))
    for j in range(N):
        for k in range(N):
            if j == k:
                continue
            rv = x[j] - x[k]
            r = np.linalg.norm(rv)
            f = 1 / (1 + np.exp(-A_DAMP * (r / (BETA * (r_vdw[j] + r_vdw[k])) - 1)))
            t = (np.eye(3) * r ** 2 - 3 * np.outer(rv, rv)) / r ** 5
            c[3 * j:3 * j + 3, 3 * k:3 * k + 3] = omega[j] * omega[k] * np.sqrt(alpha[j] * alpha[k]) * f * t
    return 0.5 * np.sum(np.sqrt(np.linalg.eigvalsh(c))) - 1.5 * np.sum(omega)


def main():
    x, alpha, c6, r_vdw = molecule(np.random.default_rng(SEED))
    with open(sys.argv[1], "w") as fh:
        fh.write("%d\n" % N)
        for j in range(N):
            fh.write("%.16e %.16e %.16e %.16e %.16e %.16e\n" % (*x[j], alpha[j], c6[j], r_vdw[j]))
        fh.write("%.6f %.6f\n" % (BETA, A_DAMP))
    print("numpy_exact_Ha %.16e" % mbd_energy(x, alpha, c6, r_vdw))


main()
