"""Numerical check of Lemma 2.1 in Kawaguchi et al. (2021).

Kawaguchi, E. S., Darst, B. F., Wang, K. and Conti, D. V. (2021). Sign-based
shrinkage based on an asymmetric LASSO penalty. Journal of Data Science 19(3),
429-449. See the addendum of theory_outline.md in this folder.

Objective (their eq. 4 with least-squares loss, no 1/n):
    0.5 * ||y - X b||^2 + lam * sum_j (|b_j| + (2 tau - 1) b_j)
Coordinate update (their eq. 6 with W = I):
    b_j = S(r_j - lam (2 tau - 1), lam) / v_j

Printed lemma: if lam (1 + |2 tau - 1|) >= ||X' eps||_inf, then
    ||X (b - bhat)||^2 <= 4 (1 + |2 tau - 1|) lam ||b||_1.
Corrected version: if lam (1 - |2 tau - 1|) >= ||X' eps||_inf, then
    ||X (b - bhat)||^2 <= 4 lam ||b||_1.

Each event is checked at its boundary, the smallest lam it allows.

Run with a Python that has numpy, e.g.
    C:/Users/20020/.conda/envs/py3.10/python.exe -I check_kawaguchi_lemma21.py

Output on 4 December 2026 (seed 20261204):
    counterexample: bhat = 0.5, lhs = 0.25, printed bound = 0
    printed event:   b = 0: 100/100 violate; b != 0: 0/200 violate, max lhs/bound 0.877
    corrected event: 0/300 violate; max lhs/bound 0.253
"""
import numpy as np


def soft(a, b):
    return np.sign(a) * np.maximum(np.abs(a) - b, 0.0)


def asym_lasso(X, y, lam, tau, iters=5000, tol=1e-12):
    """Cyclic coordinate descent for the asymmetric lasso (their eq. 6)."""
    n, p = X.shape
    c = 2 * tau - 1
    v = (X ** 2).sum(axis=0)
    b = np.zeros(p)
    r = y - X @ b
    for _ in range(iters):
        bmax = 0.0
        for j in range(p):
            rj = X[:, j] @ r + v[j] * b[j]
            new = soft(rj - lam * c, lam) / v[j]
            d = new - b[j]
            if d != 0.0:
                r -= X[:, j] * d
                b[j] = new
                bmax = max(bmax, abs(d))
        if bmax < tol:
            break
    return b


def counterexample():
    """One predictor, x'x = 1, true b = 0, tau = 0.25, lam = 1, x'eps = 1."""
    lam, tau = 1.0, 0.25
    c = 2 * tau - 1
    z = 1.0                              # |z| <= lam (1 + |c|) = 1.5: event holds
    bhat = soft(z - lam * c, lam)        # closed form, their eq. 5
    lhs = bhat ** 2
    bound = 4 * (1 + abs(c)) * lam * 0.0
    print(f"counterexample: |x'eps| = {z} <= lam(1+|c|) = {lam * (1 + abs(c))};"
          f" bhat = {bhat}, lhs = {lhs}, printed bound = {bound}")


def random_designs(nrep=300, n=60, p=40, s=3, seed=20261204):
    rng = np.random.default_rng(seed)
    pz_v = pz_n = pnz_v = pnz_n = 0      # printed event, b = 0 and b != 0
    max_ratio_pnz = 0.0
    f_v = 0                              # corrected event
    max_ratio_f = 0.0
    for rep in range(nrep):
        X = rng.standard_normal((n, p))
        beta = np.zeros(p)
        if rep % 3:                      # two thirds sparse nonzero truth, one third b = 0
            idx = rng.choice(p, s, replace=False)
            beta[idx] = rng.choice([-1, 1], s) * rng.uniform(0.05, 0.5, s)
        eps = rng.standard_normal(n)
        y = X @ beta + eps
        tau = rng.choice([0.05, 0.15, 0.25, 0.75, 0.85, 0.95])
        c = 2 * tau - 1
        score = np.abs(X.T @ eps).max()
        l1 = np.abs(beta).sum()

        # printed event at its boundary
        lam = score / (1 + abs(c))
        b = asym_lasso(X, y, lam, tau)
        lhs = np.sum((X @ (beta - b)) ** 2)
        bound = 4 * (1 + abs(c)) * lam * l1
        if l1 == 0:
            pz_n += 1
            pz_v += lhs > 1e-8
        else:
            pnz_n += 1
            pnz_v += lhs > bound + 1e-8
            max_ratio_pnz = max(max_ratio_pnz, lhs / bound)

        # corrected event at its boundary
        lam = score / (1 - abs(c))
        b = asym_lasso(X, y, lam, tau)
        lhs = np.sum((X @ (beta - b)) ** 2)
        bound = 4 * lam * l1
        f_v += lhs > bound + 1e-8
        if bound > 0:
            max_ratio_f = max(max_ratio_f, lhs / bound)

    print(f"printed event:   b = 0: {pz_v}/{pz_n} violate;"
          f" b != 0: {pnz_v}/{pnz_n} violate, max lhs/bound {max_ratio_pnz:.3f}")
    print(f"corrected event: {f_v}/{nrep} violate; max lhs/bound {max_ratio_f:.3f}")


if __name__ == "__main__":
    counterexample()
    random_designs()
