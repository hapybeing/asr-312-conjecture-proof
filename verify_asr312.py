#!/usr/bin/env python3
"""
Independent Symbolic and Computational Verification for:
Proof of Conjecture 4.5 of Hongesberg, Konvalinka, and Linusson (arXiv:2610.07442)
on Extendably 312-Avoiding Alternating Sign Rectangles.

Author: Gaurang Kumar
Date: November 30, 2026
"""

from functools import lru_cache
from math import comb
import sympy as sp


def ext_binom(n: int, k: int) -> int:
    """Standard binomial coefficient C(n, k) for any integer n and integer k."""
    if k < 0:
        return 0
    if n >= 0:
        return comb(n, k) if k <= n else 0
    return ((-1) ** k) * comb(-n + k - 1, k)


def catalan(n: int) -> int:
    """n-th Catalan number C_n = C(2n, n)/(n+1)."""
    if n < 0:
        return 0
    return comb(2 * n, n) // (n + 1)


@lru_cache(maxsize=None)
def schroder(n: int) -> int:
    """Large Schroder number Sch_n (OEIS A006318), with Sch_{-1} = 1."""
    if n <= 0:
        return 1
    if n == 1:
        return 2
    return (3 * (2 * n - 1) * schroder(n - 1) - (n - 2) * schroder(n - 2)) // (n + 1)


@lru_cache(maxsize=None)
def S_rec(r: int, k: int, d: int) -> int:
    """S^{312}_{r,k,d} computed from Propositions 4.2, 4.3 and Theorem 4.4 of arXiv:2610.07442."""
    if d < 0 or d > r or d > k:
        return 0
    if d == 0:
        return 1
    if r == k == d:
        return schroder(r - 1)
    if d == r:
        return (
            S_rec(r, k - 1, r)
            + S_rec(r - 1, k - 1, r - 1)
            + sum(schroder(i - 2) * S_rec(r + 1 - i, k + 1 - i, r + 1 - i)
                  for i in range(2, r + 1))
        )
    if d == k:
        return sum(S_rec(j, k, j) * ext_binom(r - j - 1, k - j) for j in range(0, k + 1))
    return (
        S_rec(r, k - 1, d)
        + S_rec(r - 1, k - 1, d - 1)
        + sum(
            schroder(i - 2) * (S_rec(r + 1 - i, k + 1 - i, d + 1 - i) - ext_binom(r - i, d + 1 - i))
            for i in range(2, d + 1)
        )
    )


def F_conj(r: int, k: int, d: int) -> int:
    """Right-hand side F(r, k, d) of Conjecture 4.5 (arXiv:2610.07442, Eq. 4.2)."""
    t1 = sum(
        (2 ** (i - 1)) * ext_binom(k, i) * (ext_binom(r - 2, d - i) - 2 * ext_binom(r - 2, d - i - 2))
        for i in range(1, d + 1)
    )
    t2 = ext_binom(r, d)
    t3 = sum(
        catalan(2 * i) * ext_binom(r - 1 + 2 * i, d - 1 - 2 * i)
        for i in range(0, (d - 1) // 2 + 1)
    ) if d >= 1 else 0
    t4 = 2 * sum(((-1) ** i) * ext_binom(r, d - i) for i in range(1, d + 1))
    return t1 + t2 + t3 + t4


def generate_312_avoiding_asms(n: int):
    """Backtracking generator for all n x n 312-avoiding alternating sign matrices."""
    valid_rows = []
    def build_row(pos, last_sign, row):
        if pos == n:
            if last_sign == 1:
                valid_rows.append(tuple(row))
            return
        row.append(0)
        build_row(pos + 1, last_sign, row)
        row.pop()
        if last_sign != 1:
            row.append(1)
            build_row(pos + 1, 1, row)
            row.pop()
        if last_sign == 1:
            row.append(-1)
            build_row(pos + 1, -1, row)
            row.pop()
    build_row(0, 0, [])

    results = []
    col_last = [0] * n
    ones_rows = []
    matrix = []

    def backtrack(r_idx, forbidden_31_intervals):
        if r_idx == n:
            if all(s == 1 for s in col_last):
                results.append(tuple(matrix))
            return
        for row in valid_rows:
            ok = True
            new_col_last = list(col_last)
            row_ones = []
            for c, val in enumerate(row):
                if val == 0:
                    continue
                if val == 1:
                    if col_last[c] == 1:
                        ok = False
                        break
                    new_col_last[c] = 1
                    row_ones.append(c)
                else:
                    if col_last[c] != 1:
                        ok = False
                        break
                    new_col_last[c] = -1
            if not ok:
                continue
            for c in row_ones:
                for (j1, j3) in forbidden_31_intervals:
                    if j1 < c < j3:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue
            new_forbidden = set(forbidden_31_intervals)
            for prev_ones in ones_rows:
                for j3 in prev_ones:
                    for j1 in row_ones:
                        if j1 < j3:
                            new_forbidden.add((j1, j3))
            saved_col = col_last[:]
            for c in range(n):
                col_last[c] = new_col_last[c]
            matrix.append(row)
            ones_rows.append(row_ones)
            backtrack(r_idx + 1, new_forbidden)
            ones_rows.pop()
            matrix.pop()
            for c in range(n):
                col_last[c] = saved_col[c]

    backtrack(0, set())
    return results


def is_valid_asr(submat) -> bool:
    """Verify whether an r x k matrix over {-1,0,1} is an alternating sign rectangle."""
    r = len(submat)
    k = len(submat[0]) if r > 0 else 0
    for i in range(r):
        nz = [x for x in submat[i] if x != 0]
        if nz:
            if nz[0] != 1 or nz[-1] != 1:
                return False
            for a, b in zip(nz, nz[1:]):
                if a + b != 0:
                    return False
    for j in range(k):
        nz = [submat[i][j] for i in range(r) if submat[i][j] != 0]
        if nz:
            if nz[0] != 1:
                return False
            for a, b in zip(nz, nz[1:]):
                if a + b != 0:
                    return False
    return True


def main():
    print("=" * 72)
    print("VERIFICATION SUITE: Conjecture 4.5 of arXiv:2610.07442 (ASR 312)")
    print("=" * 72)

    N_MAX = 20
    checked = 0
    for r in range(N_MAX + 1):
        for k in range(N_MAX + 1):
            for d in range(min(r, k) + 1):
                assert S_rec(r, k, d) == F_conj(r, k, d)
                checked += 1
    print(f"[PASS] Test 1: Exact match S_rec(r,k,d) == F_conj(r,k,d) for all {checked} triples (0 <= d <= r,k <= {N_MAX}).")

    t, z, x, y = sp.symbols('t z x y')
    p, q = sp.symbols('p q', integer=True, nonnegative=True)

    rad_t = sp.sqrt(1 - 6 * t + t**2)
    S_t = (1 - t - rad_t) / (2 * t)

    assert sp.simplify(t * S_t**2 + (t - 1) * S_t + 1) == 0
    assert sp.simplify(S_t / (S_t + 1) - (1 + t * S_t) / 2) == 0

    rad_z = sp.sqrt(1 - 4 * z - 4 * z**2)
    for rv in range(0, 7):
        for kv in range(0, 7):
            phi = (1 + z)**(rv - 2) * (sp.Rational(1, 2) * (1 - 2 * z**2) * (1 + 2 * z)**kv + (3 + 2 * z - rad_z) / 4)
            poly = sp.Poly(sp.series(phi, z, 0, 10).removeO(), z)
            for dv in range(10):
                assert poly.nth(dv) == F_conj(rv, kv, dv)
    print("[PASS] Test 2a-b: Schroder identities and Lemma 1 (Phi_{r,k}(z)) verified symbolically.")

    phi1 = (1 + z) * (1 + 2 * z)
    assert sp.simplify(phi1 - z * sp.diff(phi1, z) - (1 - 2 * z**2)) == 0
    z2 = t / (1 - t)
    assert sp.simplify((1 - 4 * z2 - 4 * z2**2) - (1 - 6 * t + t**2) / (1 - t)**2) == 0

    G_pq = sp.Rational(1, 2) * ((S_t + 1) / 2)**(p - 1) * S_t**(q + 1) + (1 + t * S_t) / (2 * (1 - t)**p)
    for pv in range(0, 5):
        for qv in range(0, 5):
            poly = sp.Poly(sp.series(G_pq.subs({p: pv, q: qv}), t, 0, 8).removeO(), t)
            for dv in range(8):
                assert poly.nth(dv) == F_conj(dv + pv, dv + qv, dv)
    print("[PASS] Test 2c: Lemma 2 (Lagrange inversion and G_{p,q}(t)) verified symbolically.")

    assert sp.simplify(G_pq.subs({p: 0, q: 0}) - (1 + t * S_t)) == 0

    lhs_44 = G_pq - G_pq.subs(q, q - 1)
    rhs_44 = t * G_pq + t * S_t * (G_pq - (1 - t)**(-p))
    assert sp.simplify(lhs_44 - rhs_44) == 0
    assert sp.simplify((lhs_44 - rhs_44).subs(p, 0)) == 0
    print("[PASS] Test 2d-e: Base case, Proposition 4.2 (p=0, all q>=1), and Theorem 4.4 (all p,q>=1) verified symbolically.")

    lhs_43 = x * S_t / (2 - x * (S_t + 1)) + x * (1 + t * S_t) / (2 * (1 - t - x))
    rhs_43 = x * S_t / ((S_t + 1) * (1 - x - t * S_t)) + x * (1 + t * S_t) / (2 * (1 - t - x))
    assert sp.simplify(lhs_43 - rhs_43) == 0
    assert sp.simplify((S_t + 1) * (1 - x - t * S_t) - (2 - x * (S_t + 1))) == 0
    print("[PASS] Test 2f: Proposition 4.3 (all p>=1, q=0) verified symbolically in Q[[t, x]].")

    T_xyz = ((1 + t * S_t) / 2) * (
        1 / ((1 - x * (S_t + 1) / 2) * (1 - y * S_t)) + (1 - t) / ((1 - t - x) * (1 - y))
    )
    assert sp.simplify(G_pq.subs({p: 0, q: 1}) - S_t) == 0
    gf_A268208 = (t - 1) * (-1 + 3 * t + rad_t) / (t**2 * (3 - t + rad_t))
    assert sp.simplify(G_pq.subs({p: 0, q: 2}) - gf_A268208) == 0
    T_sub = T_xyz.subs(t, x * y * z)
    ser_z = sp.expand(sp.series(T_sub, z, 0, 5).removeO())
    for dv in range(5):
        cd = ser_z.coeff(z, dv)
        sx = sp.expand(sp.series(cd, x, 0, 5).removeO())
        for rv in range(5):
            cr = sx.coeff(x, rv)
            sy = sp.expand(sp.series(cr, y, 0, 5).removeO())
            for kv in range(5):
                assert sy.coeff(y, kv) == S_rec(rv, kv, dv)
    print("[PASS] Test 2g: Corollary A (trivariate GF) and Corollary B (A006318 & A268208 slices) verified symbolically.")

    asms_by_n = {}
    for n in range(1, 6):
        asms = generate_312_avoiding_asms(n)
        assert len(asms) == schroder(n - 1)
        asms_by_n[n] = asms
    print("[PASS] Test 3a: First-principles enumeration |ASM_n^{312}| = Sch_{n-1} verified for n = 1..5.")

    asms5 = asms_by_n[5]
    bf_checked = 0
    for r in range(1, 5):
        for k in range(1, 6 - r):
            by_d = {d: set() for d in range(min(r, k) + 1)}
            for M in asms5:
                sub = tuple(M[i][:k] for i in range(r))
                if is_valid_asr(sub):
                    d = sum(1 for row in sub if any(v != 0 for v in row))
                    by_d[d].add(sub)
            for d in range(min(r, k) + 1):
                assert len(by_d[d]) == F_conj(r, k, d)
                bf_checked += 1
    print(f"[PASS] Test 3b: First-principles brute-force ASR counts match F(r,k,d) for all {bf_checked} triples with r+k <= 5.")

    print("=" * 72)
    print("ALL VERIFICATION CHECKS PASSED SUCCESSFULLY!")
    print("=" * 72)


if __name__ == "__main__":
    main()
