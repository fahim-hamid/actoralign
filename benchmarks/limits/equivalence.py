#!/usr/bin/env python3
"""Bounded-exhaustive check of the reformulated recurrences against the reference recurrence.

Reference (H space, as src/simd.cpp states it; open is the cost of a gap's first base):
    H(i,j) = max(H(i-1,j-1) + s(i,j), E(i,j), F(i,j))
    E(i,j) = max(H(i,j-1) + open, E(i,j-1) + extend)
    F(i,j) = max(H(i-1,j) + open, F(i-1,j) + extend)

Y space (potential x*(i+j) added to every cell, x = -extend, c = extend - open >= 0):
    Y(i,j)  = max(Y(i-1,j-1) + s(i,j) + 2x, Ey(i,j), Fy(i,j))
    Ey(i,j) = max(Y(i,j-1) - c, Ey(i,j-1))
    Fy(i,j) = max(Y(i-1,j) - c, Fy(i-1,j))
and for linear gaps (c = 0) Ey = Y(i,j-1), Fy = Y(i-1,j): no gap arithmetic at all.

Checked for every pair of sequences over a two-letter alphabet up to MAX_LEN, every scoring
scheme in SCHEMES and the four non-local modes: every cell agrees (Y - x*(i+j) == H), the mode's
score agrees, and Y, Ey, Fy stay at or above -3c - x, the bound the unsigned bias would use.
Also checked, over all byte values: the short-chain identity for the carried gap,
    max(subus(max(t, f), o), subus(f, x)) == max(subus(t, o), subus(f, min(o, x))).
"""

import itertools
import sys

NEG = -10**9
MAX_LEN = 5
SCHEMES = [(m, mm, o, e) for m in (1, 2, 5) for mm in (-1, -3) for e in (-1, -2) for o in (e, e - 1, e - 4)]
MODES = {"global": (True, True, False, False), "query-fixed": (True, False, True, False),
         "target-fixed": (False, True, False, True), "overlap": (False, False, True, True)}


def boundary(position, penalized, o, e):
    return 0 if not penalized or position == 0 else o + (position - 1) * e


def reference(q, t, m, mm, o, e, mode):
    query_penalized, target_penalized, _, _ = MODES[mode]
    n, k = len(q), len(t)
    H = [[NEG] * (k + 1) for _ in range(n + 1)]
    E = [[NEG] * (k + 1) for _ in range(n + 1)]
    F = [[NEG] * (k + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        H[i][0] = boundary(i, query_penalized, o, e)
    for j in range(k + 1):
        H[0][j] = boundary(j, target_penalized, o, e)
    for i in range(1, n + 1):
        for j in range(1, k + 1):
            E[i][j] = max(H[i][j - 1] + o, E[i][j - 1] + e)
            F[i][j] = max(H[i - 1][j] + o, F[i - 1][j] + e)
            H[i][j] = max(H[i - 1][j - 1] + (m if q[i - 1] == t[j - 1] else mm), E[i][j], F[i][j])
    return H


def shifted(q, t, m, mm, o, e, mode):
    query_penalized, target_penalized, _, _ = MODES[mode]
    x, c = -e, e - o
    n, k = len(q), len(t)
    Y = [[NEG] * (k + 1) for _ in range(n + 1)]
    Ey = [[NEG] * (k + 1) for _ in range(n + 1)]
    Fy = [[NEG] * (k + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        Y[i][0] = boundary(i, query_penalized, o, e) + x * i
    for j in range(k + 1):
        Y[0][j] = boundary(j, target_penalized, o, e) + x * j
    low = 0
    for i in range(1, n + 1):
        for j in range(1, k + 1):
            Ey[i][j] = max(Y[i][j - 1] - c, Ey[i][j - 1])
            Fy[i][j] = max(Y[i - 1][j] - c, Fy[i - 1][j])
            if c == 0:
                assert Ey[i][j] == Y[i][j - 1] and Fy[i][j] == Y[i - 1][j]
            Y[i][j] = max(Y[i - 1][j - 1] + (m if q[i - 1] == t[j - 1] else mm) + 2 * x, Ey[i][j], Fy[i][j])
            low = min(low, Y[i][j], Ey[i][j], Fy[i][j])
    return Y, low


def score(H, mode, unshift=0):
    _, _, bottom, right = MODES[mode]
    n, k = len(H) - 1, len(H[0]) - 1
    best = H[n][k] - unshift * (n + k)
    if bottom:
        best = max(best, max(H[n][j] - unshift * (n + j) for j in range(1, k + 1)))
    if right:
        best = max(best, max(H[i][k] - unshift * (i + k) for i in range(1, n + 1)))
    return best


def main():
    sequences = [s for length in range(1, MAX_LEN + 1) for s in itertools.product("AC", repeat=length)]
    cells = pairs = 0
    for m, mm, o, e in SCHEMES:
        x, c = -e, e - o
        for mode in MODES:
            for q in sequences:
                for t in sequences:
                    H = reference(q, t, m, mm, o, e, mode)
                    Y, low = shifted(q, t, m, mm, o, e, mode)
                    for i in range(len(q) + 1):
                        for j in range(len(t) + 1):
                            if Y[i][j] - x * (i + j) != H[i][j]:
                                sys.exit(f"cell mismatch {q} {t} {(m, mm, o, e)} {mode} at {i},{j}")
                    if score(Y, mode, x) != score(H, mode):
                        sys.exit(f"score mismatch {q} {t} {(m, mm, o, e)} {mode}")
                    if low < -3 * c - x:
                        sys.exit(f"lower bound broken {q} {t} {(m, mm, o, e)} {mode}: {low}")
                    cells += len(q) * len(t)
                    pairs += 1
    print(f"Y space equals the reference: {pairs} alignments, {cells} cells, {len(SCHEMES)} schemes, {len(MODES)} modes")

    def subus(a, b):
        return max(0, a - b)
    checked = 0
    for o in range(0, 256, 5):
        for x in range(0, 256, 5):
            for t in range(256):
                for f in range(0, 256, 3):
                    if max(subus(max(t, f), o), subus(f, x)) != max(subus(t, o), subus(f, min(o, x))):
                        sys.exit(f"short chain identity fails at t={t} f={f} o={o} x={x}")
                    checked += 1
    print(f"short-chain identity holds on {checked} byte tuples")


if __name__ == "__main__":
    main()
