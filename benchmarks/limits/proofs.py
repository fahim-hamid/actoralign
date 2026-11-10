#!/usr/bin/env python3
"""Z3 proofs of the identities the reformulated recurrences rest on (pip install z3-solver).

1. Inductive step of the Y-space transform, over unbounded integers: if the three neighbours of
   a cell satisfy Y = H + x*(i+j), Ey = E + x*(i+j), Fy = F + x*(i+j), so does the cell, for
   every substitution score, open <= extend <= 0 and position. With the boundary cells set to
   H + x*(i+j) this is the whole equivalence by induction.
2. Linear gaps (open == extend): Ey equals the left Y and Fy the upper Y, given H >= E and
   H >= F at the neighbours (true of every cell: H is a max over E and F).
3. Short carried chain, 16-bit vectors: max(subus(max(t, f), o), subus(f, x))
   == max(subus(t, o), subus(f, min(o, x))), so the carried gap need not pass through H.
4. One subtract for linear gaps, 16-bit vectors: max(subus(l, g), subus(u, g)) == subus(max(l, u), g).
"""

import z3


def prove(name, claim, *assumptions):
    solver = z3.Solver()
    solver.add(*assumptions)
    solver.add(z3.Not(claim))
    result = solver.check()
    print(f"{name}: {'proved' if result == z3.unsat else 'FAILED ' + str(solver.model() if result == z3.sat else result)}")
    assert result == z3.unsat


def imax(a, b):
    return z3.If(a >= b, a, b)


def main():
    i, j, s, o, e = z3.Ints("i j s open extend")
    hd, hl, hu, el, fu = z3.Ints("Hd Hl Hu El Fu")
    x, c = -e, e - o
    # Reference cell.
    E = imax(hl + o, el + e)
    F = imax(hu + o, fu + e)
    H = imax(imax(hd + s, E), F)
    # Y-space cell from Y-space neighbours.
    yd, yl, yu = hd + x * (i + j - 2), hl + x * (i + j - 1), hu + x * (i + j - 1)
    eyl, fyu = el + x * (i + j - 1), fu + x * (i + j - 1)
    Ey = imax(yl - c, eyl)
    Fy = imax(yu - c, fyu)
    Y = imax(imax(yd + s + 2 * x, Ey), Fy)
    scoring = [o <= e, e <= 0]
    prove("Y-space inductive step (H)", Y == H + x * (i + j), *scoring)
    prove("Y-space inductive step (E)", Ey == E + x * (i + j), *scoring)
    prove("Y-space inductive step (F)", Fy == F + x * (i + j), *scoring)
    prove("linear gaps: Ey is the left Y", Ey == yl, *scoring, o == e, hl >= el)
    prove("linear gaps: Fy is the upper Y", Fy == yu, *scoring, o == e, hu >= fu)

    t, f, go, gx, l, u, g = z3.BitVecs("t f o x l u g", 16)

    def subus(a, b):
        return z3.If(z3.UGE(a, b), a - b, z3.BitVecVal(0, 16))

    def umax(a, b):
        return z3.If(z3.UGE(a, b), a, b)

    def umin(a, b):
        return z3.If(z3.ULE(a, b), a, b)
    prove("short carried chain (16-bit)",
          umax(subus(umax(t, f), go), subus(f, gx)) == umax(subus(t, go), subus(f, umin(go, gx))))
    prove("one subtract for linear gaps (16-bit)", umax(subus(l, g), subus(u, g)) == subus(umax(l, u), g))


if __name__ == "__main__":
    main()
