"""Model inputs for the design of YM-N15 (no Monte Carlo data; nothing here is a prediction of a run).

1. Couplings at which the scale table of the program (a sqrt(sigma) at beta = 2.2 .. 2.7, used
   since YM-N06; interpolation linear in log a, end slopes continued outside the table) gives a
   small two-torus of side l the physical size s = l a sqrt(sigma).
2. The Gaussian cost of YM-R107 (its Theorem 8) on the boxes (C l, 2 C l; l, l):
     kappa_G = -2 sum over three colors and the allowed slice momenta of log tanh(n omega / 2),
     cosh omega = 1 + sum_j (1 - cos p_j),  n = C l,
   and the lowest frequency.
3. The same sum with every frequency lowered by a fraction f, as a first picture of what a
   correction of relative size f to the levels does to the cost.

Run: python3 trajectory_model.py
"""
import math

TABLE = [(2.2, 0.4690), (2.3, 0.3690), (2.4, 0.2660), (2.5, 0.1881), (2.6, 0.1326), (2.7, 0.1005)]


def beta_of(a):
    pts = [(b, math.log(v)) for b, v in TABLE]
    la = math.log(a)
    for (b0, l0), (b1, l1) in zip(pts, pts[1:]):
        if l1 <= la <= l0:
            return b0 + (la - l0) / (l1 - l0) * (b1 - b0), True
    (b0, l0), (b1, l1) = (pts[0], pts[1]) if la > pts[0][1] else (pts[-2], pts[-1])
    return b0 + (la - l0) / (l1 - l0) * (b1 - b0), False


def momenta(length, antiperiodic):
    return [2 * math.pi * (k + (0.5 if antiperiodic else 0.0)) / length for k in range(length)]


def omegas(l2, l3, l4):
    out = []
    for a3, a4 in ((False, True), (True, False), (True, True)):
        for p2 in momenta(l2, False):
            for p3 in momenta(l3, a3):
                for p4 in momenta(l4, a4):
                    out.append(math.acosh(1.0 + (1 - math.cos(p2)) + (1 - math.cos(p3)) + (1 - math.cos(p4))))
    return out


def cost(n, l, f=0.0):
    return -2.0 * sum(math.log(math.tanh(n * w * (1 - f) / 2.0)) for w in omegas(2 * n, l, l))


def main():
    sizes = (0.25, 0.5, 1.0, 1.5, 2.0)
    print("couplings (a star marks a value outside the table 2.2 .. 2.7)")
    print("  l   " + "".join(f"s={s:<9}" for s in sizes))
    for l in (2, 3, 4, 6):
        cells = []
        for s in sizes:
            b, inside = beta_of(s / l)
            cells.append(f"{b:.3f}{' ' if inside else '*'}")
        print(f"  {l}   " + "     ".join(cells))
    print("\nGaussian cost and lowest frequency")
    print("  l   C=3        C=4         l*omega_min")
    for l in (2, 3, 4, 6):
        print(f"  {l}   {cost(3 * l, l):.5f}    {cost(4 * l, l):.6f}    {l * min(omegas(8 * l, l, l)):.4f}")
    print(f"  threshold 1/19 = {1 / 19:.5f}; continuum value of l*omega_min: pi = {math.pi:.4f}")
    print("\ncost with every frequency lowered by the fraction f")
    for l in (4, 6):
        for c in (3, 4):
            print(f"  l={l} C={c}: " + "  ".join(f"f={f:.1f}: {cost(c * l, l, f):.5f}" for f in (0.0, 0.1, 0.2, 0.3)))
    print("\nsites of the measurement lattices (time 48)")
    for l in (4, 6):
        for c in (3, 4):
            print(f"  l={l} C={c}: 48 x {2 * c * l} x {l} x {l} = {48 * 2 * c * l * l * l}")


main()
