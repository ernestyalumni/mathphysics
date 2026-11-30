"""Check analytic zero locations and disk-overlap bookkeeping on fixed controls."""
import cmath
from math import ceil, cos, exp, log, log1p, pi, sin, tanh


def cost(w):
    return 2 * log1p(w) - log1p(w*w)


def zero_control():
    print("n\tA\tzero_real\tzero_imag\tzero_ratio_residual\tseed_at_real_offset")
    for n in (4, 8, 16, 32, 64, 128):
        area = 2 * n * n
        theta = pi / (2 * area)
        x = log(cos(theta) / sin(theta)) / 2
        z = complex(x, pi / 4)
        residual = abs(cmath.tanh(z) ** area + 1)
        w = tanh(x - log(2)) ** area
        assert residual < 2e-10 and 0 < cost(w) < 1/80
        print(f"{n}\t{area}\t{x:.9f}\t{z.imag:.9f}\t{residual:.3g}\t{cost(w):.10g}")
    print("limiting offset cost", cost(exp(-4*pi)))


def chaining():
    print("log2_n\ta\tsteps\tlog2_n_minus_steps")
    for power in (16, 64, 256):
        beta = power * log(2)
        for scale in (1/8, 1/4):
            steps = ceil(log1p(beta) / log1p(scale / 2))
            x = 0.0
            for _ in range(steps):
                width = scale * (1+x)
                y = min(beta, x+width/2)
                assert y-x + scale*(1+y) < 2*width
                x = y
            assert x == beta
            print(power, scale, steps, power-steps, sep="\t")


if __name__ == "__main__":
    zero_control()
    chaining()
