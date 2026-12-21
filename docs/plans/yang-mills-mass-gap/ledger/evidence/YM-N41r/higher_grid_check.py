"""Direct factorial intervals vs prior factored local-model recurrence."""
import csv
import sys
from fractions import Fraction as F
from math import factorial, lcm

from qwen_bounds import alpha

X = F(11949, 10000)
DIGITS = (12, 14, 16, 20)
TOP = 80


def direct_series(n):
    terms = tuple(X**(n+2*k) / (factorial(k)*factorial(n+k+1))
                  for k in range(49))
    next_term = X**(n+98) / (factorial(49)*factorial(n+50))
    tail = next_term / (1-X*X/(50*(51+n)))
    return sum(terms), sum(terms)+tail


def grid_floor(lo, digits):
    grid = 10**digits
    scaled = grid*lo
    return F(scaled.numerator//scaled.denominator, grid)


def lcasimir(maximum):
    result = 1
    for degree in range(maximum+1):
        labels = list(range(degree, -1, -2))
        for j in labels:
            product = 1
            for other in labels:
                if other != j:
                    product *= abs(j*(j+2)-other*(other+2))
            result = lcm(result, product)
    return result


def coefficient_charge(digits, joined):
    delta = F(2, 10**digits)
    bound = F(5, 2)
    rim_error = 180*delta
    rims, density_budget, variables = (12,425,21) if joined else (6,155,11)
    error = rims*rim_error*bound**(rims-1)
    return error+bound**rims*((1+density_budget*delta)**variables-1)


def main(table_path, cost_path):
    series_zero = direct_series(0)
    table = {}
    with open(table_path, "x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("n","digits","direct_lo","direct_hi","factored_lo","factored_hi","rounded"))
        for n in range(TOP+1):
            if n == 0:
                lo = hi = f_lo = f_hi = F(1)
            else:
                slo, shi = direct_series(n)
                lo, hi = slo/series_zero[1], shi/series_zero[0]
                f_lo, f_hi = alpha(n, X, 48)
            assert lo <= f_hi and f_lo <= hi
            for digits in DIGITS:
                delta=F(2,10**digits)
                rounded = grid_floor(lo,digits)
                assert rounded == grid_floor(f_lo,digits)
                assert rounded <= lo <= hi <= rounded+delta
                assert rounded <= f_lo <= f_hi <= rounded+delta
                table[(n,digits)] = rounded
                writer.writerow((n,digits,lo,hi,f_lo,f_hi,rounded))
    with open(cost_path, "x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("cap","digits","single_epsilon","joined_epsilon","Q_bits","Q_times_245_bits",
                         "conservative_30bit_prime_count"))
        for cap in (2,5):
            for digits in DIGITS:
                a=lcm(*(table[(n,digits)].denominator for n in range(8*cap+1)))
                b=lcm(*(table[(n,digits)].denominator for n in range(2*cap+1)))
                q=(5**3)**(2*cap)*a**18*b**6*lcasimir(2*cap)**10*lcasimir(8*cap)**2*lcasimir(6*cap)
                # B=(5/2)^6 * (1+155 delta)^11 < 245 for these grids.
                assert F(5,2)**6*(1+155*F(2,10**digits))**11 < 245
                bits=(2*q*245).bit_length()
                writer.writerow((cap,digits,coefficient_charge(digits,False),coefficient_charge(digits,True),
                                 q.bit_length(),(q*245).bit_length(),(bits+29)//30))


if __name__ == "__main__":
    main(sys.argv[1],sys.argv[2])
