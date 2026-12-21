"""Registered N41 exact rational proof checks; no numerical integration."""
import csv
from fractions import Fraction as F
from math import factorial
import sys


class Checks:
    def __init__(self, fp):
        self.writer = csv.writer(fp)
        self.writer.writerow(("check", "lower", "upper", "gap", "pass"))
        self.all_pass = True

    def less(self, name, lower, upper):
        lower = F(lower)
        upper = F(upper)
        passed = lower < upper
        self.writer.writerow((name, str(lower), str(upper), str(upper - lower), int(passed)))
        self.all_pass &= passed

    def equal(self, name, left, right):
        passed = left == right
        self.writer.writerow((name, str(left), str(right), str(abs(left - right)), int(passed)))
        self.all_pass &= passed


def term(n, k, w):
    return w**k * factorial(n + 1) / (factorial(k) * factorial(n + k + 1))


def remainder(n, k, w):
    """All terms from k onward, bounded by a geometric series."""
    ratio = w / ((k + 1) * (n + k + 2))
    if ratio >= 1:
        raise ValueError("remainder ratio must be below one")
    return term(n, k, w) / (1 - ratio)


def interval(n, x, last):
    w = x*x
    lower = sum(term(n, k, w) for k in range(last + 1))
    upper = lower + remainder(n, last + 1, w)
    scale = x**n / factorial(n + 1)
    return lower*scale, upper*scale


def run(check):
    x = F(11949, 10000)
    w = x*x
    wl, wh = F("1.427"), F("1.428")
    check.less("w lower", wl, w)
    check.less("w upper", w, wh)
    check.less("x/2 lower", F(".597"), x/2)
    check.less("x/2 upper", x/2, F(".598"))
    check.less("x^2/6 upper", w/6, F(".238"))
    check.less("x^3/24 upper", x**3/24, F(".0712"))

    lower_terms = [
        ["1", ".7135", ".1696", ".0201"],
        ["1", ".4756", ".0848", ".0080"],
    ]
    upper_terms = [
        ["1", ".714", ".170", ".02023", ".001445", ".000073"],
        ["1", ".476", ".085", ".0081", ".000485", ".000021"],
        ["1", ".357", ".051", ".00405", ".000207", ".000009"],
        ["1", ".2856", ".034", ".00232", ".000104", ".000004"],
    ]
    for n, values in enumerate(lower_terms):
        check.equal(f"H{n} constant lower", F(values[0]), term(n, 0, wl))
        for k, c in enumerate(values[1:], 1):
            check.less(f"H{n} term{k} lower", F(c), term(n, k, wl))
    for n, values in enumerate(upper_terms):
        check.equal(f"H{n} constant upper", term(n, 0, wh), F(values[0]))
        for k, c in enumerate(values[1:5], 1):
            check.less(f"H{n} term{k} upper", term(n, k, wh), F(c))
        check.less(f"H{n} k>=5 upper", remainder(n, 5, wh), F(values[5]))

    check.less("H0 lower sum", F("1.9"), sum(map(F, lower_terms[0])))
    check.less("H1 lower sum", F("1.567"), sum(map(F, lower_terms[1])))
    for n, bound in enumerate(["1.907", "1.575", "1.42", "1.33"]):
        check.less(f"H{n} upper sum", sum(map(F, upper_terms[n])), F(bound))

    check.less("alpha1 hand lower", F(".49")*F("1.907"), F(".597")*F("1.567"))
    check.less("alpha1 hand upper", F(".598")*F("1.575"), F(".5")*F("1.9"))
    check.less("alpha2 hand upper", F(".238")*F("1.42"), F(".18")*F("1.9"))
    check.less("alpha3 hand upper", F(".0712")*F("1.33"), F(".05")*F("1.9"))
    zlo, zhi = interval(0, x, 48)
    for n, upper in [(1, F(".50")), (2, F(".18")), (3, F(".05"))]:
        slo, shi = interval(n, x, 48)
        check.less(f"alpha{n} positive series upper", shi/zlo, upper)
        if n == 1:
            check.less("alpha1 positive series lower", F(".49"), slo/zhi)

    a1 = F(".5")
    a1lower = F(".49")
    a2, a3 = F(".18"), F(".05")
    a4 = F(6, 5)**4 / factorial(5)
    check.less("a4 factorial ceiling", a4, F(".018"))
    A_tail = 25*F(".018")**4 / (1 - F("1.2")**2*F(".2")**4)
    B_tail = 5*F(".018")**3 / (1 - F("1.2")*F(".2")**3)
    G_tail = F("6/5")**4 / factorial(4) / (1 - F(".24"))
    check.less("A2 factorial tail", A_tail, F(".000003"))
    check.less("B2 factorial tail", B_tail, F(".00003"))
    check.less("G factorial tail", G_tail, F(".114"))
    A, B, G = F(".01"), F(".019"), F("2.86")
    check.less("A2 global upper", 9*a2**4 + 16*a3**4 + F(".000003"), A)
    check.less("B2 global upper", 3*a2**3 + 4*a3**3 + F(".00003"), B)
    check.less("G global upper", 1 + 2*a1 + 3*a2 + 4*a3 + F(".114"), G)

    check.less("axis character variance", 1 + 3*a2 - 4*a1lower**2, F(".77")**2)
    axis = 2*a1**4 * F(".77") + A
    check.equal("single axis allowance", axis, F(".10625"))
    check.less("two-axis squared standard-deviation", 2*axis**2, F(".151")**2)
    check.less("rectangle variance", 1 + 3*a2**2 - 4*a1lower**4, F(1))
    check.equal("two low mixed allowances", 2*a1**6 + 12*a1**6*a2, F(".065"))
    check.less("other mixed allowance", G*(2*2*a1**3*B + B**2), F(".029"))
    check.equal("standard deviation ceiling", F(".151") + F(".065") + F(".029"), F(".245"))

    check.equal("axis mean allowance", 2*(4*a1**5 + a2*A), F(".2536"))
    check.less("two low mixed mean allowances", (2*a1**4)**2*(1 + 3*a2), F(".0241"))
    C = F(1, 300)
    check.equal("C2 allowance", A/3, C)
    check.less("other mixed mean allowance", G*(2*F(1, 8)*C + C*C), F(".0025"))
    check.less("mean floor", F(".719"), 1-F(".2536")-F(".0241")-F(".0025"))
    E = F(581, 5000)
    check.less("row coefficient", F(245, 719)**2, E)
    v = F(27, 50)
    radical_allowance = v*(1 - E)-E
    check.less("radical allowance positive", F(0), radical_allowance)
    check.less("radical allowance squared", E*(1 + E), radical_allowance**2)
    q = F(21, 50)
    threshold = v*v / (1 - v*v)
    check.equal("q threshold rational", threshold, F(729, 1771))
    check.less("q upper", threshold, q)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: scalar_bounds.py OUTPUT_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        checks = Checks(fp)
        run(checks)
    sys.exit(0 if checks.all_pass else 1)
