"""Exact one-rim character sums, independent of any matrix recoupling engine."""
import csv
import sys
from fractions import Fraction

MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
FIXTURES = (("flat", Fraction(1)), ("collinear", Fraction(0)),
            ("rational", Fraction(1, 5)))


def character_values(scalar, top):
    values = [Fraction(1)]
    if top > 0:
        values.append(2 * scalar)
    for n in range(1, top):
        values.append(2 * scalar * values[n] - values[n-1])
    return values


def coefficients(regime, top):
    alpha = [Fraction(1)]
    beta = [Fraction(1)]
    for n in range(1, top+1):
        alpha.append(Fraction(0) if regime == "haar" else Fraction(1, (n+1)**2))
        beta.append(Fraction(1, 2*n+1) if regime == "formal-formal" else Fraction(0))
    return alpha, beta


def moments(cap, regime, scalar, remove_top=False):
    alpha, beta = coefficients(regime, 2*cap)
    chi = character_values(scalar, 2*cap)
    h = [(n+1)*alpha[n]**3 for n in range(cap+1)]
    result = dict.fromkeys(MOMENTS, Fraction(0))
    result["M"] = sum(h[n]*alpha[n]*beta[n]*chi[n] for n in range(cap+1))
    for n in range(cap+1):
        for m in range(cap+1):
            spins = range(abs(n-m), n+m+1, 2)
            ga = sum(alpha[r]*chi[r] for r in spins)
            gy = sum(beta[r]*chi[r] for r in spins)
            joint = sum(alpha[r]*beta[r]*chi[r] for r in spins)
            magnetic = sum(beta[r]*(r+1) for r in spins)
            hm = h[n]*h[m]
            normalized = hm / ((n+1)*(m+1))
            result["Z"] += hm*beta[n]*beta[m]*ga
            result["U"] += hm*alpha[n]*alpha[m]*gy
            result["V"] += hm*joint
            result["U0"] += normalized*alpha[n]*alpha[m]*chi[n]*chi[m]*magnetic
            rotational = ga
            if remove_top and n == m == cap:
                rotational -= alpha[2*cap]*chi[2*cap]
            result["V0"] += normalized*rotational*magnetic
    return result


def haar_control(cap, regime, scalar, data):
    alpha, _ = coefficients(regime, 2*cap)
    chi = character_values(scalar, 2*cap)
    assert data["M"] == data["Z"] == 1
    assert data["U"] == sum((n+1)**2*alpha[n]**8 for n in range(cap+1))
    assert data["V"] == sum((n+1)**2*alpha[n]**6 for n in range(cap+1))
    assert data["U0"] == sum(alpha[n]**8*chi[n]**2 for n in range(cap+1))
    assert data["V0"] == sum(alpha[n]**6 * sum(alpha[r]*chi[r] for r in range(0, 2*n+1, 2))
                             for n in range(cap+1))


def main(path):
    with open(path, "x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("K", "regime", "subset", "fixture", "moment", "numerator", "denominator"))
        count = 0
        for cap in (2, 5):
            regimes = ("haar", "formal-haar", "formal-formal") if cap == 2 else ("haar", "formal-haar")
            for regime in regimes:
                for name, scalar in FIXTURES:
                    data = moments(cap, regime, scalar)
                    assert all(isinstance(x, Fraction) for x in data.values())
                    if regime != "formal-formal":
                        haar_control(cap, regime, scalar, data)
                    if regime == "haar":
                        assert all(value == 1 for value in data.values())
                    if regime == "formal-haar" and name == "flat":
                        alpha, _ = coefficients(regime, 2*cap)
                        mutation = moments(cap, regime, scalar, remove_top=True)
                        lost = alpha[cap]**6*alpha[2*cap]*(2*cap+1)
                        assert lost > 0
                        assert data["V0"]-mutation["V0"] == lost
                    for moment in MOMENTS:
                        value = data[moment]
                        writer.writerow((cap, regime, "12", name, moment,
                                         value.numerator, value.denominator))
                        count += 1
        assert count == 90


if __name__ == "__main__":
    main(sys.argv[1])
