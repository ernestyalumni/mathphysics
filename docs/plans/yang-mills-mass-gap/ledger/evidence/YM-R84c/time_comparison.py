"""Exact rational comparisons for the SU(2) conditional and growing time-period bounds."""
from fractions import Fraction as F
from math import factorial


def series_upper(x, kind, order=12):
    """Upper sum of exp, cosh, or sinh at positive x using a geometric tail."""
    if kind == 'exp':
        last, step = order, 1
        first = 0
    else:
        last, step = 2*order + int(kind == 'sinh'), 2
        first = int(kind == 'sinh')
    partial = sum(x**j / factorial(j) for j in range(first, last+1, step))
    next_j = last + step
    ratio = x**step * factorial(next_j) / factorial(next_j + step)
    assert ratio < 1
    return partial + x**next_j / factorial(next_j) / (1-ratio)


def susceptibility_check():
    pi_lo, pi_hi = F(157,50), F(22,7)
    r = F(4,5)
    haar_lo, haar_hi = 4/(3*pi_hi), 4/(3*pi_lo)
    raw_rise = haar_hi*(F(3,40) + F(8,35)*(series_upper(r,'cosh')-1-r*r/2)/r**2)
    sign_ratio = 4*haar_lo*r/series_upper(r,'sinh')
    near_density = 2/pi_lo*series_upper(r*r/4,'exp')
    correction = (sign_ratio-near_density)/(16*series_upper(r*r/4,'exp'))
    assert raw_rise < F(35,1000) < F(41,1000) < correction
    print('raw rise upper / mean correction lower', float(raw_rise), float(correction))
    beta = F(2,15)
    lower = 18*beta*haar_lo / series_upper(beta**2/8,'exp')
    assert lower > 1
    print('worst-case row lower at beta=2/15', float(lower))


def certify(beta, eta, min_time, min_short_time):
    # Every interpolated staple field must stay inside the radius in (3).
    assert 0 < beta <= F(2,15)
    assert eta > 1 and min_time >= 4 and min_short_time//8 >= 2
    skew_row = 12 + eta**2 + eta**-2 + 2*(eta+eta**-1)
    comparison = F(4,3)*beta*skew_row/F(157,50)
    assert comparison < 1
    m = min_time
    h = 1536*beta*m**4*eta**(3-m)
    assert F(m+1,m)**4 < eta
    assert 0 <= h < 1
    u = h/(1-h)
    assert u < F(1,90)
    b = min_short_time//8
    log_s = 2304*beta*b*(8*(b+1))**3*eta**(3-3*b)
    assert F(b+1,b)*F(b+2,b+1)**3 < eta**3
    assert log_s < F(1,50)
    print('beta', beta, 'eta', eta, 'weighted row upper', float(comparison))
    print('all m >=', min_time, 'H upper', float(h), 'u upper', float(u))
    print('all m >=', min_short_time, 'log shorter-period ratio upper', float(log_s))


if __name__ == '__main__':
    susceptibility_check()
    certify(F(1,10),F(2),40,128)
    certify(F(13,100),F(8,7),256,768)
    print('PASS')
