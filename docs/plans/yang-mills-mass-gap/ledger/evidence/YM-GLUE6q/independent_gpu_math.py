"""Registration-only binary64 arithmetic oracle; no producer imports."""
from fractions import Fraction as Q
import re

MIN_SUB=Q(1,2**1074)
MAX_FINITE=Q((2**53-1)*2**971)
PRECISION=Q(1,10**12)
INVALID,NONPOSITIVE,UPPER_BAD,INCONSISTENT=1,2,4,8


def need(condition,message):
    if not condition: raise ValueError(message)


def hex_q(text):
    """Read an exact represented finite binary64 value, rejecting silent rounding."""
    match=re.fullmatch(r'([+-]?)0[xX]([0-9a-fA-F]+)(?:\.([0-9a-fA-F]*))?[pP]([+-]?\d+)',text)
    need(match is not None,'invalid finite hexadecimal float')
    sign,whole,frac,exponent=match.groups()
    frac=frac or ''
    exponent=int(exponent)
    need(len(whole)+len(frac)<=64 and abs(exponent)<=2048,'oversized hexadecimal float')
    power=exponent-4*len(frac)
    exact=Q(int(whole+frac,16))*pow2(power)
    if sign=='-': exact=-exact
    need(abs(exact)<=MAX_FINITE,'binary64 overflow')
    # This is a check of representability, not an arithmetic evaluation of a term.
    need(Q.from_float(float.fromhex(text))==exact,'hex value not represented exactly')
    return exact


def pow2(power):
    return Q(2**power) if power>=0 else Q(1,2**(-power))


def directed_nonnegative(value,up):
    """Exact binary64 grid rounding for nonnegative rational values used here."""
    need(value>=0 and value<=MAX_FINITE,'outside finite nonnegative domain')
    if value==0: return Q(0)
    exponent=value.numerator.bit_length()-value.denominator.bit_length()
    if value<pow2(exponent): exponent-=1
    step=pow2(max(-1074,exponent-52))
    quotient=value/step
    integer,remainder=divmod(quotient.numerator,quotient.denominator)
    result=step*(integer+int(up and remainder!=0))
    need(result<=MAX_FINITE,'directed overflow')
    return result


def harmonic(a,b,u):
    if not a or not b: return Q(0)
    return 1/(u/a+(1-u)/b)


def lower_oracle(a,b,lo,hi):
    return sum(min(harmonic(x[0],y[0],lo),harmonic(x[0],y[0],hi)) for x,y in zip(a,b))


def upper_oracle(a,b,point):
    if point in (0,1): return Q(1)
    return min(Q(1),sum(harmonic(x[1],y[1],point) for x,y in zip(a,b)))


def denom_round(a,b,u,up):
    round64=lambda val:directed_nonnegative(val,up)
    return round64(round64(round64(1-u)*a)+round64(u*b))


def evaluate(columns,first,second,lo,hi,witness):
    """Return exact mathematical lower/upper and independently implied flag bits.

    columns are sequences of [(directed lower, directed upper), ...].
    This oracle's enclosures are exact functions of the supplied represented
    endpoints, not of the producer's underlying higher precision masses.
    """
    if not (0<=first<len(columns) and 0<=second<len(columns) and 0<=lo<=witness<=hi<=1):
        return Q(0),Q(1),INVALID
    if first==second: return Q(1),Q(1),0
    a,b=columns[first],columns[second]
    need(len(a)==len(b) and len(a)>0,'bad row count')
    if any(not(0<=x[0]<=x[1] and x[1]>0) for x in a+b):
        return Q(0),Q(1),INVALID|NONPOSITIVE
    flags=0
    # Establish required underflow flags by exact rounded grids; no GPU source.
    for (al,ah),(bl,bh) in zip(a,b):
        if al==0 or bl==0:
            flags|=NONPOSITIVE
        else:
            numerator=directed_nonnegative(al*bl,False)
            denom=max(denom_round(al,bl,lo,True),denom_round(al,bl,hi,True))
            if not denom or directed_nonnegative(numerator/denom,False)==0:
                flags|=NONPOSITIVE
        if witness not in (0,1) and denom_round(ah,bh,witness,False)==0:
            flags|=UPPER_BAD
    return lower_oracle(a,b,lo,hi),upper_oracle(a,b,witness),flags


def compare_output(actual_lower,actual_upper,actual_flags,exact_lower,exact_upper,
                   expected_flags,positive_lower=False,precision=False):
    need(0<=actual_lower<=exact_lower<=1,'GPU lower bound exceeds exact oracle or range')
    need(0<=exact_upper<=actual_upper<=1,'GPU upper bound misses exact oracle or range')
    need(actual_lower<=actual_upper,'inconsistent GPU bounds')
    need(actual_flags==expected_flags,'unexpected GPU status flags')
    if expected_flags & INVALID:
        need(actual_lower==0 and actual_upper==1,'invalid-input result not fail-closed')
    if positive_lower: need(actual_lower>0,'targeted aggregate lower not positive')
    if precision:
        need(exact_lower-actual_lower<=PRECISION and actual_upper-exact_upper<=PRECISION,'normal bound too loose')
