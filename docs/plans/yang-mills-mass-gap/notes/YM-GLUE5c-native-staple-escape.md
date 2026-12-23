# YM-GLUE5c — Native uniform staple escape and a threshold obstruction

**Status:** exact native Wilson paper estimates, December 23, 2026.
Independent review requested. No simulation or gap result.
There is a uniform-in-start escape bound for a proper staple-norm
good set. At beta=11949/5000 no such norm threshold can satisfy
both (G) and (E) in GLUE4's single-link discrete-metric criterion.

## 1. Escape from small staple norm

Use normalized SU(2) Haar on S³, nondegenerate four-dimensional
plaquette geometry (e.g. even tori of periods at least four), and the
Wilson weight exp(beta sum_p ReTr U_p/2). A link conditional is

    p_H(x)=exp(H·x)/Z(|H|), Z(k)=2 I_1(k)/k, |H|≤6 beta.

For beta>0 its density is at most M_beta=exp(6 beta)/Z(6 beta),
because exp(-k)Z(k)=E_Haar exp(-k(1-X_0)) decreases with k.
Use the eight-stage deterministic direction/anchor-parity single-link
schedule covering each link once per round.

For test link e denote by s_e the norm of its sum of six staples.
Declare bad pins when s_e≤r. In a full preceding round, choose a
pin link v of e updated at the latest stage among its 18 distinct
pins. Condition on the past and other outputs of that stage.
Independent same-stage draws give v conditional Haar density at most
M_beta. All other pins are then fixed and will not be rewritten in
that round. Each of the 18 pins occurs in exactly one staple, so
varying v maps Haar to Haar in that staple by fixed multiplication
and possibly inversion. Given fixed other staples, small s_e means
a unit quaternion X lies in a radius-r Euclidean ball with arbitrary
center b. For 0<r<1 and center length u>0 the cosine threshold is
(1+u²-r²)/(2u)≥sqrt(1-r²), with an empty event if u=0.
The S³ cap probability is

    C(r)=(arcsin r-r sqrt(1-r²))/pi
         = (2/pi) integral_0^r x²/sqrt(1-x²) dx
         ≤ 2r³/[3pi sqrt(1-r²)].

Consequently uniformly over starting configurations and the phase of
the preceding full round,

    P(s_e≤r after the round) ≤ tau_r=min(1,M_beta C(r)).     (1)

The same bound holds at equilibrium by invariance of the heat bath.
This is a genuine uniform escape input for this proper good set.

Joint domination: in a finite collection F of test links, select J
with pairwise disjoint pin sets. The maximum conflict degree is at
most 18*(18−1)=306, so |J|≥|F|/307. For each test in J choose its
latest-stage witness as above. Order the stages chronologically;
earlier tested events are already measurable when later witnesses
are sampled. At one stage condition on all other outputs of that
stage; the remaining witnesses are independent, and the tests have
disjoint pin sets. Thus their conditional cap bounds multiply,
stage by stage, and

    P(all e in F bad after the round)
      ≤ tau_r^|J| ≤ (tau_r^(1/307))^|F|.                   (2)

Again this holds at stationarity, with a strict static-domination
parameter when tau_r<1. It establishes (E) and (D) for the specified
small-threshold set, not (G).

## 2. No staple norm threshold passes (G)+(E) at the benchmark

Set beta=11949/5000, a=149/25, b=7/25 and s*=sqrt(178/5)=sqrt(35.6).
For any one of the 18 pins choose the other five staples identity
and change that pin so its staple goes between the unit
quaternions (24/25, ±7/25, 0, 0). The distinct staple paths allow
this by choosing all their other links appropriately, absorbing
inversions and fixed factors. Both resulting fields have norm s*
and components (a, ±b, 0, 0).

If r<s*, both pins are good. Their conditional TV distance is

    v = [Z(beta*a)/Z(beta*s*)] E_(beta*a)|sinh(beta*b*X_1)|,
                                                               (3)

where E_k means density exp(k X_0)/Z(k). Put A(k)=E_k X_0=I_2(k)/I_1(k).
Given X_0=t, the transverse vector is uniform on S² of radius
sqrt(1-t²). Therefore E_k|X_1|=(1/2)E_k sqrt(1-X_0²)
≥(1/2)E_k(1-X_0²)=3 A(k)/(2k). The last identity follows by
integrating the derivative of (1-t²)^(3/2) exp(k t) over [-1,1],
whose boundary terms vanish. Use |sinh x|≥|x| and the fact that
log Z is 1-Lipschitz, with s*−a=b²/(s*+a)≤b²/(2a). Then

    v ≥ [3b/(2a)] A(beta*a) [1−beta*b²/(2a)].

The rational certificate in §3 gives A(beta*a)>89/100, so

    v > 68525948631/1110050000000 > 1/18.                  (4)

The good-pin single-link influence supremum for every one of the
18 pins is at least v, since the pair just constructed can be
chosen for each pin separately. A single-link block has no
interior gauge vertex. Hence its Hamming influence row sum, also
the child budget theta for this periodic schedule, exceeds one.
(G) with theta<1 fails for every threshold r<s*.

For r≥s*, use §1's latest-refresh witness to bound the good
probability. The other five staples have sum of norm u≤5.
For u>0 the event |X+B|>r requires cosine along B larger than

    (r²-u²-1)/(2u) ≥ (s*²-26)/10 = 24/25,

by monotonic decrease in u for r>1. If u=0 the event is impossible.
This Haar cap has measure

    (2/pi) integral_(24/25)^1 sqrt(1-t²) dt
      ≤ [4 sqrt(2)/(3 pi)] (1/25)^(3/2) < 2/375.

The rational certificate in §3 gives M_beta<70. Thus uniformly
after a full scan

    P(s_e>r) < 140/375.                                    (5)

This also bounds the stationary good probability. In particular,
any bound (E) uniform in starting configurations after ANY fixed
number of stages must have tau≥1-140/375>1/2: average that
bound over the stationary initial law, invariant at every stage.
Since the geometric constants q,w of GLUE4 are at least one,
theta+2 tau q w>1. This fails the sufficient input regardless of
escape duration. Equations (4) and (5) cover all r with strict goodness
s_e>r, including r=s*. If r<0 all pins good; if r≥6 none good.

This is a no-go statement for these staple-norm threshold good sets
in the specific single-link Hamming GLUE4 coefficient, not for
selective good sets, continuous quotient costs, larger blocks,
multiround global rho_T or other contraction arguments.

## 3. Exact rational certificate

For I_v(x)=sum_{k≥0}(x/2)^(2k+v)/(k!(k+v)!), bound I1 above by
50 positive terms plus the first omitted term divided by one
minus the next decreasing ratio. Bound I2 below by 50 terms.
For e^K take terms 0..100 and the geometric upper tail starting
at 101 (ratio K/102). The exact finite arithmetic is:

    from fractions import Fraction as Q
    from math import factorial
    beta=Q(11949,5000); a=Q(149,25); b=Q(7,25); x=beta*a
    N=50
    def I(v):
        return sum((x/2)**(2*k+v)/factorial(k)/factorial(k+v)
                   for k in range(N))
    t=(x/2)**(2*N+1)/factorial(N)/factorial(N+1)
    ratio=(x*x/4)/((N+1)*(N+2))
    assert I(2)>Q(89,100)*(I(1)+t/(1-ratio))
    lower=Q(3,2)*b/a*Q(89,100)*(1-beta*b*b/(2*a))
    assert lower==Q(68525948631,1110050000000)
    assert lower>Q(1,18)
    K=6*beta
    Z_lower=sum((K*K/4)**k/factorial(k)/factorial(k+1)
                for k in range(N))
    E_upper=sum(K**k/factorial(k) for k in range(101))
    E_upper+=K**101/factorial(101)/(1-K/102)
    assert E_upper<70*Z_lower
    assert 1-70*Q(2,375)>Q(1,2)

The finite rational inequalities were evaluated directly. There is
no statistical or truncated-series sign inference.

