# YM-GLUE5f. Three center masks obstruct raw one-link good-pin criteria

Codex PI paper derivation and separate Codex audit, December 23, 2026.
Depends on GLUE5c 3d15fd80a (latest refreshed staple pin and M_beta<70
at the benchmark) and GLUE4 (G),(E). Extends the norm-threshold
obstruction to arbitrary gauge-invariant raw single-link good classes.

## 1. Three disjoint pin groups

On a nondegenerate periodic four-dimensional lattice (periods>=4), the
six SU(2) staples of e=(x,y=x+mu) each contain three external pin links.
Their 18 distinct pins partition into disjoint groups of six: tail
connectors, opposite parallel middle links, and head connectors.
Write S for the sum of the six transported unit quaternions, so the
conditional sphere density of e is proportional to exp(beta S dot X).

Three center-valued site gauge transforms send S to -S, while changing
precisely one of these six-pin groups in each case.

- Flip the sign at x only.
- Flip the sign at x and all six x±nu for transverse directions nu,
  leaving y and y±nu unchanged.
- Flip the sign at y only.

For the second mask both ends of each tail connector change, neither
end of a head connector changes, and one end of each middle edge
changes, as required. Other changed links outside the pin set are
irrelevant. The nondegenerate periods make the two endpoint sets
distinct.

Let the good set be gauge invariant. Each of these three transforms
takes any good pin to another good pin. The raw one-link Hamming
coupling cost is conditional TV, hence (G) with coefficients c_{e,l}
implies, with v(k)=TV(p_k,p_{-k}) for opposite S^3 scalar tilts,

    sum_{l in d e} c_{e,l} >= 3 v(beta |S|)
                      for every good pin of e.           (1)

Also the raw TV diameter of that good class is at least v(beta |S|).

If the maximal OUTGOING total theta=max_l sum_e c_{e,l}<1 in a
finite one-link round, then some site has an INCOMING total<1,
by summing all coefficients. This also holds counting block
occurrences in a periodic covering schedule of single-link updates:
there are at least as many update occurrences as links. For such a
selected occurrence either the good set is empty or every good pin
has v(beta |S|)<1/3. The stationarity of every stage makes the
external-pin marginal law at its phase the usual stationary Wilson law.

## 2. Opposite-tilt threshold

Put beta_*=11949/5000, r_*=7/20=.35 and k_0=5/6.
Then beta_* r_*>k_0. Haar scalar t has density
(2/pi)sqrt(1-t²) on [-1,1], normalization Z(k)=E_H exp(k t), and

    v(k)= E_H sinh(k |t|)/Z(k).

It is increasing: equivalently v is the expectation of sign(t)
under the positive k tilt, whose derivative is its covariance with
t (two increasing functions). Using E|t|=4/(3pi),
E|t|³=8/(15pi) and positive sinh terms,

    E_H sinh(k_0 |t|) >= 565/(486 pi)
                      > 3955/10692 > 11/30.

Here pi<22/7 and 3955*30>11*10692. The normalization series gives

    Z(k)=sum_{j>=0}(k²/4)^j/(j!(j+1)!)
        <= exp(k²/8),

since (j+1)!>=2^j. In particular Z(k_0)<=288/263<11/10,
using the geometric series upper bound on exp(25/288).
Thus v(k_0)>1/3. Every good pin of the selected occurrence
in (1) has |S|<r_* at the benchmark. The same conclusion
holds wherever the raw good-row diameter is at most 1/3.


## 3. Sharpened latest-pin cap

GLUE5c's latest-pin argument selects the last refreshed pin of
a fixed link among the 18 external staple pins during a complete
covering single-link round. Condition on the history before its
stage and the other outcomes in that stage; simultaneous draws
are conditionally independent because they share no plaquette.
The selected link's conditional tilt norm is at most K=6 beta.
All other staple pins are fixed after that stage. For |S|<=r<1
the selected unit quaternion must lie in a cap whose scalar
coordinate in its frame is t>=sqrt(1-r²).

Among tilts of norm k<=K, the test-cap mass is at most its
aligned K-tilt mass. At any fixed norm the density superlevel
sets are caps; by layer cake their intersections with the
test cap have area at most the smaller of the two cap areas,
attained when their centers coincide. Once aligned, increasing
the norm increases the cap mass by monotone covariance.

At the benchmark K>14; d=1-sqrt(1-r_*²)<D=8/125=.064.
GLUE5c 3d15fd80a establishes M_beta=e^K/Z(K)<70 here.
Changing scalar coordinate to u=1-t, the aligned cap
probability is bounded by

    70 (2 sqrt(2)/pi) int_0^d e^(-K u) sqrt(u) du
      < 70 int_0^D (1-14u+98u²) sqrt(u) du.

Here 2sqrt(2)/pi<1, and the polynomial upper bound on e^(-14u)
is positive for all u>=0. The integral equals
D^(3/2) [2/3-(28/5)D+28D²]. The bracket is exactly
19826/46875<3/7, and sqrt(D)<253/1000. It follows that

    P(|S|<=.35) < 70 (8/125)(253/1000)(3/7)
                 = .48576 < 1/2.                       (2)

This is a uniform estimate after a complete round from any start;
averaging over the invariant Wilson law gives the same estimate
for the stationary pin probability. It is exact finite arithmetic,
not a lattice measurement.

## 4. All gauge-invariant good classes: raw G+E failure

For every choice of gauge-invariant raw single-link good classes
and (G) coefficients, either theta>=1 or some update occurrence
has stationary good probability below .48576 by (1)-(2). In the
latter case any uniform (E) bound tau on the bad-exterior
probability at that occurrence, regardless of the number of
preceding stages, obeys tau>1/2 by averaging over stationarity.
Therefore theta+2 tau q w<1 is impossible since q,w>=1.

For the same theta<1 classes the static simultaneous property
(D) requires z>1/2 already at a singleton. This obstructs the
small-z input of GLUE5e for these raw one-link classes at the
benchmark. Independently, a uniformly small raw good-row
diameter delta<=1/3 implies good probability below .48576 at
every link by the opposite-tilt bound. Thus GLUE5d's criterion
with small delta,z cannot be supplied directly by these classes.

Scope is the gauge-invariant good set and raw Hamming single-link
comparison. It does not exclude gauge-fixed raw specifications,
gauge-adjusted block comparisons, larger blocks, continuous
quotient metrics, or optimal global transport over multiple
rounds.


## 5. Running beta

The same three gauge masks hold at any beta. Use the fixed
k_0 above, so incoming sum<1 implies staple norm
|S|<k_0/beta. If beta>=beta_*, this radius is below r_*.
Already the simpler GLUE5c Haar cap estimate is sufficient
at large beta. For K=6 beta>=1,

    e^(-K) Z(K)
      =(2/pi) int_0^2 e^(-K u) sqrt(u(2-u)) du
      >= (4/(3 pi e)) K^(-3/2),

by restricting to 0<=u<=1/K. Thus M_beta<=(3 pi e/4)K^(3/2).
The Haar cap satisfies C(r)<=2r³/(3pi sqrt(1-r²)), from
its derivative. At the selected update occurrence,

    P(good) <= (3 pi e/4)(6 beta)^(3/2)
                * 2(k_0/beta)^3/(3pi sqrt(1-r_*²))
             = O(beta^(-3/2)).                         (3)

For theta<1 its bad stationary probability tends to one as
beta tends to infinity. The same restriction holds for
uniformly small raw row diameters. This is a running-coupling
obstruction to the direct raw gauge-invariant one-link good-pin
criteria; it supplies no lower or upper bound on the physical
Wilson transfer gap itself.

## Status

Independent Codex paper calculations checked the three masks,
opposite-tilt threshold, exact cap inequalities and averaging
argument. GLUE5c supplies M_beta<70 and the latest-pin proof.
No data acquisition or hardware required. The general Wilson
volume-uniform contraction and continuum construction remain open.

