# YM-N33r. Independent radial check and vanishing continuous escape barrier

## Verdict

REVIEW accept, scoped same-family paper audit of
N33 at 31ff30f6f092c50933dc1463e57a0dfa58fe585e.
I independently derived the ordinary SU(2)
center-field star minimum before reading the
N33 note. I then checked its exact radial
partition and leading Laplace constant below.
The sequential continuous escape argument is
an additional deduction. No numerical run.
A different model family's review remains
required before program reliance.

## 1. Block minimum and null directions

Let \(q_a\) be the four relative outgoing
quaternions with inactive directions fixed
to 1. At the uniform ij center field the
increment of dimensionless plaquette cost
is half the signed sum of squared pairwise
chords, with a single negative sign at
the pair i,j. Write \(m=(q_i+q_j)/2\) and
let k,l be the two other axes. Independently
expanding that sum gives
\[
 \Delta E
   = |q_k-m|^2+|q_l-m|^2+\tfrac12|q_k-q_l|^2 .
                                                               \tag{1}
\]
This agrees with N33 (2), with its factor
\(\beta/2\) for the negative-log weight.
Since all \(q_a\) are unit vectors, equality
forces \(q_k=q_l=m\), hence \(|m|=1\) and
\(q_i=q_j=m\). At any non-root vertex
an inactive axis forces all these to 1.
At the root a common quaternion is a
local gauge change.

The tangent nullspace consists of
\(A_k=A_l=(A_i+A_j)/2\) with inactive
slots fixed to zero. At the root this
has six real dimensions (common gauge
plus the three antisymmetric directions).
If three directions are available, or
only the pair i,j is available, the
non-gauge nullspace has three dimensions.
For a direct antisymmetric rotation
\(q_i=\exp(\theta X)\), \(q_j=\exp(-\theta X)\),
\(q_k=q_l=1\), \(|X|=1\), (1) gives
\(\Delta E=2(1-\cos\theta)^2
=\theta^4/2+O(\theta^6)\).
This independently confirms the quartic
degeneracy claimed in N33.

## 2. Exact pair-sum integral and asymptotic

For independent unit quaternions \(q_1,q_2\)
the dot product \(u\) has density
\((2/\pi)\sqrt{1-u^2}\) on \([-1,1]\).
Since \(a=|q_1+q_2|=\sqrt{2+2u}\),
its radial density is
\[
 p(a)=(2/\pi)a^2\sqrt{1-a^2/4},\qquad 0\le a\le2.
\]
Both pair sums are rotation invariant in
four real dimensions; their independent
directions are uniform given their radii.
Writing their angle as \(\phi\) and second
radius as \(b\), the expression in N33 (2)
is \(a^2-b^2+8-2ab\cos\phi\).
The angular Laplace integral is
\[
 \int_{-1}^1 (2/\pi)\sqrt{1-u^2}e^{t u}\,du
                  =2I_1(t)/t
\]
with its continuous value 1 at zero.
This verifies N33 (3) including the sign
of both radial exponents.

For the large-\(\beta\) asymptotic,
put \(a=2-X/\sqrt\beta\),
\(b=2-Y/\beta\). The exponential after
extracting the Bessel factor is
\[
  \exp\{\beta[b^2-4-(a-b)^2/2]\}
                        \longrightarrow e^{-4Y-X^2/2}.
\]
Here
\[
 \begin{split}
  p(a)\,|da|&\sim(8/\pi)\beta^{-3/4}\sqrt X\,dX,\\
  p(b)\,|db|&\sim(8/\pi)\beta^{-3/2}\sqrt Y\,dY,\\
  e^{-\beta ab}\,[2I_1(\beta ab)/(\beta ab)]
       &\sim \tfrac18\sqrt{2/\pi}\,\beta^{-3/2}.
 \end{split}
\]
These three prefactors multiply to
\((8/\pi^2)\sqrt{2/\pi}\,\beta^{-15/4}\).
The gamma integrals are
\[
  \int_0^\infty\sqrt X e^{-X^2/2}dX
      =2^{-1/4}\Gamma(3/4),\qquad
  \int_0^\infty\sqrt Y e^{-4Y}dY=\sqrt\pi/16 .
\]
The resulting normalized limit is exactly
\[
                  2^{-3/4}\Gamma(3/4)/\pi^2 .
\]

For a direct domination argument the
dot-product integral above, after
\(v=1-u\), gives
\(2I_1(t)/t\le C e^t(1+t)^{-3/2}\)
by \(\sqrt{1-u^2}\le\sqrt{2v}\).
It also gives the stated large-\(t\)
constant by dominated convergence with
\(tv\) fixed. Outside \(a,b\ge1\) the
extracted exponent is at most
\(-c\beta\) for a fixed \(c>0\), since
the continuous exponent has its unique
maximum at \(a=b=2\).
Inside \(a,b\ge1\), the scaled square-root
density factors are bounded by
\(C\sqrt X,C\sqrt Y\), the angular factor
after scaling is uniformly bounded, and
\[
 \beta(4-b^2)\ge3Y,\qquad
 \tfrac12(X-Y/\sqrt\beta)^2
         \ge X^2/4-Y^2/(2\beta)
         \ge X^2/4-Y/2,
\]
using \(0\le Y\le\beta\).
The integrable majorant
\(C\sqrt{XY}e^{-X^2/4-5Y/2}\)
proves the asymptotic without relying
on a heuristic degenerate saddle approximation.

## 3. Sequential single-link escape with arbitrary excess cost

The coherent global decrease noted in N33
also has a precise consequence for
single-block communication heights. Use
Wilson plaquette cost \(\sum_p(1-\tau_p)\),
without the overall factor \(\beta\).
At the uniform ij center configuration
there are four negative i-links indexed
by the vertices \(s\) of the spectator
square. Hold all other links fixed. Choose
a common unit imaginary quaternion \(X\)
and replace the four negative links by
\(-\exp(\theta_s X)\) with \(\theta_s\in[0,\pi]\).
They turn from \(-1\) to \(1\) as the
angles increase. The exact total cost
on this four-angle subspace is
\[
 E(\theta)=
    \sum_{s}(1+\cos\theta_s)
       +\sum_{\{s,t\}\ {\rm spectator\ edge}}
                         (1-\cos(\theta_s-\theta_t)).          \tag{2}
\]
Indeed each ij face has exactly one of
these links, retaining its original
negative center sign; each affected
spectator face has the difference of
the two neighboring angles and positive
center sign. All other faces stay at
identity. In particular \(E(0)=8\)
and the coherent path with all
\(\theta_s=\theta\) has energy
\(4(1+\cos\theta)\) decreasing to zero.

This simultaneous path can be replaced
by legal outgoing-vertex updates with
arbitrarily small maximal energy excess.
Let \(h=\pi/M\). For each of \(M\)
rounds increase the four angles
one at a time by \(h\). Each individual
change affects only one outgoing
link and is a permitted block choice.
Throughout a round the four angles
differ pairwise by at most \(h\).
The first sum of (2) is nonincreasing
under each step, and the spectator
square has four edges, so the second
sum is at most \(4(1-\cos h)\).
Every intermediate state therefore
has total cost at most
\(8+4(1-\cos h)\), and the path ends
at the identity field. The infimum
of maximal path energy minus initial
energy, over all finite sequences of
these allowed continuous block moves,
is zero as \(M\to\infty\).

Thus these particular exact SU(2)
coordinate-wise minima have no
positive continuous energy barrier
of the type creating the discrete
Z2 Arrhenius exponent in N32d.
This does not establish a spectral
gap or its asymptotic power for
the continuous SU(2) block generator.
The local quartic conditional scale
of N33 is still real, and a chain
may have slow behavior for other
reasons, including the geometric
size and manner of its allowed
resamplings. No inference about
physical-size blocks or the continuum
mass gap follows.
