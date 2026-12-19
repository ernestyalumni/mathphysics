# YM-N34u. Exact scalar-only reconstruction and identification of the optimal plaquette sector

## Result

The full six-face Rayleigh pencils of N34t simplify
at **every** finite real coupling. In the ordinary
open SU(2) unit spatial cube, the averaged conditional
off-diagonal covariance of a three-face disk is exactly
zero. The two-face off-diagonal covariance is strictly
negative for every nonzero coupling. Hence the minimum
of the full plaquette span always lies in the lower/upper
constant sector, and its exact generalized quadratic
equation can be reconstructed from the existing three
scalar outputs \(D_2,D_3,\operatorname{Var}(F)\) of N34b,
without the extra global derivative series of N34t.
This is an analytic finite-geometry result awaiting
independent review. No continuum or unrestricted spectral
gap conclusion.

## 1. Equal-disk identity

Use the exact sphere convolution with separate face
couplings as in N34t. In the notation there,
\(c_\Delta=c_d-c_o\), and \(k_{m,o}\) is the averaged
conditional covariance of two distinct traces in the
same \(m\)-face disk. At equal coupling, the
conditional mean of each individual face trace
given its boundary holonomy \(U\) is the common
class function \(r_m(U)\), by central convolution
symmetry. It is unchanged under inversion of \(U\).

Split the six-face sphere into two three-face disks.
Given the shared boundary holonomy, their internal
integrals factorize. Thus their traces in distinct
disks have zero conditional covariance, and the
conditional means on both disks equal \(r_3(U)\).
Since every distinct pair of global traces has
the same covariance, total covariance gives
\[
                          c_o=\operatorname{Var}(r_3(U))\ge0.
                                                               \tag{1}
\]
For two faces in the *same* three-face disk,
the covariance of their conditional means
is also exactly \(\operatorname{Var}(r_3(U))\).
Consequently
\[
       k_{3,o}=c_o-\operatorname{Var}(r_3(U))=0,\qquad
       k_{3,d}=c_\Delta,\qquad D_3=3c_\Delta .                 \tag{2}
\]
This exact identity explains the vanishing
off-diagonal coefficient seen in both the
strong- and low-coupling limits of N34t.

## 2. Strict two-face sign by the sphere bridge

In the convolution representation write
\(U_j=g_1\cdots g_j\), \(1\le j\le6\), with
\(U_6=1\). On the first \(j\)-face disk,
exchangeability of trace observables gives
\(\mathbb E[\tau_1\mid U_j]=r_j(U_j)\).
The product kernel of the bridge factorizes
at any intermediate product \(U_j\): the
earlier disk trace variables and later
increments are conditionally independent
given this intermediate group holonomy.
This is seen directly by changing to
the boundary product in the iterated Haar
convolution. Thus the Markov relation
\(\tau_1\to U_2\to U_3\) yields
\[
          r_3(U_3)=\mathbb E[r_2(U_2)\mid U_3] .
\]
Ordinary total variance now implies
\[
   \operatorname{Var}(r_2(U_2))\ge
                   \operatorname{Var}(r_3(U_3))=c_o,
   \qquad k_{2,o}=c_o-\operatorname{Var}(r_2(U_2))\le0 .
\]
The inequality is strict when \(\beta\ne0\).
For a two-face disk with boundary \(1\),
the two normalized traces coincide
and its conditional mean is that of one
Haar trace tilted by \(e^{2\beta\tau}\),
which is nonzero for nonzero \(\beta\):
it is the derivative of a strictly convex
even log partition. At boundary \(-1\)
the two traces are opposite, the action
sum is zero, and each conditional mean
is zero. Thus \(r_2\) is a nonconstant
continuous function for \(\beta\ne0\).
The conditional law of \(U_2\) given \(U_3\)
has a strictly positive Haar density,
proportional to the product of the
positive two-face partition and the
positive one-face weight evaluated at
the remaining group increment. It sees
open sets of differing values of \(r_2\).
Therefore its conditional variance is
strictly positive and total variance gives
\[
                     k_{2,o}<0\quad(\beta\ne0).                \tag{3}
\]
All these conditional laws are the exact
sphere product bridge integrals, with
the actual Gibbs boundary distributions.
No posterior approximation or sign
assumption on a character coefficient
is used.

## 3. Reconstructed optimum from the existing scalar integrals

Define
\[
 c=c_\Delta=D_3/3,\qquad
 q=-k_{2,o}/c=(2c-D_2)/(4c),\qquad
 r=c_o/c=(\operatorname{Var}(F)-6c)/(36c).
                                                               \tag{4}
\]
Here \(c>0\), \(r\ge0\), and \(0\le q<1/2\):
the upper bound follows from
\(D_2=2c(1-2q)>0\), since the conditional
variance of the two-face sum is positive
on a neighborhood of boundary identity.
For \(\beta\ne0\), (3) gives \(q>0\);
at Haar \(q=r=0\).

Equations (2) and (3) simplify N34t (6) to
\[
 C/c=I_6+r J_6,\qquad
 D_{LL}/c=3 I_3,\quad D_{LU}=0,\quad
 D_{UU}/c=(3-q) I_3-qJ_3 .
\]
The two orientation sum-zero sectors have
Rayleigh eigenvalues \(3\) and \(3-q\)
(each twice). The two constant-group
pencils in lower,upper order are
\[
        C_{\rm const}/c=I_2+3rJ_2,\qquad
        D_{\rm const}/c=\operatorname{diag}(3,3-4q).
\]
For \(q>0\) the pure upper constant vector
has quotient \((3-4q)/(1+3r)<3-q\).
Thus the full six-dimensional minimum lies
in this constant-group sector for every
nonzero coupling. The smaller root of
\[
        (1+6r)\lambda^2
          -(6-4q)(1+3r)\lambda+3(3-4q)=0                     \tag{5}
\]
is exactly that minimum. All six are
degenerate at three when \(\beta=0\).
The uniform all-face quotient is
\((3-2q)/(1+6r)\), independently verifying
the scalar normalization of (4).
Formula (5) with (4) reuses the existing
numerical scalar disk results completely.
Because the original disk integrations
are floating, a numerical postprocess
of those values remains a checked floating
estimate, not a directed spectral enclosure.

The low-temperature values \(q\to1/8\)
and \(r\to1/24\) of N34t in (5) recover
the exact limit \((99-\sqrt{201})/40\).
The Haar and small-coupling values also
recover N34's maximal-corner optimization.
No assertion about a full spectral gap
follows from the exact minimizer within
this six-face span.
