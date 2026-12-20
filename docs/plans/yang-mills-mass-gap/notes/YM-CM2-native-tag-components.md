# YM-CM2. Localizing the native-tag posterior by frame components

## Status and dependence

Conditional paper reduction following CM1, `3a60f413b\), and R552an.
It treats the actual stochastic frame and predictor branches of the
November density, including the fallback tags. No new run or numerical
test. The required posterior probability and mixing bounds are new
premises, pending proof; independent-family review of the paper
reduction is required.

The useful distinction is that the posterior frame-tag model has exact
nearest-neighbor component factorization **conditional on the full fine
field and the full coarse output**. An ordinary covariance estimate
for the conditional fine field and a path-tail bound for its bad frame
regions together suffice for the fully observed score bound CM1 (6).
There is also a deterministic curvature witness for every bad frame
site. The argument does not assume that bad frame tags have uniformly
weak interactions.

## 1. Integrate the predictor tags first

Use the same November source pin as CM1,
`c1bb5a5566b2bad9d593980d470439f815895317`, and its actual
level-\(k+1\) field \(U=Y_{k+1}\) and output \(V=Y_k\). Write
\(L=a_k/a_{k+1}\), \(J=J(k+1)\),
\(r_0=(J+3)L\). Let a coarse site \(x\) be called a bad frame
site for \(U\) if
\[
 \neg\mathrm{usesMin}
       (C,\mathrm{expandAt}(\mathrm{embed}\,x,U)).
\]
This is a deterministic local function of \(U\), defined by
`RG/Patch.lean:102–104`. Its dependence region is the
endpoint-centered fine box of radius \(r_0\) in
`RG/Patch.lean:44–49`. It is gauge invariant by
`Branch/Transport.lean:107–109`.

Conditional on \(U\), the frame tags \(t_x\) have independent
site masses \(m_x(t_x)\). Given them, the predictor tags
\(r_e\) have independent normalized masses
\(m_e(r_e;t_x,t_{x+\hat a})\) at each positive coarse bond
\(e=(x,a)\). The selected prediction \(P_e\) is a function
only of these two frame values, the local \(U\) links and
\(r_e\). The conditional output density is its independent
shifted noise law at each bond. These statements are literal
`RG/Block.lean:31–48,63–67,118–131`.

Now condition on a fixed full \(V\) as well. The posterior law
of the site frame tags, by summing over all predictor tags, is
proportional to
\[
   \prod_x m_x(t_x)\prod_{e=(x,a)} H_e(t_x,t_{x+\hat a}),
 \qquad
   H_e(t_x,t_{x+\hat a})=
      \sum_{r_e}m_e(r_e;t_x,t_{x+\hat a})p_e(V_e\mid U,t,r_e).
                                                               \tag{1}
\]
The \(H_e\)'s are strictly positive because they are normalized
predictor mixtures of positive noise densities. Once \(t\) is
specified, the posterior predictor tags are again independent
over bonds, with their own masses multiplied by their own
observed-bond noise factors and normalized by \(H_e\).
This remains true when the initial predictor used its fallback
branch.

On a nonbad site `frame` is the unique selected minimizing
frame and independent of its frame tag,
`RG/Patch.lean:142–149,175–179`. The unused frame tags
at these sites are uniform and no \(H_e\) depends on them.
When both endpoints of a bond are bad, the bond factor
in (1) can couple their tags; when only one is bad it
is a unary factor in that tag. Consequently, deleting the
nonbad sites from the coarse nearest-neighbor graph, the
posterior frame law is the product of independent tag laws
over the connected components of the remaining graph, and
independent unused tags.

For each bond \(e\), if at least one endpoint is bad, let
\(\mathcal C_e(U)\) denote the bad component touching the bond.
It is unique because the two endpoints are nearest neighbors.
If neither is bad, set \(\mathcal C_e(U)=\varnothing\).
For distinct bonds \(e,f\), let \(S_e,S_f\) be the real
unit-generator scores of CM1. Given \(U,V\), the score
variables are independent unless
\(\mathcal C_e=\mathcal C_f\ne\varnothing\). Indeed after
fixing the site frame values their predictor tags have
independent posterior laws, and all relevant remaining frame
variables are in independent components. Thus for the actual
full posterior,
\[
  |\operatorname{Cov}(S_e,S_f\mid U,V)|
       \le \rho^2\,
            {\bf1}_{\mathcal C_e=\mathcal C_f\ne\varnothing}.   \tag{2}
\]
The covariance bound on the component event follows simply
from the uniform absolute bound \(\rho\) on each score.

## 2. Truncate a component without changing its interior posterior

Put \(a_e(U,V)=\mathbb E[S_e\mid U,V]\). If
\(\mathcal C_e\) is nonempty, integration of its tag law
in (1) shows that \(a_e\) uses the \(U\)-reads for only
the sites of that component and the two endpoints of every
incident bond, and those fixed \(V\)-values on incident bonds.
If the component is empty only the endpoint patches and
\(V_e\) are needed. This gives a pointwise bounded local
version on any finite component whose boundary of good
frame sites has been identified; no linearity or smoothness
of the minimizing frame enters. Measurability follows from
the actual `Branches` kernel and finite discrete sums.

Let \(x=\mathrm{base}(e)\). For an integer \(R\ge2\),
inspect the bad indicators in the coarse closed sup-distance
ball \(B_R(x)\). If either endpoint has a path of bad sites
to its radius-\(R\) boundary, put \(a_e^R(U,V)=0\).
Otherwise identify its whole component within \(B_{R-1}(x)\)
(or the empty component) and compute the finite-component
posterior mean exactly. If there is no boundary-reaching path,
no exterior bad site can belong to that component, since the
first step out must cross the boundary. All component factors
and good endpoint frames can then be read from its interior
and boundary. This proves
\[
 |a_e^R|\le\rho,\qquad
 |a_e-a_e^R|\le\rho\,{\bf1}_{E_e(R)},                             \tag{3}
\]
where \(E_e(R)\) is the above boundary-reaching bad component
event. At fixed \(V\), \(a_e^R\) is a finite-regulator bounded
function of \(U\) whose complete fine link dependence is
inside a radius \(L(R+h)\) fine box about \(\mathrm{embed}\,x\),
where \(h=J+6\) is conservative. Indeed each frame patch
radius is \((J+3)L\), each incident connector travels between
the two endpoint boxes in `RG/Block.lean:34–37`, and the
paths and flag of the branch are read within these boxes.
The extra \(3L\) margin covers connectors, endpoints and the
shell tests. The set of positive fine links required is at
most \(4(2L(R+h)+1)^4\). All these statements apply on
fitting periodic boxes. Fixed \(V\) outside the truncated
region is never queried by this function.

The full posterior covariance decomposes as
\[
 \operatorname{Cov}(S_e,S_f\mid V)
   =\mathbb E[\operatorname{Cov}(S_e,S_f\mid U,V)\mid V]
        +\operatorname{Cov}(a_e,a_f\mid V).                     \tag{4}
\]
There is no difference between using tags explicitly as in
(1) or including them in the hidden variable of CM1.
For any \(V\), each \(a_e,a_f,a_e^R,a_f^R\) is bounded by
\(\rho\). Subtracting the two covariance expressions,
one variable at a time, and using (3) gives
\[
 |\operatorname{Cov}(a_e,a_f\mid V)
     -\operatorname{Cov}(a_e^R,a_f^R\mid V)|
    \le 2\rho^2\big(\Pr(E_e(R)\mid V)+\Pr(E_f(R)\mid V)\big).
                                                               \tag{5}
\]
All probabilities and covariances below are with the full
\(V\) fixed, not a marginal posterior omitting any links.

## 3. A sufficient pair of posterior bounds

Here are explicit assumptions sufficient to infer CM1 (6):

1. There are \(C_{B,k}\ge0,b_k>0\) such that
   \(\Pr(E_e(R)\mid V)\le C_{B,k}e^{-b_kR}\) at every bond,
   integer \(R\ge2\) in the fitting layouts, and full output \(V\).
2. The actual conditional fine law \(U\mid V\) satisfies
   for bounded measurable real functions \(F,G\) depending on
   fine-link sets \(A,B\),
\[
 |\operatorname{Cov}(F,G\mid V)|
   \le C_{U,k}|A|\,|B|\,\|F\|_\infty\|G\|_\infty\,
                    e^{-\gamma_k d_f(A,B)},\qquad\gamma_k>0,     \tag{6}
\]
   where \(d_f\) is fine-lattice max-distance between base sites.
   It suffices to prove (6) for the truncated conditional score
   functions just constructed. The displayed all-bounded-function
   hypothesis is a convenient strongest version, allowing exterior-
   dependent test functions at each held-fixed \(V\).

Constants in both hypotheses must be uniform in retained
cutoffs, fitting periods and **all** conditioned output values.
No such bounds are inferred from the formal kernel coefficients.

Let \(d=d(\mathrm{base}(e),\mathrm{base}(f))\),
\(h=J+6\), and suppose \(d\ge 8h+16\). Choose
\(R=\lfloor d/8\rfloor\ge2\). If the two bad components
touch the same component it contains a path from an endpoint
of \(e\) to one of \(f\) and hence reaches the \(R\)-shell
of \(e\). Equations (2), (4), (5), and assumption 1 imply
\[
 |\operatorname{Cov}(S_e,S_f\mid V)|
   \le 5\rho^2 C_{B,k} e^{-b_k R}
           +|\operatorname{Cov}(a_e^R,a_f^R\mid V)|.
                                                               \tag{7}
\]
For the second term, the supports have radius at most
\(L(R+h)\) about their respective embedded coarse base sites.
Their separation is at least \(L(d-2(R+h))\ge Ld/2\);
 embedding multiplies periodic max-distance by \(L\).
Each complete fine link count is bounded by \(4(2L(R+h)+1)^4\).
Using the bound \(R+h\le d/4\) gives the convenient loose
product bound \(16L^8(1+d)^8\) for \(L\ge1\).
Thus (6) and (7) imply
\[
 |\operatorname{Cov}(S_e,S_f\mid V)|
   \le \rho^2\left[5C_{B,k}e^{-b_k R}
      +16 C_{U,k} L^8(1+d)^8 e^{-\gamma_kLd/2}\right].           \tag{8}
\]
Distances smaller than \(8h+16\) use the trivial bound
\(\rho^2\).

One explicit exponential bound without a polynomial distance
factor is obtained by first lowering \(b_k\) to
\(\widetilde b_k=\min(1,b_k)\), setting \(s_k=\gamma_kL/4>0\)
and
\[
  \alpha_k=\min\{\widetilde b_k/8,\ s_k,\ 1/(8h+16)\}.
\]
We have
\((1+d)^8e^{-s_kd}\le 2^7[1+(8/(e s_k))^8]\)
by maximizing \(d^8e^{-s_kd}\), and
\(e^{-\widetilde b_k R}\le e\,e^{-\widetilde b_kd/8}\).
Use also \(\alpha_k d\le1\) in the short-distance case.
Consequently (8) gives CM1 (6) with this \(\alpha_k\) and
\[
  A_k=(\rho_k^*)^2\left[
    e+5e C_{B,k}
      +16\cdot2^7 C_{U,k}L^8
                   \left(1+(8/(e s_k))^8\right)\right].        \tag{9}
\]
These constants feed directly into CM1 (10)–(11).
In particular the bad component diameter part and the
conditional fine-field mixing part are kept as separate
obligations. The factor \(L^8\) is retained because (6)
was stated in fine-link coordinates. No independence of the
unconditioned Wilson field has been used.

## 4. A deterministic large-curvature witness for each bad frame site

Each expression tested by `usesMin` is the holonomy of an
axial triangle on the integer cover of its patch:
travel \(0\to u\) in an axis order, \(u\to v\) in another
axis order, then \(v\to0\) along the inverse first-order
route. With both \(u,v\) within radius \(r_0=(J+3)L\)
in four coordinate directions, the three route lengths
are at most \(4r_0,8r_0,4r_0\), so the closed route has
length at most \(16r_0\).

One can reduce any such route to the empty walk by adjacent
swaps of different-axis steps followed by cancellations of
opposite steps on the same axis. Sorting by axis needs at
most \((16r_0)^2/2=128r_0^2\) swaps. Every elementary swap
is a plaquette replacement. All intermediate routes and
plaquette vertices are in the same patch box: the order of
the steps within each coordinate axis never changes during
the sorting, so each coordinate prefix in any reordered
route has the value of some prefix in that coordinate of
the original route, which is within the patch range.
Subsequent opposite-step cancellation also stays inside it.
The chord distance is the normalized Hilbert–Schmidt distance
to the identity, invariant under left and right unitary
multiplication of the compared matrices. Hence a plaquette
replacement changes the final holonomy by a distance at most
the chord of that plaquette (whether oriented positively
or inversely). The triangle inequality bounds the closed
route chord by \(128r_0^2\) times the maximum internal
plaquette chord. The `usesMin` condition of
`RG/Patch.lean:102–104` follows whenever all internal
plaquettes have chord strictly less than
\[
                       t_{\mathrm{frame}}
                 = C.frame\_cut/(128r_0^2).                    \tag{10}
\]
Equivalently every bad frame site has at least one internal
plaquette with chord at least \(t_{\mathrm{frame}}\).
This witness uses the branch definition rather than an
assumption of small fine links in a gauge-fixed chart.

Here is a concrete sufficient joint tail estimate for assumption 1.
Define \(D_J=(4(J+3)+1)^4\) and
\(P_0=6(2r_0+1)^4\), an upper bound on the number of
positive plaquettes entirely inside a frame patch. Assume for
every list of distinct witness plaquettes in disjoint frame
patch boxes and every held-fixed full output \(V\),
\[
 \Pr(\mathrm{all\ witness\ chords}\ge t_{\mathrm{frame}}\mid V)
                 \le p_k^{\,m}                                  \tag{11}
\]
for \(m\) witnesses, with \(0<p_k<1\).

The event \(E_e(R)\) requires a self-avoiding bad path of at
least \(R-1\) steps from one of the two endpoints. Its first
\(R-1\) steps have \(R\) distinct sites. Choose deterministically
a separated subset of those sites by greedily removing every
remaining site of sup-distance at most \(2(J+3)\) from a
chosen site. Each removal eliminates at most \(D_J\) sites.
The resulting \(\ge R/D_J\) sites have disjoint fine frame
patch boxes because their coarse separation is \(>2(J+3)\).
By (10) and a union bound over the at most \(P_0\) witnesses
in each of these boxes, (11) bounds the probability of that
path being bad by \((P_0p_k)^{R/D_J}\), provided \(P_0p_k<1\).
There are at most \(2\cdot8^{R-1}\) candidate paths of the
required length since the coarse lattice has eight nearest
neighbors. Thus
\[
 \Pr(E_e(R)\mid V)
 \le 2 \left[8(P_0p_k)^{1/D_J}\right]^R.                         \tag{12}
\]
This is assumption 1 with \(C_{B,k}=2\) and
\(b_k=-\log[8(P_0p_k)^{1/D_J}]>0\) whenever
\(P_0p_k<8^{-D_J}\).
No independence of actual plaquette defects is assumed; the
entire needed joint conditioned tail is explicit in (11).

## 5. Remaining questions

The native tag factorization is exact. The exponential estimate
(8) depends on the two stated conditioned premises, with the
worst-case full output conditioning required by CM1 and R552an.
A good-field concentration theorem for the original
unconditioned Wilson history does not provide (11).
A global probability bound on bad fields also does not give a
joint estimate for widely separated witnesses **uniformly in
the specified output**. The representation's forced gas
locality obstruction in CM1 remains applicable to attempts
to prove (6) directly from absolute activities. At the same
time the actual output density and conditioning kernel have
more structure than an arbitrary abstract lawful representation.

The immediate technical questions are whether an actual
native conditional fine-field reset estimate implies (6) in
the presence of fallback frames, and whether it implies the
uniform joint curvature tail (11) at the quantitative threshold
(10), or a less conservative bad-frame bound directly.
If uniform conditioning in \(V\) fails, a replacement of
R552an's influence estimate by a defective or weighted
conditioned version would need a new propagation proof.
The weak variance premise in the explicit coarse marginal
remains an independent obligation.
