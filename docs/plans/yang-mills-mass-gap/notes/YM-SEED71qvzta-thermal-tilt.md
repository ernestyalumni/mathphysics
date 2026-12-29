# YM-SEED71qvzta. Rare trial components can dominate the normalized thermal diagonal

## Result

Use the fundamental SU(2) Wilson box and the **scalar** form (8) of
SEED71qvzt at `f816fd897`. Take \(12\mid m,\ N=(2m)^3,\ \beta\to\infty\),
\(\log m/\beta\to 3\pi^2/11,\ s=m/(2\beta)\) and fix \(\gamma=1/4\).
Fix a target cell \(j_0\) and its distinct half translate \(j_1\). Use simultaneous
gauge invariants, either with or without the even half-translation restriction.
Let \((\eta_n,f_n)\) be an orthonormal eigensystem of the scalar form
\({\cal A}_v\) in that sector, including the constant. Define
\[
 F_v(s)=\sum_n e^{-s\eta_n},\qquad
 d\widehat\mu_{v,s}=
 \frac{\sum_n e^{-s\eta_n}|f_n|^2}{F_v(s)}\,d\mu_v .
\]
This definition by a positive sum requires no choice of pointwise kernel.
Write \(D_l=D_{0,l}\) for the minimized electric cost of SEED71qvzt.

There are smooth strictly positive invariant trials v, the same ones for
both sectors, with
\[
 L^m=1+o(1),\qquad
 \|v-v_*\|_{L^2(\mathrm{Haar})}=o(1),\qquad
 \liminf\widehat\mu_{v,s}\{D_{j_0}\ge1,\ D_{j_1}\ge1\}>0 .           \tag{1}
\]
Here \(v_*\) may be the Perron function scaled to minimum one or the positive
short-cylinder supersolution of SEED71qvzp §4. In the second case one may
use the same \(\ell,\Lambda\) and retain \((1-T/\Lambda)v\ge1/4\).
For any fixed \(0<u<1\), the ordinary bound in SEED71qvzt (7) gives
\(E_{\mu_v}\exp(u\beta D_{j_0})\le(1-u)^{-54}\), whereas (1) gives a thermal
expectation at least \(c\exp(u\beta)\).

This disproves a trial-uniform promotion of that ordinary cost estimate.
It leaves open the thermal law of either specific unperturbed trial,
and the possibility of directly estimating the inverse coefficients
without using D. The construction makes \(F_v(s)\) large. It gives
no lower bound on the excited Wilson count.

## Labels

**Conjectured** pending independent review. **Source-claims** for the
coordinate system, vertical gap and ordinary moment of SEED71qvzt, the
short-cylinder supersolution of SEED71qvzp and the running law as used
there. The bump construction builds on SEED71qvzr §4. The extra issue
here is how much of the *normalized* scalar heat trace lies on a prescribed
pair of bad cells as the cutoff changes. This is a paper argument.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzt-seven-spin SEED71qvzp-pair-heat SEED71qvzr-observed-heat SEED71qvzl-short-cylinder
do
    git show f816fd897:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Six scalar coordinates at each end

Use the coordinates of SEED71qvzt §1 before taking the remaining white
gauge quotient. All base cells have product reference Haar on 30 nonpivot
X links and 29 R variables. With the omitted R anchor equal to one,
the other endpoint \(Y_0\) has nonpivots \(R_e^{-1}X_e\). The two sets
of target pivots are identity. The base probability is
\[
 d\mu_v\ \propto\ b(X)b(Y_0)\prod_l Z_l(R)\,dz,\qquad b=a v,           \tag{2}
\]
where a is the Wilson magnetic half weight, \(dz\) is base Haar and
\(Z_l\) is the seven-spin normalizer in SEED71qvzt (4). In particular
\(|\log Z_l|\le36\beta\). The unrestricted form uses squared round X
and R derivatives with coefficients \(1-2\gamma\) and
\(\alpha_l=\gamma/[C_0(1+\beta^2\min(\Gamma_l^{-1},\Gamma_l^{-2}))]\),
respectively. These coefficients are independent of the trial. By
SEED71qvzt (6), for large \(\beta\) they lie between
\[
               c(1+\beta)^{-C}e^{-2\beta}\quad\text{and}\quad C .    \tag{3}
\]
The proof only needs this global lower bound.

At the target O of \(j_0\), pair the six axial directions into three perpendicular
pairs. Each pair \(d,e\) gives the square through
\(O,O+d,O+d+e,O+e\). Its two pivots and two nonpivots all belong to the
cell, and the three squares are link-disjoint. Avoid the anchor among
the nonpivots. Indeed orient the names of the axes so the anchor starts
at \(O+e_1\) and ends at \(O+2e_1\) or \(O+e_1+e_3\). Use the pairs
\((e_1,e_2),(-e_1,e_3),(-e_2,-e_3)\). Repeat by translation at \(j_1\).
Write \(c(x)\in[-1,1]^6\) for these six real parts of plaquette
holonomies on a raw slice x, in the same order on both cells.
The translation exchanges the two triples.

Under \(dz\), \(c(X)\) and \(c(Y_0)\) are twelve independent coordinates
with common density \(2\sqrt{1-t^2}/\pi\). Indeed, trade each nonanchor R
for its \(Y_0\) link by Haar invariance. The only link shared by the two
nonpivot arrays in a cell is the unused anchor. For the two nonpivots
\(U,V\) of each square use \(UV^{-1},V\), choosing the traversal
accordingly. The first variable has real coordinate t and imaginary
part \(\sqrt{1-t^2}\,\omega,\ \omega\in S^2\) with independent uniform
angle. On compact interior t intervals these changes and their inverses
have uniformly bounded differentials in the product metrics. We use this
fact only in the two marked cells. All remaining variables there are
ordinary spheres. The same six-coordinate marginal on a single raw
Haar slice follows directly by link disjointness.

For each of the three squares in \(j_0\),
\[
 |c_i(X)-c_i(Y_0)|^2\le4\sum_{e\in\square}|X_e-Y_e|^2
                 =8\sum_{e\in\square}(1-\operatorname{Re}p_e).
\]
This is the product telescoping inequality for unit quaternions.
The two traces on the left do not change under the Y-only gauge fixing,
so the bound holds for every choice of the seven fiber spins in that
cell. Summing the disjoint inequalities and minimizing over the fiber
gives \(D_{j_0}\ge\sum_{i=1}^3|c_i(X)-c_i(Y_0)|^2/8\). The same holds at
\(j_1\) with the last triple. Thus if all six coordinates differ by
at least 1.8, then both costs are at least \(3(1.8)^2/8>1\).

### 2. Trials on the growing family

The invariant transfer has kernel on invariant inputs
\(a(x)e^{-\beta|x-y|^2/2}a(y)\) against probability Haar. Each magnetic
or electric action has at most \(CN\) bounded terms, so the kernel and
a lie between \(e^{-C\beta N}\) and 1. The Perron value \(\lambda\)
has the same bounds. We will use
\[
            1/2\le v_*\le e^{C\beta N}.                              \tag{4}
\]
For the Perron function the ratio of maximum to minimum follows by
comparing kernel rows. For the second trial, SEED71qvzp §4 gives
\(g=(1-T/\Lambda)v_*\) between \(1/2\) and \(3/2\), also after averaging
over the half translation. Indeed the subtracted error in its resolvent
identity tends to zero in sup norm. In its notation
\[
 b_{\rm cyl}=\lceil512\beta^{1/3}\rceil,\quad
 \sigma=\beta^{-180N},\quad
 (\Lambda/\lambda)^{b_{\rm cyl}}\ge(1+\sigma)(1-\beta^{-200N})
                                      \ge1+\sigma/2 .
\]
Testing g against the positive Perron function gives
\(\min v_*\le(3/2)/(1-\lambda/\Lambda)\le C b_{\rm cyl}/\sigma\).
Comparing \(g+Tv_*/\Lambda\) at two points gives the ratio bound
\(\max v_*/\min v_*\le\max(3,e^{C\beta N})\). This proves (4).

Set
\[
          k=2\lceil e^{\beta^2 N^2}\rceil,\qquad
          r=e^{-\beta^3 N^3} .
\]
Choose \(k/2\) equally spaced numbers in \([.94,.96]\), and their
negatives for the other half. Denote them by \(t_i\).
Use the smooth bump \(h(u)=\exp[-1/(1-u^2)]\) on \(|u|<1\), zero
elsewhere. Put
\[
  b_i(x)=r^{-5/2}\prod_{d=1}^6 h((c_d(x)-t_i)/r),\qquad
  v=v_*+a^{-1}\sum_{i=1}^k b_i,\qquad b_0=a v_* .                   \tag{5}
\]
Thus \(b=\sum_{i=0}^k b_i\) in (2). Every summand is gauge and translation
invariant for the required actions. The cubes enlarged to radius \(3r\)
are disjoint for large \(\beta\). The ordinary Haar mass of each \(b_i\)
is comparable to \(r^{7/2}\), and its squared norm to r. Thus
\[
 \|v-v_*\|_2^2\le e^{C\beta N}k r,\qquad
 \|T(v-v_*)\|_\infty\le e^{C\beta N} k r^{7/2}.
\]
For the Perron baseline use \(v\ge v_*\ge1\) and \(\ell=\lambda\)
to obtain \(1\le L\le1+e^{C\beta N}k r^{7/2}\), where
\(L=\sup(Tv/v)/\ell\). The lower inequality follows by integration
against the Perron function. For the short-cylinder baseline,
\((1-T/\Lambda)v\ge1/4\) because \(T(v-v_*)/\Lambda=o(1)\).
One can use the original \(\ell\) and \(L\le\Lambda/\ell\) of
SEED71qvzp. Both give \(L^m=1+o(1)\). The added functions need
not obey the upper bound on the residual g used for the baseline.

### 3. The lower bound after normalization of the test vectors

For each index \(i>0\) take a smooth cutoff \(\chi_i\) of the six
coordinates, equal to one within sup radius \(2r\) of its center,
supported within \(3r\), with derivative bounded by \(C/r\). Use the
same symmetric product cutoff on both triples. Take
\(u_{ij}=\chi_i(c(X))\chi_j(c(Y_0))\) for \(1\le i,j\le k\).
They are invariant and mutually orthogonal for distinct ordered
pairs. The \(k^2/2\) opposite-sign ordered pairs are supported on
\(B=\{D_{j_0}\ge1,\ D_{j_1}\ge1\}\). Indeed the coordinate differences
on those supports exceed 1.8.

In the unnormalized law (2) the squared norm of each \(u_{ij}\)
is at least \(e^{-C\beta N} r^7\) by its own \(b_i b_j\) term.
On the support of a derivative of the first cutoff only \(b_0(X)\)
can contribute at that end. The other end contributes at most
\(e^{C\beta N}(r^6+r^{7/2})\) after integration in its six coordinates.
Using the product reference coordinates and (3)–(4), the numerator of
the energy quotient is at most
\(e^{C\beta N} r^{-2}r^6 r^{7/2}\), including the term with ends
exchanged. Both derivatives can involve X links, so use the squared
triangle inequality. The common normalizer cancels and
\[
      {\cal A}_v(u_{ij})/\|u_{ij}\|_{\mu_v}^2
                      \le e^{C\beta N}r^{1/2}=o(1/s).
\]
The normalized tests \(w_{ij}\) for the opposite-sign pairs form an
orthonormal list supported on B.
By Bessel on the functions \(1_B f_n\) and scalar spectral Jensen,
\[
 F_v(s)\widehat\mu_{v,s}(B)
   \ \ge\sum_{\rm opposite}\langle w_{ij},e^{-s{\cal A}_v}w_{ij}\rangle
   \ \ge (1-o(1)) k^2/2 .                                          \tag{6}
\]
In particular the tiny pair weights in (2) do not enter (6) as a
second multiplicative factor. We still need a bound on the denominator.

### 4. An upper bound by component heat traces

Expand (2) into \((k+1)^2\) positive components with endpoint factors
\(b_i(X)b_j(Y_0)\), \(0\le i,j\le k\), keeping \(\prod_l Z_l\)
in each. Normalize each separately as \(\mu_{ij}\), with positive
mixture weights \(\omega_{ij}\) summing to one. Use the **same** base
derivative coefficients in all components. Work before the remaining
gauge projection for component upper bounds. On bump supports take the
form closure of restrictions of smooth functions with free boundaries.
For every smooth f the diagonal map
\[
                  f\longmapsto (\sqrt{\omega_{ij}} f)_{ij}
\]
preserves both norm and energy from \(\mu_v\) to this direct sum.
It extends on the form domain by completion. Min–max therefore gives
\[
                 F_v(s)\le\sum_{i,j=0}^k F_{ij}^{\rm full}(s) ,     \tag{7}
\]
where the right traces are unprojected and include each constant.
No reciprocal mixture weights appear. We justify compactness and bound
these traces next.

Use the following one-dimensional comparison for a bump variable
\(t=t_i+ru\). After rescaling, its reference probability is proportional
to \(h(u)\,du\) on \((-1,1)\) and its gradient cost has factor
\(r^{-2}\ge1\). The operator for the unscaled gradient has simple
constant ground state and heat trace at \(0<\tau\le1\) bounded by
\(C\tau^{-1/2}\). Indeed smooth functions up to the endpoints can
be cut off there with arbitrarily small weighted first-order error,
by the exponential decay of h. Multiplication by \(\sqrt h\) on compact
supports gives a Schrödinger form with potential
\((\log h)'^2/4+(\log h)''/2\), bounded below since the positive term
of order \((1-|u|)^{-4}\) dominates. Compare to the ordinary Dirichlet
interval spectrum minus a constant. Zero gradient forces constancy on
the connected interior. Thus this weighted form has compact resolvent
and a positive gap. Ordinary sphere factors also have polynomial heat
bounds and positive gap by the spherical spectrum.

When either endpoint index is zero, change coordinates just on the
marked squares of the constrained ends as in §1, leaving the other
spheres intact. The reference is a product of at most twelve rescaled
bump factors and \(O(N)\) spheres. The Haar factors \(\sqrt{1-t^2}\)
stay bounded above and below. The ratio of maximum to minimum of the
remaining density relative to this product is at most \(e^{C\beta N}\)
by (2) and (4). The energy metric dominates \(e^{-C\beta}\) times
the product metric by (3) and the bounded coordinate changes. Comparing
Rayleigh quotients to the product, at \(s\ge1\) the trace is at most
its product trace at \(e^{-C\beta N}\). Thus
\[
                F_{ij}^{\rm full}(s)\le e^{C\beta N^2}
                          \qquad(ij=0).                            \tag{8}
\]
The same comparison also works without any bump variables. All
constants are independent of k and r. In particular these bounds
establish compactness, using the larger product domains for lower
eigenvalue bounds if needed.

### 5. A uniform bound for two positive bump indices

With both \(i,j>0\), the choice of \(a^{-1}\) in (5) removes both
magnetic factors from that component exactly. Every unmarked cell
then has the same independent law \(Z_l(R)\,dz_l/\int Z_l\,dz_l\).
The marked cells also separate, since (5) is a product over the two
triples. The unprojected form is a sum of cell forms. It suffices
to bound the product of their heat traces, using the tensor domain
as a comparison if necessary.

On an unmarked cell the X links are Haar. The R law is the image of
36 independent \(p_e\) with density proportional to
\(\exp(\beta\operatorname{Re}p_e)\) under the pivot and anchor map
of SEED71qvzt §1. This follows by integrating the h and w variables
in that change of coordinates. The map has bounded differential
independent of \(\beta\) on this fixed product of compact groups.
The independent spherical tilts have a uniform positive gap by the
disk argument of SEED71qvzt §2. Applying the product inequality to the
pullback gives a uniform positive gap for the unweighted gradients
in the cell. By (3) the cell gap for the actual form is at least
\(c(1+\beta)^{-C}e^{-2\beta}\). Its time-one trace is at most
\(e^{C\beta}\) by comparison to its fixed number of Haar spheres
using (2)–(3). Consequently the product of all unmarked heat traces
at s is at most
\[
   \left(1+\exp[C\beta-(s-1)c(1+\beta)^{-C}e^{-2\beta}]\right)^{N/12}
                            =1+o(1) .                             \tag{9}
\]
Here \(\log s/\beta\to3\pi^2/11>2\) and \(\log N=O(\beta)\).

For each marked cell the reference after the coordinate changes
is a fixed product of rescaled bumps and spheres. Cover the sphere
factors by a fixed finite number J of small coordinate boxes with
metric and volume comparable to Euclidean ones. Retain the whole
rescaled interval for each bump in each box. Choose the boxes so
that \(\log Z_l\) has oscillation at most \(\beta/10\) in each
resulting chart for all sufficiently small r. This is uniform in
the centers, since \(R\mapsto\log Z_l\) has derivative at most
\(C\beta\) by differentiation of the compact integral in SEED71qvzt
(4), and the unscaled t widths are \(2r\). All other density ratios
relative to the product reference on the chart are bounded by fixed
constants. On each chart the free-boundary eigenvalues dominate
those for the fixed product of bump and Neumann box forms multiplied
by \(c(1+\beta)^{-C}e^{-2.1\beta}\). This uses (3), the density
oscillation and the rescaling factor \(r^{-2}\ge1\).

To check the covering comparison, restriction to all J charts with
their unnormalized restrictions of the cell measure increases squared
norm by a factor between 1 and J, and increases energy by at most J.
Min–max gives the cell eigenvalues bounded below by those of the chart
direct sum divided by J. The product trace per chart at the resulting
time \(s c(1+\beta)^{-C}e^{-2.1\beta}/J\) tends uniformly to one.
The time goes to infinity because \(3\pi^2/11>2.1\).
Hence each marked trace is at most \(J(1+o(1))\). Together with (9),
\[
                      F_{ij}^{\rm full}(s)\le C_1
                                \qquad(i,j>0)                      \tag{10}
\]
with \(C_1\) independent of the box, centers, k and r.

### 6. Order of choices and scope

Combining (7)–(10),
\[
        F_v(s)\le C_1 k^2+(2k+1)e^{C\beta N^2}
                    \le (C_1+o(1))k^2 .
\]
With (6) this proves (1). At a fixed cutoff one can first choose k
large compared to the mixed bound and then take r small. A fixed k
along the growing family would leave (8) unpaid. The explicit growing
choices in §2 dominate that term, keep \(kr\) small and make the
plateau energy negligible even after multiplication by s. The proof
does not require convergence of resolvents on a varying family of
Hilbert spaces.

The perturbed trials obey the one-sided transfer comparison and are
arbitrarily close in the indicated ordinary norm. At bump centers the
ratio \(Tv/v\) can become very small. The added terms do not come
from the finite-column formula of SEED71qvzp §4. No claim is made
against two-sided pointwise trial control, against an estimate exploiting
that exact formula, or against the weighted observation test of
SEED71qvzr. In particular (1) does not establish thermal growth of
\(\gamma/\alpha_{j_0}\). SEED71qvzt controls this quantity from above
on the bad set, which supplies no converse lower bound there.

## Not done

**GAP.** The two-sided approximation in SEED71qvzsa §7, at
commit 5c77968b3, transfers normalized heat probabilities for that
particular trial. The required upper estimates on the Perron law still
need proof.
