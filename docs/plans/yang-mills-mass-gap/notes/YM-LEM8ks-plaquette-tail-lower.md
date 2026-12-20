# YM-LEM8ks — A Wilson plaquette-tail lower bound and the small-chart defect scale

## Result

For the ordinary SU(2) Wilson law the probability of a fixed fine
plaquette having quaternion angle greater than \(\alpha\),
\(0<\alpha<\pi/2\), has the following uniform lower bound:
\[
 \Pr(\theta_p>\alpha)\ \ge\
 \frac{1}{1+\exp\{6\beta_W(1-\cos(2\alpha))\}} .                 \tag{1}
\]
In fact the bound holds conditional on all but one of its link
variables. With logarithmic bare tuning and a sufficiently small
fixed good-chart threshold, the particular local defect
coefficient of LEM8k cannot tend to zero at physical-size cubes
via a uniform upper bound on this tail. This is an obstruction
to that coefficient estimate, not a lower bound on the optimal
weak Poincare defect or a failure of the true fiber inequality.

## 1. Conditional normalization and the angular shift

Use the action
\(S=\sum_p(1-\tau(U_p))\) with
\(\tau(U)=\tfrac12\operatorname{Tr} U=\cos\theta(U)\) real for
\(U\in\mathrm{SU}(2)\), where \(0\le\theta\le\pi\).
Fix all links except one e in the distinguished plaquette.
On the fitting four-dimensional periodic lattice there are
six plaquettes incident on that link. Each term involving e
is \(\tau(A U^{\pm1}B)\) with A and B fixed products of
other links. For a positive orientation use
\(\tau(AUB)=\tau(UBA)\). For a negative orientation use
invariance of \(\tau\) under inversion and cyclicity to obtain
\(\tau(AU^{-1}B)=\tau(UA^{-1}B^{-1})\).
Thus the exact normalized link density with respect to
probability Haar is
\[
 \nu(dU)=\frac{e^{\beta_W S_e(U)}}{Z_e}\,dU,\qquad
 S_e(U)=\sum_{i=1}^6\tau(U C_i),\qquad
 Z_e=\int e^{\beta_W S_e(V)}\,dV,                               \tag{2}
\]
where each \(C_i\in\mathrm{SU}(2)\) is fixed.
The six additive unit action terms and the action terms
outside this star cancel between numerator and denominator.
Each summand in \(S_e\) is the cosine of a group angle, so
\(-6\le S_e(U)\le6\).

Let F(U) be the distinguished plaquette holonomy as a
function of U, with the exterior fixed. It is an isometry
of the group angle distance because it has the form
\(A U^{\pm1} B\). Put
\(A_\alpha=\{U:\theta(F(U))\le\alpha\}\) and
\(E_\alpha=A_\alpha^c\).
For any \(2\alpha<\vartheta\le\pi\) choose \(h\in \mathrm{SU}(2)\)
of angle \(\vartheta\). Both \(U\mapsto hU\) and
\(U\mapsto h^{-1}U\) preserve Haar and send \(A_\alpha\)
into \(E_\alpha\): by the reverse triangle inequality
\[
 \theta(F(h^{\pm1}U))\ge\vartheta-\theta(F(U))>\alpha .
\]

In the defining two-dimensional representation
\(h+h^{-1}=2\cos\vartheta\,I\). Therefore
\[
 \frac{S_e(hU)+S_e(h^{-1}U)}{2}
   =\cos\vartheta\, S_e(U)
   \ge S_e(U)-6(1-\cos\vartheta).
\]
By arithmetic-geometric mean for the two normalized
densities in (2), with \(\beta_W\ge0\),
\[
 \frac{e^{\beta_W S_e(hU)}+e^{\beta_W S_e(h^{-1}U)}}{2Z_e}
 \ge e^{-6\beta_W(1-\cos\vartheta)}
                     \frac{e^{\beta_W S_e(U)}}{Z_e}.
\]
Integrate on \(A_\alpha\). Each density term on the left
integrates to at most \(\nu(E_\alpha)\), since its
Haar-translated domain lies inside \(E_\alpha\).
Consequently
\[
 \nu(E_\alpha)\ge e^{-6\beta_W(1-\cos\vartheta)}
                        (1-\nu(E_\alpha)).
\]
Solve for the probability and let
\(\vartheta\downarrow2\alpha\). This proves (1) uniformly
in the six staples. Integrating over the exterior preserves
the same lower bound. The argument uses both directions
of the rotation; the simpler one-direction Lipschitz
comparison would give the weaker exponential cost linear
in the angle.

## 2. Consequence for the LEM8k coefficient

LEM8j uses good log balls of radius \(r_0\) and good
coarse-plaquette angle \(\delta_0\). The independent local
geometry check in LEM8gjr (3654ef3b8) gives sufficient
small-fine-angle thresholds via the explicit upper
bounds \(3\alpha\) on inside link angle, \(42\alpha\)
on each nonroot coordinate relative to its projected link,
and \(88\alpha\) on the corresponding coarse plaquette.
In particular one may choose a fixed
\[
 0<\alpha<\min(r_0/42,\delta_0/88,\pi/2).
\]
The precise numerical constants are loose, and choosing
smaller alpha retains all these local implications.

Let \(a\downarrow0\), with the Wilson coefficient satisfying
\(\beta_W/\log(1/a)\to b\in(0,\infty)\).
For the native trajectory this is the logarithmic
bare running in the appropriate normalized SU(2)
Wilson convention; see
OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YangMills/LatticeFields.lean:50–54
for the corresponding source running property.
Suppose \(p_{\beta_W}\) is a uniform one-face upper
bound for this fixed alpha tail, as in LEM8k. It must
at least equal the actual probability in (1), hence
\[
 p_{\beta_W}\ge \tfrac12
            \exp[-6\beta_W(1-\cos(2\alpha))].
\]
For a physical-size aligned fiber cube, its coarse
side u satisfies \(u a\ge c>0\) along the refinement.
The defect coefficient of LEM8k is proportional to
\(K(\beta_W)(u+\ell(\beta_W))^4p_{\beta_W}\),
with \(K\ge1\). Its logarithm therefore has the lower
bound
\[
 (4-6b(1-\cos(2\alpha))+o(1))\,\log(1/a)+O(1).
\]
If \(6b(1-\cos(2\alpha))<4\), the displayed coefficient
diverges along the physical refinement. For every finite
positive b there are fixed thresholds compatible with
the local chart inequalities that satisfy this strict
condition. One can ensure it by choosing additionally
\(\alpha<1/\sqrt{3b}\), using
\(1-\cos(2\alpha)\le2\alpha^2\).

This is a definite scale obstruction for the stated
small thresholds. A different estimate exploiting actual
averaging of the frozen pattern, a different charge,
or a different approximation may avoid that specific
coefficient. The lower bound does not determine the
variance contribution caused by the rare configurations.
It does not rule out using LEM8k at mesoscopic cube
sizes polynomial in beta, where an exponential upper
tail might still pay the polynomial factors. The
subsequent scale-uniform assembly of the weak inequality
remains separate.
