# YM-K31A: conditional minorization is not uniform bad-pin escape

## Status and scope

**Rigorous abstract finite-chain results; native SU(2) application open.**

This note is the first research packet of independent lane A. It derives a common-Haar
minorization criterion and an explicit reversible two-state countermodel. It does not prove a
native Wilson density bound, conditional interior screening, a volume-uniform escape, or
`R_T < 1`. No numerical measurement was performed.

Sources inspected by the lane were `YM-R552rareqb-good-pin-return.md` and
`YM-R552starc-codex-green-limit.md`. The Gaussian calibrations in the latter are not transferred
to native Wilson laws here. The algebra below was checked by the coordinator; independent
cross-family review is pending.

## 1. Common-Haar minorization

Let `K` be a compact group with normalized Haar probability measure `nu`. For an admissible pin
`b`, let the conditional heat-bath law be

\[
  \mu_b(du)=h_b(u)\,\nu(du).
\]

**Proposition 1.1.** If `0 < c <= 1` and `h_b(u) >= c` for Haar-a.e. `u`, uniformly over a
specified pin family, then

\[
  \mu_b=c\nu+(1-c)\rho_b,\qquad
  \rho_b(du)=\frac{h_b(u)-c}{1-c}\,\nu(du),
\]

with the residual omitted when `c=1`. A common Bernoulli(`c`) coin and a common Haar draw on
success couple any two such rows with agreement probability at least `c`. Equivalently,
`||mu_b-mu_b'||_TV <= 1-c`.

More generally, without a common minorant, maximal coupling gives the sharp identity

\[
  \Pr(U_b=U'_{b'})=1-\|\mu_b-\mu_{b'}\|_{\rm TV}
  =\int_K\min\{h_b,h_{b'}\}\,d\nu .
\]

Thus a zero uniform minorant does not prove every pair has zero overlap; disjoint supports are
the extreme obstruction.

## 2. Good-pin probability answers a different question

Let `mu_z` be the actual fixed-exterior equilibrium pin law and `q_z=mu_z(G)` for a good set `G`.
Suppose `h_b >= c(b)` on good pins.

For the **conditional good-pin mixture**,

\[
  \overline h_{z,G}(u):=\int h_b(u)\,\mu_z(db\mid G)
  \ge \int c(b)\,\mu_z(db\mid G)=:\overline c_{z,G}.
\]

Only `q_z>0` is required to define this conditional law; its minorant has no factor `q_z`.
For the **unconditional fresh-pin mixture**, taking `c=0` where no bound is available,

\[
  \overline h_z(u)\ge \alpha_z:=\int c(b)\,\mu_z(db)
  \ge q_z\,\overline c_{z,G}.
\]

If `c(b)>=c_G>0` on `G`, then `alpha_z>=q_z c_G`. Consequently `inf_z q_z>0` and `c_G>0`
suffice for an equilibrium-averaged fresh-pin minorant. They do **not** give worst-pin escape.
That requires, for example, a pinwise uniform bound

\[
  c_{\rm bad}:=\inf_z\inf_{b\in G^c}c(b)>0,
\]

or a separate integrated/collar/path estimate. If an essential infimum is intended instead, the
measure on `(z,b)` and the treatment of null sets must be specified; an almost-everywhere bound
alone is not a worst-pin bound. Averaging over a reference pin law rather than the actual `mu_z`
also does not prove a uniform conditional-kernel bound.

For a joint return, marginal good-pin probability must further be distinguished from coverage
`p_G(x)=pi_z(G\mid x)`. The countermodel below makes this distinction quantitative.

## 3. Iteration must match the agreement event

Suppose every stage `s`, conditionally on every allowed history, has a common-Haar minorant
`alpha_s`.

* For one success among independent stage coins,

  \[
  \Pr(\text{at least one success})\ge 1-\prod_{s=1}^S(1-\alpha_s).
  \]

* If `S` distinct links are updated once, successful links are never reopened, and full
  agreement requires every link to succeed, then the all-success construction gives

  \[
  \Pr(U_s=U'_s\ \forall s)\ge\prod_{s=1}^S\alpha_s.
  \]

* The full-state TV bound `prod_s(1-alpha_s)` requires an absorbing coupling in which already
  coupled full states remain coupled. One successful link update is not full-vector agreement.

In particular, an all-success lower bound `alpha_*^S` tends to zero as `S` grows when
`alpha_*<1`; it cannot silently be recycled as a uniform large-`S` certificate.

## 4. A reversible countermodel

Take `K={0,1}` with uniform Haar measure, one good pin `g`, and one bad pin `d_0`. For
`0<epsilon<=1`, define the joint law

\[
\begin{array}{c|cc}
 &X=0&X=1\\ \hline
Y=g&\epsilon/2&1/2\\
Y=d_0&(1-\epsilon)/2&0 .
\end{array}
\]

Then `pi_X` is uniform and

\[
 q:=\pi(Y=g)=\frac{1+\epsilon}{2}\longrightarrow\frac12
 \qquad(\epsilon\downarrow0).
\]

The link densities relative to Haar are

\[
 h_g(0)=\frac{2\epsilon}{1+\epsilon},\qquad
 h_g(1)=\frac{2}{1+\epsilon},\qquad
 h_{d_0}(0)=2,\qquad h_{d_0}(1)=0.
\]

Hence the bad pin has zero Haar minorant and the best uniform good-pin minorant is
`2 epsilon/(1+epsilon)`, which tends to zero. Nevertheless, at the good pin the heat-bath
refresh is independent of the old `X`: conditional screening in this rank-one sense persists
for every `epsilon>0`.

Coverage also degenerates despite the uniform positive lower bound `q>=1/2` on marginal
good-pin probability:

\[
 p_G(0)=\epsilon,\qquad p_G(1)=1.
\]

For an explicit return-chain control, let a good pin refresh `X` from its conditional law and a
bad pin hold `X` fixed. The resulting kernel is

\[
 K_G=
 \begin{pmatrix}
 1/(1+\epsilon)&\epsilon/(1+\epsilon)\\
 \epsilon/(1+\epsilon)&1/(1+\epsilon)
 \end{pmatrix}.
\]

It is reversible with respect to uniform `pi_X`; on the centered subspace,

\[
 \lambda_G=\frac{1-\epsilon}{1+\epsilon},\qquad
 \operatorname{gap}(K_G)=\frac{2\epsilon}{1+\epsilon}.
\]

Its best common-Haar minorant and its two-row overlap are also exactly
`2 epsilon/(1+epsilon)`. At `epsilon=0`, `K_G=I`.

Therefore a uniform positive lower bound on `q`, together with good-pin conditional refresh,
is compatible with arbitrarily small return gap and arbitrarily small uniform escape. Marginal
`pi(G)` alone controls neither `p_G(x)` nor worst-row overlap.

## 5. Strongest honest route for lane A

Two estimates must be established on the **same actual fixed-exterior law**, with the same
schedule and boundary cost accounting:

1. **Conditional interior screening:** prove a good-law angle/return estimate together with
   interior-conditional coverage `p_G(x)>=p_*>0`, apart from explicitly bounded defects.
   Marginal `q_z` and a good-pin angle constant alone are insufficient.
2. **Uniform bad-pin escape:** independently prove a worst-pin density/overlap bound, a uniform
   integrated bad-pin bound, or a collar/finite-path construction that supplies one. Good-pin
   probability cannot repair a zero pointwise bad-pin minorant.

Every collar energy multiplicity, additive defect, and bounded-test quantifier must be included
in the final comparison. A separate theorem must then compare the resulting coupling/TV estimate
with the actual terminal modulo-gauge cost defining `R_T`.

For example, suppose `kappa>0` and a separate proof gives

\[
 R_T\le 1-\kappa A_T+\eta_T .
\]

Then sufficient conditions for this bound alone to imply `limsup_T R_T<1` are
`inf_T A_T>0` and `limsup_T eta_T<kappa inf_T A_T`. More generally, the displayed upper bound
tends uniformly below one whenever `limsup_T(eta_T-kappa A_T)<0`. Neither the comparison nor
these uniform bounds follows from Proposition 1.1.

## Verdict

This packet supplies a rigorous coupling criterion and a falsifying control for quantifier
errors. It does **not** establish a native SU(2) good-pin class, a uniform escape constant, or a
volume-uniform `R_T<1` at `beta=11949/5000`.

## Resume here

For a specified native patch and update family, construct explicit `c_{T,z}(b)` and attempt to
prove a positive bound uniform in `T,z` for either the integrated minorant or the worst-pin
minorant, including bad pins. Independently establish the good-law angle, coverage, and defect
estimates. Then prove the missing comparison to the terminal modulo-gauge `R_T`; until that is
done, no native uniform-gluing claim is warranted.
