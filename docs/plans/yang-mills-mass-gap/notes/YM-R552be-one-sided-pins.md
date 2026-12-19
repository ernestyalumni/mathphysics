# YM-R552be. One-sided temporal data and a variance test on differences

## Result

The prediction of a bounded time difference from one distant
temporal side costs \(O(1/R)\) in returned ordinary \(L^2\),
uniformly for moving central tests. Thus a variance inequality
on central differences, allowing subtraction of that prediction
and an \(o(1)\) defect, suffices for positive-energy exclusion.
This route has a single open variance premise after the paper
locality and native inputs. It permits an extra vacuum.

## Labels

**Conjectured** for this application pending independent review.
**Source-claims** as in R552al and R552ba. The PI suggested
isolating the part of the tail subject to half-space reflection
positivity. Here the proof uses finite support and a quantitative
diagonal estimate before increasing the opening.

## Evidence

### 1. A one-sided prediction estimate

Use R552bb `e23ef2574` geometry \(D=D_k\), with central
side \(n\) cube, radius parameter \(R=\lceil s^2\rceil+11\),
\(s=\log(1/a_k)\) and \(\ell_-\le n a_k\le\ell_+\).
Write \(D_r\) for the concentric side \((2r+1)n\) box.
Round radius parameters down. Take a set \(S\) of level-\(k\)
pins on the future side, for instance the next layer of
thickness \(n\) outside the positive time face of \(D\)
with the same transverse section. More generally use any
fixed-at-\(k\) finite data set in times at least
\(3Rna_k/4\) above the central origin. Fix the origin on
the embedded lattice with rounding of the central cube
within one cube width. All sets and shifts must eventually
fit without wrap interference. Use actual marginal laws of
\(Y_k\), with **all unobserved exterior integrated out**.

For a real invariant \(0\le U\le1\) supported on \(D_{R/2}\)
define \(w=(1-\tau_{-2})U\) using translations by schedule
units. Then, with \(\mathcal L=\limsup_h\limsup_N\) along
the issued returns,
\[
 \mathcal L\sup_U
  \|\mathbb E_\nu[w\mid Y_k|_S]\|_2
       \le 2/(p+2),\qquad p=\lfloor R\ell_-/32\rfloor          \tag{1}
\]
for every sufficiently large fixed opening. The supremum
allows bounded measurable tests varying with both regulators.

To prove this take a real invariant function \(V\) of the
pins with ordinary \(L^2\) norm at most one. Such tests
suffice for the dual norm by conditional equivariance.
At each finite regulator the optimizing test is a scalar
multiple of a bounded conditional mean unless the norm is
zero. Use the aligned reflection plane at integer time
\(b=\lfloor 5Rna_k/8\rfloor\). By R552ac (7) the dependence
expansion from \(k\) through the finer levels tends to zero.
For all large \(k\), even shifting \(U\) forward by \(p\)
keeps its cone strictly on the past side. All pin cones
are in the future. Shifts by common integer units and the
reflection commute with conditional pullback in the sense
of R552ai Section 1. Given the original fine field, disjoint
cones have independent seeds. Thus \(\nu(w V)\) is exactly
the fine pairing of their pullbacks. Reflection
Cauchy–Schwarz at \(b\) bounds it by the product of their
reflected norms. The pin factor is at most one by ordinary
Cauchy–Schwarz, reflection invariance and conditional Jensen.

For the other factor write \(B\) for the fine pullback of
\(U\), and \(A=\Theta_b\tau_p B\), a future function at
\(b\). With conjugation in the reflection,
\[
               \Theta_b(1-\tau_{-2})B
                            =\tau_p(1-\tau_2)A .
\]
For this calculation take subsequences realizing the
iterated upper limit of the dual norm with near maximizers.
At fixed \(k\), all integer forward translates of the chosen
\(A\) have bounded ordinary norm, with modulus at most one.
Use R552am `1229b1c1c` Section 3 on this countable list,
centering coordinates at \(b\). Each fixed minor eventually
fits. At fixed period keep only fitting entries and then
pass on the same outer subsequence. This gives a self-adjoint
contraction \(T\) in the resulting Gram space. Indeed shift
symmetry and bounded forward powers give log convexity and
contraction exactly as there. With \(X=T^2\) the limiting
squared reflected norm is at most
\[
    \|T^p(1-X)A\|^2
       \le \max_{0\le t\le1} t^p(1-t)^2\le 4/(p+2)^2 .
\]
For the last step maximize at \(p/(p+2)\), giving
\((p/(p+2))^p4/(p+2)^2\). This proves (1) without assigning positive
zero-temperature spectra to finite-period data.

### 2. One sufficient variance assumption

Let \(P_z^D\) resample the intersection of the side \(n\)
cube \(V_z\) with \(D\), given all other cells of \(D\),
under the **free marginal**. Put \(A_D=n^{-4}\sum_z(I-P_z^D)\).
Assume, for the \(U,w\) of Section 1 with the same \(S\),
\[
 \omega\,\mathbb E_\nu {\rm Var}(w\mid Y_k|_S)
      \le \langle w,A_D w\rangle_\nu+\epsilon,\qquad
   \omega>0,\quad \epsilon\ge0,\quad
                 \mathcal L\epsilon\longrightarrow0              \tag{2}
\]
along openings \(k\to\infty\), uniformly in the tests.
Here \(\omega\) is common. For pins outside \(D\), an averaged
inequality at typical pins using their own conditional block
residuals suffices, since conditioning on the extra pins
decreases mean residuals. The displayed inequality permits
the larger free residuals. It only tests differences of
functions with a bounded primitive. By (1) and total variance
it is equivalent, allowing a changed vanishing defect, to
\[
      \omega\,{\rm Var}_\nu w
                  \le\langle w,A_D w\rangle_\nu+\epsilon' .       \tag{3}
\]
Indeed add \(\omega\) times the squared supremum prediction
norm at the regulator, and use (1). The converse follows by
dropping a nonnegative term. This equivalence applies only
to the differences and the one-sided data specified here.
A pin on every side is not licensed by (1).

### 3. Evolving a difference with its two supports aligned

Take a bounded real invariant \(0\le f\le1\) of \(Y_k\)
with support in a fixed physical box near the center. Use
the collar kernels \(K_z\) of R552aq `8017ae9af` with \(H=1\).
Let \(\mathcal A\) be all bases for which the cube with its
collar lies within \(D_{R/3}\). Set
\[
 B=n^{-4}\sum_{z\in\mathcal A}(I-K_z),\qquad
 U_v=e^{-vB}f,\qquad w_v=(1-\tau_{-2})U_v .
\]
The evolution is a Poisson average of finite-step updates. The primitive remains
in \([0,1]\), invariant, and supported in \(D_{R/3}\).
The second term evolves with the translated active region
by translation equivariance of the kernels. Both supports
fit \(D_{R/2}\). A single evolution on an unshifted finite
set need not commute with the translation.

Write \(Q_0=7^4 e^3\), \(Q_*=\max(1,Q_0,\omega)\).
For \(Z\) the union of the two sets of cube bases hitting
the initial supports, let \(s_0\) be the sum of their
cardinalities divided by \(n^4\). It is bounded uniformly
for these physical supports. R552aq (8) applied separately
gives
\[
 n^{-4}\sum_z e^{d_*(z,Z)} o_z(w_v)\le s_0 e^{Q_0 v}.
\]
Here \(d_*\) measures max-distance divided by \(n\) and
\(o_z\) varies \(V_z\cap D\). Also
\[
 \mathbb E_\nu |w'_v+A_D w_v|
             \le s_0 e^{Q_0 v}(\delta_W+e^{-R/5}).               \tag{4}
\]
For each term use R552ar `2a5cb228d` Section 2. At active
bases, the mean TV error in resampling inside \(D\) is
bounded by \(\delta_W\) by conditional Jensen since \(D\)
fits the larger window and includes the collar. At inactive
bases with nonempty intersections the full projection
residual is at most the corresponding oscillation. The
scaled distance of such bases from the corresponding
initial bases is at least \(R/5\) eventually, since the
active box has radius \(\lfloor R/3\rfloor\), only two
cube widths are lost at its faces, and the initial physical
support and shift stay bounded. Sum using the weighted
inequality for each primitive. By R552az (4) and R552ba,
\(\mathcal L\delta_W\to0\) on these openings.

For \(W(v)={\rm Var}_\nu w_v\), the mean vanishes by
translation invariance, and \(|w_v|\le1\). Thus
\[
 W'(v)/2\le -\omega W(v)+\epsilon'
                  +s_0 e^{Q_0 v}(\delta_W+e^{-R/5}).
\]
For any real \(0\le g\le1\) supported in \(D\), let \(d\)
be the scaled distance of its initial bases from \(Z\).
Integrating the covariance derivative with the free
projections gives
\[
 |\operatorname{Cov}_\nu(w_0,g)|
   \le \sqrt{W(v)}+
       v s_0 e^{Q_0v}(e^{-d}+\delta_W+e^{-R/5}).                  \tag{5}
\]
Indeed the projection terms vanish for cubes missing \(g\)
and each remaining inner product costs at most \(o_z(w_v)\).
Use (4) for the error. In particular for each **fixed** \(v\)
the iterated upper limit first through both returns and
then in \(k\) of \(W(v)\) is at most \(e^{-2\omega v}\).
Only convergence to zero of the additive errors is used.

### 4. Positive-energy consequence

Use R552bd `4933b5d37` Sections 3–4 for a fixed earlier
normalized output template \(A(Y_l)\). At each \(k>l\),
take \(f\) from the real and imaginary parts of the conditional
pullback of \(\Theta A\) to \(Y_k\). Take \(g\) similarly
from the pullback of \(\tau_{2m}(1-\tau_2)A\). Rescale to
the required range. The two backward cones are disjoint
at all sufficiently large fixed \(m\), then \(k\) sufficiently
large and periods fitting. Thus (5) bounds the pairing of
the reflected difference against its translated partner
on the shared earlier output. Indeed the pullback commutes
with \(\tau_{-2}\), and the reflected difference is
\((1-\tau_{-2})\Theta A\). Mean corrections vanish for
differences. The distance is at least \(2m/\ell_+-O_{A,l}(1)\).

Set \(v=m/(Q_*\ell_+)\). At fixed \(m\) take both returns,
then \(k\to\infty\) in the bound. The left pairing on
the earlier field is independent of the intermediate \(k\)
at each fitting regulator by composition of the actual kernels.
The common Gram limit therefore satisfies
\[
 0\le\langle(1-X)u,X^m(1-X)u\rangle
     \le C_{A,l}(1+m)e^{-\omega m/(Q_*\ell_+)},                   \tag{6}
\]
where \(u\) is the corresponding centered auxiliary vector.
Here \(X\) is the R552am positive Gram shift on the common
lists, independent of any maximizing subsequence in (1).
Let \(m\to\infty\) only now. By R552bd Section 4 and
the full determining approximation R552am (4), there is
no native centered spectrum in
\[
                  (0,\omega/(2Q_*\ell_+)).
\]
This is conditional on (2), the cited locality inputs and
the common native reduction. A zero-energy component is
invisible to the filter. A unique vacuum would need its
own argument. There is no reliance on full exterior tail
triviality for this route.

### 5. Checks

Session inputs using repository-relative note variables.

```sh
git show 4933b5d37:$FBD |sed -n '120,171p;209,248p'
git show 638dc9521:$FAI |sed -n '38,60p'
git show 638dc9521:$FAM |sed -n '187,216p'
git show 8017ae9af:$FAQ |sed -n '23,59p'
git show 2a5cb228d:$FAR |sed -n '45,103p'
git show 0bac04101:$FAZ |sed -n '86,99p'
```

## Not done / not checked

**GAP:** The difference inequality (2) is open. It cannot
be inferred here from R552bb (3) conditioned on all sides.
The method controls only a pin set lying on one separated
temporal side. No numerical or unconditional gap conclusion.

## Resume here

Check the near-maximizer Gram selection, the two active sets
and the single open inequality (2). Investigate a test along
the actual local evolution that avoids uniform variance for
unrelated observables.
