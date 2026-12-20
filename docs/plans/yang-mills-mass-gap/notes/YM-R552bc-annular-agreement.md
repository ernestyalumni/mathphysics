# YM-R552bc. A shared event on separated shells as an obstruction

## Result

Assume the averaged pinned variance bound of R552bb. If the
proposed spectral exclusion fails, a single binary event must
be readable on every one of a family of disjoint shells, with
minority mass at least a fixed mesh power and disagreement
smaller than every mesh power. This is a necessary condition
under the other paper hypotheses. Excluding such agreement
even on one pair of the shells suffices in place of the
boundary conductance bound. Neither premise is proved here.

## Labels

**Conjectured** for the paper implications conditional on the
cited arguments. **Source-claims** as in R552ba. All laws and
comparisons in Sections 1–2 are at finite regulators.

## Evidence

### 1. A common predictor

Use R552bb `2db75644a` Sections 1, 3–4, including (1) and
(3), omitting its (4). In particular \(q_x\) is the local
positive Gibbs law on the box \(D\) of radius parameter
\(R=\lceil s^2\rceil+11\) given exterior collar \(x\).
Draw \(x\) from the **actual** collar law \(\lambda\).
Let \(\widetilde\nu(dx,dU)=\lambda(dx)q_x(dU)\), so
\[
     {\rm TV}(\widetilde\nu,\nu_{C\cup D})=\bar\tau .
\]
All observations below are compared on this joint window,
including the exterior collar \(C\). Write \(D_j\) for the
concentric box of side \((2j+1)n\), with the same central
cube. Choose shells
\[
    S_j=D_{j+1}\setminus D_j,\qquad
    \lceil R/3\rceil\le j\le\lfloor 2R/3\rfloor .
\]
Even a thinner exterior layer on \(D_j\) of integer thickness
at least the interaction diameter and at most \(n\) works.
We use site cells with their four outgoing positive bonds.

For any invariant \(0\le f\le1\) supported within a fixed
physical distance of the center put
\[
       h(x)=q_x f,\qquad
       h_j(u)=\gamma(f\mid S_j=u)
\]
using the explicit local density in R552bb Section 1.
Each \(h_j\) is a function of just that shell. Under \(q_x\)
the conditional expectation of \(f\) given \(S_j\) and all
the rest outside \(D_j\) equals \(h_j\). Indeed every log
term meeting \(D_j\) is contained in \(D_j\cup S_j\).
Normalization cancels all others. Gauge invariance follows
by changing the integration variables under site gauge
transformations, also for arbitrary gauges at shell vertices.

Apply R552bb (6) at each fixed pin to \(f\) and the indicator
of \(h_j>h(x)\). Their covariance equals half of
\(q_x |h_j-h(x)|\) by conditional expectation and equality
of the means. The scaled distance between update supports
is at least \(R/4\) eventually. With the notation
\(c=\omega/(2Q_*)\), \(T_f(t)=(1+s_f t)e^{-ct}\) there,
take \(v=R/(8Q_*)\). Thus for each \(j\)
\[
   \mathbb E_\nu |h_j-h|
    \le \Delta_f:=
         2T_f(R/4)+2\sqrt{\bar\epsilon/\omega}+\bar\tau .         \tag{1}
\]
Here \(h\) reads the actual exterior collar. Since \(s_f\)
is bounded for fixed physical supports, \(\Delta_f\) is
negligible in the R552bb sense. That is,
\(\mathcal L\Delta_f=o(a_k^b)\) for every fixed \(b>0\)
along the given openings, with \(\mathcal L=\limsup_h\limsup_N\)
in the issued order (outer index \(h\) unrelated to the
predictor). Multiplying by the number of shells preserves
this property.

### 2. A sufficient two-shell test

For just one pair \(i,j\) in the indicated range, for example
the extremes, suppose invariant events on their respective
shells obey
\[
  \nu(E)(1-\nu(E))\le L_s\,\nu(E\triangle F)+\delta,\qquad
              L_s\le e^{C_0(1+s)},                                \tag{2}
\]
with fixed \(C_0\) and negligible nonnegative \(\delta\).
The pair may depend on the regulator. It suffices to test
\(E=\{h_i>t\}\), \(F=\{h_j>t\}\) at common thresholds
for the central tests used below. Integrating in \(0<t<1\),
the left side gives half the independent-copy absolute
difference for \(h_i\). That bounds its variance from above
since values lie in \([0,1]\). By (1) the integrated disagreement
is at most \(2\Delta_f\). Hence
\[
 \operatorname{Var}_\lambda h
            \le 2\Delta_f+4L_s\Delta_f+2\delta                    \tag{3}
\]
by comparing \(h\) and \(h_i\) in mean square.
One sufficient condition for (2) is maximal correlation at
most \(1-\alpha\) between the invariant shell subspaces with
\(\alpha^{-1}\le e^{C_0(1+s)}\). Indeed for indicators \(U,V\)
the mismatch is \(\mathbb E(U-V)^2\), at least
\(\alpha({\rm Var}\,U+{\rm Var}\,V)\) by the centered
correlation bound. This version has zero additive cost.

For \(0\le g\le1\) anywhere in \(D\) at scaled update
distance \(d\), the mixture identity under \(\widetilde\nu\)
gives directly
\[
 |\operatorname{Cov}_\nu(f,g)|\le
 T_f(d)+\sqrt{\bar\epsilon/\omega}+3\bar\tau+
                             \sqrt{{\rm Var}_\lambda h}.          \tag{4}
\]
Use R552bb (7), Cauchy–Schwarz for the covariance of the
means, and TV for the product and both means. Under (2) the
last three terms are negligible. Apply R552bb Section 5 after
(9), using this negligible error in place of the one there.
The same native assumptions then exclude centered spectral
energies below \(c/\ell_+\) in schedule units. This is a
conditional replacement for R552bb (4), with no single-link
comparison needed.

### 3. Necessary shared event under failure

Assume all the Section 2 hypotheses for the spectral application
**except** (2), retaining the averaged pinned bound. Suppose
the returned centered spectrum meets \([0,c/\ell_+)\).
There is a fixed \(b>0\) such that for every sufficiently
large opening in the sequence and cofinally in the two
returns there are invariant events \(E_j\) on **all** the
specified shells with
\[
 \begin{split}
 \min_j\min\{\nu(E_j),1-\nu(E_j)\}&\ge a_k^b,\\
 \nu(\text{some two indicators differ})&\le \xi_k,
                      \qquad \xi_k=o(a_k^l)\quad(l>0).           \tag{5}
 \end{split}
\]
Cofinally means for arbitrarily large outer indices and,
for each of those, arbitrarily large cutoffs on the issued
return. Events can vary with the regulator. The exponent
and negligible envelope can depend on the violated rate
and witnessing word. Here are details of the lower bound.

Choose \(0\le E_*<c/\ell_+\) and a fixed centered grid word
with nonzero projection on \([0,E_*]\), using the determining
family. In the joint Gram space of R552aq (14), the projected
norm of its matched approximants on
\(X\ge e^{-2E_*}\) is eventually bounded below by a
positive constant by norm convergence. Thus for each large
\(k\) and each positive integer \(m\) the actual centered
matched pairing at delay \(2m\) satisfies
\[
             \mathcal L|C_k(m)|\ge a_* e^{-2E_*m}                \tag{6}
\]
for fixed \(a_*>0\). The integer is fixed before returning.
The lower bound uses positivity of \(X^m\) in the joint
Gram space, with no assumption on a finite thermal spectrum.

After rescaling real and imaginary parts to \([0,1]\),
the sum of the four absolute real covariances times
\(e^{B(1+s)}\) bounds the absolute original pairing for
some fixed \(B\) by the matched-word bound. Take
\(m=\lceil D_0 s\rceil\) with
\(2(c/\ell_+-E_*)D_0>B+1\). Both supports fit for large
openings. By (6), cofinally in the two returns some real
pair has absolute covariance at least
\[
          (a_*/8) e^{-B(1+s)-2E_*m}.
\]
On these regulators the first term of (4) is little-oh of
this lower bound since \(d\ge2m/\ell_+-O_f(1)\) and \(d=O(R)\).
The other two explicit costs before the variance term are
also little-oh after passing to sufficiently late return
indices. More precisely, increase the iterated limsup of
the sum of the negligible errors (including (1) for these
supports) by \(e^{-R}\). The resulting negligible envelope
bounds the costs for all sufficiently late outer indices
and then sufficiently large cutoffs depending on that
index. Intersect with the cofinal choices above. By (4)
there is a fixed \(b_0>0\) with
\({\rm Var}_\lambda h\ge a_k^{b_0}\) there.

Finally set \(p_t=\lambda(h>t)\), \(0<t<1\). The integral
of \(p_t(1-p_t)\) is at least \({\rm Var}_\lambda h\).
The set where the product is at least \(a_k^{b_0}/2\)
therefore has length at least \(a_k^{b_0}/2\) (use the
crude upper bound 1). The integral of the probability
that **any** shell threshold differs from the threshold for
\(h\) is at most \((R+1)\Delta_f\) by (1) and the union
bound. Choose one common threshold on this set with mismatch
at most \(4(R+1)\Delta_f/a_k^{b_0}\), using the negligible
envelope above for a regulator-independent \(\xi_k\).
Then \(E_j=\{h_j>t\}\) have both probabilities at least
\(a_k^{b_0}/2-\xi_k\). Taking \(b=b_0+1\) gives (5).

A check at fixed cutoff cannot establish (5). Conversely,
even an exactly shared event would not locate a soft native
word without a coupling to the determining family. For this
proof, (5) must be excluded only in the specific conditional
predictions constructed above. At finite regulators a normalized
centered indicator on one shell and one on another in (5)
have correlation at least \(1-O(\xi_k/a_k^b)\), since the
squared norm of their centered difference before normalization
is at most \(\xi_k\) and both unnormalized variances are at
least \(a_k^b/2\). This is a singular value diagnostic with
a required accuracy.

### 4. Checks

The session displayed these paper inputs with variables
standing for their repository-relative note paths.

```sh
git show 2db75644a:$FBB |sed -n '21,63p;158,200p'
git show 2db75644a:$FBB |sed -n '214,258p'
git show fb35168ba:$FAZ |sed -n '72,94p'
git show 460c244b9:$FAQ |sed -n '266,296p'
```

## Not done / not checked

**GAP:** No proof of pinned block variance or exclusion of
(5) for the native law. No acquisition or mass-gap claim.

## Resume here

Check the mixture marginal in (1), the common threshold,
and the cofinal quantifiers. Seek a direct annular bound
on conditional predictions, including the possibility of
rare interfaces with very long memory.
