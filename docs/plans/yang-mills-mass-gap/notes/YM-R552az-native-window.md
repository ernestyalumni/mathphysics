# YM-R552az. Native window locality from the repaired log density

## Result

Under explicit growth assumptions on the opening levels, the
ordinary unselected SU(2) output satisfies the mean collar
condition of R552ar on its growing physical windows. Two entropy
proofs give the same cost. Neither uses a probability estimate
under a trial gas. The remaining physical input in this route
is a weak variance inequality on the actual window marginal.
No continuum gap is claimed.

## Labels

**Conjectured** for this paper chain conditional on R552aw–ay
and the stated producer assumptions. **Source-claims** for
the November history, fine reflection positivity and the
independent reconstruction and replacement inputs. The gates
and weak variance need separate verification.

## Evidence

### 1. What must be checked on the schedule

Use the actual selected history, ordinary unselected law \(\nu\)
of \(Y_k\) and fitting tori of R552ay `0e861bb51`. Use the
same family at every step. Set \(s=\log(1/a_k)\),
\(b_0=\widehat\beta_k\), \(P=\exp[(\log\log b_0)^2]\).
Along openings \(k\to\infty\) assume both
\[
 \begin{split}
 1+C_0+c_{\rm dir}+c_{\rm lin}^{-1}+J(k+1)&=P^{o(1)},\\
 \log(2+b_0+\widehat\beta_{k+1}+C_0+c_{\rm dir}
                                      +\sigma^{-1}+b)&=o(P^{1/3}).
 \end{split}                                                      \tag{1}
\]
These are R552aw (7) and R552ay (2), with fixed noise penalty.
Here \(C_0,\sigma\) are the path budget and width, \(b\)
the gate relaxation, \(c_{\rm dir},c_{\rm lin}\) the two clip
coefficients and \(J\) the patch index. The next level enters
through the last noise. The bounds are uniform in later cutoff
\(N>k\) and fitting periods. This is a conditional test on
a given sequence. Delaying a stage of a new producer would
require establishing the corresponding family and its returns.

Let \(M\) denote the site count, \(Q\) the unnormalized density
of \(\nu\) relative to probability product Haar. R552ay (6)–(7)
give
\[
 \begin{split}
 |\log Q-\Phi|&\le B,\qquad
     B=M(\Delta+2a)+K N_{\rm large},\\
 M^{-1}\nu B&\le b_k:=\Delta+2a+K e^{-P^{2/3}m_*}
                                =o(a_k^j)\quad(j>0).            \tag{2}
 \end{split}
\]
Use common upper bounds for \(K,\Delta\) if regulator dependent.
Here \(a\) is the R552ay floor and \(m_*=\lceil(1+s)^2\rceil\).
Both \(\Phi\) and \(B\) are sums of bounded measurable terms
with base-site max-diameter at most \(d_k=e^{o(s)}\).
Their proof uses the actual positive last-step kernel, the
signed-gas deletion estimate R552as Sections 3–4, the
SU(2) filling in R552ax and the joint tail in R552aw.
It does **not** require the R552at tile probability, the
R552av shell estimate or the withdrawn R552ap reduction.

### 2. First proof by a local lower density

Set \(Q_-=\exp(\Phi-B)\) and let \(\gamma\) be its normalized
law, with partitions \(Z_-,Z\) for \(Q_-,Q\). Then
\(0<Q_-\le Q\) pointwise, so
\[
 {\rm KL}(\nu\Vert\gamma)=
    \nu(\log Q-\Phi+B)+\log(Z_-/Z)\le 2M b_k .                    \tag{3}
\]
This direction avoids an expectation of the error under
\(\gamma\). In particular it is safe even if \(B\) has a
large maximum on a rare field.

Take cubes \(V\), side \(n\), at any fixed physical scale
\(0<\ell_-\le n a_k\le\ell_+\). Let \(C\) be the collar
of thickness \(Hn\) outside \(V\) for a fixed integer
\(H\ge1\), and \(D\) the rest of the window \(W\) of side
\(w=(4R+1)n,\ R=\lceil s^2\rceil+H+10\), centered as in
R552ar `45e11a1f0`. All refer to sites with four outgoing
positive links. For a torus side at least \(2w\), write
\[
 \delta_W=\mathbb E_\nu {\rm TV}
                (\nu(V\mid C,D),\nu(V\mid C)).
\]
Since \(d_k\le Hn\) eventually, R552ar (5) yields
\[
            2\delta_W^2\le I_\nu(V;D\mid C)
                              \le 2(2w)^4 b_k .                 \tag{4}
\]
The actual law is translation invariant. Since \(w=O(e^s(1+s)^2)\),
both upper bounds vanish faster than every mesh power.
The same proof works for any sufficiently separated packing
with a collar as thin as \(d_k\) in sites and window side
\(e^{O(s)}\). The finite window is important.

### 3. Second proof by recombining cubes

Take the R552ar disjoint window packing. In each window keep
track of the central cube \(V_i\), its collar \(C_i\) and
remainder \(D_i\). Write \(U\) for all cells outside the
central cubes. There are at least \(M/(2w)^4\) windows. Define
a comparison law
\[
        \mu(dU,dV)=\nu_U(dU)\prod_i\nu(dV_i\mid C_i).
\]
It preserves the joint marginal on each \(V_i\cup C_i\)
and on \(U\). Any term of diameter at most \(d_k\) either
lies in \(U\) or touches only one central cube and lies in
its union with its collar. Thus \(\mu\Phi=\nu\Phi\) and
\(\mu B=\nu B\). This uses the local count of large components
on the original field in (2). The two laws need not agree
on any larger set.

All these finite densities are strictly positive and bounded
above and away from zero at each regulator by compactness
and the positive output kernel. In particular
\(\mu\log(d\mu/d{\rm Haar})=\nu\log(d\mu/d{\rm Haar})\)
because the log splits over \(U\) and the cube-collar pairs.
Consequently
\[
 \begin{split}
 {\rm KL}(\nu\Vert\mu)+{\rm KL}(\mu\Vert\nu)
   &=(\nu-\mu)\log Q\\
   &=(\nu-\mu)(\log Q-\Phi)\le 2M b_k .                          \tag{5}
 \end{split}
\]
On the other hand, the first KL is at least
\(\sum_i I_\nu(V_i;D_i\mid C_i)\). Indeed discard the
conditional KL of the joint given \(U\) to the product of
its actual conditional marginals. What remains is the sum
of conditional KL costs from \(\nu(V_i\mid U)\) to
\(\nu(V_i\mid C_i)\). Project \(U\) to \(C_i,D_i\) and use
convexity. Translation invariance gives (4) again, including
the TV bound by conditional Pinsker and Jensen. This proof
uses no partition comparison or stationarity of \(\mu\).

### 4. The remaining variance question

Let \(\Lambda\) have side \((2R+1)n\), as in R552ar. Use
its actual marginal and set \(P_x^\Lambda\) to resample
\(V_x\cap\Lambda\) conditionally on the rest of \(\Lambda\).
The remaining estimate on this route is, for every real
bounded continuous gauge-invariant \(f\),
\[
 \omega\,{\rm Var}_{\nu_\Lambda}(f)\le n^{-4}\sum_x
  \left[\|(I-P_x^\Lambda)f\|_2^2+\epsilon\,o_x(f)^2\right],       \tag{6}
\]
where \(o_x\) varies the same intersection and the common
\(\omega>0\) is independent of the openings and returned
regulators. Require nonnegative defects with
\(\limsup_h\limsup_N\epsilon_{k,N,p_h}=o(a_k^j)\) for every
fixed \(j>0\) on the same openings as (1).

Under (6), (4) supplies the other part of R552ar (3).
With its full hypotheses, in particular R552ak–am for the
native unselected determining family and R552aq for the
weighted propagation and positive joint shift, the implication
would exclude centered spectral energies below
\[
       \omega/(2\max\{1,\omega,(2H+5)^4 e^{H+2}\}\ell_+)
\]
in schedule units. This uses one delay chosen at each fixed
opening, first taking cutoff return at fixed issued period,
then the same outer return, then increasing the opening.
It cannot be inferred from a measurement of a single
operator or one finite torus.

Locality alone does not establish (6). For instance consider
binary spins in a window with empty-boundary nearest-neighbor
density proportional to \(\exp[-J \#\{\text{disagreeing edges}\}]\).
There is exact collar independence with a single layer.
If \(V_\Lambda\) is the site count, the probability outside
the two constants is at most \(2^{V_\Lambda} e^{-J}/2\).
Take \(J=2V_\Lambda\). The sign of the spin sum, zero at ties,
has mean zero and variance approaching one. For each intersection
its projection residual variance is bounded by four times the
nonconstant probability, by predicting from a single site
outside the intersection. Its oscillation is at most two.
Summing with \(n^{-4}\) costs \(O((1+R)^4)\) for the relevant
bases. Both terms on the right of (6) then tend to zero
for the indicated defects. This finite-state control separates
the two estimates. It is not an example from the native gauge law.

### 5. Source checks

The following commands displayed the working-note dependencies.
The `F` variables are the corresponding repository-relative
note paths.

```sh
git show 0e861bb51:$FAY |sed -n '89,109p;209,249p'
git show 854927089:$FAW |sed -n '181,208p'
git show 45e11a1f0:$FAR |sed -n '22,43p'
git show 45e11a1f0:$FAR |sed -n '43,75p;117,141p;151,190p'
git show 460c244b9:$FAQ |sed -n '154,182p'
```

## Not done / not checked

**GAP:** Neither the schedule gates on the intended issued
family nor (6) has been established here. The cited paper
proofs remain subject to independent review. No measurements,
finite-period spectral certificate or continuum mass-gap claim.

## Resume here

Check both entropy directions and the locality of the error
count. Seek the growth gates at available opening levels.
Test whether (6) can be verified on a finite-range box law
with its actual boundary mixture, retaining covariance of
the conditional means over the pins.
