# YM-R156b | A two-state control with a moving length

## Result

This family passes the fixed-width and moving-width tests of YM-R155 and YM-R155b, has a small-width obstruction, and satisfies the integer growth conclusion for every pair of widths in range. It supplies a positive check on the proposed tests. YM-R156 gives a family with the other outcome. The two constructions are finite-state models, with no Wilson spatial geometry.

## Labels

**conjectured** for this analytic paper example. No simulation or physical seed. The two-state check also uses a separate Codex derivation of the probability angle.

## Evidence

### 1. A bare step and its full price

Fix \(a\ge1\) and a width \(b\ge512\), with \(N=48b^3\). Take the uniform law on a two-point slice and, given the two consecutive slice states, \(N\) independent uniforms \(Y_j\) on \([0,1]\) for that step, independent across steps. Give each slot the price
\[
                 Y_j+\mathbf1_{\rm change}/(aN).
\]
They lie in \([0,2]\). The tilt by the negative total price times \(t\) gives the step
\[
 T(t)=\frac{Q(t)}2\begin{pmatrix}1&s\\s&1\end{pmatrix},\qquad
 Q(t)=\left(\int_0^1e^{-ty}\,dy\right)^N,\quad
 s=e^{-t/a},\quad \lambda=\frac{1-s}{1+s},\qquad r=\lambda^b .
\]
This is analytic, entrywise strictly positive, positive semidefinite at \(t\ge0\), and rank one at zero. On periods \(b,2b\), the same step gives
\[
 K_b=2\log\operatorname{Tr}T^b-\log\operatorname{Tr}T^{2b}
      =k(r),\qquad k(r)=\log\frac{(1+r)^2}{1+r^2}.
\]
The scalar growth bound of YM-R156 §3 follows with its width error \(\delta=0\), because \(r_n=r_b^{n/b}\) for fixed \(t\). At \(t=0\) all \(r_b\) vanish and both sides of the comparison are zero. In particular \(cK_n\le(cK_b)^{n/b}\) whenever \(n\ge b\ge512,\ K_b\le1/17\), with \(c=1699/100\). The width-dependent scalar \(Q\) cancels.

Use \(M\ge2,\ \beta=a\log M\). For \(b\le M\) at the endpoint,
\(r\ge((M-1)/(M+1))^M\ge1/9\).
Indeed \(\operatorname{arctanh}(z)/z\) increases on \((0,1)\) by its power series. Thus \(K_b\ge\log(100/82)>1/17\). This is the lower-length conclusion alone. There is no point-return law here. For \(b\) large compared with \(M\) we have \(r\le e^{-2b/M}\) by the same series.

### 2. The exact opposite covariance

For \(4\mid b\) use the spatially averaged step analog and its width-two mean as in YM-R155. The marked matrix is \(B=-T'/N\). Both \(B\) and \(T\) are diagonal in the fixed sum and difference basis. The conditional independence of distinct steps gives the ordinary two-mark formula. In that basis there is no off-block component to cancel, and the uncorrected trial \(j=0\) achieves the infimum of the opposite covariance. The probability vector is \((1,r)/(1+r)\). If the two eigenvalues of \(T\) are \(\nu_i\), then for \(t>0\)
\[
 C_b^{\rm opt}=\operatorname{Var}_\pi\left(-\frac{\nu_i'}{N\nu_i}\right)
       =\frac{r}{(1+r)^2}\frac{((\log\lambda)')^2}{N^2}.
\]
Consequently
\[
 g_b=24b^4\sqrt{C_b^{\rm opt}}
     =\frac{d}{dt}\arctan\sqrt r
     =\frac{bs}{a}\frac{\lambda^{b/2-1}}{(1+s)^2(1+r)}.             \tag{1}
\]
The right side extends to zero there. At \(t=0\) the ordinary opposite marks are independent and the covariance is zero. The action count \(Nb=48b^4\) yields the factor \(1/2\) in front of the probability-score norm in (1).

For the one-step version every **nonzero** time separation has the same covariance, since \(B\) commutes with \(T\). Thus the four-mode inequality in YM-R158 §2 is an equality at its first comparison, \(G_3=(Nb)^2 C_b^{\rm opt}=4g_b^2\). The independent uniform price contributes to the contact variance and cancels out of this contrast.

### 3. Two successful tests

For \(b=4LM\) at fixed integer \(L\ge1\), eventually
\[
 \int_0^\beta g_b(t)\,dt=\arctan\sqrt{r(\beta)}\le e^{-4L}
                    < \Psi(1/17),\quad \Psi(x)=\arccos e^{-x/4}.
\]
For example \(e^{-4}<1/16\) and \(\cos(1/16)\ge1-1/512>e^{-1/68}\). Hence (6a) passes at a single width for all sufficiently large \(M\).

For the moving choice of YM-R155b §1a, \(a_M=a\) exactly. On a positive-duration step put \(z=bs\). Then \(L\le z\le2L\), so (1) gives
\[
       a g_b\le z\exp(-z+2s)\le e^2 L e^{-L}
\]
when \(L\ge512\). Fix any \(\epsilon>0\). For sufficiently large fixed \(L\) this is at most \(a\Delta/[(a+\epsilon)\log2]\), where \(\Delta>0\) is the angle difference of YM-R155. Thus the local test (1a) passes. The length in the parameter of each allocated interval is at most \(a\log2\), so the corresponding integral of \(g_b\) is at most \(a\Delta/(a+\epsilon)<\Delta\). Later allowances are \(\Delta\) and the first is \(\Psi(d_+)>\Delta\). This is compatible with the conditional obstruction to the unmasked maximum (6), since the lower-length and scalar comparison inputs to the shifted-band argument hold here. The test on the current width charges only its own assigned interval.

## Not done / not checked

GAP: there is no construction from gauge links, consistency under permutation of the four axes, or claim about a continuum hierarchy. The coefficient \(a\) was chosen for this surrogate. Success here and failure in YM-R156 separate the tests on this class. Neither gives their outcome for the Wilson integral.
