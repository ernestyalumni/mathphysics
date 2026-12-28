# YM-SEED71qs. A signed bound up to a finite list of axial rotations

## Result

Use the ordinary one-bit Wilson experiment of SEED71c–f, \(s\ge8,\ \beta\ge0\). Write \(C_L=(B,D_{\partial,L})\) for the raw sufficient cut protecting \([0,L]\), \(2\le L\le s\), and R for **all** missing transverse raw links at \(0<x_j<L\), including the pivots. Keep every raw longitudinal link at \(C_L\). There are \(M=54s^2\) crossing rails. Allow an extra reading Z with the omissions and invariance in §1, including the local transcript of SEED71qm or no extra reading. Use a deterministic choice of h private steps per rail.

There is an orbit O determined by \(C_L,R\) and these fixed choices which specifies R up to at most \(2h^M\) possibilities. Set
\[
       a=h/(1+6\beta),\qquad
       b=\frac{2e^{-a/2}}{1-e^{-2a}-2e^{-3a/2}},\qquad
       u=\tanh(M\operatorname{artanh} b)
\]
when the denominator is positive and \(b<1\), with \(u=1\) otherwise. Then
\[
     \boxed{\quad |E[S\mid C_L,Z,O]|\le u\quad\text{a.s.},\qquad
        \Pi(C_L,Z,O)\le \min(u^2,2M b^2)\quad}                    \tag{1}
\]
using just the trivial bound in the exceptional case, and \(\Pi(G)=E[E(S\mid G)^2]\).

For \(L=\lceil15(1+6\beta)\log s\rceil\le s\), take \(h=\lfloor L/3\rfloor\). On the logarithmically running family these private sets fit even with the first transcript. Both the posterior square and the **whole gain** of O after the real outside pins and Z are \(O(s^{-3})\). The remaining ambiguity can be indexed with at most
\[
            1+\lceil 54s^2\log_2 h\rceil
                     =O(s^2\log(2\beta))\quad\text{bits}.         \tag{2}
\]
This is one finite rotation choice per longitudinal line and one common bit. The gain from restoring those choices stays open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the shell geometry and one-bit chart. The PI checked the phase disintegration and parity argument. Author-side checks covered the axis-dependent gauge action, the sharper contour estimate and the mean information bound. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71c-sign SEED71d-blanket SEED71f-restoration SEED71qm-blind-windows SEED71qr-common-collar
do
    git show 91f0d24fc:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Select private steps and disintegrate their phases

Write \(x=x_j\). Rail i has vertices \(v_{i,t}\), \(0\le t\le L\), at level t, and raw positive links \(U_{i,t}\), \(0\le t<L\). These lines have disjoint vertices. Temporarily remove them from \(C_L\) and call the remaining reading E, including B. Their internal vertices miss P and Q and have no incident raw edge in E. The negative and positive P slabs have vertex ranges contained in \([-s,0]\) and \([s,2s]\) respectively. The observed j arc stays in \([-2s,3s]\) in the period \(8s\). See SEED71c §§1,3 and 71d §2.

Fix \(J_i\subset\{0,\ldots,L-1\}\) of size h on each rail, \(1\le h\le L\). Z must omit every edge at these selected positions and preserve the site actions of §2 at fixed independent seeds. Include the seeds in Z. For the SEED71qm transcript, omit positions in all radius-\(3r\) raw supports when selecting \(J_i\). The number thus excluded on a given line is at most
\[
 (6r+1)\left(1+\left\lfloor(L+6r-1)/(10r)\right\rfloor\right)
                   \le(3/5+o(1))L
\]
for \(r\to\infty,\ L/r\to\infty\), as in SEED71qr. Hence \(h=\lfloor L/3\rfloor\) fits. This counts all original inputs with the earlier levels withheld. Extra observations on links with both endpoints strictly in \(L<x<4s\), including the local inputs of the common code in SEED71qr under its hypotheses, also satisfy the condition.

Fix a unit imaginary quaternion \(n_{i,0}\) on each rail. Use
\[
       n_{i,t+1}=U_{i,t}^{-1}n_{i,t}U_{i,t},\qquad
       U_{i,t}=\exp(n_{i,t}\theta_{i,t}) V(n_{i,t},n_{i,t+1}).    \tag{3}
\]
Here \(V(n,n')^{-1}nV(n,n')=n'\) is any measurable section, for example by shortest rotation with a fixed convention at antipodal pairs. Given the current axis, Haar on the link gives a uniform next axis and a uniform remaining phase modulo \(2\pi\), by invariance under the stabilizer. Induction disintegrates the reference measure into independent sphere measures for the new axes, circle phases and ordinary Haar off the rails. Keep the original Wilson weight in these variables.

Record all axes and the unselected phases. At selected steps on a given rail, record their differences from the first selected phase modulo \(2\pi\) and the residue of that first phase modulo \(\pi/h\) in \([0,\pi/h)\). Call all this data D. The remaining coordinates are \(z_i\in\mathbb Z/(2h)\), adding the common shift \(\pi z_i/h\) at every selected step of line i. At fixed D under reference Haar, each \(z_i\) is independently uniform by circle translations and subdivision into equal arcs. R uses no rail links.

### 2. One rotation choice per line

Use the finite group
\[
 \mathcal A=\{q\in(\mathbb Z/(2h))^M:
                   q_i\equiv q_j\pmod2\text{ for all }i,j\}.
\]
For q with common parity p set \(N_i(t)=|J_i\cap[0,t)|\). At the axes just recorded use the site rotations
\[
          g_{v_{i,t}}=\exp(-n_{i,t}\pi q_i N_i(t)/h).              \tag{4}
\]
Elsewhere take \(g=(-1)^p\) for \(L\le x\le4s\) and \(g=1\) outside. These prescriptions agree at the endpoints. Under \(U_{vw}\mapsto g_v U_{vw}g_w^{-1}\), the equation \(U_{i,t}n_{i,t+1}=n_{i,t}U_{i,t}\) gives left multiplication of the rail link by
\(\exp(n_{i,t}\pi q_i{\bf1}_{t\in J_i}/h)\). Thus all axes stay fixed, D is unchanged and \(z_i\mapsto z_i+q_i\). At fixed axes these transformations preserve the disintegrated reference by translation of the phases and ordinary Haar invariance on all remaining links. The Wilson action is unchanged pointwise. This proves invariance for these field-dependent rotations without assuming a general invariance under arbitrary field-dependent changes of gauge.

Only central rotations occur on the Q graph and pin components. The negative component is fixed, the positive component has site sign \((-1)^p\). Therefore the framed squares, short contact transports and \([K]\) stay fixed and S is multiplied by \((-1)^p\). The raw edges in E stay fixed too. In fact the only noncentral sites are internal rail vertices, the open transverse levels are erased, and the return seam is outside the observed arc.

At fixed axes let O be the orbit of R under (4), for example represented by the lexicographically least tuple of quaternions. It is measurable and invariant because the maps form a group at these axes. There are two common parities and h choices on each line at a given parity, so the group has order \(2h^M\). At the full \(C_L\) the axes are known, and one group-element index suffices to reconstruct R from O. Stabilizers can only reduce the count. This is a raw-coordinate reading. It requires no invariance under rotations other than those just verified.

### 3. The parity of a discrete tilt

Write \(G=(E,D,Z,O)\). An odd element in (4) preserves G and reverses S. Thus \(P(S=1\mid G)=1/2\). At fixed D and all raw off-rail links, all parts of G are determined, since Z omits the selected edges. The same is true of S.

Now hold the other \(z_j\) fixed and vary \(z_i\). No two selected links of this straight line share a plaquette. At this conditioning each staple is fixed, each link occurs linearly in its incident real traces and its rotation in (3) is sinusoidal in the common shift. Summing the terms and using the six staples per link gives the exact conditional weights
\[
       P(z_i=j\mid D,U_{\rm off},(z_a)_{a\ne i})
              \ \propto\ \exp(\rho\cos(\phi+\pi j/h)),
              \qquad 0\le\rho\le 6\beta h .                       \tag{5}
\]
Independent public seeds can be included. The off-rail tuple here is used only for this estimate. In particular R itself will not be retained in G.

For clarity let \(I_n(\rho)\) be the nth Fourier coefficient of \(e^{\rho\cos x}\). For \(u_0=(1+6\beta)^{-1}\), shift its integral to \(x-\mathrm i u_0\) for \(n>0\). Periodicity cancels the two vertical sides. Taking the absolute value on the shifted line shows
\[
       |I_n(\rho)|/I_0(\rho)
                 \le \exp[-nu_0+\rho(\cosh u_0-1)] .
\]
For \(0<u_0\le1\), the Taylor series gives
\(\cosh u_0-1\le u_0^2/[2(1-u_0^2/12)]\).
Since \(6\beta u_0=1-u_0\), the positive term is at most \(hu_0/2\). Thus at \(n=jh,\ j\ge1\) the ratio is at most \(e^{-(j-1/2)a}\) with \(a=hu_0\). The same bound holds for negative indices of the same magnitude.

In (5) the average of the weights times \((-1)^j\) uses the odd multiples of h in the Fourier series. The average without the sign uses the even multiples, including zero. After dividing both by \(I_0\), the numerator in absolute value is at most \(2e^{-a/2}/(1-e^{-2a})\) and the denominator is at least \(1-2e^{-3a/2}/(1-e^{-2a})\). This is the bound b in (1). All series are absolutely convergent. The estimate survives mixing at \(G,S\) and any earlier list of parities, by the support just checked.

### 4. Restoring the actual raw rails

Put \(p_i=z_i\bmod2\). When \(b<1\), the conditional likelihood ratio of S for each new parity outcome is bounded between \((1-b)/(1+b)\) and its reciprocal, even at the preceding parity readings. Starting at fair odds, multiplication gives
\[
                 |E[S\mid G,(p_i)_i]|
                           \le\tanh(M\operatorname{artanh} b).
\]
Also the KL of the next parity to the fair bit is at most its chi-square divergence, bounded by \(b^2\). The chain rule gives \(I(S;(p_i)_i\mid G)\le M b^2\), since charging against fair rather than the actual predictive mixture adds a nonnegative divergence.

All independent even shifts of the \(z_i\) preserve \(G,S\) and the entire parity list. They act transitively within each parity vector. Averaging over that subgroup proves the uniform conditional law on the remaining residues given \(G,S,(p_i)_i\). In particular the rest of the \(z_i\) add zero information. Together with D they restore exactly the full raw rails, so the final observation is \((C_L,Z,O)\). The posterior bound and binary Pinsker at the fair starting law prove (1).

At the stated \(h=\lfloor L/3\rfloor\), \(a\ge5\log s-1\), hence \(b=O(s^{-5/2})\), \(u=O(s^{-1/2})\), and \(2Mb^2=O(s^{-3})\). For \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and \(\beta\) asymptotic to a positive multiple of \(\log(1/a_{\rm lat})\), \(L=O(\beta^2)\) fits and \(\log h=O(\log(2\beta))\). The estimates precede all further ordered returns.

### 5. The exact remainder

At fixed \(G_*=(C_L,Z,O)\) index the distinct possible representatives by a deterministic ordering. Let their true conditional masses be \(w_j\) and the corresponding sign predictions \(m_j=E[S\mid G_*,R=R_j]\), with arbitrary defaults at zero mass. Then
\[
 \begin{split}
  E m_f^2&\le\Pi(C_L,Z,O)+
        \tfrac12 E\sum_{i,j} w_i w_j(m_i-m_j)^2,\\
      m_f&=E[S\mid B,D_{\rm shell}].
 \end{split}                                                       \tag{6}
\]
Indeed the right side is exactly \(\Pi(C_L,Z,R)\) by conditional variance. Use the sufficiency of \(D_\partial\) for the full posterior and projection. With no Z this is equality. No uniform law for the transverse representatives at fixed raw rails has been proved. In particular their weights are not the uniform residual law used to restore the longitudinal phases in §4.

## Not done / not checked

**GAP:** The estimate pays the transverse orbit, which is much richer than simply omitting every transverse edge in the interval. The remaining term in (6) can still cost order one. The common parity used to restore the rails is not by itself the residual in (6). No sign attenuation after all pins or continuum gap is claimed.

## Resume here

Test the actual weights in (6). Keep the compensating change of the longitudinal staple energy when shifting between transverse representatives at fixed raw rails.
