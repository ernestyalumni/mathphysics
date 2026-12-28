# YM-SEED53b. A Wilson plane susceptibility and the absolute two-arm cost

## Result

For a cubic grid of \(N=m^3\) original scalar probes at spacing h, set
\[
  \tau=\frac{R^8}{s^6}+\frac{R^4}{\sqrt\beta}\sqrt{\frac{\log(2M)}{M}},
      \qquad x=(R/h)^{16},\qquad M=\lfloor\beta^{1/12}\rfloor .
\]
In the regime below the even drift's axial susceptibility, after subtracting its zero-lag variance, costs at most \(C(x+N\tau^2)\) per squared unit of transverse coefficients. The **absolute** filtered overlap on the entire tracked span at zero arm error costs at most
\[
                            C(N x^2+N^2\tau^4).                     \tag{1}
\]
Both estimates include the constant grid direction. The first term of (1) uses summability of the distance-dependent covariance square. The second term still allows coherent drift.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED50–53 and their indicated inputs. The PI suggested the parity-resolved susceptibility and the local diagonal correction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED50-middle-interface SEED51b-decrement SEED52-drift SEED52b-wavelets SEED53-plane
do
    git show 94341b727:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Recondition both ends at their actual separation

Keep the original unselected Wilson torus of SEED53 with \(\beta\) sufficiently large, \(s\ge M\), and R large with \(R\le M\) and \(R^8/s^6\) sufficiently small. Take the grid of SEED52 on the upper time facet, \(h\in8\mathbb N,\ D=h/8\ge C_0R,\ m\ge2,\ mh\le s/2\). Keep the margin \(h/2\) in the unexpanded spatial cube. At each center use
\[
 f_j=L_j-EL_j,\qquad b_j=E[f_j\mid\mathcal H_j],\quad
 B_{jl}=E[\overline b_j b_l],\quad
 v=\|f_j\|_2^2-\|b_j\|_2^2,\quad \mathcal V=vI_N+B .
\]
Here the exterior \(\mathcal H_j\) is all raw links anchored at maximum distance at least D from center j. The Wilson conditional density shows \(b_j\) reads only the immediate exterior layer. Thus for the common exterior \(\mathcal H\) of raw links outside all boxes the same predictions apply. Interior boxes are conditionally independent. By SEED52 (2), \(\mathcal V\) is the true Gram of the original centered scalar list. SEED53 gives \(B_{jj}\le C(x+\tau^2)\). By SEED51 enlarge the lower bounds on R, \(\beta\) and \(h/R\) and decrease the allowed \(R^8/s^6\) so \(v\ge v_0>0\). In particular \(R^4/\sqrt\beta\le M^{-2}\).

Each center may use either the original pair \(f_j,b_j\) or its site reflection about its own center in a chosen spatial axis, with the reflected exterior. Denote the choice by a prime. For distinct centers at distance \(r=h|j-l|_\infty\),
\[
 \left|E[\overline b'_j b'_l]\right|
       =\left|E[\overline f'_j f'_l]\right|
       \le C[(R/r)^{16}+\tau^2].                                   \tag{2}
\]
In the equality subtract the innovations at the two centers in succession. Each has mean zero against the opposite local observation, including the opposite drift. To bound the remaining scalar covariance replace each box by one of radius \(\lfloor r/4\rfloor\), reflecting it if the probe was reflected. Its new conditional expectation again reads only its exterior layer. Reflection may move an oriented link anchor by one relative to the reflected site, so use the full link and the reflected box. The enlarged boxes with their boundary layers are still disjoint. Applying the same two orthogonalities in reverse gives **equality of the signed covariance** to the one between the two enlarged-box predictions. Each second norm is bounded by \(C[(R/r)^8+\tau]\) by SEED53 and symmetry of the full torus law. This proves (2). The larger boxes are used for just one pair at a time.

Since a row has \(O(k^2)\) centers at grid distance k, we get
\[
 \begin{split}
   \|B\|_{\rm op}&\le C(x+N\tau^2),\qquad
   \operatorname{tr}B\le CN(x+\tau^2),\\
   \operatorname{tr}(B^2)&=\sum_{j,l}|B_{jl}|^2
                        \le C(Nx^2+N^2\tau^4).                     \tag{3}
 \end{split}
\]
Sum \(k^{2-16}\) for the operator row bound and \(k^{2-32}\) for the squared row. The squared row retains a factor N improvement in the first term over bounding every off-diagonal entry by its nearest-neighbor estimate.

### 2. The true axial susceptibility

Fix one spatial axis and let \(\Theta_j\) be site reflection across the axial plane at center j, including inversion of reversed links. Set \(b_j^+=(b_j+\Theta_j b_j)/2\), and define \(f_j^+\) likewise. For any complex transverse coefficients a on the first plane put \(F=\sum a_j b_j^+,\ F_0=\sum a_j f_j^+\). Write U for translation by h along the axis and \(\chi(F)=m^{-1}\|\sum_{r=0}^{m-1} U^r F\|_2^2\). Then
\[
 \begin{split}
 \chi(F)&=\chi(F_0)-
              (\|f_0^+\|_2^2-\|b_0^+\|_2^2)\|a\|^2,\\
 0&\le\chi(F)-\|F\|_2^2\le C(x+N\tau^2)\|a\|^2 .                  \tag{4}
 \end{split}
\]
The first line is the signed equality of §1 for every pair of distinct centers expanded in the two orientations. The diagonal correction is exact even when reflection changes the anchor set. For the lower sign, \(E[\overline F U^r F]\ge0\) for \(1\le r<m\) by site reflection through \(rh/2\), since F is even and its links lie within \(h/4\) of the first plane. Both seams fit by SEED52 §2. Thus the zero-frequency value also bounds the tapered variance at every axial frequency. For the upper bound remove the same-plane terms, apply (2) to the others, and use the absolute row sum on the three-dimensional grid. The repeated coefficient list divided by \(\sqrt m\) has norm \(\|a\|\). This proves (4). The odd part still has multiplier at most 2 by SEED52 (4). Equation (4) is additive in coefficient norm. It does not divide by a possibly tiny drift variance.

### 3. Keep an absolute price on the same span

Let W project onto the entire centered scalar span in the **true middle measure**. This is a subprojection of the common upper tangent reading P in SEED50. It need not agree with the nonlinear innovation space of SEED51b. For either arm distance \(k_\pm\ge D\), the endpoint observation is inside \(\mathcal H\) by SEED51b §1. Use the isometry from coefficient space onto W obtained from the list f by multiplying on the right by \(\mathcal V^{-1/2}\). In this basis the Grams of the true predictions \(A_0W\) and \(C_0^*W\) are both bounded above in positive order by
\[
               J=\mathcal V^{-1/2} B\mathcal V^{-1/2}
                           =B(vI_N+B)^{-1}.                       \tag{5}
\]
Thus \(J\) has norm at most \(\lambda/(v+\lambda)\) for \(\lambda=C(x+N\tau^2)\). The true overlap and the individual traces satisfy
\[
 \begin{split}
 \|A_0 W C_0\|_{\rm HS}^2
       &\le \operatorname{tr}J^2\le v^{-2}\operatorname{tr}(B^2),\\
 \|A_0 W\|_{\rm HS}^2,\ \|C_0^* W\|_{\rm HS}^2
       &\le T_*=\min\{\operatorname{tr}J,\,
          CN[(R/k_*)^{16}+\tau^2]/v\},\qquad k_*=\min(k_-,k_+).
                                                                    \tag{6}
 \end{split}
\]
Indeed take the trace of the product of the two compressed Grams. Increase each positive factor in turn to J. Commutation between the two original Grams is unnecessary. The second trace option uses SEED53 at distance \(k_*\) on each individual scalar and \(\mathcal V^{-1}\preceq I_N/v\).

Take the repaired products A,C of SEED50, with both true interface projections and operator errors \(\eta_-,\eta_+\) against \(A_0,C_0\) as in SEED50b §3. Write \(D_{\rm G}=A^*A,\ E_{\rm G}=CC^*\), with filters \(D_\alpha,E_\gamma\) of SEED50. Then
\[
 \begin{split}
 \|\sqrt{D_\alpha}W\sqrt{E_\gamma}\|_{\rm HS}
    &\le\|A W C\|_{\rm HS}\\
    &\le p=\sqrt{\operatorname{tr}J^2}
        +(\eta_-+\eta_+)\sqrt{T_*}+\sqrt N\,\eta_-\eta_+ .           \tag{7}
 \end{split}
\]
The first step is trace monotonicity in each compressed Gram. In the second expand about the true arms, applying (6) to the two first-order errors and \(\|W\|_{\rm HS}=\sqrt N\) to the joint one. Equations (3), (6) and (7) prove (1). The complete SEED50 estimate is
\[
 G\le 3\zeta+
 \left(p+\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
                      +\rho\sqrt{d_\perp e_\perp}\right)^2
          +\alpha\operatorname{tr}E_{\rm G}
          +\gamma\operatorname{tr}D_\alpha .                       \tag{8}
\]
Here \(\zeta\) is the absolute centering price, \(\rho\) bounds the conditional corner correlation and \(d_\perp,e_\perp\) are the filtered traces off P. The triangle inequality allows reinforcement between the three middle pieces. Only the first has been estimated by this calculation.

### 4. A range where coherent accumulation matters

For example take
\[
 R=\lfloor M^{1/4}\rfloor,\qquad h\asymp M^{3/4},\qquad
 m=\lfloor M^{7/2}\rfloor,\qquad s\ge 4mh,\qquad k_\pm\ge M ,
\]
with the divisibility and placement above, on available arms. Then \(N\asymp M^{21/2}\), \(x=O(M^{-8})\) and \(\tau^2=O(M^{-11}\log(2M))\). The squared prediction bound on the full normalized span is \(O(M^{-1/2}\log(2M))\) by (5), including coherent combinations. The absolute squared overlap at zero arm error is at most
\[
                      C(M^{-11/2}+M^{-1}\log^2(2M)).
\]
Also \(T_*=O(M^{-1/2}\log(2M))\). In the same estimates the old width-independent error \(R^4/\sqrt\beta\) alone would contribute \(NR^8/\beta\asymp M^{1/2}\) to the operator budget. This comparison concerns upper estimates. It gives no lower bound on the actual response. One can use a subgrid when the available facet is larger.

## Not done / not checked

**GAP:** The coherent term still grows with N at fixed coupling. The example pays for only this span. Neither the remaining common modes, the corner or the two trace tails in (8), nor the operator approximation at the required accuracy have been controlled. Use the issued \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and coupling, first the cutoff at each fixed outer index and then the same outer returns. The size assumptions are conditional at each regulator. No physical gap follows here.

## Resume here

Exploit simultaneous Wilson face bounds on the translated residuals before applying the single-probe logarithmic loss. Preserve the squared Gram trace.
