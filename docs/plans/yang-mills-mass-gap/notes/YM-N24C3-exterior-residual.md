# YM-N24C3 — Relative residual for the exterior-square gap

## Result

For the ordered first gap within a sector that contains both vacuum and first excitation, the ordered-state certificate (2) of YM-N24C can break down when the full error is much larger than the second eigenvalue. One can instead estimate two leading norms, independently: the vacuum norm and the norm of the exterior-square operator. This permits a relative error measured directly on the exponentially small exterior spectrum, even when the full error cannot resolve the individual second eigenvalue.

Use the same assumptions and recursion \(A_{j+1}=B_j^*B_j\). Work throughout in the chosen physical sector \(\mathcal H_Q\). For the full physical first gap take \(Q=I_\mathrm{phys}\). Write \(W(C)=\wedge^2 C\) on the antisymmetric square of that space. It is a multiplicative representation with \(W(C^*)=W(C)^*\). Hence
\[
 W(A_{j+1})=W(B_j)^*W(B_j).
\]
When \(A_j\ge0\), \(W(A_j)\ge0\), with leading eigenvalue \(\lambda_0(A_j)\lambda_1(A_j)\), including multiplicity.

Let \(v_j=\|A_j\|\), \(w_j=\|W(A_j)\|\), \(b_j=\|B_j\|\), \(c_j=\|W(B_j)\|\). With \(v_j,w_j>0\),
\[
      g_j=2^{-j}\log(v_j^2/w_j)
\]
is the gap per original step. Suppose certified bounds \(b_j\ge l_{v,j}>0\), \(c_j\ge l_{w,j}>0\), and
\[
 \|A_j-B_j\|\le d_{v,j},\qquad
 \|W(A_j)-W(B_j)\|\le d_{w,j}.
\]
Set \(\epsilon_{v,j}=d_{v,j}/l_{v,j}<1\) and \(\epsilon_{w,j}=d_{w,j}/l_{w,j}<1\). The norm triangle inequality gives \(v_j/b_j\in[1-\epsilon_{v,j},1+\epsilon_{v,j}]\) and \(w_j/c_j\in[1-\epsilon_{w,j},1+\epsilon_{w,j}]\). Since \(v_{j+1}=b_j^2\) and \(w_{j+1}=c_j^2\), one gets the exact interval
\[
\begin{split}
 2^{-j}\bigl[2\log(1-\epsilon_{v,j})-\log(1+\epsilon_{w,j})\bigr]
 &\le g_j-g_{j+1}\\
 &\le 2^{-j}\bigl[2\log(1+\epsilon_{v,j})-\log(1-\epsilon_{w,j})\bigr].
\end{split}                                                     \tag{1}
\]
Sum these corrections and compare with a terminal interval for \(g_J\). In particular the terminal factor bounds in spaces \(\mathcal H_Q,\wedge^2\mathcal H_Q\) directly give
\[
 2^{-(J-1)}\log(l_{v,J-1}^{\,2}/u_{w,J-1})
 \le g_J\le
 2^{-(J-1)}\log(u_{v,J-1}^{\,2}/l_{w,J-1}).
\]
The formula permits degenerate vacuum or excited eigenvalues. A zero or unresolved exterior norm is an unresolved gap. Exact sector correspondence is required, just as in YM-N24C. Common rescalings multiply the exterior norm by the square of the spatial-operator rescaling and cancel in (1).

The relevant new residual is \(W(A_j)-W(B_j)\) itself. It is not necessary to bound it using the full-space error multiplied by \(\|A\|+\|B\|\), although that inequality holds after realizing the exterior operator as a restriction of \(A\otimes A-B\otimes B\). That general bound can lose the targeted exterior scale.

## Numerical moment contractions

For a factor on the selected space and its exterior square define
\[
\begin{array}{ll}
 m_{v,k}=\operatorname{Tr}(B^*B)^k,&
 h_{v,k}=\operatorname{Tr}((A-B)^*(A-B))^k,\\
 m_{w,k}=\operatorname{Tr}\bigl(W(B)^*W(B)\bigr)^k,&
 h_{w,k}=\operatorname{Tr}\bigl((W(A)-W(B))^*(W(A)-W(B))\bigr)^k.
\end{array}
\]
Here the subscript \(w\) traces over the antisymmetric Hilbert space. Use the same leading moment ratios and upper roots of residual moments as YM-N24C equation (5), separately for the two spaces. For arbitrary small scales, directed roots should be relative rather than absolute: for positive \(x\), let \(e=\lfloor\log_2 x\rfloor\), \(q=\lfloor e/n\rfloor\), \(t=x\,2^{-nq}\in[1,2^n)\). Enclose \(t^{1/n}\) by dyadic integer-root inequalities before multiplying by \(2^q\). This avoids making a positive arbitrarily small norm unresolved merely because an absolute dyadic grid was chosen. Moment input uncertainty and cancellation remain independent limitations.

On the doubled physical space, the factor exterior residual is the restriction of
\[
                    A\otimes A-B\otimes B                         \tag{2}
\]
to global negative copy-swap. Operator (2) commutes with global swap, so the restricted residual's adjoint-square moments are obtained from the full residual's adjoint-square tensor with the swap-odd trace of YM-N24C2. For a sector \(Q\) insert \(Q\) on each replica before restricting to copy antisymmetry.

There is also a directly marked version of (2) for the auxiliary tensor compression \(A\to B\). In the double-copy MPO use the isometry \(U_i\otimes U_i\) on each double auxiliary bond. Its kept insertion is \(P_i\otimes P_i\), and its omitted insertion is \(I-P_i\otimes P_i\). These insertions are symmetric under simultaneous copy swap. Apply the telescoping formula (1) of YM-N24C2 to the doubled auxiliary chain. Each marked operator then commutes with global physical copy swap, as global swap just exchanges the two MPO replicas and their identical or swap-symmetric bond insertions. Its restriction to the antisymmetric space is a valid marked exterior residual. For exact orthogonal \(P_i,Q_i\), the omitted insertion resolves as
\[
 I-P_i\otimes P_i
 =Q_i\otimes P_i+P_i\otimes Q_i+Q_i\otimes Q_i .
\]
The first two pieces are exchanged by swap and should be combined to preserve the commuting marked operator. One may use the whole omitted insertion as a single mark. Numerical nonorthogonality requires the same completeness remainder discussed in YM-N24C2. Minkowski on the antisymmetric space bounds \(h_{w,k}\) by the marked moment roots through (3) of that note. This is a concrete contraction for a residual targeted directly to a tiny neutral second-state product.

## Why the exterior-targeted residual matters

Consider \(A=\operatorname{diag}(1,a)\), \(B=\operatorname{diag}(1-\delta,a)\), \(0<a<1-\delta<1\). The direct second-value perturbation based on the full residual compares \(\delta\) to \(a\). It cannot resolve the second value when \(a\ll\delta\). However \(W(A)=a\), \(W(B)=(1-\delta)a\). Both relative leading norm residuals in (1) equal \(\delta/(1-\delta)\). The interval correction is of order \(\delta\), independent of the arbitrarily small \(a\). This is a finite exact control of the proposed certificate, not a general estimate on a tensor approximation.

The erased excitation \(B=\operatorname{diag}(1,0)\) has \(W(B)=0\). It still fails the required denominator despite excellent full trace retention. A generic approximation may damage the exterior sector just as badly. The proposal requires that its actual exterior residual be small relative to its exterior top. It adds an independently checkable sufficient condition for the same-sector physical gap, not a cutoff-uniform bound on that residual.

## Implementation/review

Extend the weekend YM-N24C task to feed the vacuum and exterior leading moment arrays and their distinct residual moments into (1). Test the exact diagonal vacuum-bias fixture with \(a=2^{-40}\), and also a scale below ordinary fixed-point roots with \(a=2^{-400}\). Test a nonsymmetric perturbed factor with a directly formed exterior matrix and verify multiplicativity under pairing. At width two on a generic exact rational MPO, form double-copy marked residuals, check they commute with global physical swap, restrict them to the antisymmetric basis and compare their sum to the direct exterior residual. The previously tested mark counterexamples still apply. No new physical measurement is needed for these controls.

Status: paper proposal pending independent-family review. It uses standard exterior power and singular value identities. The contribution is the targeted relative error budget and a compatible MPO residual contraction. Neither a standalone positive-transfer construction nor the exterior calculation by itself establishes the physical continuum mass gap.
