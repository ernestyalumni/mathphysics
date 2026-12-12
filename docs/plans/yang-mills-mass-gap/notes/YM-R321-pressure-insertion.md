# YM-R321 | A centered Wilson insertion at the volume scale

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson integral and notation of YM-R320. Thus \(b\ge3\), \(b\le N_i\le2b\), \(W=\prod_i N_i\), \(u=W/t\), \(q=9(W-1)\). Let \(S\) be the sum of the elementary face prices \(1-{\rm Re}\,U_p\), and use the same bounded \(\gamma_N\) as in YM-R162 Section 6. Set
\[
                     E_N(t)=u+\frac{\sqrt u+t^{-1/4}}{\log t}.
\]
Uniformly for **\(t\ge A b^4\)** with \(A\) sufficiently large the proposed paper estimate is
\[
       \boxed{\displaystyle
       t\mathbb E_N S=\frac q2+3-\frac1{\log t+\gamma_N}
                                              +O(E_N(t)).}           \tag{1}
\]
For the doubled-time strip cost \(K_b\) of YM-R320 (2), the periods \(B=(b,2b,2b,2b)\), \(C=(2b,2b,2b,2b)\) are held fixed during differentiation. Then
\[
 \begin{aligned}
 tK_b'(t)&=\tfrac32+\frac2{\log t+\gamma_B}-\frac1{\log t+\gamma_C}
                                             +O(E_C(t))\\
         &=\tfrac32+\frac1{\log t}
                               +O\big((\log t)^{-2}+b^4/t\big).      \tag{2}
 \end{aligned}
\]
The error is small enough to prove strict positivity of the slope for large absolute \(A\). To see the correction \(1/\log t\) with smaller error one needs \(b^4\log t=o(t)\). No derivative of the pressure approximation is taken.

## Labels

**conjectured**. Paper argument, conditional on the pressure and probability comparisons of YM-R320 and their stated inputs. It uses the transport bound YM-R319 on a family of smooth potentials and a radial integration by parts with compact support. The slope is for cold periodic rectangles, with no extrapolation to physical running. No measurement or formal verification.

## Evidence

### 1. A signed tilt with the same Hessian

At \(a\) in the allowed constant domain of YM-R314 use the ordinary transverse slice, counting measure and the full ellipsoid \(\mathcal B=\{v:\|\nabla v\|_2\le e\}\). Use \(S_a(v),S_0=S_a(0),Q_a=S_a''(0)\), and
\[
 \begin{split}
        R(v)&=\log(J(a,v)/J(a,0)),\qquad \mathcal D=v\cdot\partial_v,\\
        H(v)&=S_a(v)-S_0-\tfrac12\mathcal D S_a(v),\\
        G_a&=(2\pi/t)^{q/2}(\det Q_a)^{-1/2}.
 \end{split}
\]
The zero and first derivatives of \(S_a-S_0\) at the origin vanish on the slice. The constant, linear and quadratic terms of \(H\) vanish. In particular
\[
     H''(v)[p,p]=-\tfrac12 S_a'''(v)[v,p,p],
       \qquad |H''(v)[p,p]|\le C e\|\nabla p\|_2^2 .                \tag{3}
\]
To check the estimate, use the array \(\mathscr F\) of quaternion face deviations from identity, so \(S_a=\|\mathscr F\|_2^2/2\). By YM-R314 Sections 2 and 5,
\[
 \begin{split}
  \|\mathscr F\|_2&\le C(\kappa+e+e^2),\qquad
     \|\mathscr F' p\|_2\le C\|\nabla p\|_2,\\
  \|\mathscr F''[v,p]\|_2&\le C\|v\|_4\|p\|_4,\qquad
     \|\mathscr F''[p,p]\|_2\le C\|p\|_4^2,\\
  \|\mathscr F'''[v,p,p]\|_2&\le C\|v\|_\infty\|p\|_4^2 .
 \end{split}
\]
For the last estimate each face contributes at most a constant times \(\|v\|_\infty\sum_{l\in\partial F}|p_l|^2\) before taking the second norm. This follows by the product rule and bounded derivatives of the four exponentials. Sum its square using bounded incidence. No nonlocal projection is differentiated here. Expand \(S_a'''\) into the pairings of the first and second derivatives and the pairing of the face deviation with the third derivative. The mean-zero Sobolev inequalities bound \(\|v\|_4+\|v\|_\infty\) by \(Ce\) and \(\|p\|_4\) by \(C\|\nabla p\|_2\). This proves (3). The normalized determinant estimate also gives
\[
                   |R(v)|+|\mathcal D R(v)|\le C\|v\|_2^2.           \tag{4}
\]
Indeed the proof of YM-R314 (9) bounds the second derivative of \(s\mapsto R(sv)\) by \(C\|v\|_2^2\) on \(0\le s\le1\), with zero first derivative at zero.

Fix \(\kappa,e\) first to meet the chart bounds and make (3) smaller than half the curvature bound. Choose the injectivity radius \(a_*\) with \(4a_*<e\), then the moment threshold of YM-R320 for these constants. Use YM-R320 (6) and (11), including its version with \(tS_0-3\), at this common \(e\). The auxiliary \(\eta\) of Section 2 is fixed next and \(A\) last. For either sign the potential \(S_a\pm H\) has the same value and Hessian as \(S_a\) at zero and the same curvature lower bound up to a fixed factor on \(\mathcal B\). It is translation invariant. Its terms still have uniformly bounded third and fourth derivatives, since \(\mathcal D\) acting on one plaquette uses its four variables only and the Wilson terms have bounded derivatives through order five on this region.

Let \(\nu\) have density on \(\mathcal B\) proportional to \(e^{-t(S_a-S_0)+R}\) and \(w=w_a(v)\) be the nonnegative product of the four handle cutoffs as in YM-R320. Then
\[
 \mathbb E_\nu\|v\|_2^2\le C u,\qquad
                  |t\mathbb E_\nu(w H)|\le C u.                     \tag{5}
\]
For the first, the log integral changes by at most \(Cu\) upon adding \(\|v\|_2^2\) to the correction, by applying YM-R319 (1) with and without this addition. Apply Jensen. The sector bound uses only the four ordered products of \(e^{v_l}A_i\), since all gauge frames cancel in a class function. Their first derivatives on a radial segment cost at most \(\sum_{l\in\mathcal H}|v_l|\) in total and the second derivatives at most its square by the product rule. The smooth cutoff preserves these bounds up to constants. For the second, apply YM-R320 Section 3 separately to \(S_a\), \(S_a+H\) and \(S_a-H\). Each **unnormalized** weighted integral divided by \(G_a\) is \(w_a(0)+O(u)\), using (3) for the latter two. The unweighted \(\nu\) normalizer divided by \(G_a\) is \(\exp(O(u))\). Therefore \(\mathbb E_\nu[w(e^{\pm tH}-1)]\le C u\). The pointwise inequality \(e^x-1\ge x\) and \(w\ge0\) give (5) in both directions. This step estimates a signed mean. Estimating the mean of the absolute cubic instead could lose a square root.

### 2. A tail estimate inside the large chart

With \(a_*>0\) as in the injectivity proof of YM-R314, decrease it to ensure \(4 a_*<e\). Then the support of any cutoff in \(\|v\|_2\le a_*\) lies in the interior of \(\mathcal B\), since \(\|\nabla v\|_2\le4\|v\|_2\) in four dimensions. Uniformly in the angular tuple,
\[
              \Pr_\nu(\|v\|_2\ge a_*/2)\le \exp(-c t/b^2).          \tag{6}
\]
Here is a direct proof to avoid a dimension factor from a change of Gaussian covariance. Take a sufficiently small fixed \(\eta>0\), \(L=\eta t/b^2\), and choose \(B\) as a uniform upper bound in (4). In the upper transport bound YM-R319 (3) use
\[
             V=t(S_a-S_0)-(B+L)\|v\|_2^2 .
\]
The proof of that inequality requires only \(V''\succeq c' t D\) here, which holds on the full ellipsoid for sufficiently small \(\eta\) and sufficiently large \(A\) by \(\|D^{-1}\|\le C b^2\). Retain the \(L\) dependence in the bounds after applying the inequality. The Gaussian mean costs at most \(C u+C L W/t\) by symmetry and the fourth moment. The cubic gradient and its remainder cost \(C u\) as in YM-R319 (5)–(7). The added squared gradient divided by \(t\) costs at most
\[
                       C(B+L)^2 b^2 W/t^2 .
\]
This uses only the conditioned Gaussian second moment and the inverse norm. Divide by the actual unweighted normalizer, at least \(G_a\exp(-Cu)\), to obtain
\[
        \log\mathbb E_\nu e^{L\|v\|_2^2}
               \le C u+C(\eta+\eta^2)W/b^2 .
\]
Markov gives (6) after increasing \(A\), as the negative term is \(-\eta t a_*^2/(4b^2)\). Since \(b^4\le t/A\), this exponential dominates every fixed power of \(t^{-1}\).

### 3. Centering by radial integration

Take a smooth radial cutoff \(0\le\psi\le1\) equal to one up through \(a_*/2\) and zero from \(a_*\) onward, with \(|\mathcal D\psi|\le C\). The cutoff is independent of \(a,t\). Integration of the divergence of \(v\psi w e^{-t(S_a-S_0)+R}\) in the linear slice has zero boundary term. Hence
\[
 \begin{split}
   \mathbb E_\nu[\psi w(t(S_a-S_0)-q/2)]
     &=t\mathbb E_\nu[\psi w H]\\
     &\quad+\tfrac12\mathbb E_\nu[
          \psi w\mathcal D R+\psi\mathcal D w+w\mathcal D\psi]
       =O(u).                                                       \tag{7}
 \end{split}
\]
To verify the last step use (4)–(6). On \(\mathcal B\), \(t|H|\le C t W\) by local bounded derivatives and \(\|v\|_\infty\le Ce\), so removing \(\psi\) from that term costs a negligible error. The same tail bounds the cutoff derivative. For the sector term,
\[
     \mathcal D w(v)=w'(0)[v]+
                   O\left(\left(\sum_{l\in\mathcal H}|v_l|\right)^2\right)
\]
by differentiating along the segment as in YM-R320 Section 3. The linear term averages to zero even with \(\psi\) since \(\nu\) and \(\psi\) are translation invariant and every \(v\) has mean zero per orientation. The remaining mean is \(O(b^2/t)\) by (5) and translation invariance. It is \(O(u)\).

### 4. Recover the signed physical integral

Use the exact identity with factor \(16w\) for the physical integral and its action insertion from YM-R320 Section 2. We explain why the parameter integrals with factor \(\psi\) represent these integrals to arbitrary inverse powers of \(t\), even after inserting \(tS-q/2-3\). The region where \(\psi>0\) is injective by YM-R314 Section 6. The pushforward on this region, including the cutoff, is a submeasure of the physical measure weighted by \(16w\). Write \(I_\psi\) for the mass of this submeasure. If \(I_{\rm tail}\) denotes the upper area integral with \(\|v\|_2>a_*/2\), then \(I_\psi\ge I_+-I_{\rm tail}\). Hence by YM-R320 (6)
\[
                  0\le I_N-I_\psi
                         \le C_L t^{-L} I_N+I_{\rm tail}.
\]
This estimate of positive missing mass suffices for a bounded signed insertion, without selecting an inverse on the noninjective part.

For the area tail apply (6) at each \(a\), dropping the factor \(w\le1\). The unweighted upper parameter integral with the same factor 16 is \(O(P_N t^{-3}\log t)\) by YM-R320 Sections 3–5, using its determinant majorant and bounded cap. More explicitly, YM-R314 (10), (12) bound the normalized determinant by \(C e^{C\sqrt{WS_0}}\). After including \(e^{-tS_0}\) and the \(e^{O(u)}\) transverse error from YM-R319 (1), this is at most \(C e^{-tS_0/2}\). Equation (18) of YM-R314 bounds its integral in \(dy\). Here \(P_N\) is the common factor in YM-R320 (11). This upper estimate is comparable with the actual integral by YM-R320 (1) with \(A\) large. Both here and on the physical torus the absolute insertion is at most \(C t W=O(t^2)\), since \(S\le12W\). Thus the missing contribution after inserting is still \(O_L(t^{-L})I_N\) for every fixed \(L\), increasing the power in the bad-set bound as needed.

Decompose the insertion in the injective domain as
\[
         tS-q/2-3=(tS_0-3)+\big(t(S_a-S_0)-q/2\big).
\]
In the first term \(\psi\) can be removed inside the parameter integral by (6) with the same negligible tail estimate. Now use the weighted version of YM-R320 (11). In the second term (7) yields an error at most \(C u\) times the unweighted upper parameter integral. This gives
\[
 \begin{split}
 \frac{I_N}{P_N}\big(t\mathbb E_N S-q/2-3\big)
   &=\int (2tf(y)-3)e^{-2tf(y)} A_N(y)\,dy\\
   &\quad+O\big(t^{-3}(\sqrt u+u\log t)\big).
 \end{split}
\]
By YM-R162 Section 6 the integral equals \(\pi^6(2t)^{-3}(-1+O(t^{-1/4}))\). The denominator \(I_N/P_N\) has the same prefactor times \(\log t+\gamma_N+O(t^{-1/4}+\sqrt u+u\log t)\) by YM-R320 (11) and (6) there. Division is uniform since this bracket is at least \((\log t)/2\) for large \(A\). This proves (1).

Finally \(K_b\) uses the original Wilson integral as the bulk normalizations cancel. Differentiate that finite integral at fixed periods:
\[
 t K_b'=t\mathbb E_C S-2t\mathbb E_B S .
\]
Since \(W_C=2W_B\), the \(q/2+3\) terms give \(3/2\). Equation (1) now yields the first line of (2). For the second use the uniform bound on \(\gamma_N\) and \(2\sqrt u/\log t\le u+1/(\log t)^2\).

## Not done / not checked

GAP: The slope is in the cold regime where \(K_b\) itself grows. The statement gives no slope at fixed physical lengths with logarithmic tuning and no derivative of a comparison across different lattices. It does not establish a continuum limit, uniqueness or mass gap.

## Resume here

Inspect the signed tilt in (3)–(5), use of a growing quadratic coefficient only in the transport inequality for (6), the angular cutoff in (7) and the submeasure argument. A larger box range would need a cancellation of the common volume term or estimates beyond a fixed small-energy chart.
