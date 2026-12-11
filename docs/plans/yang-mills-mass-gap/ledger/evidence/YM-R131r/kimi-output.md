## Referee assessment

I found no counterexample to (1), including the forest equality. The potentially delicate issues—identical Haar matchings versus independent edge permutations, hairpin removal, periodic nonbacktracking words, and the determinant exponent—are handled consistently. I independently reproduced the five-parallel-bond example, the Bessel estimates, the Bass factorization and torus traces through length eight, and spot-checked the endpoint arithmetic. I did **not** reproduce the complete registered exact-rational computation.

### 1. The squared contraction and the two permutation issues

The character normalization is correct:
\[
\frac{e^{\beta\cos\theta}}{c(\beta)}
 =\sum_{\ell\ge0}d_\ell a_\ell\chi_\ell,\qquad
 a_\ell=\frac{I_{\ell+1}(\beta)}{I_1(\beta)},
\]
since the unnormalized coefficient is \(I_\ell-I_{\ell+2}=2(\ell+1)I_{\ell+1}/\beta\). Also, termwise comparison of the Bessel series gives
\[
d_\ell a_\ell\le \frac{(\beta/2)^\ell}{\ell!},
\]
which is sufficient for the stated absolute convergence.

At a vertex, (4) contains the **same** matching \(\pi_v\) in the row and column factors. Thus the Haar integral is a sum of \(|A_\pi|^2\), not a sum over unrelated row and column matchings. On the other hand, the symmetric-projector permutations inside \(A_\pi\) and its conjugate are initially independent. The text treats these two issues differently, as required:

1. If \(\pi_v\) pairs two strands of one bond, transposing those strands changes the alternating tensor’s sign while leaving the symmetric edge projector invariant. Hence \(A_\pi=0\). This cancellation is legitimately performed first.
2. For each surviving \(\pi\), write \(A_\pi=\mathbb E_\sigma A_{\pi,\sigma}\). Jensen then gives
   \[
   |A_\pi|^2\le \mathbb E_\sigma |A_{\pi,\sigma}|^2 .
   \]
   This diagonal permutation average is an upper bound; it is not an assertion that the two original permutation sums were identical.

For fixed permutations the diagram decomposes into loops. Each loop has modulus \(2\), so its squared contribution is \(4^L\). Relabeling slots at one end of every bond absorbs the permutations and bijectively preserves retained pairings. Consequently the permutation average disappears after summation.

The factorial comparison also checks out. Retention implies \(\ell_e\le k_v\) at each incident vertex. The smoothing argument gives
\[
\prod_{e\ni v}(\ell_e+1)!\le ((k_v+1)!)^2,
\]
and multiplying over vertices and taking square roots yields
\[
\prod_v(k_v+1)!\ge\prod_e(\ell_e+1)!.
\]
Thus the prefactor is at most \(\prod_e a_{\ell_e}/\ell_e!\).

### 2. Loop counting and attempted refutation on trees

A retained vertex pairing always joins two different geometric bonds. The resulting closed word therefore cannot immediately reverse the same bond, but it may return to the previous vertex by a different parallel bond. This is exactly the exclusion \(b\ne\bar a\) in \(B_t\).

For a connected labeled component of length \(n\), there are \(2n\) choices of root and direction. Distinct bond-occurrence labels keep these choices valid even when the geometric word is a repeated power; no additional cyclic-automorphism correction is needed. Ordering \(m\) components contributes \(m!\), which is precisely the denominator in the exponential formula. The trace includes both directions and the closing transition. Hence
\[
\sum_{\ell,\pi\ {\rm retained}}\prod_e\frac{t_e^{\ell_e}}{\ell_e!}\,4^{L(\pi)}
=\exp\!\left(2\sum_{n\ge1}\frac{\operatorname{Tr}B_t^n}{n}\right)
=\det(I-B_t)^{-2}.
\]
Absolute convergence follows from \(\rho(B_t)<1\).

The forest assertion survives a direct attempt at refutation. A leaf’s normalized integral is exactly one, so induction gives \(Z_*=1\). A forest has no closed nonbacktracking arc walk, so \(B_t\) is nilpotent and its determinant is one, for every admissible \(t\).

By contrast, forbidding a return to the previous **vertex** would be false: on two parallel bonds,
\[
Z_*=\frac{c(2\beta)}{c(\beta)^2}>1
\]
for \(\beta>0\), while the bond-based determinant is nontrivial. On a general cycle, putting \(s=\prod_e r(\beta_e)\), I reproduced
\[
Z_*\le\sum_{\ell\ge0}(\ell+1)^2s^\ell
=\frac{1+s}{(1-s)^3}\le(1-s)^{-4},
\]
with \(\det(I-B_r)=(1-s)^2\).

### 3. Independent five-bond calculation

For five parallel bonds with degrees \((2,1,1,1,1)\), character fusion gives
\[
\chi_1^4=2\chi_0+3\chi_2+\chi_4,\qquad
\int\chi_2\chi_1^4=3.
\]

I also reproduced the post-Jensen count. At either vertex, label the two doubled-bond strands \(X_1,X_2\). A retained local matching is obtained by choosing the two simple bonds paired together and then assigning the remaining two simple bonds to \(X_1,X_2\): \(6\cdot2=12\) matchings. There are therefore \(12^2=144\) retained vertex-matching pairs.

Fix the matching at one vertex. Among the twelve at the other, six give one loop, five give two loops, and one gives three loops. Their total weight is
\[
6\cdot4+5\cdot16+1\cdot64=168.
\]
Summing over the twelve choices at the first vertex and dividing by \((4!)^2\) gives
\[
\frac{12\cdot168}{576}=\frac{2016}{576}=\frac72.
\]
Thus the exact value \(3\), post-Jensen value \(7/2\), strict slack, and count \(144\) all check. This is a useful nontrivial test of performing hairpin cancellation before Jensen. Separately, coordinate integration reproduces the fundamental cycle integrals \(1,\frac12,\frac14\) for lengths \(2,3,4\), including the odd cycle.

### 4. Bessel and Bass factors

The recurrence
\[
r_j'=1-\frac{2j+1}{\beta}r_j-r_j^2
\]
and the first-crossing argument prove \(r_j<r_h\) for \(j>h\), hence \(a_\ell\le r_1^\ell\). Moreover,
\[
r_3\le\frac\beta8,\qquad
r_2\ge\frac{\beta}{6+\beta^2/8},
\]
which, inserted into \(r_1=\beta/(4+\beta r_2)\), gives exactly
\[
r_1\le \widehat t(\beta)\le\beta/4.
\]
I also reproduced the derivative numerator \(9216+12\beta^4\), so \(\widehat t\) is increasing.

The arc/vertex identities give the Bass formula with exponent \(|E|-|V|\). On the \(4^3\) torus, \(|V|=64\), \(|E|=192\), and the adjacency eigenvalues \(6-2j\) have multiplicities \(\binom6j\). Thus the displayed determinant is correct. Its expansion begins
\[
-\log\det(I-B_t)
=480t^4+5120t^6+95280t^8+1941504t^{10}+\cdots .
\]
The first three coefficients give
\[
\operatorname{Tr}B_1^4=1920,\quad
\operatorname{Tr}B_1^6=30720,\quad
\operatorname{Tr}B_1^8=762240.
\]
Geometrically, the length-four trace is \(8(192+48)=1920\): 192 plaquettes and 48 straight winding cycles. The row-sum value \(\rho(B_t)=5t\) is also correct.

### 5. Endpoint arithmetic and finite-volume conclusion

Write
\[
L(t)=-2\log\det(I-B_t),\qquad C(t)=2(e^{L(t)}-1)^2 .
\]
At \(\beta=0.370\),
\[
\widehat t=\frac{17.810653}{193.6428}
=0.0919768408637\ldots .
\]
My independent series evaluation of the factored determinant gave
\[
C(\widehat t)\approx0.012499176,
\]
agreeing with the stated passing value. At \(t=0.092\), corresponding to bare \(t=\beta/4\) at \(\beta=0.368\), I obtained
\[
C(0.092)\approx0.012526866,
\]
agreeing with the stated failing value. These were numerical series evaluations, **not** a reproduction of the exact rational gate or its directed decimal rounding. I did not independently recompute the remaining table entries, including the complete arithmetic for the \(0.395\) endpoint.

The interval argument itself is valid: \(L(t)\) has nonnegative trace coefficients, \(C(t)\) is increasing, and both explicit \(t(\beta)\) are increasing. Therefore a strict pass at a grid endpoint proves the bound for every smaller nonnegative \(\beta\).

Finally, using YM-R129’s identification of the box combination with \(\kappa(2)\),
\[
\kappa(2)\le2\log(1+s_2)
\le2s_1^2
\le2(Z_*-1)^2
\le C(t).
\]
Consequently (3) **does follow logically** from (1), YM-R129, and the registered passing evaluations; no additional volume step is hidden. The analytic reduction is verified here, but the un-recomputed rational table entries remain numerical quotations for this review. This is a finite-volume seed only, not a continuum or mass-gap result.
