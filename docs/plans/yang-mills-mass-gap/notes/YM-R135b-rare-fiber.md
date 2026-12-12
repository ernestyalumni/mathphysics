# Rare cells after any fixed positive transfer power

## Result

For every integer \(r\ge1\), there are real symmetric, positive definite, entrywise strictly positive matrices \(T_t\) and separate deterministic boundary maps with the following properties. Normalize \(A_t=T_t^r/\|T_t^r\|_2\) in Frobenius norm and form the fine law \(p_t\) by squaring its entries. Its actual coarse law \(q_t\) has pointwise square root positive definite. For \(t\downarrow0\),
\[
 \begin{split}
 0<k(q_t)&<1/80,\\
 \Delta I_t=I(X;Y)-I(U;V)&=\Theta(t^2),\\
 k(p_t)-k(q_t)&=\Theta(t).
 \end{split}                                                            \tag{1}
\]
Here \(k(p)=-\log\operatorname{Tr}[(\sqrt p\,\sqrt p^{\,*})^2]\) with pointwise square roots. Thus even at a fixed large time no finite universal multiplier of the discarded mutual information bounds the change in cost. This rules out \(k(p)\le k(q)+C\Delta I\), including a multiplier locally bounded as a function of the positive coarse cost. The coefficient **one** on \(k(q)\) matters. A threshold criterion allowing an additional multiple of \(k(q)\) is compatible with (1), since one can bound a square-root cross term by a weighted sum. The fixed power \(r\) stays unchanged while \(T_t\) varies.

## Labels

Paper counterexample for finite positive transfer matrices. Independent paper review in YM-R135r. These matrices need not satisfy the Wilson action or the common rectangular constraints across four axes.

## Evidence

### A split endpoint of a path

Let \(d=r+1\) and take a path with vertices \(0,\ldots,d\). On these labels let \(B\) have diagonal entries one except at vertex 1 where it has value \(D>1\). Its nearest-neighbor entries are \(1/4\) and other off-diagonal entries zero. Thus \(B\ge I/2\) as a quadratic form. Split vertex 0 into two labels \(+,-\), and write
\[
 u=(e_++e_-)/\sqrt2,\qquad w=(e_+-e_-)/\sqrt2 .
\]
Identify vertex 0 with \(u\). In the orthonormal basis of visible labels and \(w\), let \(T_0=B\oplus0\). Set
\[
 v=(4u+3w)/5,\quad C=v e_d^*+e_d v^*,\quad
 T_t=T_0+t C+t^2(2I+\mathbf1\mathbf1^*).
\]
Here \(\mathbf1\) is the vector of ones in the physical \(+,-,1,\ldots,d\) coordinates. Both entries of \(v\) on the split site are positive. Consequently every entry of \(T_t\) in those coordinates is strictly positive for \(t>0\). On the visible subspace the matrix is bounded below by \(I/3\) for sufficiently small \(t\). The coupling to \(w\) is \(3t e_d/5\), while its diagonal is \(2t^2\). The Schur complement is at least \((2-27/25)t^2>0\).

Let \(F_t=T_t^r\) and let \(M_t\) be the matrix of Frobenius norms of its blocks under the merging of \(+,-\) back to 0 on both sides. With \(S_t=\|F_t\|_2^2=\|M_t\|_2^2\), the actual coarse amplitude is exactly \(M_t/\sqrt{S_t}\). At \(t=0\) we have \(F_0=B^r\oplus0\) and \(M_0=B^r\), which is positive definite. Thus \(M_t\) remains positive definite by continuity. For fixed \(r\), \(D^{-1}B\to e_1e_1^*\) as \(D\to\infty\), so the normalized \(M_0\) approaches rank one. First choose a finite \(D\) large enough that \(k(q_0)<1/80\), then take \(t\) small. Strict positivity of the cost follows from the presence of at least two positive singular values.

### A first-order cost

At \(t=0\) every block of \(F_0\) has positive norm except \(0d,d0\), by the path distance and the positive diagonal. In each occupied block the normalized block direction is the tensor of uniform unit vectors on its two labels. Hence the derivative of its norm is the corresponding entry of the compression of \(F'_0\) to the visible subspace. The only exceptions to this derivative rule can be the two empty blocks.

Write \(a=\langle u,F'_0 e_d\rangle,\ b=\langle w,F'_0 e_d\rangle\). Differentiating the matrix power gives
\[
 F'_0=\sum_{j=0}^{r-1}T_0^j C T_0^{r-1-j},\qquad
 b=\tfrac35(B^{r-1})_{dd}>0,\quad a\ge\tfrac45(B^{r-1})_{dd}>b .
\]
Only \(j=0\) contributes to \(b\), and all visible terms contributing to \(a\) are nonnegative. Thus the right derivative of the \(0d\) block norm is \(\sqrt{a^2+b^2}\), strictly larger than \(a\). Since the common squared normalization cancels,
\[
 k(p_t)-k(q_t)=\log\frac{\operatorname{Tr}M_t^4}{\operatorname{Tr}F_t^4},
 \qquad
 \left.\frac{d}{dt}\right|_{0+}[k(p_t)-k(q_t)]
 =\frac{8(B^{3r})_{0d}}{\operatorname{Tr} B^{4r}}
      \bigl(\sqrt{a^2+b^2}-a\bigr)>0 .                                \tag{2}
\]
The trace derivative follows by cyclicity. The two exceptional blocks contribute equally, and \(3r\ge d\) gives a positive path weight. This computes the **actual** cost difference, without replacing it by a bound on the error of a trial state.

### A second-order information loss

For the upper bound choose the uniform conditional law on each visible label, independently on the two sides. At each formerly occupied cell the conditional distribution is a smooth perturbation of the strictly positive uniform product. Its divergence to that product is \(O(t^2)\) by \(D(P\Vert Q)\le\sum(P-Q)^2/Q\), which follows from \(\log z\le z-1\). Each formerly empty cell has probability \(O(t^2)\), and its divergence is at most \(\log2\). Summing gives \(O(t^2)\). The actual one-side conditional marginals minimize this average, since substituting any other trials adds the two marginal conditional divergences by the chain rule. The minimum equals \(\Delta I_t\).

For the lower bound, given the coarse pair \(0,d\), the fine distribution on the split vertex tends to
\[
             \frac{((a+b)^2,(a-b)^2)}{2(a^2+b^2)} .
\]
It differs from the limiting one-side conditional law given just vertex 0, which is uniform. The conditional divergence at that pair therefore tends to a positive constant. Its probability is \((a^2+b^2)t^2/S_0+o(t^2)\). This proves the matching lower bound. The information loss comes from dependence on the opposite coarse label even though the opposite fiber in that pair is a singleton.

### Dependence on a small coarse cost

A specialization also tests the dependence on \(k(q)\) in the square-root term of R135. For \(r=1\) use the three vertices \(0,1,2\), \(D\ge16\), and replace both path weights by \(\sqrt D/2\). The eigenvalues of \(B\) are \(1,\lambda_+,\lambda_-\) with \(\lambda_+\ge D,\ \lambda_+\lambda_-=D/2,\ \lambda_++\lambda_-=D+1\). Therefore \(1/3<\lambda_-\le1/2\), and the same Schur argument works for small \(t\). At \(t=0\),
\[
 k(q_0)\le 2\log(1+(1+\lambda_-^2)/\lambda_+^2)
       \le 5/(2D^2)<1/80 .
\]
Here \(a=4/5,\ b=3/5,\ (B^3)_{02}=D(D+2)/4\) and
\(\operatorname{Tr} B^4\le (\operatorname{Tr} B^2)^2=(D^2+D+2)^2\le4D^4\). Thus (2) is at least \(1/(10D^2)\). All occupied cells change only at order \(t^2\) before conditioning and contribute \(O(t^4)\) in the uniform trial bound. The two rare cells give
\[
 \limsup_{t\downarrow0} \frac{\Delta I_t}{t^2}
 \le \frac{2\log2}{D^2+D+2}\le 2/D^2 .
\]
Consequently for **each** \(D\ge16\),
\[
 \liminf_{t\downarrow0}
 \frac{k(p_t)-k(q_t)}{\sqrt{k(q_t)\Delta I_t}}
 \ge \frac1{10\sqrt5}.
\]
One may take the small-\(t\) limit first and then \(D\to\infty\). This is a statement about orders, without a claim of best constants.

### Origin and checks

The rare-edge warning in R52 concerns the likelihood ratio inside a sufficient certificate. A separate Grok 4.7 response predicted the square-root order by a nearly canceled coarse entry but left the fine positive lift and the actual purity derivative unproved. The split endpoint, path power, Schur complement and direct trace derivative above supply those steps independently. The computation of the information loss uses the identity from YM-R135, reproduced by factorization of the density ratios. Inspect the comparison points from the plan directory with

```sh
sed -n '7,13p' notes/YM-R52-sufficient-coarse-endpoints.md
sed -n '/### Two allowances/,/### A correlated test/p' notes/YM-R135-unweighted-entropy.md
```

## Not done / not checked

The example does not exclude a linear estimate under additional locality, geometry or regularity hypotheses. The power is fixed before the perturbation is taken. This does not provide uniform constants in time, identify a physical lattice transfer or violate a Wilson seed. No numerical run or formal verification was used.
