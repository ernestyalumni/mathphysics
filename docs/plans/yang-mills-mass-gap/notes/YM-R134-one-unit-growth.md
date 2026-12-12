# One-unit growth of the four-dimensional Wilson rectangle

## Result

Keep the bare coupling fixed, nonnegative and isotropic. For a positive integer \(m\) let
\[
 K_m=2\log Z(m,2m,2m,2m)-\log Z(2m,2m,2m,2m)
\]
with periodic boundary conditions and the full Wilson partition function. Then
\[
 \boxed{\quad m\ge128,\quad K_m\le 1/18
 \quad\Longrightarrow\quad 17K_n\le(17K_m)^{n/m}\quad(n\in\mathbb N,\ n\ge m).\quad}        \tag{1}
\]
On a returning family with the construction and attachment hypotheses below, a frequent bound \(K_{LM}\le d\) for a fixed integer physical length \(L>0\), mesh denominator \(M\), and \(0<d\le1/18\) excludes the selected energy band \(0<E\le u\) for
\[
                           u<L^{-1}\log(1/(17d)).                         \tag{2}
\]
In particular the sufficient cost allowance increases by a factor \(5/2\) over \(1/45\). At the old allowance the new rate is \(\log(45/17)/L\). Neither assertion supplies the starting inequality on the physical family.

## Labels

Paper proof of (1) under positive transfer and axis permutation hypotheses, with the periodic isotropic Wilson case included. Conditional paper consequence (2). Two independent paper reviews accept (1). See YM-R134r for the scope of the native-family checks. The argument uses no measurements.

## Evidence

### Axis traces and the two dilation costs

Write \(g=\log Z\), \(D_i x\) for doubling side \(i\) and \(R_i x\) for multiplying it by \(r\ge1\) whenever the resulting side is integral. Set
\[
 p_i(x)=2g(x)-g(D_i x),\qquad e_i(r;x)=r g(x)-g(R_i x).
\]
Use the following two properties of \(Z>0\).

1. It is invariant under permutations of the axes. Relabel sites, links and plaquette labels in the Haar integral. Reversing a plaquette orientation leaves the real trace unchanged.
2. With transverse sides fixed, \(Z\) at each positive integer length \(t\) is the limit of \(\operatorname{Tr}T_q^t\) for one sequence of finite positive semidefinite matrices independent of \(t\). For Wilson this is the axis cut and common quadrature in R54 and R55. The matrix may change when the transverse sides change.

Both costs are nonnegative by monotonicity of the power norms of the nonnegative eigenvalues. Scalar normalizations exponential in the varied length cancel. For \(j\ne i\),
\[
              p_i(R_jx)=r p_i(x)-2e_j(r;x)+e_j(r;D_i x).                 \tag{3}
\]
In particular **the last term has a plus sign**. We will pay for it by an entropy bound at double length.

We prove the needed one-axis estimates on finite spectra, then pass to the common trace limit at integer endpoints. The participating matrices are eventually nonzero by positivity of the limiting partition functions. All uses of the small-cost hypothesis in this passage have strict slack. Real powers below are used only on a single finite spectrum.

### Calibration of the leading level

At length \(m\), divide by the largest eigenvalue to power \(m\) and remove one occurrence of that level. Denote the remaining positive powers by \(x_a=(\lambda_a/\lambda_{\max})^m\), write \(s_v=\sum_a x_a^v,\ s=s_1\), and set
\[
 P(v)=2\log(1+s_v)-\log(1+s_{2v}),\qquad
 \phi(w)=\log\frac{(1+w)^2}{1+w^2}.
\]
Zero eigenvalues have no effect. Since \(s_2\le s\), \(P(1)\ge\log(1+s)\). Thus \(P(1)<\log 2\) gives \(s<1\). Also \(s_2\le s^2\) gives \(P(1)\ge\phi(s)\). The function \(\phi\) increases strictly on \([0,1]\). Consequently
\[
 P(1)\le\phi(w_0),\quad w_0=1/34
 \quad\Longrightarrow\quad s\le w=\phi^{-1}(P(1))\le w_0.             \tag{4}
\]
If the remainder is empty all the one-axis estimates below hold with zero cost. Throughout \(0\le w\le1\),
\[
             \frac{2w}{1+w+w^2}\le\phi(w)\le\frac{2w}{1+w}.             \tag{5}
\]
The lower bound is \(\log z\ge2(z-1)/(z+1)\) for \(z\ge1\). The derivative of the upper bound minus \(\phi\) is \(4w^2/((1+w)^2(1+w^2))\).

### Transverse growth

At length \(2m\), the cost of dilation by \(r\) on this spectrum is
\[
 r\log(1+s_2)-\log(1+s_{2r})
 \le (r-1)\left(\log(1+s_2)+
       \frac{2\sum_a x_a^2\log(1/x_a)}{1+s_2}\right)
 \le (r-1)w^2(1+2\log(1/w)).                                         \tag{6}
\]
The first inequality uses the tangent at 1 of the convex log sum of exponentials being subtracted. For the second, \(x\log(1/x)\) increases up to \(1/e\), and \(\sum_a x_a\le w\). By (5) the right side is at most \((r-1)P(1)/8\). Indeed \(w(1+2\log(1/w))\) increases up to \(w_0\), and
\[
 \tfrac12(1+w_0+w_0^2)w_0(1+2\log34)<1/8.
\]

Now put \(h=1/m,\ r=1+h\). Let \(X_k\) have short side \(i\) of length \(m\), \(k\) transverse sides of length \(2m+2\) and \(3-k\) of length \(2m\). Write \(P_k=p_i(X_k)\). Choose an ungrown transverse side \(j\). In \(D_iX_k\), shortening \(j\) to \(m\) gives exactly \(X_k\) with \(i,j\) exchanged. Its cost in direction \(j\) is therefore \(P_k\). Thus (6) bounds the positive term of (3), and the negative term can be dropped. We obtain
\[
                 P_{k+1}\le(1+9h/8)P_k,\qquad 0\le k<3.                \tag{7}
\]
This is a valid induction starting at \(P_0=K_m\), since
\[
 \frac{(1+9/1024)^3}{18}<\frac{68}{1191}
       =\frac{2w_0}{1+w_0+w_0^2}\le\phi(w_0).                         \tag{8}
\]
In particular each limiting cost is strictly below the cap before the next quadrature is chosen.

### Growth in the short direction

Keep all three transverse sides at \(2m+2\), so the endpoint costs are \(P_3\) and \(K_{m+1}\). Use one finite spectrum as in (4). For \(1\le v\le r\), write \(a_\ell=x_\ell^v\). Differentiating gives
\[
 -vP'(v)=2\sum_\ell \log(1/a_\ell)
 \left(\frac{a_\ell}{1+s_v}-\frac{a_\ell^2}{1+s_{2v}}\right).
\]
Every coefficient is nonnegative since \(a_\ell(1+s_v)\le w_0(1+w_0)<1\). This first proves \(P(v)\le P(1)\). With a nonempty remainder \(P(v)>0\), so set \(w=\phi^{-1}(P(v))\) anew. By (4), \(a_\ell\le s_v\le w\). The sum of the coefficients in parentheses is
\[
 \frac{1}{1+s_{2v}}-\frac{1}{1+s_v}
 =\frac{\exp(P(v))-1-s_v}{(1+s_v)^2}
 \ge\frac{w(1-w)}{(1+w)(1+w^2)}.
\]
For fixed \(P(v)\) the numerator decreases and stays nonnegative up to \(s_v=w\), where \(s_{2v}\) would equal \(w^2\). Combining both sides of (5) gives
\[
 \begin{split}
 -v(\log P)'(v)
 &\ge \frac{1-w}{1+w^2}\log(1/w)\\
 &\ge \log(2/P(v))-E,\qquad E=138/1000 .
 \end{split}                                                           \tag{9}
\]
Indeed the loss is at most
\(\log(1+w+w^2)+(w+w^2)\log(1/w)\le(35/1156)(1+\log34)<E\).
Both terms being bounded increase on the indicated interval.

For \(Y(v)=\log P(v)-\log2+E\), (9) gives \(vY'(v)\le Y(v)\). Integrate the nonpositive derivative of \(Y(v)/v\), exponentiate, include the empty remainder by equality and take the trace limit. This yields
\[
                K_{m+1}\le P_3^r\exp(h(E-\log2)).
\]
No logarithm of a limiting zero cost is taken. By (7), Bernoulli's inequality \(1+9h/8\le r^{9/8}\), and \(r\log r\le h+h^2/2\) (integrate \(\log(1+h)\le h\)),
\[
 K_{m+1}\le K_m^r
 \exp\!\left(h\left[E-\log 2+\frac{27}{8}(1+1/256)\right]\right)
 \le 17^h K_m^r.                                                       \tag{10}
\]
For an exact check of the tight constant,
\[
 E+\frac{27}{8}(1+1/256)<35263/10000<\log34<353/100.
\]
The last two bounds follow by adding five times the series for \(\log 2\) and once that for \(\log(17/16)\). For \(z=1/3,1/33\), respectively, sum \(2\sum_{j=0}^{9}z^{2j+1}/(2j+1)\) and bound the positive remainder by \(2z^{21}/(21(1-z^2))\), from the integrated geometric series. Thus \(17K_{m+1}\le(17K_m)^{(m+1)/m}\). Since \(17K_m\le17/18<1\), the hypotheses persist. The exponents telescope, proving (1).

### The original returning family

Here (2) is a conditional paper statement. Fix all of the following.

1. The original Wilson family, extraction order and table in R48 with `C.Makes`, `order.Ordered`, `Symmetric` and `Smooth`, including the joint source and reflected estimates. Take the R30 chamber and resolution with its output, received ensemble tables, `Basic`, smoothness, homogeneity, selected phase, `Attachment` and `FieldCore` in the same reconstruction.
2. Assume the mesh denominator \(M\) and physical period \(P_{\rm phys}\) tend to infinity along that order, with native side \(N=P_{\rm phys}M\) eventually even.
3. Suppose that frequently on this very order \(\beta\ge0\) and \(K_{LM}\le d\) for a fixed \(L,d\) as in the result.
4. Take \(L\) a positive integer, \(0<d\le1/18\), and \(u<L^{-1}\log(1/(17d))\).

The auxiliary rectangles at each regulator use that regulator's coupling, without retuning. A sufficient nested version is frequency in the **returned** volumes followed by eventual validity in the mesh at each such volume, as in O10 with the cost threshold replaced. No assertion of persistence under further arbitrary subsequences is needed.

Here is the exact identification of the nested premise. In R56, `shortCost_eq` gives twice the log of the short rectangle minus the log of the doubled cube. The positive lengths in `shortBox` are unchanged by the maximum with one in `natDims`. The definitions of `logBox` and `realBox` therefore give \(K_{LM}\) on each axis by permutation. Replace the constant in the *predicate*, since the compiled O10 statement uses \(1/45\). If eventual failure on the returned product filter held, its pullback to the iterated filter would fail the bound eventually in mesh for every sufficiently late returned volume. A frequent volume with eventual mesh success contradicts this. The two nested eventual statements may be intersected at that same volume.

Set \(m=LM,\ n=N/2,\ q=17d,\ z=q^{n/m}\). Eventually \(n\ge m\ge128\). At a good regulator (1) gives on the **native** spatial slice
\[
 \frac{Z(n,N,N,N)^2}{Z(N,N,N,N)}-1
 =e^{K_n}-1\le \frac{K_n}{1-K_n}
 \le \frac{18}{289}z<\frac34 z.                                       \tag{11}
\]
Here \(z\to0\) since \(n/m=P_{\rm phys}/(2L)\to\infty\). The real integral for the numerator at length \(n\) is R56's `native_axis` with the underlying box constant \(N\) and that axis updated to \(n\). Its proof uses `box_axis` and `box_real`. R55's `uniform_graph` on those transverse lengths identifies the graph partition with `stripPartition`, and `original_cube` identifies the denominator. R37 therefore gives, eventually on the sampled native matrix \(T\) at this fixed regulator,
\[
                 \operatorname{Re}\frac{(\operatorname{Tr} T^n)^2}
                 {\operatorname{Tr} T^N}<1+3z/4.
\] In R37 and R43 the parameter named `n` denotes our **full** native side \(N\), while the exponent in `strip_half_ratio` is our \(n=N/2\). The convergence of the full trace to a strictly positive partition ensures the sampled matrix is eventually nonzero. Use `strip_sample_positive` and `normalized_top_basis` as in R43 to obtain the unitary diagonalization, positive maximum and a top index. The normalization by that maximum cancels in the half ratio because \(2n=N\). Normalize its eigenvalues to \(w_a\in[0,1]\), with one maximal index \(o\), and set \(S_t=\sum_{a\ne o}w_a^t\). Then
\[
 S_n\le\frac{(1+S_n)^2}{1+S_{2n}}-1<3z/4,\quad
 w_a^m\le q\ (a\ne o),\qquad S_N\le S_n^2<9z^2/16.                    \tag{12}
\]
This is the replacement for the margin and tail conclusions of R43's dyadic `wilson_sample_margin`. The finite definition `oddsTail w o N` sums exactly \(w_a^N\) over the indices other than \(o\), so it equals \(S_N\). The middle inequality raises \(w_a^n<z\) to \(m/n>0\). No divisibility of \(n\) by \(m\) is required.

Here are the changes to R48's row argument explicitly. For any finite source list fix the joint choices, widths and reflected controls before choosing the error \(0<\varepsilon\le1\). Intersect the frequent premise with the eventual source controls, period room, side conditions and \(9z^2/16\le\varepsilon\). The period room is seed-independent, following from growth of the physical periods on the order. At one such regulator choose a **single** quadrature fine enough for both shifts of every test and (11) on the sampled matrix. In the construction of the row use \(t=LM\), weight bound \(q\) from (12), and the same two reflected estimates with multiplier \(S_N\le\varepsilon\). Their half-period identities use just \(2(N/2)=N\). The constants \(B,J\) are fixed by the joint source choices as before. This produces the generic R48 source rows for \(q\), without asserting its special dyadic predicate. The row limit and finite-support identities give the centered source-heat inequality at shift \(2L\) with multiplier \(q^2\). R30 gives (2) since \(0<q<1\) and \(q<\exp(-Lu)\).

In a formal development (12) would replace the dyadic matrix lemma, the new frequent hypothesis would replace the special rectangle predicate, and the selected-row, finite-support and boundary wrappers would need parameter \(q\) instead of their hard-coded \(44/45\). The underlying row limit and source-integral theorem already take this parameter. Nothing in the paper argument changes a compiled signature.

### Source checks

All paths here are relative to the plan's ledger/evidence directory. The paper argument uses the following inspected statements and definitions. To inspect any one at the author revision, use the indicated range with the command below, from the plan folder.

```sh
sed -n '82,96p' ledger/evidence/YM-R54/GraphTrace.lean
```

- YM-R54/GraphTrace.lean, lines 82–96, and YM-R55/AxisEnergy.lean, lines 68–78, give the sampled matrix, positivity, trace limits and axis identification.
- YM-R55/AxisOriginal.lean, lines 26–41, and YM-R37/Rectangular.lean, lines 47–61, connect the uniform transverse graph and the native strip matrix.
- YM-R48/SelectedRows.lean, lines 37–105, identifies the places using period shape, margin and tail. YM-R48/Rows.lean, lines 12–32, gives the adjustable parameter of the row and the exact limiting inequality.
- YM-R48/RectangleBand.lean, lines 31–41 and 56–67, and YM-R30/SmearedBand.lean, lines 15–26, give the last two interfaces. YM-O10/SeedForms.lean, lines 19–25, records the original nested quantifiers.
- YM-R37/Rectangular.lean, lines 63–70, YM-R43/WilsonMargin.lean, lines 16–61, and YM-R43/FiniteMargin.lean, lines 11–15, identify the fields to keep in the matrix argument. YM-R46/NativeError.lean, lines 25–32 and 42–51, uses the same full-side tail in each reflected bound.
- YM-R56/BoxRules.lean, lines 49–52 and 151–156, YM-R56/WilsonRecursion.lean, lines 10–16 and 32–44, and YM-O10/SeedForms.lean, lines 37–47, identify the unmodified cost and the pullback of the nested premise.

## Not done / not checked

The new estimates have not been compiled in Lean. The proof establishes neither the cost premise in the ultraviolet limit nor a quantitative nontrivial field, continuum uniqueness or the Clay assertion. A single finite measurement cannot supply or rule out the frequent physical bound. In particular (1) does not start at a six-site short side.
