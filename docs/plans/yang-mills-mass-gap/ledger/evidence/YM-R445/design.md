# YM-R445. Directed full-spin purity from the exact two-site SU(2) moments

## Scope and pinned inputs

Use the collapsed spatial \((1,1,2)\) geometry of R419, with two distinct z bonds and all six indexed magnetic faces. Use the exact Gram, first, and second magnetic matrices reproduced by R441 at 3755f251. The matrix records are sealed, SHA-256 699a068f4834a5b2d6c8cd08d52febeacd2d4d94096492b45a4645a30ec324b5. This packet supplies a directed finite anisotropic enclosure to the separately assigned R420 contraction. It does not take ownership of R420 or infer the periodic physical seed from a collapsed box.

Set \(T=D^{1/2}W D^{1/2}\), \(W=e^{sM}\), \(M=\frac12\sum_{\rm faces}\operatorname{Tr}U_p\), with all spins in the original transfer. The temporal normalized Wilson eigenvalues are \(a_i(t)=I_{i+1}(t)/I_1(t)\) for twice-spin i. The same retained projection P as R441 keeps \(i\le1\) on each link. Let Q=1-P and use the blocks \(B=PTP,\ E=QTQ,\ C=QTP\). The aim is to enclose \(\Pi=\operatorname{Tr}T^4/(\operatorname{Tr}T^2)^2\) for the registered t,s below. Use exact rational arithmetic with outward approximations of elementary special functions.

## Low-spin magnetic and electric comparisons

With \(G=C^{(0)}\), form \(W_2=G+s C^{(1)}+(s^2/2)C^{(2)}\) as a bilinear matrix in the R441 nonorthogonal basis. It represents \(P(1+sM+(sM)^2/2)P\), positive since \(1+x+x^2/2\ge1/2\). The Taylor remainder for \(PWP\) in the true Hilbert space has operator norm at most
\[
               \delta_3=e^{6|s|}(6|s|)^3/6 .
\]
Thus \(PWP\) is between \((1-2\delta_3)W_2\) and \((1+2\delta_3)W_2\) in quadratic form, with the obvious bilinear interpretation. Require \(2\delta_3<1\) on all registered inputs.

The retained electric diagonal \(D_0(a)\) has entries \(a^{|S|}\), \(a=a_1(t)\), for support S. Its eigenvalues commute with G. Compute traces of powers 2 and 4 by the similar coordinate matrix \(D_0(a)G^{-1}W_2\). For endpoints \(a_-,a_+\), ordered trace moments are monotone in a by conjugating D with the positive square root of the magnetic polynomial on the retained Hilbert space. Multiply their bounds by \((1\mp2\delta_3)^n\). No squaring of a general operator inequality is assumed.

The exact omitted magnetic second moment is the nonnegative bilinear operator \(C^{(2)}-C^{(1)}G^{-1}C^{(1)}\). Its coordinate representative is \(L=G^{-1}C^{(2)}-(G^{-1}C^{(1)})^2\). When evaluating \(\operatorname{Tr}(D_0(a)L)\), group diagonal entries by support weight. Each resulting coefficient is nonnegative: it is the trace of a compression of a positive operator to an electric support subspace. For real s,
\[
 \|C\|_{\rm HS}^2\le
 a_2^+ \Big(
    |s|\sqrt{\operatorname{Tr}(D_0(a_+)L)}
      +\delta_2\sqrt{\operatorname{Tr}D_0(a_+)}
       \Big)^2,\quad
          \delta_2=e^{6|s|}(6|s|)^2/2.                          \tag{1}
\]
This follows from \(Q W P=s\,QMP+Q(W-I-sM)P\), the Hilbert–Schmidt triangle inequality and \(\|D_{\rm hi}\|\le a_2^+\). Only local positivity and the actual omitted magnetic variance are used. Use rigorous upper square roots. Also \(\|B\|\le b=e^{6|s|}\) and \(\|E\|\le e_*=e^{6|s|}a_2^+\).

## Full electric tail and all-spin purity

For retained electric cap K, label the z bonds \(b,c\). At site i with self-loop labels \(h,k\), use
\[
 m(h,k;b,c)=\sum_{u=0,2,\ldots,2h}\sum_{v=0,2,\ldots,2k}
                  \sum_{w=|b-c|,|b-c|+2,\ldots,b+c} N_{uv}^w ,
\]
where \(N_{uv}^w\) is one for the triangle and parity rule and zero otherwise. The electric trace is exactly
\[
    Z_{D,n}^{(K)}=\sum_{b,c\le K}a_b^n a_c^n
            \left(\sum_{h,k\le K}a_h^n a_k^n m(h,k;b,c)\right)^2 .
\]
Use K=1 to check the independent R419 retained polynomials, and K=8 plus the tagged-link tail. The positive other edge factors in the physical Haar trace are conjugacy averages of a positive convolution kernel, including on self-loops, where the two endpoint group variables coincide. Therefore the trace weight lost by cap K is at most \(6\sum_{i>K}(i+1)^2 a_i^n\) times the exact untruncated electric trace. The bound \(a_i\le(t/2)^i/(i+1)!\) follows term-by-term from the positive Bessel series. Sum the factorial tail with a rational geometric bound. Subtract the independently bounded \(Z_{D,n}^{(1)}\) from the all-spin bounds to enclose the Q electric trace. Since \(e^{-6|s|}D_{\rm hi}\preceq E\preceq e^{6|s|}D_{\rm hi}\), scale these endpoints by \(e^{\mp6n|s|}\) for bounds on moment n of E.

From the two-by-two block operator,
\[
 Z_2=\operatorname{Tr}B^2+\operatorname{Tr}E^2+2\|C\|_{\rm HS}^2 .
\]
Squaring \(T^2\) gives
\[
\begin{aligned}
 Z_4&=\operatorname{Tr}(B^2+C^*C)^2
      +\operatorname{Tr}(E^2+CC^*)^2+2\|CB+EC\|_{\rm HS}^2,\\
 0&\le Z_4-\operatorname{Tr}B^4-\operatorname{Tr}E^4\\
   &\le 2\ell^2+2[b^2+e_*^2+(b+e_*)^2]\ell ,
                   \qquad \ell\ge\|C\|_{\rm HS}^2.
\end{aligned}
\]
Use these comparisons and independent lower/upper endpoints for \(Z_2,Z_4\). Divide as \(Z_4^-/ (Z_2^+)^2\) and \(Z_4^+/(Z_2^-)^2\), intersect with [0,1]. Compute threshold intervals for \(e^{-1/45}\) and \(e^{-1/80}\) before comparing. If a lower endpoint exceeds a threshold's upper endpoint, the fixture passes that threshold; if an upper endpoint is strictly below its lower endpoint, it excludes it. Otherwise report interval unresolved.

## Grid, controls and predictions

Use temporal t in \(\{3/20,9/50,6/25,2.3898\}\), spatial s in \(\{0,1/500,1/200,1/100\}\), n=2,4. Check seals and symmetry in all eight sectors before entry. At s=0 the off-block term is identically zero and the direct all-spin electric interval must enclose the same pure electric trace as the block method. For the magnetic variance recheck each electric degree total nonnegative and at least one strictly positive. Validate independent rational matrix trace oracles on a small hand matrix with nonzero leakage. Include a comparison in which keeping only B gives a different purity from the successful full interval.

Predict that at \(0\le s\le1/200\), temporal \(3/20\) passes both thresholds, \(9/50\) passes \(1/45\) and excludes \(1/80\), and \(6/25\) and 2.3898 exclude both. The \(s=1/100\) verdict is an observed result. These are prespecified finite statements subject to directed accuracy. If a comparison fails or the prediction is wrong, preserve the result and explain which. Do not treat these fixture thresholds as evidence about the \(n\times(2n)^3\) Wilson sequence.

Two independent reducers are required before measurement, with frozen input digest, design, code and interval scale. Use one low-priority CPU per reader, at most 15 minutes and less than 1 GiB. Release upon completion. No GPU is required.

## Output schema

For each ordered t token 0.15, 0.18, 0.24 and 2.3898, and each s token 0, 0.002, 0.005 and 0.01, emit TRACE as the lowercase string trace, followed by t, s, 2 and the directed lower and upper decimals. Emit the same token sequence for 4, then a row beginning purity followed by t, s, directed lower and upper decimals and the two outcomes for 1/45 and 1/80. Write 12 decimal digits after the point, with outward rounding. Use the lowercase outcomes pass, exclude, unresolved computed using the exact internal bounds. Output is whitespace-delimited without a header. Independent interval endpoints may differ if both are directed and agree to the reported precision or are independently explained; require a genuine exact arithmetic comparison of the central Gram and magnetic input, and document precision-dependent threshold checks. Unit controls and timing diagnostics go to stderr.
