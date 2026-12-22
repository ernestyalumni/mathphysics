# N41C0s norm allowances and N41F product simplex — independent paper review

**REVIEW accept** for N41C0s at `21be69458` and the product simplex verification design at `fb7bac1de`, under the stated finite-regulator hypotheses. This is an independent same-model-family paper check. No physical moment acquisition ran for this review.

## 1. N41C0s Hilbert-space and covariance estimates

- C0r (4) and (6) at `653b4491b` bound the squared \(L^2\) difference under the same true product \(g,Y\) laws and the pointwise shared-frame mean difference. The exact directed record at `8248a4b79` gives \(h<2078/10^6\), \(m<424/10^6\) for K=2. The independent rational comparison of its BTT_hi entry with \((2078/10^6)^2\) is also strict. The directed Htail_hi and mT_hi floors in units of \(10^{-9}\) are 2077777 and 423602. The inherited mean lower bound in N41 Section 7 is \(14/25\), given there from the N38h mean_lo entry. Thus \(M_K>0\) and \(M_K/M\le 1+m/L\).
- Under the actual central laws the common rotation is unitary. Its Haar projection commutes with the partial expectations. Each indicated ANOVA component is an orthogonal Hilbert projection. In particular \(u\) uses \((1-E_g)E_Y\), whose difference norm is bounded by \(m\), since the initial pointwise \(E_Y\) difference has that bound and centering is an orthogonal contraction. The other four components use the full \(L^2\) difference \(h\). Dividing the triangle inequality by the true mean proves (1). Rearranging it with the positive margin \(L\sqrt{v_*}-t\) proves the sufficient test (2).
- For N41Q Section 2 at `5630aabf8`, the integral operator \(A\) has kernel the rotated unnormalized centered row. Its Hilbert–Schmidt squared norm is the integral of the squared kernel norm. The identity \(AA^*=M^2\bar Q\) follows directly by integrating over the *same* shared frame and rotation in the two copies. Thus \(\|A\|_{S_4}=M T^{1/4}\). The difference norm in \(S_4\) is at most its Hilbert–Schmidt norm, which is at most \(h\), using the unitarity and \(1-E_Y\). The Schatten-four triangle inequality and mean comparison give (5). Composing with P, or centering also in g and then composing with P, are contractions on the respective kernel Hilbert spaces and supply the claimed invariant and fluctuating variants. A positive signed grid replacement is not assumed, and its finite-coefficient error still needs its own charge.
- Independent abstract control: take a one-dimensional centered output subspace and a single rank-one response operator \(A_K\) with a same-direction perturbation \(A-A_K\). Then the Schatten-four triangle inequality is equality, and both Schatten norms of the perturbation equal its single singular value. The fourth root of the covariance's squared HS norm is the appropriate quantity even at rank one. Squaring or taking a fourth root later than this comparison would lose the stated control.

## 2. Exact rational endpoint checks

Use the integer unit \(D=10^6\), \(L_D=560000\), \(m_D=424\), \(h_D=2078\). For each listed finite threshold \(v_{K,D}\), root ceiling \(c_D\), and full target \(v_{*,D}\), check

    c_D^2 − D v_{K,D} >= 0
    v_{*,D}(L_D D)^2 − D[(L_D+m_D)c_D+t_D D]^2 > 0.

All ten comparisons in the two tables pass. The second margin is strictly positive in every row (the smallest is 6829892960000000000000000). The first margin vanishes only for the two exact decimal roots .2 and .3.

For a color pair with invariant cap a and total cap b, convexity on \(0\le x\le a\le b\) gives the maximum at \(x=0\) or \(x=a\). The two endpoint numerator margins for the squared proposed amplitude c are \(3c_D^2-b_D^2\) and \(3c_D^2-3a_D^2-(b_D-a_D)^2\). Direct integer comparisons give

| a | b | c | First margin | Second margin |
|---|---|---|---:|---:|
| .032 | .042 | .033 | 1503000000 | 95000000 |
| .027 | .224 | .130 | 524000000 | 9704000000 |
| .0467 | .0924 | .0537 | 113310000 | 19910000 |
| .0722 | .2239 | .1294 | 101870000 | 11581670000 |

This proves the Cauchy bounds for unequal corners without independently maximizing total and invariant coordinates. The axis squared margins are 41000000 and 34000000 for the first table, 42440000 and 2060000 for the second, after clearing \(10^{12}\). The joined bounds (3) and (4) give respective exact integer margins

    14·939000² − 100·(2·220000² + 163000²) = 7194000000 > 0
    5·949500² − 24·(2·276600² + 183100²) = 30773730000 > 0.

The actual-return diameter relation from N38k `e8fd6adad`, (5)–(6), is \(q\ge e/(1-3e+e^2)\). At \(e=.14,q=.24\) the cleared comparison margin is \(3904/10^6>0\). At \(e=5/24,q=1/2\) it is \(1/1152>0\). Both strict sufficient implications are established on the stated geometry *if* the cap-two inequalities are separately certified for the exact finite physical moments. The old failed cap-one \(u\) target remains failed.

## 3. Product simplex chart verification

The D0d signed chart source at `94a89b22c`, signed_chart_polynomial and chart_data, confirms the signed tests use raw second moments and squares of the mean. A mean of separately bounded degree K, and raw second moments of separately bounded degree 2K, give separate degree 2K in the signed expressions. Clearing the positive stereographic denominators to power 2K leaves total degree at most 4K in each group of dimensions 1,2,3. The increasing coordinate-order simplices cover each normalized box with disjoint interiors, so there are twelve initial product simplices. Existing chart orientation boundaries are included.

The simplex Bernstein monomial coefficient follows from the multinomial factorial moment. Its denominator divides \(m!\) for degree at most m. The product basis count \((m+1)\binom{m+2}{2}\binom{m+3}{3}\) gives 2625, 66825, and 538265 at K=1,2,3. The comparison with tensor-product coordinate boxes is a per-root memory comparison.

For a midpoint split of vertices i and j, all other barycentric coordinates and \(\lambda_i+\lambda_j\) are unchanged. At fixed other exponents and with \(n=k_i+k_j\), the multinomial coefficient factors into a common other-index coefficient and the ordinary degree-n binomial coefficient of this pair. The split acts exactly by the univariate midpoint de Casteljau rule along that line. A common scale \(2^m\) clears every one of the line transforms since \(n\le m\). Direct affine reconstruction of a product leaf and recomputation of its coefficients is an independent replay strategy. A single negative lower Bernstein coefficient is not a failure witness. A rational point with negative companion upper signed value and complete domain accounting are required as proposed.

One condition to retain in a higher-degree signed implementation is the directed positivity of the lower mean before using monotonic squaring of \(M\pm\varepsilon\), or a valid direct enclosure of the squared interval. Also retain each exact physical coefficient error, omitted-rim charge and the actual chart domains. None of these is supplied by the simplex basis change. The proposed degree and memory reduction is correct, independent of whether the cap-two signed targets pass or whether the higher-degree contraction is feasible.
