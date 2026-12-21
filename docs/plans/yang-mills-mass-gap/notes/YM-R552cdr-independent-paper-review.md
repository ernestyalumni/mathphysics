# Independent review of the two-arc signed trace

**Accept the conditional equivalence (2), finite error bound (7), and unmarked control** at CD pin 2bcfd1663633832812796142ae5a69db28a0468c. Clarify the scope of the final sentence at line 434 as detailed below. The pinned paper has six numbered sections. This review covers §§4–6, equation (7), and the actual-law comparisons in §§1–3 on which §4 depends. The signed Wilson estimate remains **inconclusive**. This is a same-family paper audit and supplies no cross-family signoff.

## Which law is being tested

**Accept, lines 26–149.** At fixed endpoints, reversing the second three-leg arc gives the same positive measure \(J\) on its two middle fields as the forward arc, by self-adjointness and reversed durations. The unnormalized six-leg integrand therefore uses two independent copies conditional on the pins. Its integrated signed differences give \(Zq_J\), with the factor of two on the covariance and coefficient \(-\rho\) on each variance. Its pin density is \(Z^2/S(2t)\) in diagonal reference. Integrating out the complementary arc on the issued ring gives instead \(ZH/S(P)\). The comparison uses the same fine couplings and geometry; it makes no identification of the two normalized laws.

For \(I=\int ZL\), Cauchy–Schwarz gives \((\int HL)^2\le S(2d)\int L^2\le2S(2d)I\). BY's lower estimate then gives exactly (4). In the opposite direction use \(\int HL\le 2S(P)\bar e\). BT's common-space extraction applies to both durations because \(2t\) and \(2d\) have limits strictly above the cap time. Strong kernel convergence in \(L^2\) gives \(L^1\) convergence of the two products. Their limiting common active class squares imply \(Z_{\rm lim}^2\,d\xi^2\ll Z_{\rm lim}H_{\rm lim}\,d\xi^2\). Truncating the limiting density ratio works even for the moving functions \(L/Z\), bounded by two. This proves \(I\to0\) whenever the actual mean defect vanishes. Strict positivity at each finite cutoff alone would not give that conclusion.

**Accept the test choice and limit order, lines 151–255.** On each pin rectangle choose a maximizing pair of inner cell tests for the compressed array. Switching between the full and compressed objectives costs at most \(16\eta\) for the optimum and \(16\eta\) for the selected pair. The cell-mean step uses conditional independence inside the two labels after replacing the middle kernel. On \(Z\le M\) pay the integral of the resulting error once. On \(Z>M\) use the pointwise \(5Z\) difference bound. Only the true signed integrals of the separate rectangles are summed with a factor \(m_W^2\). Each rectangle is admissible in (1), even though different rectangles select different tests. The physical criterion demands one common \(\rho<1/2\). At each position of each sufficiently late fixed period, fix the tail tolerance and \(M\), then the approximation accuracy and a bounded cell count, **before** taking the cutoff limit. In the wider window the shell estimate for \(Z=k_t\) uses \(t-2\tau_N/3\) with positive limiting margin; BZ's clipped condition is still required for the middle approximation. Neither a sign at one regulator nor a defect tending to zero only along the outer periods suffices.

## The sixth-trace error

**Accept, lines 257–353.** For \(K=K_l\), \(Q=Q_0\), \(Q^\perp=1-Q\),
\[
\|K-QKQ\|_6\le2\|Q^\perp K\|_6,\qquad
\|Q^\perp K\|_6^6={\rm Tr}[(Q^\perp K^2 Q^\perp)^3].
\]
Pinching \(K^2\) in Schatten norm three bounds the sum of the two diagonal cube traces by \({\rm Tr}\,K^6\). The other diagonal block is \((QKQ)^2+QKQ^\perp KQ\); eigenvalue monotonicity bounds its cube trace from below by \({\rm Tr}\,G_l^6\). This checks both the sign and constant in the stated remainder. The absolute coefficients in the signed integrand sum to \(4+4\rho\). Telescoping six factors with contraction multipliers and using trace Hölder charges each of \(a,b,c\) twice, giving precisely (7). Keep \(S(2t)\) in the denominator for every term, including the compressed observable. The finite-grid bound multiplies the mesh error by the actual compressed mass relative to that denominator.

Disjoint positive basis supports give independent draws with densities equal to the squared basis functions conditioned on the full label tuple, including repeated labels. Replacing \(f,g\) by their label means preserves cross products and decreases the two negative variance costs; pin weights can be optimized at indicator vertices. Every maximizing set of label choices lifts to bounded slice tests. This justifies taking a difference of suprema after the trace estimate. For the bounded-cardinality existence assertion each leg satisfies \(4l>\tau_N\) with a strict limiting margin, so BY's low-energy partition can approximate all three legs in Schatten four and hence six. A small Schatten error controls the difference of the two sixth norms; their uniform boundedness then controls the sixth-trace deficit. No computable small Wilson list or sign follows from its existence.

## The pin indicators

**Accept the unmarked calculation, lines 355–405.** Expanding and symmetrizing the lag-zero minus lag-two terms gives \(x^6+y^6-x^2y^4-x^4y^2\); the lag-one minus lag-three terms give \(x^5y+xy^5-2x^3y^3\). Factoring gives the two displayed weights. The inequality \(2xy\le x^2+y^2\) gives the half bound for equal spacings. In the biased bit the unmarked ratio is \(2/5\) and the conditional two-one-pin ratio is \(34/57\), with equal variances by reflection. Both the original and comparison rings give these pins positive probability through the stated mesh refinement.

**Clarification to line 434.** The supplied choice \(\rho=9/20\) rules out dropping *both* indicators. One indicator already detects this particular violation. The stronger statement that either single endpoint can be insufficient also holds, using the same bit and \(\rho=49/100\). Here is an exact paper check. Write \(M=32P=\left(\begin{smallmatrix}31&1\\15&17\end{smallmatrix}\right)\), and keep \(x\) fixed with \(y\) unrestricted. Use the bit value as the inner test. After a common positive rescaling the three unnormalized moments are

| \(x\) | \(D_f^2\) | \(D_g^2\) | \(D_fD_g\) |
|---|---:|---:|---:|
| 0 | 155 | 183 | 62 |
| 1 | 85 | 57 | 34 |

For example the first entry in each row is the sum over \(u,v,y,v',u'\) of \((u-u')^2 M_{xu}M_{uv}M_{vy}M_{yv'}M_{v'u'}M_{u'x}\), divided by 368640. The other two columns replace that squared difference by \((v-v')^2\) and \((u-u')(v-v')\). Every bit test is affine in the bit value, so arbitrary pairs of tests can only attain correlation up to the third column divided by the geometric mean of the first two. Both ratios are below \(49/100\), since \(100^2 c^2<49^2 ab\) in each row \((a,b,c)\). The \(x\)-only signed test therefore passes on every pin subset, and reflection gives the same result for \(y\) alone. At both one pins \(34/57>49/100\), giving a positive two-pin witness. At the paper's \(9/20\), conditioning only on \(x=1\) already gives the balanced ratio \(2(34)/(85+57)=34/71>9/20\). This refinement is a control on which supremum is being tested.

**Unchecked.** No running Wilson upper bound on \(\Delta\), heat-cap estimate, numerical evaluation, or independent reconstruction of BS's native return argument. The conditional exclusion still depends on those upstream hypotheses. No measurements or kernel checks were run.
