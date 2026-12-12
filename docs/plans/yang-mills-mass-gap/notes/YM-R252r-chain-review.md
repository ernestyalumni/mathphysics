# YM-R252r | Open-chain comparison and frustrated-block event rates

## Result

Both independent readings support the open-chain variance and logarithmic Sobolev estimates of YM-R252. The length independence uses the specific bond and a comparison of **two** costs at each cut. The entropy application leaves an exterior variational bound. The second pair of readings verifies the conditional and unconditioned estimates of YM-R253. In particular the cost of a favorable local trial enters the lower probability rate with a minus sign.

## Labels

**conjectured**. Four paper readings and Codex checks of 6282bcba and 8253e334, including the clarifications at cac0a6f0 and 403f145f. The cited tilt, conditional block and plaquette inputs are separate. No numerical or formal validation.

## Evidence

SHA-256 digests identify the public mathematical packet and each reply.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R252 | Kimi K3.1 Pro | f554fbd78b1ff45c117f6e80ffcb64fd7e9cd3ab5fcfb9e720b9709f82b3d11c | adc0b42a6dc92b8a723a09d38a78876a2547e8a536a9dfab6c8febae0ca165d9 |
| R252 | Opus 5.5 | f554fbd78b1ff45c117f6e80ffcb64fd7e9cd3ab5fcfb9e720b9709f82b3d11c | 151175cd5846612a46301f04c4d1988e3db9dce0789957cc0347e97b50be3873 |
| R253 | Kimi K3.1 Pro | f5c8cd2385d3d1aa5f0b82315d05cc029a6c0eab53a0d710cd2b5e5075a9ce65 | 211d18820bb46b4cb18dc610fe0578a19f11c747651c346460e4f49d683b97ca |
| R253 | Opus 5.5 | f5c8cd2385d3d1aa5f0b82315d05cc029a6c0eab53a0d710cd2b5e5075a9ce65 | 48c14d4abdf68d8b1ca6782500f9bd936a735c3d3e201acec2d79ad09db2b178 |

### 1. Bond, inverse density and maximal correlation

In YM-R252 (3), the \(b\) coefficient cancels when \(2p+2q+s=2a+2d+w\). For \(|a+d|\le1\) the proposed unit-ball witnesses give exactly eight in the scalar upper bound. In the other case \(|a+d|=1+h\), the choices give \(2a-q-s=2(n-d)+h(n-w)/2\) and \(|a-n|=|d-n|=\sqrt{1-h}\). Substituting bounds the sum by \(8\sqrt{1-h}+4h\le8\). The five denominator powers before taking the square root of the exponential comparison cost \(c^{-5/2}(1+6t)^{15/4}\) by the cap estimate. This checks (4), including coincident vectors. The two one-variable log oscillations separately give the rough ratio \(e^{4t}\).

In the four-variable integral of Section 2, the negative part of the one-pair product \(fg\) is at most \((f-g)^2/4\). Its cost is at most \(e^{4t}Z(1-r)/2\). Applying (4) to the other estimate and using Cauchy–Schwarz on the two crossed pairs gives \(2KZ(1-r)\). Adding \((1-r)R_{xy}\) costs at most \(e^{4t}(1-r)\). The result \(R\le(7K/2)(1-\rho)\) is uniform over both one-sided boundary laws. A bound on each quantity separately could lose a second exponential factor.

### 2. Conditioning and uniformity in length

For a sweep between two independent chains each cut configuration has the two original half-marginals in product. Its likelihood ratio relative to the full law is exactly the inverse edge ratio. Telescoping the single updates with weights \(R_{i-1}+R_i\) costs \(2(1+\sum R_i)\) after the two-copy variance factor. On the other hand the centered conditional expectation operators compose. Each end row or column has second norm at most \(e^{2t}\), and the interior operator product is bounded by \(\exp(-\sum_{\rm int}R_i/D)\). Restoring the omitted two edges gives (7), valid from distance two.

An interval conditioned on its exterior may have different ratios. Starting from that conditional law, cut off end stretches of conditional weight at least \(B\). If they fit, (7) puts each endpoint likelihood, averaged given the middle, within a factor \(1\pm1/100\) of its mean. The factors multiply by the Markov property. The normalized middle likelihood ratios in both directions are bounded by \((101/99)^2\). Each edge inverse therefore differs by at most \((101/99)^6<2\), using two single-site and one pair marginal. The two removed portions together cost at most \(2(B+e^{4t})\), proving (8) even in the case where they do not fit.

The intervals between retained blocks have at most three blocks each, with conditional weight at most \(11B\). Thus the sweep and variance tensorization give \(24B\). On the retained odd-block chain each intervening full block gives the near-product ratio. A change of one alternating coordinate affects at most two opposite conditionals, each by total variation at most \((101/99)^2-1<1/16\). Alternating expectations therefore contract the maximum coordinate oscillation by \(1/8\) per step. On bounded centered functions the iterates of the positive self-adjoint two-step operator have second norm at most \(C_f 64^{-k}\). The spectral theorem, or the successive squaring argument, gives operator norm at most \(1/64\) by density. Empty sides are trivial. The two conditional variances sum to at least \(7/8\) of the original variance, giving (2) since \(48\cdot8/7<64\).

### 3. Entropy and the return to the full field

The entropy split is an identity even when the two conditioning sets omit intermediate sites. For normalized \(f\) and \(r=\int(f-1)^2\) the moderate portion of its error is at most \(17r\). The portion with either conditional density above four is bounded by \((6\log D_1+8/e)r\) using the product density bound. Since \(r\le2{\rm Var}\,f\), this yields \(40+12\log D_1\). Under the two-sided bound with error \(\delta\) the vanishing marginal integrals of \(z-1\) give \(4\delta r\). The sphere estimate uses the Ricci tensor \(2I\), the log density slope at most \(6t\) and oscillation at most \(12t\). The defective coefficient \(18t^2+12t\) becomes \(144t^2+96t+22\) after recentering and Poincaré. This step concerns the smooth Wilson conditional class, even though (2) is more general.

The midpoint recursion costs only \(\lceil\log_2 N_0\rceil\) levels. Above this length the children have length at most \(3n/4\), the probability of double charging is at most \(10s_n\), and the additive charge is at most \(8Cs_n\). The backward geometric sum of the \(s_n\) is less than \(1/32\). The product of the multiplicative costs is below two, and the final bound \(2(L_0+C)\) covers the additive ones. No length dependence remains. Restoring the selected spins uses at most two center occurrences per spin and six per center. With spin Poincaré \(1/3\) and tilt covariance at most \(I/4\) this gives the variance factor \(1+t^2\), and the bounded score estimate gives the entropy factor \(1+16t^2\).

For (16), the two score estimates come from boundedness plus Poincaré, and the exponential moment of a Lipschitz score plus entropy. The first costs \(16C_b\cdot3f_b\), the second \(36\Lambda_b^2\), before the common link factor. Since \(\Lambda_b\ge2C_b\), both branches are covered by \(8\Lambda_b\min(3f_b,36\Lambda_b)\). Division by \(2\sqrt g\) and reserving half of the block energy give (16). The remaining half absorbs (17) at \(\theta\ge2\max\Lambda_b\).

The Opus report requested a direct check of the restart. The inequality above applies to every full-field ensemble of the stated class. The optimizer, its bound \(tQ_w\bar D_\mu/\alpha^2\) with \(Q_w<16\), and the actual-label projection are all on the original ring and unchanged. With \(\theta=\alpha^2/(32t)\) the energy charges at most \(\bar D_\mu/2\). Thus the restart uses the same factor \(2(1-q)\) on the new marginal cost. The earlier \(\alpha\ge2800t\) requirement sufficed for seven-link log oscillation and holds eventually on the list in any case. No finite uniform upper bound for the new cost follows from the restart alone.

### 4. Signed caps, the unconditioned trial and moment direction

In YM-R253, the four sets of five marks from \(A,B\) give eight shared sides and twelve unshared marks. The two far \(C\) marks complete the 22. All 30 noncenter routes contain one of these marks, and no center route contains one. Parallel marks in a family do not differ by a transverse unit step. Opposite signs along the selected direction occupy different segments. The \(A,B\) families are separated by their \(\mu\) levels and the far \(C\) marks by their \(\lambda\) levels. Periods at least eight avoid extra incidences, so there are 132 distinct touched faces.

The common sign flip gives average price 132 at paired cap points and preserves the saturation. For the raw ordered event, the canceling shared pairs have mean zero and the two far transports have mean of norm one. After the uniform permutations the remaining twelve marks have mean norm \(1/3\) each by orthogonality. This gives price at most \(132+6(2+12/3)=168\) in expectation. The cap probabilities cost a fixed factor and Jensen gives **lower** probability bounds under every frozen-link choice.

For the cheaper trial use only 20 marks and the seven internal links. Of 120 marked faces, 28 are in the block, leaving 92 outside. The 36 block faces include eight without a mark, initially flat. At identity internal links the block price is 30. Minimization replaces it by \(36-6\sqrt2\). The total becomes \(126-6\sqrt2-6|b^0_{C+}+b^0_{C-}|\). Orthogonal \(C\) targets give the cheaper stated choice. Local alignment of the frozen links is a measurable event by minimization over a compact gauge group. Flatness of the **whole local box** implies this frozen-link event by the ordered-path argument. The aligning gauge obtained from all links need not be a function of the frozen links. For the conditional lower bound one only uses existence of an aligning gauge separately at each frozen configuration. No probability of flatness of the full torus is required on growing boxes.

Conversely, on a radius-\(r\) saturated event the 36 face prices sum to at least \(36-6\sqrt2-6r\). The joint exponential moment gives the stated upper rate in the iterated limit. The inverse diagonal uses \(C_b\min(108,36C_b)\), which grows linearly in a large \(C_b\). Hence a lower bound on the optimal conditional coefficient gives the lower rate \(p d_*-S\). This conclusion is about the diagonal upper bound for \(W^{-1}\), so it gives no lower bound on \(W^{-1}\) by itself.

## Not done / not checked

GAP: The uniform chain estimate assumes an open nearest-neighbor system of the prescribed type. It does not cover a general connected set of centers. The marginal entropy estimate, sharp local trial price and true physical mass gap remain open.

## Resume here

Test explicit packings against the one-shared-spin geometry, including their cycles, and check large inverse coefficients against actual score derivatives before transferring a diagonal obstruction to a matrix.
