# YM-R194r | Review of the neutral records and the original-period twist

## Result

For the finite fundamental \(SU(2)\) Wilson field, YM-R194 (13) bounds the strip cost by twice the information between independently sampled entries of the two neutral tables, \(6\log(2)(1-r_1)\), and twice the sum of the one-sided screening errors. The sampled indices are hidden and \(r_1\) uses a single temporal twist at the original period. The proof of the separate conditional-sign estimate (5) needs an explicit normalization of the collar path weights. With that normalization its displayed bound holds. Both physical upper bounds required by (13) remain open.

## Labels

**conjectured**. Independent paper check of the finite comparisons and the stated uses of earlier results. This review uses the one-string screening guarantees of YM-R186, YM-R188 and YM-R191.

## Evidence

### 1. The amplitude and the group entropy

Let \(T\) be the projected transfer divided by its largest eigenvalue and \(Q=T^{m/2}/\sqrt{S(m)}\). The density at opposite slices is the pointwise square of its nonnegative kernel. The fourth operator moment is \(S(2m)/S(m)^2\). The marginal square roots are unit vectors. Jensen for the joint law followed by the operator norm inequality therefore gives \(K_m\le 2I(X,Y)\), where \(I\) denotes mutual information. At positive finite coupling the kernel is pointwise strictly positive and positive semidefinite as an operator. The same properties hold at zero coupling with a rank-one operator. These properties have different uses in the proof.

On an orbit of the eight seam changes normalize the amplitudes by \(\mathbb E_H q^2=1\). For \(c=(\mathbb E_Hq)^2\), the mean of \(1-c\) under the separately averaged law is \(p_{\rm ch}(m)\). This follows by projecting the amplitude onto the invariant sector before squaring its Hilbert–Schmidt norm. The relative entropy cost is the mean of \(\operatorname{Ent}_H(q^2)\). The lower bound follows from affinity and Jensen. The sharp upper constant for eight uniform points is \((4/3)\log 7\). For the two-value reduction the constant is \(\log((1-p)/p)/(1-2p)\) at the smaller mass \(p\). It is largest at \(p=1/8\). The two stationary maxima at ratios \(1\) and \((1-p)/p\) and the single sign change of the third derivative verify the scalar inequality. Sharpness pertains to the finite group inequality.

For any common choice of three independent seams, write \(\rho(h)=\mathbb E_k q_kq_{kh}\) and \(D=\sum_e |e|\widehat q(e)^2\). Positivity of the amplitudes gives \(\rho(h)\ge0\). Parseval, the bound of one half on odd-weight mass, and \(\sum_h\rho(h)=8c\) give respectively \(D\ge1-c\), \(D\ge2(1-c)-1/2\), and \(D\ge2-4c\). Multiplication by \(2\log 2\) gives the three chords of \(-\log c\) on the intervals cut at \(1/8,1/4,1/2,1\). Since \(2D=\sum_i(1-\rho(h_i))\), integration proves the direct transfer bound in (12). Its first line gives a separate entropy bound. Conditioning each binary coordinate on the other two and using \(\psi''(s)=(z-\operatorname{artanh}z)/z^3\le-1/3\) with the normalized weights \(M\) gives that bound.

### 2. One-sided screening and the signs

Given the first table and the second orbit, the first actual index is uniform. It can be replaced by a fresh index in this pair of variables. With this first sampled entry now an exterior observation for the second collar, the second replacement has the same justification. The two uses of screening concern the original one-string conditional laws. This proves (9) with independent hidden indices. A fixed index or a revealed pair of tables gives a different experiment.

Given both tables the two signs have joint probability \(p(xy)/8\). Parseval gives \(C_{\rm sign}=\mathbb E(8\sum_g p(g)^2-1)\). For (7) the same independent reconstruction kernel applies after each relabeling. The two successive one-string replacements cost at most \(\sqrt{\varepsilon_X}+\sqrt{\varepsilon_Y}\) in square-root density norm. Subtracting the mean over seam changes is an orthogonal projection. The centered amplitude variance for the slices equals \(p_{\rm ch}(m)\). For the records, Hölder gives \((\sum\sqrt p)^2/8\ge1/(8\sum p^2)\) at each table value. Jensen gives (7) with the averaged \(C_{\rm sign}\).

Write the raw transfer as \(\widetilde T=\lambda_0 T\). In Section 4 divide the ordinary path weight on **each** collar of length \(b\) by \(\lambda_0^b\). Integrating its interior then gives \(T^b\). With the two exterior factors \(T^d\) and \(m=2b+2d\), the total weight integrates to \(S(m)\). The terms in (6) with one trivial character cost at most \(2 S_{\rm ch}(d)\). The ordered distinct nontrivial pairs cost at most \(6 S_{\rm ch}(2d)\) by geometric means, or \((6/7) S_{\rm ch}(d)^2\) by products. Retaining the unscaled raw collar weights would multiply both sides of the intermediate integral comparison by \(\lambda_0^{2b}\). The final normalized (5) and its original denominator stand as written.

Given a table event of probability \(p>0\), restricting the invariant integral in (5) allows its conditional upper bound to grow by \(1/p\). Screening after arbitrary postselection would require another argument. The last paragraph of Section 6 has an additional fixed-geometry, small-coupling, almost-sure upper bound for the conditional coefficients, proved by domination on every invariant table event. That upper bound persists on such events. The lower bound there uses facing signs or the specified one-bit enlargement and an average over the tables. The ratio obstruction uses \(2d<m\) and \(t\downarrow0\) at fixed geometry.

### 3. Twist, scale and the use of measurements

In the full periodic integral \(r_i=\operatorname{Tr}(T^m U_{h_i})/S(m)\). The normalized spectral weight of all characters odd on seam \(i\) is \((1-r_i)/2\). A union bound on the three bits and spatial permutation symmetry give \(p_{\rm ch}(m)\le3(1-r_1)/2\). The twist, \(K_m=\log(\widetilde S(m)^2/\widetilde S(2m))\), and \(p_{\rm ch}(m)\) are invariant under a scalar change of the transfer. Here \(\widetilde S(j)=\operatorname{Tr}\widetilde T^j\). A mixed-period expression such as \(S_{\rm ch}(2d)/S(m)\) does require the conversion factor \(\lambda_0^{m-2d}\) when raw traces are used.

The converse in Section 8 uses results outside the screening argument. With \(v=m/3\le d\), positivity bounds \(\log S(d)\) above by the strip cost at width \(d\) in the same spatial box. The multiplier in YM-R165 (1) is \(5^3\), and YM-R183 (17) gives \(I_{\rm tab}\le250K_v\) because the two tables are generated separately from the outer pairs. At \(m=3600m_0\), YM-R134L and YM-R168 give \((1699/100)K_v\le (99/100)^{1200}\le1/400^2\) starting from a six-percent hit at \(m_0\ge512\). This verifies the factors, the normalization and the change to one fixed multiplier before asking for arbitrarily fine hits.

The Kimi K3.1 Pro and Opus 5.5 readings both support the group inequalities and screened comparison. The collar correction above resolves their normalization difference. Coarsening an information channel and testing finitely many sign correlations supply lower witnesses. Certifying (13) needs upper evidence on the full sampled information and the twist deficit. The record construction uses exact averages and conditional laws. Neither an assertion of general sampling impossibility nor a universal variance law for a proposed twist estimator follows from this review.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R194 | Kimi K3.1 Pro | fe7668bdf1b7e379a784b2cb492b525c9d1dc3c095a57c62dacef5162196002d | 612e25d7d8a6a91693392f072a5a0749c82b10de390150b5b2dd6f7e78992c0a |
| R194 | Opus 5.5 | fe7668bdf1b7e379a784b2cb492b525c9d1dc3c095a57c62dacef5162196002d | 5c0156459dcce899b0f0ffd0f3d7e34565028de2651636d18bc22b7f755ef227 |

## Not done / not checked

GAP: The occurrence of small neutral information and small original-period twist deficit at common physical hits is open. The imported scale amplification has been checked against its stated hypotheses and constants on paper. This review supplies no numerical measurement or formal replay.

## Resume here

The normalization in Section 4 and the spectral interpretation of Section 7 are explicit at 26e2cd3d, following the readings of 340835e8. When reporting a numerical probe, specify its direction as a lower witness or a certified upper bound and the law under which it is evaluated.
