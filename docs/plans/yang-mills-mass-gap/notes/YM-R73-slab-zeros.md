# YM-R73. Complex zeros of the short and doubled temporal-slab polynomials

Request R-17 of the PI. Base: `notes/YM-R71-temporal-slabs.md` at `6b50f33`, where both copies of a slab carry the same mark parameter. Program: `Rust/exact-transfer/examples/ym_r73_slab_zeros.rs`. Outputs: `ledger/evidence/YM-R73/`. Author: claude-r73 (Claude Opus 5.5).

The packet answers the second question that the first independent review of YM-R71 (`notes/YM-R71-claude-review.md`, not yet on this branch) put to the strategist:

> Any extension toward isotropy must replace pointwise-small magnetic marks by a reference law that absorbs \(O(1)\) spatial action per slab, as the paper's resume section says. The degree-\(m\) cancellation is algebraic and holds at every \(\lambda\); what fails at large \(\lambda w\) is the analytic tail. Should the next packet first measure, in the \(\mathbb Z_2\) or S3 model, the zero-free radius in \(z\) of the exact short and double slab polynomials as \(\lambda w\) grows, since (5) needs that radius to exceed one uniformly in volume?

## Result

1. **Obstruction at a YM-R71 control.** In the exact S3 control of YM-R71 the series of \(\log(Z_{\rm s}^2/Z_{\rm d})\) about \(z=0\) has radius \(0.387389\ldots<1\): \(\gcd(Z_{\rm s},Z_{\rm d})=1\), and the nearest singularity is a conjugate pair of zeros of \(Z_{\rm d}\). \(Z_{\rm s}\) has a real zero in \([-0.3945635,-0.3945627]\); the two polynomials have 5 and 10 zeros in \(|z|<1\). The physical value is \(\kappa=3.93\cdot10^{-3}\). This control lies outside the small-mark hypothesis of YM-R71: its electric marks reach \(5/4\) at \(w=2\), and its square marks are bounded only by \(2^w-1=7\) at \(w=3\). The \(\mathbb Z_2\) control of YM-R71 is zero-free on \(|z|\le2\), with radius \(3.04100\).
2. **Mechanism on one square.** For \(m\) slabs of equal width, \(Z_{\rm s}=\nu_1^m+\nu_2^m\) and \(Z_{\rm d}=\nu_1^{2m}+\nu_2^{2m}\), where \(\nu_{1,2}(z)\) are the eigenvalues of the slab kernel. Hence every zero lies on \(|\nu_1|=|\nu_2|\), a common zero requires both eigenvalues to vanish (and the tested polynomials are coprime), and as \(m\to\infty\) some zeros converge to the eigenvalue branch points \(\tau^2=4\delta\). The nearest simple branch point bounds the limiting radius from above under the lemma’s hypotheses. In the tested rows the floating curve scan places the minimum there; the global minimum is uncertified.
3. **No uniform radius as the slab accumulates magnetic weight.** At temporal weight \(u=1/2\) and fixed magnetic weight \(v\), \(|z_b|\) first grows with the width \(w\) and then decreases roughly geometrically. Certified values: \(|z_b|=0.98430\) at \((v,w)=(9/10,12)\), \(0.92156\) at \((2/3,24)\), and \(0.80514\) at \((1/2,48)\). At \((9/10,4)\), \(Z_{\rm s}\) first has zeros in \(|z|<2\) at \(m=8\). At \((9/10,12)\) it first has zeros in \(|z|<1\) at \(m=6\), so the log-ratio radius is already below one at \(m=3\) and stays below one for all large \(m\). In these cases the electric marks are at most \(1/16\).
4. **Spatial size.** At fixed slab data the radius decreases with the spatial graph, in every tested row of the strips \(1\times1\), \(1\times2\), \(1\times3\). At \((v,w,m)=(9/10,12,2)\) it is \(1.0103\), \(0.88222\) and \(0.82147\), so size alone moves it below one. At \((9/10,12,4)\) on the \(1\times2\) strip it lies in \([448089/524288,224045/262144)\) (corrected; see Evidence). At \((2/3,2,2)\) it is \(2.2196\) on one square and \(0.91401\) on the \(2\times2\) periodic torus, whose nearest zeros lie at \(0.716\pm0.568i\). The S3 radius is \(0.347\) at \(v=1,w=3\).
5. **The physical ratio.** On \([0,1]\) every factor \(1+xf\) is nonnegative, so \(Z_{\rm s},Z_{\rm d}>0\) and \(\log(Z_{\rm s}^2/Z_{\rm d})\) is real-analytic there. On one square the curve \(|\nu_1|=|\nu_2|\) keeps a positive distance from \([0,1]\) for all \(m\), and \(0\le\kappa\le2r^m\) with \(r=\nu_2(1)/\nu_1(1)\). The obstructions above therefore concern the disk about \(0\), not the segment \([0,1]\).
6. **Missing step for SU(2).** Estimate (5) of YM-R71 requires, uniformly in the side \(2t\) and the period, a zero-free disk of radius larger than one, or a neighborhood of \([0,1]\) with conformal control. On one square equimodularity constrains the zeros. In higher dimension several eigenvalues can cancel in a trace, including eigenvalues from different center sectors. A uniform Taylor-tail estimate also needs control of the analytic logarithm on the chosen contour, for instance via a bound on the complete normalized excited trace. Finite-size data certify no growing-volume bound.

## Labels

- Items 1, 3 and 4, numbers: **reproduced**. The polynomials are exact and have rational coefficients. Nearest-zero annuli, disk counts and \(\gcd=1\) are certified exactly (Schur–Cohn counts, a modular gcd test and a sign change). Zero locations, the strip entries marked *, and the word "roughly geometric" are floating-point candidates only. The corrected \(1\times2\) bracket in item 4 is **reproduced**: the PI's exact counts on an ARM build, recounted here.
- Item 2 and the positivity statements of item 5: **conjectured** (elementary paper proofs below, not kernel-checked). That the branch point is the nearest point of the curve \(|\nu_1|=|\nu_2|\) is **reproduced** only by a floating scan, not enclosed.
- Item 6: **conjectured**. Away from one square it rests on the accumulation of zeros on equimodular sets (Beraha–Kahane–Weiss, from memory, unverified).

## Evidence

### Models and polynomials

The models are exactly those of `ledger/evidence/YM-R71/`.

- \(\mathbb Z_2\). The single-step link law is \((1+us)/2\) with \(s=\pm1\). The spatial weight at each slice is \(1+v\varphi\), where \(\varphi\) is the plaquette flux. Haar measure is normalized.
- S3. The two spatial holonomies \(a,b\) live on the one-plaquette torus. A link step keeps the link with probability \(1/2\) and otherwise redraws it from Haar. The slice weight is \(1+v[ab\ne ba]\), and \(v=1\) is the YM-R71 control.

Marks of a slab of width \(w\):

- the electric marks \(p_w(x_e^{-1}y_e)-1\);
- one square mark per plaquette, \(\prod_s(\text{slice weight})-1\), read along the bridges.

When several plaquettes share bridges (strips, torus), the program uses the joint conditional moments \(\mathbb E[\prod_{p\in S}f_p\mid\text{ends}]\) for all subsets \(S\). Then \(Z(z)=\mathbb E\prod_i(1+zf_i)\) is the YM-R71 polynomial exactly. The gauge-reduced slab matrix \(T_w(z)\) is indexed by gauge orbits (flux classes for \(\mathbb Z_2\), simultaneous-conjugacy classes for S3). With the identical list on both copies,
\[
Z_{\rm s}(z)=\operatorname{Tr}\prod_bT_{w_b}(z),\qquad Z_{\rm d}(z)=\operatorname{Tr}\Big(\prod_bT_{w_b}(z)\Big)^2,\qquad Z_{\rm s}(0)=Z_{\rm d}(0)=1 .
\]
The program asserts \(Z(0)=1\) and the vanishing of the coefficients of \(2\log Z_{\rm s}-\log Z_{\rm d}\) below degree \(m\) in every case. The radius of convergence of \(\log(Z_{\rm s}^2/Z_{\rm d})\) about \(0\) is the smallest modulus of a zero of the numerator or denominator of \(Z_{\rm s}^2/Z_{\rm d}\) in lowest terms.

### Certification

*Disk counts.* Let \(p\) be a real polynomial of degree \(n\) with \(p(0)\ne0\). Put \(p^*(z)=z^np(1/z)\) and \(Tp=p(0)p-a_np^*\), a polynomial of degree at most \(n-1\) with \(Tp(0)=p(0)^2-a_n^2\). On \(|z|=1\), \(|p^*|=|p|\). By Rouché, \(N(Tp)=N(p)\) if \(|p(0)|>|a_n|\). Otherwise \(N(Tp)=N(p^*)=n-N(p)\), where \(N\) counts zeros in \(|z|<1\). Iterate on the actual degree of \(Tp\) down to a constant. If no step has \(Tp(0)=0\), the count is exact and \(p\) has no zero on \(|z|=1\): such a zero would persist through every step, but the last polynomial is a nonzero constant. The program applies this to \(p(rz)\) at rational \(r\), in integers with the content removed at each step. A nearest-zero annulus \([r_-,r_+)\) means count \(0\) at \(r_-\) and count \(\ge1\) at \(r_+\). A floating Aberth iteration only proposes \(r_\pm\). The counts agree with the floating roots in every tested case (`check` mode).

*Common factors.* \(\gcd(Z_{\rm s},Z_{\rm d})\) is computed modulo \(p=2^{61}-1\). If it has degree \(0\) there, and \(p\nmid\operatorname{lc}(Z_{\rm s})\), the rational gcd is constant: a primitive common factor \(h\in\mathbb Z[z]\) has \(\operatorname{lc}(h)\mid\operatorname{lc}(Z_{\rm s})\), so \(h\bmod p\) keeps its degree and divides both reductions. Otherwise an integer primitive remainder sequence decides. The modular test gave degree \(0\) in every case, so nothing cancels anywhere.

### Replays and second representations

The program reproduces the YM-R71 values exactly (`control.txt`):

- \(\mathbb Z_2\): \(Z_{\rm s}(1)=163327169054793252017/149587343098087735296\), and the first defect coefficient \(11175723008/6731656365763916015625\) at degree 5. At \(v=0\) the first coefficient is \(1/140737488355328\) at degree 20.
- S3: \(Z_{\rm s}(1)=3212756570871804481/12173449145352192\), and the degree-5 defect \(4734578257439990931827/535475251337913969159168\).

Second transfer representation:

- `second.txt`: the unreduced 16-state kernel of one \(\mathbb Z_2\) square. Links are labeled around the cycle, bridges are enumerated path by path (path masses asserted equal to \(p_w\)), and the 16 vertex gauges are summed explicitly. It agrees with the reduced \(Z_{\rm s}\) (degree 25) and \(Z_{\rm d}\) (degree 50) at the 51 points \(z=k/3\), \(|k|\le25\). The polynomials are therefore identical.
- `second-s3.txt`: the unreduced 36-state S3 kernel with explicit conjugation sums. It agrees with the reduced \(Z_{\rm s}\) (degree 15) and \(Z_{\rm d}\) (degree 30) at 31 points. The exact signs of \(Z_{\rm s}\) at \(-789127/2000000\) and \(-3945627/10000000\) are \(+\) and \(-\).

### The decisive controls (`control.txt`)

| model | nearest zero of \(Z_{\rm s}\) | nearest zero of \(Z_{\rm d}\) | zeros in \(|z|<1\), \(|z|<2\) | \(\kappa(1)\) |
|---|---|---|---|---|
| \(\mathbb Z_2\) square, \(u=\frac12,v=\frac13\), widths (2,3,2,2,3) | \(2.5443\pm1.6956i\), \(|z|\in[3.057566,3.057572)\) | \(2.5248\pm1.6950i\), \(|z|\in[3.040996,3.041002)\) | 0, 0 and 0, 0 | \(1.45\cdot10^{-15}\) |
| S3, \(v=1\), widths (2,3,2,3,2) | \(-0.394563\) (real), \(|z|\in[0.3945627,0.3945635)\) | \(-0.386756\pm0.022146i\), \(|z|\in[0.3873890,0.3873898)\) | 5, 5 and 10, 10 | \(3.93\cdot10^{-3}\) |

### One square: exact structure

**Lemma.** Let \(T(z)\) be a \(2\times2\) polynomial matrix with eigenvalues \(\nu_1,\nu_2\), \(\tau=\operatorname{tr}T\), \(\delta=\det T\), and \(M=T^m\). Then:

- (a) \(\operatorname{Tr}M=\tau^{\epsilon}\prod_{k=0}^{\lfloor m/2\rfloor-1}\big(\tau^2-4\cos^2\tfrac{(2k+1)\pi}{2m}\,\delta\big)\) with \(\epsilon=m\bmod2\). The same holds for \(\operatorname{Tr}M^2\) with \(m\) replaced by \(2m\).
- (b) Every zero of \(\operatorname{Tr}M\) or \(\operatorname{Tr}M^2\) satisfies \(|\nu_1|=|\nu_2|\), that is, \(\tau^2=c\delta\) for some \(c\in[0,4]\).
- (c) \(\operatorname{Tr}M\) and \(\operatorname{Tr}M^2\) have a common zero only where \(\tau=\delta=0\).
- (d) As \(m\to\infty\), every zero of \(\tau^2-4\delta\) is a limit of zeros of the \(k=0\) factor.

*Proof.* \(\nu_1^m+\nu_2^m=\prod_{\omega^m=-1}(\nu_1-\omega\nu_2)\). Pairing \(\omega\) with \(\bar\omega\) gives \(\nu_1^2+\nu_2^2-2\operatorname{Re}\omega\,\nu_1\nu_2=\tau^2-(2+2\operatorname{Re}\omega)\delta\). For odd \(m\), \(\omega=-1\) is unpaired and gives \(\tau\). This proves (a); (b) follows from \(\nu_1^m=-\nu_2^m\). For (c), \(\mu_1+\mu_2=0=\mu_1^2+\mu_2^2\) forces \(\mu_1=\mu_2=0\). For (d), \(\tau^2-c_m\delta\to\tau^2-4\delta\) uniformly on compact sets, and Hurwitz's theorem applies. \(\square\)

On one square \(T_w(0)\) has rank one, so \(\delta(0)=0\) and the curve avoids a neighborhood of \(0\). For equal widths the radius at period \(m\) is therefore at least \(\operatorname{dist}(0,\{|\nu_1|=|\nu_2|\})\) for every \(m\), and its limit superior is at most \(|z_b|\). The floating scan over \(c\in[0,4]\) (4001 grid values with golden-section refinement) finds the minimum at \(c=4\), the branch point, in every tested case. The scans also show the expected approach. At \(v=1/3,w=2\) the nearest zeros of \(Z_{\rm s}\) for \(m=2,4,8\) have moduli \(3.0113,2.8358,2.7944\) (`strips-a.txt`, \(1\times1\) rows), decreasing toward \(|z_b|=2.76337\).

For \(x\in[0,1]\), every factor \(1+xf\) is at least \(1-x\), because \(1+f\ge0\) for each mark. Hence \(T_w(x)\) is entrywise positive, \(\nu_1(x)>|\nu_2(x)|\) by Perron–Frobenius, and the curve does not meet \([0,1]\). At \(z=1\), \(T_w(1)\) is similar to a positive definite matrix, so \(r=\nu_2(1)/\nu_1(1)\in[0,1)\) and \(\kappa=\log\frac{(1+r^m)^2}{1+r^{2m}}\in[0,2r^m]\).

### One square: branch points (`branch.txt`)

The discriminant \(\tau^2-4\delta\) is exact. Its nearest zeros are certified to seven digits; in every row they are a conjugate pair.

| \(w\) | \(v=1/10\) | \(1/3\) | \(1/2\) | \(2/3\) | \(9/10\) |
|---|---|---|---|---|---|
| 1 | 1.82637 | 1.55867 | 1.43335 | 1.33852 | 1.23775 |
| 2 | 3.43818 | 2.76337 | 2.40455 | 2.16273 | 1.93456 |
| 3 | 5.97350 | 4.17748 | 3.45132 | 2.83749 | 2.17059 |
| 4 | 9.66258 | 5.24584 | 3.67372 | 2.74174 | 1.96082 |
| 8 | 18.6265 | 5.24450 | 3.22581 | 2.18447 | 1.36824 |
| 12 | 18.4883 | 4.87096 | 2.79060 | 1.75009 | 0.98430 |
| 16 | 18.3077 | 4.46477 | 2.38557 | 1.39876 | 0.71903 |
| 24 | 17.8352 | 3.68292 | 1.74829 | 0.92156 | 0.40784 |
| 32 | 17.2427 | 3.03227 | 1.31468 | 0.63665 | 0.24604 |
| 48 | 15.8397 | 2.12580 | 0.80514 | 0.33618 | 0.09904 |
| 64 | 14.3473 | 1.56792 | 0.53183 | 0.19219 | 0.04249 |

At large \(w\) the branch points lie in \(\operatorname{Re}z<0\) and approach \(0\) (for example \(-0.0380\pm0.0191i\) at \((9/10,64)\)). The best radius over all widths is \(18.6\) at \(v=1/10\), \(5.42\) at \(v=1/3\) (\(w=6\)), and \(2.17\) at \(v=9/10\) (\(w=3\)). At large \(w\), \(1/|z_b|\) is of the order of the accumulated magnetic weight \(\lambda_0(v)^w\), where \(\lambda_0\) is the Perron eigenvalue of the one-step flux chain. For example, \(\lambda_0(9/10)^{64}\approx24.4\) while \(1/|z_b|=23.5\). This comparison is floating-point and is not derived.

### One square: first periods with zeros in the disks (`witness.txt`)

| \((v,w)\) | \(|z_b|\) | first \(m\) with zeros of \(Z_{\rm s}\) in \(|z|<r\) | nearest zero at that \(m\) (certified annulus) |
|---|---|---|---|
| \((9/10,4)\), \(r=2\) | 1.96082 | \(m=8\) (\(t=32\)) | \(-0.2373\pm1.9795i\), \([1.9937075,1.9937115)\) |
| \((1/2,24)\), \(r=2\) | 1.74829 | \(m=2\) (\(t=48\)) | \(-1.6299\pm0.9745i\), \([1.8989912,1.8989950)\) |
| \((9/10,12)\), \(r=1\) | 0.98430 | \(m=6\) (\(t=72\)) | \(-0.6481\pm0.7562i\), \([0.9959564,0.9959584)\) |
| \((9/10,16)\), \(r=1\) | 0.71903 | \(m=1\) (\(t=16\)) | \(-0.81750\) (real), \([0.8174937,0.8174953)\) |
| \((2/3,24)\), \(r=1\) | 0.92156 | \(m=2\) (\(t=48\)) | \(-0.8626\pm0.4431i\), \([0.9697399,0.9697418)\) |

For equal widths \(Z_{\rm d}\) at period \(m\) is \(Z_{\rm s}\) at period \(2m\), so at \((9/10,12)\) the log-ratio radius is already below one at \(m=3\). By part (d) of the Lemma and the certified \(|z_b|<1\), it is below one for all sufficiently large \(m\). Smaller periods were not tested for monotonicity.

### S3 (`s3.txt`)

Radius of \(\log(Z_{\rm s}^2/Z_{\rm d})\) for \(m\) equal slabs. \(\gcd=1\) throughout.

| \(v\) | \(w\) | \(m=2\) | \(m=4\) | \(m=8\) | zeros of \(Z_{\rm d}\) in \(|z|<1\), \(|z|<2\) at \(m=8\) |
|---|---|---|---|---|---|
| 1/10 | 2 | 2.4901 | 2.7968 | 2.8609 | 0, 0 |
| 1/10 | 3 | 3.9582 | 3.8918 | 3.8918 | 0, 0 |
| 1/3 | 2 | 1.7623 | 1.7406 | 1.7406 | 0, 6 |
| 1/3 | 3 | 1.5633 | 1.5486 | 1.5420 | 0, 16 |
| 1 | 2 | 0.7223 | 0.7167 | 0.7138 | 16, 16 |
| 1 | 3 | 0.3470 | 0.3467 | 0.3467 | 16, 16 |

The nearest zeros lie in \(\operatorname{Re}z<0\). At \(v=1\) they are close to the negative axis.

### Spatial size (`strips-a.txt`, `strips-b.txt`, `strips-c.txt`, `torus.txt`)

The open strips \(1\times k\) (\(k\) adjacent squares in a row; \(3k+1\) links, \(k\) plaquettes, \(2^k\) gauge classes) at \(u=1/2\) give the following radii of \(\log(Z_{\rm s}^2/Z_{\rm d})\). The letter marks whether the nearest singularity is a zero of \(Z_{\rm s}\) (s) or \(Z_{\rm d}\) (d). Annuli are certified for \(m=2\); disk counts are certified throughout.

| \(v\) | \(w\) | \(m\) | \(1\times1\) | \(1\times2\) | \(1\times3\) |
|---|---|---|---|---|---|
| 1/10 | 2 | 2 | 3.7587 d | 3.4540 s | 3.3168 s |
| 1/10 | 2 | 4 | 3.5468 d | 3.3416 d | 3.2577 d |
| 1/3 | 2 | 2 | 2.8358 d | 2.5762 d | 2.4766 d |
| 1/3 | 2 | 4 | 2.7944 d | 2.5349 d | 2.4325 d |
| 1/3 | 3 | 2 | 4.3409 d | 3.8712 d | 3.6896 d |
| 1/3 | 3 | 4 | 4.2171 d | 3.7918 d | 3.6274 d |
| 2/3 | 3 | 2 | 2.9841 d | 2.6270 d | 2.3269 d |
| 2/3 | 3 | 4 | 2.8737 d | 2.5379 d | 2.2687 d |
| 9/10 | 4 | 2 | 2.0975 d | 1.7279 d | 1.6373 d |
| 9/10 | 4 | 4 | 1.9937 d | 1.6604 d | 1.5816 d |
| 9/10 | 12 | 2 | 1.0103 d | 0.88222 s | 0.82147 s |
| 9/10 | 12 | 4 | 0.99087 d* | [0.8546619, 0.8546639] d† | 0.83059 d* |
| 2/3 | 24 | 2 | 0.93493 d | 0.84174 d | 0.80440 s |
| 2/3 | 24 | 4 | 0.92498 d* | 0.82984 d* | 0.80669 d* |

Entries marked * are floating candidates for the nearest zero, not certified moduli. For them only the exact counts in \(|z|<1\) and \(|z|<2\) are certified, and the floating roots reproduce those counts. The entry † is certified; see the correction below.

In every row the radius decreases as the strip grows. At \((v,w,m)=(9/10,12,2)\) one square is zero-free on \(|z|\le1\) (radius \(1.0103\)), while \(Z_{\rm d}\) has 8 zeros in \(|z|<1\) on the \(1\times2\) strip and 12 on the \(1\times3\) strip (exact counts). In that row the size alone moves the radius below one.

*Correction (\(1\times2\) strip, \(v=9/10\), \(w=12\), \(m=4\)).* An intermediate run of this program used a floating root finder whose complex division underflowed. For this \(Z_{\rm d}\) (degree 72) it returned no finite roots, so the radius would have been attributed to the nearest zero of \(Z_{\rm s}\), near \(0.88400\). The PI's independent exact counts, on an ARM build, isolated the nearest zero modulus of \(Z_{\rm d}\) first in \([0.853515625,0.85546875]\) and then in \([448089/524288,\,224045/262144]=[0.8546619,0.8546639]\). There are zero roots below the lower radius, two below the upper radius, and the short radius exceeds \(0.883998\). The certified statements, all recounted by `$B bracket` (`bracket.txt`), are:

- \(Z_{\rm d}\) has 0 zeros in \(|z|<448089/524288\) and in \(|z|<437/512\), 2 in \(|z|<224045/262144\) and in \(|z|<219/256\), and 16 in \(|z|<1\).
- \(Z_{\rm s}\) has 0 zeros in \(|z|<441999/500000=0.883998\), 0 in \(|z|<219/256\), and 2 in \(|z|<89/100\).
- \(\gcd(Z_{\rm s},Z_{\rm d})\) is constant (modular test), so the two zeros of \(Z_{\rm d}\) do not cancel against \(Z_{\rm s}^2\).

The recount at the PI's finer radii agrees: \(Z_{\rm d}\) has 0 zeros in \(|z|<448089/524288\) and 2 in \(|z|<224045/262144\). Hence the radius of \(\log(Z_{\rm s}^2/Z_{\rm d})\) in this case is a conjugate pair of zeros of \(Z_{\rm d}\), with modulus in \([448089/524288,\,224045/262144)\). The corrected finder's floating candidate, \(-0.5634\pm0.6427i\) with modulus \(0.8546623\), is a guide only.

The corrected finder uses Smith's complex division and Newton-polygon starting points. Each scan line now also checks that the floating roots reproduce the exact counts in \(|z|<1\) and \(|z|<2\). When they do not, the line carries a bracketed note. In the final outputs every such note reports agreement of both counts. The floating lists lack only roots of large modulus, whose top coefficients were dropped as numerically negligible.

The \(2\times2\) periodic torus (8 links, 4 plaquettes, 32 gauge classes) at \(w=2\), compared with one square:

| \(v\) | \(m\) | square | \(2\times2\) torus | torus: nearest zeros | torus: zeros of \(Z_{\rm d}\) in \(|z|<1\), \(|z|<2\) |
|---|---|---|---|---|---|
| 1/10 | 2 | 3.7587 | 2.4755 | \(2.2300\pm1.0749i\) (\(Z_{\rm s}\)) | 0, 0 |
| 1/10 | 4 | 3.5468 | 2.6171 | \(2.5347\pm0.6513i\) (\(Z_{\rm s}\)) | 0, 0 |
| 1/3 | 2 | 2.8358 | 1.5685 | \(1.3825\pm0.7408i\) (\(Z_{\rm s}\)) | 0, 6 |
| 1/3 | 4 | 2.7944 | 1.6048 | \(1.3666\pm0.8413i\) (\(Z_{\rm d}\)) | 0, 10 |
| 2/3 | 2 | 2.2196 | 0.91401 | \(0.7165\pm0.5675i\) (\(Z_{\rm d}\)), \([0.914012,0.914014)\) | 2, 16 |
| 2/3 | 4 | 2.1767 | 0.90987 | \(0.7194\pm0.5571i\) (\(Z_{\rm d}\)) | 6, 32 |

On the torus the nearest zeros lie in \(\operatorname{Re}z>0\). At \(v=2/3\) they are \(0.57\) from the positive axis. The physical values \(\kappa(1)\) are \(0.280\) and \(0.0213\) at \(m=2,4\), much larger than on the square: the torus has nearly degenerate holonomy sectors. The torus is the only closed spatial graph tested. It is also the only tested case with a radius below one set by zeros in \(\operatorname{Re}z>0\). Every other radius below one is set by zeros in \(\operatorname{Re}z<0\) (floating locations).

### Commands

From `Rust/exact-transfer`, with the build directory in a private folder:

```
cargo build --release --offline --example ym_r73_slab_zeros --target-dir <build>
B=<build>/release/examples/ym_r73_slab_zeros
$B control   > control.txt     # about 25 s
$B second    > second.txt      # about 25 s
$B second-s3 > second-s3.txt   # about 2 min
$B branch    > branch.txt      # about 20 s
$B witness   > witness.txt     # about 1 min
$B s3        > s3.txt          # about 1 min
$B torus     > torus.txt       # a few minutes
$B strips 0,1,2,3 > strips-a.txt   # strip cases by index; the chunks
$B strips 4,5     > strips-b.txt   # ran in parallel, the last one is
$B strips 6       > strips-c.txt   # the slowest (tens of minutes)
$B bracket d > bracket-d.txt; $B bracket s > bracket-s.txt   # concatenated as bracket.txt
```

`$B check` compares the exact counts with the floating roots and tests the modular gcd against the remainder sequence. Timing lines go to standard error. In the scans, "not certified" marks an annulus that was not attempted (large \(m\)); the disk counts at \(r=1,2\) are certified in every row.

## Not done / not checked

- No growing-volume statement. The largest spatial graph is the \(2\times2\) periodic \(\mathbb Z_2\) torus. A \(3\times3\) torus (1024 flux-holonomy classes, 18 links) needs a dual representation that was not written.
- The bound "radius at least \(|z_b|\) for every \(m\)" on one square uses the floating curve scan. Only \(|z_b|\), the finite-\(m\) counts and the annuli are certified.
- For transfers of dimension greater than two, the link between radii and equimodular sets is interpretation only (from memory, unverified).
- The magnetic normalization follows the YM-R71 \(\mathbb Z_2\) control: slice weight \(1+v\varphi\), with Haar mean one. The unshifted weight \(e^{\lambda\varphi}\) multiplies each slice by \(\cosh\lambda\). That changes the marks and hence the polynomial in \(z\), though not its value at \(z=1\). It was not scanned.
- The temporal weight was fixed at \(u=1/2\). Larger \(u\), closer to the SU(2) electric regime of large \(\beta\), was not scanned.
- SU(2) itself was not computed. No conformal-map version of estimate (5) on a neighborhood of \([0,1]\) was attempted.
- The positive real transfer scans of YM-R72 were not repeated. Only \(\kappa(1)\) is printed.

## Questions for the strategist

1. On the \(2\times2\) torus the nearest zeros move into \(\operatorname{Re}z>0\) (\(0.72\pm0.56i\) at \(v=2/3\)). Should a dual-representation computation on \(3\times3\) and \(4\times4\) tori test whether they approach \([0,1]\) as the side grows? If they pinch the segment, no domain adapted to \([0,1]\) can replace the disk, for that interpolation. This would locate an obstruction to the analytic continuation step.
2. If they stay away, should estimate (5) be restated on a conformal image of a neighborhood of \([0,1]\)? Such a route needs a volume-uniform neighborhood and a bound on the logarithm on its contour. A transfer approach must also control the number and weights of excited contributions.

## Resume here

Done: exact short and doubled polynomials for the YM-R71 finite models; certified radii, counts and non-cancellation; the one-square structure and branch points; scans in magnetic weight, width and period; strips \(1\times1\) to \(1\times3\) and the \(2\times2\) torus; second representations for the \(\mathbb Z_2\) and S3 controls; the correction of the \(1\times2\) strip radius. Next, in order of value:

- a flux (dual) representation for \(\mathbb Z_2\) on \(L\times L\) tori, \(L=3,4\), to follow the zeros in \(\operatorname{Re}z>0\);
- the scan at \(u\) close to one;
- the unshifted magnetic normalization.
