# YM-R247r | Anchor measures, powers and tolerances

## Result

Both readings support the normalized row test and the localized versions as finite-transfer implications. The \(\tau^{3/2}\) power in the estimate linear in \(\sqrt{J_r}\) cannot be lowered uniformly, even close to top-state dominance. Neither reading supplies the small covariance or reference cost on the Wilson sequence.

## Labels

**conjectured**. Independent paper readings of 28d977aa with a Codex adjudication. The clarifications in 4ebf80be record the Markov contraction, separate the two sampling conventions and make the response tolerance explicit. No measurement or kernel claim.

## Evidence

The recorded digests are SHA-256 of the public mathematics packet and the reply in each reading.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R247 | Kimi K3.1 Pro | 6425c868f37fa2a6495a24e2620d552d8c754ef4120306908ae3e79137a03f61 | 3f8671cba6d34d6ee7f4167d39745cb842cc463d5ddf73a0423c5e368b9fa711 |
| R247 | Opus 5.5 | 6425c868f37fa2a6495a24e2620d552d8c754ef4120306908ae3e79137a03f61 | 2e7dd28e8270eee221a9d462902910e3822f9f7d64fd90ef85eb3b44d91bed00 |

### 1. The comparison before inserting an anchor

At the true opposite law \(C\), the density is the pointwise square of \(\ell\) in \(\mu^{\otimes2}\). It has unit row sums and is symmetric, hence is a contraction by conditional Jensen. Its Gram representation makes it positive semidefinite. Removing the constant projection gives the positive operator \(R\) with \(0\preceq R\preceq I-1\otimes1\). The integral of \((\ell-1)^2\) outside \(E^2\) is at most \(4\epsilon\), from \((\ell-1)^2\le\ell^2+1\) and the two marginals of each law. On \(E^2\) the subtraction of \(\langle w,Rw\rangle\) from \(M\) leaves exactly the weighted integral of \((\ell-1)^2(\ell+1)\). Hölder with powers \(3/2,3\) also uses \(|\ell-1|\le\ell+1\). Thus \(1-\lambda\le2\epsilon+(HM)^{2/3}/2<1/20\) at \(HM\le1/84,\epsilon\le1/128\).

For the second estimate, the pointwise square of the residual kernel has total \(p\) and row sums \(s\). Its positive rank-one lower bound \(s\otimes s/p\), combined with the top square and the removal of constants, gives \((s-p)\otimes(s-p)/(p\lambda^2)\). The mixed contribution is positive as well. Retaining the two specified pairings in the trace and minimizing the resulting quadratic in \(g\) yields
\[
        M\ge \frac{2p c^2}{\lambda(1+2\lambda^2)},\qquad
                 Hc^2\ge(\lambda^2-\epsilon)^3 .
\]
The second follows by Hölder applied to \(u^2\mathbf 1_E\), since \(u^2\le1\). The coefficient \((1+2\lambda^2)/(2\lambda^5)\) is at most \((20/19)^3+(20/19)^5/2\), and \((1-\epsilon/\lambda^2)^{-3}\le21/20\). Their product is less than two. The case \(p=0\) needs no division. This checks \(p\le2HM\le1/42\), then \(K_{2r}\le-2\log(1-p)\le2/41\).

### 2. Which measure supplies each power

For the direct version \(d(y)=\ell(y,y)\), \(w=\mathbf1_E/\sqrt d\), one has \(d\,d\mu=\tau\,d\mathbb P_r\). Inserting the intermediate integration in the operator square of the restricted \(A\) gives \(\tau_E J_{r,E}^{\rm in}\) in the positive trace. The other trace factor is bounded by \(\int_E(d-1/d)d\mu\le\tau_E\). This uses the anchor conditioned on \(E\) and unconditioned target draws with responses zero off \(E\). It gives (6).

For the shorter anchor use \(a=\sqrt{d\mu/dy}\). With \(b=d\mathbb P_k/d\mu\) one has \(w/a=\mathbf1_E\sqrt{Z_k/T^k(y,y)}\). In the composition \(T^{2k}(y,v)\) the two outer factors therefore give one \(Z_k\), while insertion of the independent \(\mathbb P_k\) supplies the other one. No target truncation applies to this anchor. Pairing with \(R\) gives the conditional covariance at fixed anchor, averaged afterwards. The power comparison for \(r\ge2k\) is operator order before the positive trace. For \(r=2k+\Delta\),
\[
 2\log S_k-\tfrac12\log S_{2r}
 =K_k+\tfrac12K_{2k}+\tfrac12(\log S_{4k}-\log S_{4k+2\Delta}).
\]
Convexity bounds the last difference before its half by \((\Delta/k)K_{2k}\). This checks the \(3/2\) and \(7/4\) exponents, with the latter using \(\Delta=1,\ k\ge2\).

### 3. Statistical and sharpness checks

Independent bits conditioned on the slices reproduce products of the response means. The common anchor must persist across the subtraction, including the independent target. A shared threshold instead gives an upper bound by Jensen in the \(R\) seminorm. The same applies to the finite response list after an \(L^2\) approximation. In particular \(1/n+\sqrt{\delta/4}\le\sqrt\delta\) at \(n\ge2/\sqrt\delta\). The number of thresholds gives no confidence statement. Sampling the rings, resolving the normalized ratios, and bounding sampling error remain different tasks.

The diagonal terms retained in (11) are spectral terms, weighted by the cubes of the positive residual eigenvalues. Cauchy–Schwarz with their sum \(\tau-\lambda\) as denominator gives the stated lower bound. In the retention example the entries of the pointwise square at each centered one-coordinate projection have eigenvalue \((2\sigma+(n-2)\sigma^2)/S_{2r}\), by squaring \(n\mathbf1_{\{x=y\}}-1\). The two-coordinate cross terms are orthogonal to the range in question. Consequently \(p^2/(\tau^3J_r)\to2/5\). The coefficient from (11) after division by \(\tau^3\) tends to \(1/2\). The simpler estimate \(6\tau^{3/2}\sqrt{J_r}\) uses \(\lambda\ge1/2\) and improves the numerical coefficient \(2\tau^2\) only for \(\tau>9\).

## Not done / not checked

GAP: No estimate of the required covariance on a physical Wilson ring, no uniform reference cost, and no simulation or continuum conclusion. The example concerns the half-period anchor and does not show sharpness for the shorter one.

## Resume here

Try to charge the normalized test to an observable on the ordinary ring. Preserve the anchor law in the derivative calculation and compare any shorter width at the same transverse volume.
