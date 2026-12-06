# YM-R74. Analytic continuation of the canceled slab defect along the physical segment

Request R-18 of the PI. Base: `020cc19`, the YM-R73 draft with the exact short and doubled slab polynomials (the YM-R73 branch tip was still `020cc19` when read), and the slab identity of `notes/YM-R71-temporal-slabs.md` with the shared-marking clarification `6b50f33`. Also read: the YM-R72 note `notes/YM-R72-correlated-slab-reference.md` (not on this branch), the YM-R74m note on scalar normalization (Codex, not on this branch), and the PI's independent ARM calculation of the Haar-mean marking (private output, not in this repository). Program: `Rust/exact-transfer/examples/ym_r74_segment_corridor.rs`. Outputs: `ledger/evidence/YM-R74/`. Author: claude-r74 (Claude Opus 5.5).

## Result

1. **Corridor inequality.** Let \(\Omega\supset[0,1]\) be simply connected with no zero of \(Z_{\rm s}Z_{\rm d}\), let \(H=2\log Z_{\rm s}-\log Z_{\rm d}\) be the branch with \(H(0)=0\), and let \(q=|\varphi^{-1}(1)|\) for the conformal map \(\varphi:\mathbb D\to\Omega\), \(\varphi(0)=0\). If \(-A_-\le\operatorname{Re}H\le A_+\) on \(\Omega\), then \(\kappa\le\frac{2W}{\pi}\arctan\frac{q^m\sin b}{1-q^m\cos b}\) with \(W=A_++A_-\), \(b=\pi A_-/W\). With an upper bound alone, \(\kappa\le 2A_+q^m/(1+q^m)\). For a disk \(D(c,R)\), \(q=R/(R^2+c(1-c))\).
2. **A priori form.** Zero-freeness and the trivial growth \(|Z(B;z)|\le\prod_{i\in B}(1+|z|\,\|f_i\|_\infty)\) give, by Borel–Carathéodory, \(\kappa\le\frac{48}{\pi}Kmq^m\) for \(m\ge2\), \(q<1-1/m\). Here \(K=\sum_{i\in B_{\rm s}}\log(1+\hat R\|f_i\|_\infty)\le M\log(1+\hat RF)\), with \(M\propto|\Lambda|m\) marks, \(\hat R=\sup_\Omega|z|\) and \(F\) the largest mark norm. Spatial volume and mark size enter only through \(\log K\). The only nonuniform input is \(q\).
3. **Lower bounds on \(q\).** A zero at distance \(a\) from \(0\) or from \(1\) forces \(q\ge1+2a-2\sqrt{a(1+a)}\ge1-2\sqrt a\) (Koebe). With Lemma B of YM-R72, a bound of form 2 with \(q\) uniform in the spatial box implies the gap \(E_1\ell\ge\log(1/q)\) at slab width \(\ell\).
4. **Pinned S3 example (\(m=5\), \(\kappa=3.934237\cdot10^{-3}\)), certified.** Every tested disk with margin at most \(1/4\) about \([0,1]\) is zero-free in both markings. With the exact boundary extremes of \(\operatorname{Re}H\), item 1 gives \(\kappa\le4.27\cdot10^{-3}\) on \(D(\frac12,\frac{33}{64})\) and \(7.90\cdot10^{-3}\) on \(D(\frac12,\frac34)\). For margins of at least \(1/2\) it exceeds \(1/45\); the best certified value is \(2.89\cdot10^{-2}\). The a priori form 2 is at least \(1.1\cdot10^2\) on every certified disk. On **every** admissible corridor it is at least \(2.86\) in the original marking and \(3.07\cdot10^{-2}\) in the Haar-mean marking. This is the first failed inequality: the a priori bound cannot reach \(1/45\) at \(m=5\).
5. **Growing \(m\).** FAMILY-RESULT
6. **What could be uniform.** Only \(q\), the conformal size of a zero-free corridor for the marked slab polynomials with bounded \(\hat R\). The boundary supremum of \(\operatorname{Re}H\) is then controlled extensively, and that suffices. By item 3, a uniform \(q\) presupposes a uniform gap at width \(\ell\) and a marking whose zeros stay at distance of order one from \(0\) and \(1\). Nothing here establishes it for any growing family.

## Labels

- Items 1–3 and Theorems 1, 2, Lemmas 3, 4 below: **conjectured** under the program's convention (paper proofs from the Schwarz lemma, Borel–Carathéodory, and the Koebe quarter and growth theorems; the classical theorems are used from memory, unverified as to textbook location; not kernel-checked).
- Item 4 and the certified rows of §6: **reproduced** (exact arithmetic). Zero-freeness: exact Schur–Cohn counts after an exact Taylor shift. Boundary extremes: exact Gaussian-integer Taylor data at rational boundary points with exact remainder sums. Logarithms and arctangents of the resulting exact rational bounds are evaluated in double precision with a margin \(10^{-9}\). The values of \(q\) are exact rationals. The universal lower bounds in item 4 combine certified distances to the nearest zeros with Lemma 3 and a monotone grid bound evaluated in double precision with a relative margin \(10^{-9}\).
- Item 5: certified zero counts and exact \(\kappa_m\) (**reproduced**); a priori bounds as in item 4; the extrapolated thresholds are **conjectured** arithmetic.
- Item 6: **conjectured**. The comparison with complete analyticity in §8 is from memory, unverified.
- Floating root locations and the floating scan (§6) are guidance only.

## Evidence

### 1. Setting, branch and normalization

The marked polynomials are those of YM-R71 and YM-R73. For the short circle with mark set \(B_{\rm s}\), \(|B_{\rm s}|=M\), and the doubled circle \(B_{\rm d}\) (every slab twice, with the same width, marks and parameter, `6b50f33`),
\[
Z_{\rm s}(z)=\mathbb E\prod_{i\in B_{\rm s}}(1+zf_i),\qquad Z_{\rm d}(z)=\mathbb E\prod_{i\in B_{\rm d}}(1+zf_i),\qquad Z_{\rm s}(0)=Z_{\rm d}(0)=1 .
\]
The value at \(0\) is one because each slab kernel at \(z=0\) is the constant kernel on the normalized Haar boundary space. YM-R71 proves that every Taylor coefficient of \(2\log Z_{\rm s}-\log Z_{\rm d}\) below degree \(m\) vanishes; YM-R73 and the program here assert it exactly in every case computed.

*Branch.* Let \(\Omega\) be a simply connected domain containing \([0,1]\) on which \(Z_{\rm s}Z_{\rm d}\) has no zero. Define
\[
H(z)=\int_0^z\Big(\frac{2Z_{\rm s}'}{Z_{\rm s}}-\frac{Z_{\rm d}'}{Z_{\rm d}}\Big)d\zeta
\]
along any path in \(\Omega\). Then \(H(0)=0\), \(e^H=Z_{\rm s}^2/Z_{\rm d}\), and \(H=O(z^m)\). On \([0,1)\) every factor satisfies \(1+xf_i\ge1-x>0\), because \(1+f_i\ge0\). Hence \(Z(x)\ge(1-x)^{|B|}>0\), and \(Z(1)\) is the positive physical partition function. Thus \(H\) restricted to \([0,1]\) is the real logarithm, and \(H(1)=\kappa=\log(Z_{\rm s}(1)^2/Z_{\rm d}(1))\). The real part \(\operatorname{Re}H=2\log|Z_{\rm s}|-\log|Z_{\rm d}|\) is single-valued and harmonic on \(\Omega\) for any branch.

*Conformal size.* For a conformal map \(\varphi:\mathbb D\to\Omega\) with \(\varphi(0)=0\), put \(q(\Omega)=|\varphi^{-1}(1)|\). It does not depend on the choice of \(\varphi\) (rotations), it is the pseudo-hyperbolic distance of \(0\) and \(1\) in \(\Omega\), and it decreases when \(\Omega\) grows (Schwarz–Pick). For a disk \(D(c,R)\) with \(c-R<0<1<c+R\), the map \(\zeta=(z-c)/R\) sends \(0,1\) to \(-c/R,(1-c)/R\), so
\[
q=\frac{|\zeta_1-\zeta_0|}{|1-\bar\zeta_0\zeta_1|}=\frac{R}{R^2+c(1-c)} .
\]
For \(c=\frac12\) this is \(R/(R^2+\frac14)\): \(q=\frac{12}{13}\) at \(R=\frac34\) and \(q=\frac{2112}{2113}\) at \(R=\frac{33}{64}\). In exact arithmetic, \(q^m\le1/45\) first holds at \(m=48\) and \(m=8042\), respectively (`illustration.txt`). This confirms the PI's figures.

### 2. Theorem 1 (corridor inequality)

Let \(\Omega\), \(H\), \(q\) be as in §1, \(s=q^m\), and suppose \(-A_-\le\operatorname{Re}H\le A_+\) on \(\Omega\) with \(A_\pm\ge0\). (Since \(\operatorname{Re}H(0)=0\), both are nonnegative, and if either vanishes then \(H\equiv0\).) Then:

- (a) one-sided: \(\kappa\le 2A_+s/(1+s)\);
- (b) strip: \(\kappa\le\frac{2W}{\pi}\arctan\frac{s\sin b}{1-s\cos b}\), with \(W=A_++A_-\) and \(b=\pi A_-/W\); for \(A_+=A_-=A\) this is \(\kappa\le\frac{4A}{\pi}\arctan s\);
- (c) ratio form: if only \(Z_{\rm d}\) is zero-free on \(\Omega\) and \(|Z_{\rm s}^2/Z_{\rm d}|\le e^{A_+}\) there, then \(\kappa\le\log(1+se^{A_+})-\log(1+se^{-A_+})\).

*Proof.* Rotate \(\varphi\) so that \(w_1=\varphi^{-1}(1)=q>0\), and put \(g=H\circ\varphi\). Then \(g\) has a zero of order at least \(m\) at \(0\), and \(g(q)=H(1)=\kappa\) because \(H\) is single-valued on \(\Omega\).
(a) \(\operatorname{Re}g<A_+\) is equivalent to \(|g|<|2A_+-g|\), so \(u=g/(2A_+-g)\) maps \(\mathbb D\) into \(\mathbb D\) with a zero of order \(m\). Schwarz's lemma applied to \(u/w^m\) gives \(|u(q)|\le s\). Since \(u(q)=\kappa/(2A_+-\kappa)\) is real, \(\kappa\le2A_+s/(1+s)\).
(b) The map \(\zeta\mapsto\eta=\exp(i\pi(\zeta+A_-)/W)\) sends the strip \(-A_-<\operatorname{Re}\zeta<A_+\) onto the upper half plane, and \(\eta\mapsto(\eta-\eta_0)/(\eta-\bar\eta_0)\), \(\eta_0=e^{i\pi A_-/W}\), sends that onto \(\mathbb D\) with \(0\mapsto0\). The composite with \(g\) again has a zero of order \(m\). At real \(\zeta=\kappa\) its modulus is \(\sin(\pi\kappa/2W)/\sin(\pi(\kappa+2A_-)/2W)\le s\). Solving \(\sin a=s\sin(a+b)\) for \(a=\pi\kappa/2W\) gives \(\tan a=s\sin b/(1-s\cos b)\).
(c) \(G=(Z_{\rm s}^2/Z_{\rm d})\circ\varphi\) is analytic on \(\mathbb D\), \(|G|\le K:=e^{A_+}\), \(G(0)=1\), and \(G-1=e^g-1\) has a zero of order \(m\). Then \(h=(G/K-1/K)/(1-G/K^2)\) maps \(\mathbb D\) into \(\mathbb D\) with a zero of order \(m\), and \(G(q)=e^\kappa\) needs no branch. From \(h(q)\le s\) we get \(e^\kappa\le(1+sK)/(1+s/K)\). \(\square\)

Form (a) is the PI's \(H/(2M-H)\) variant. Form (c) admits zeros of \(Z_{\rm s}\) inside \(\Omega\), but its constant \(e^{A_+}\) is exponential in an extensive \(A_+\), so only (a) and (b) can survive growing volume. Since \(\sinh A\ge A\), (c) is never better than (a) on the same domain. In the pinned example the zero nearest to \(\frac12\) belongs to \(Z_{\rm d}\) in both markings (distance \(0.8870\) against \(0.8946\) for \(Z_{\rm s}\) in the original marking, \(1.3820\) against \(1.4803\) in the Haar-mean marking, floating), so (c) admits no larger disk about \(\frac12\).

The proof uses \(\varphi\) only through \(\varphi(0)=0\), \(\varphi(q)=1\), and zero-freeness of \(\varphi(\mathbb D)\). Any analytic \(\varphi\) with real coefficients works if the real path \(\varphi([0,q])\) reaches \(1\), with \(q\) the first such point. Univalence is not needed. This allows certified polynomial corridors; only disks are used below.

### 3. Theorem 2 (a priori form): dependence on volume and \(m\)

Let \(\Omega\) be as in §1 with \(\hat R=\sup_\Omega|z|<\infty\), and put \(K=\sum_{i\in B_{\rm s}}\log(1+\hat R\|f_i\|_\infty)\). Then \(\log|Z_{\rm s}|\le K\) and \(\log|Z_{\rm d}|\le2K\) on \(\Omega\), because \(|\mathbb E\prod(1+zf_i)|\le\prod(1+|z|\,\|f_i\|_\infty)\) and the double carries every mark twice. For \(q<r<1\),
\[
\kappa\le\frac{4A(r)}{\pi}\arctan\Big(\frac qr\Big)^m,\qquad A(r)=2K\,\frac{1+r}{1-r},
\]
and for \(m\ge2\), \(q<1-1/m\),
\[
\kappa\le\frac{48}{\pi}\,K\,m\,q^m<15.3\,Kmq^m .
\]

*Proof.* \(\log Z\circ\varphi\) is analytic on \(\mathbb D\), vanishes at \(0\), and has real part at most \(K_Z\), where \(K_Z=K\) for \(Z_{\rm s}\) and \(2K\) for \(Z_{\rm d}\). Borel–Carathéodory gives \(|\log Z(\varphi(w))|\le2K_Z|w|/(1-|w|)\). On \(|w|\le r\), with \(x=r/(1-r)\),
\[
\operatorname{Re}H\le 2K+2\cdot2Kx,\qquad -\operatorname{Re}H\le 2K+2\cdot2Kx ,
\]
both equal to \(A(r)\). Apply Theorem 1(b) to \(w\mapsto H(\varphi(rw))\), for which \(1\) sits at modulus \(q/r\). For the second display take \(r=1-1/m\) and use \(\arctan x\le x\) and \((2m-1)(m/(m-1))^m\le6m\). Equality holds at \(m=2\). For \(3\le m\le6\) the values are \(5.63m,5.53m,5.49m,5.47m\), and for \(m\ge7\) the bound \(e(2m-1)/(m-1)\le13e/6<6\) applies. \(\square\)

*Volume and \(m\).* \(K\le M\log(1+\hat RF)\) with \(M=n_{\rm c}|\Lambda|m\) marks (YM-R71: \(n_{\rm c}=6\), \(|\Lambda|=(2t)^3\)). In YM-R71's Wilson marks the magnetic norm is at most \(e^{\lambda w}-1\), so \(\log(1+\hat RF)\le\lambda w_{\max}+\log(1+\hat R)\). Thus
\[
\kappa\le\frac{48}{\pi}\,n_{\rm c}\,|\Lambda|\,m^2\,\big(\lambda w_{\max}+\log(1+\hat R)\big)\,q^m .
\]
Along the YM-R71 geometry \(|\Lambda|=(2t)^3\), \(m\approx t/\ell\), this tends to zero as soon as \(q\le\bar q<1\) and \(\hat R\) are uniform and \(t/\ell\gg\log t/\log(1/\bar q)\). The spatial volume, the period and the mark size cost only logarithms in \(m\). For comparison, YM-R71's cluster bound \(|\log Z(B;z)|\le|B|\) on \(|z|\le2\) gives \(\Omega=D(0,2)\), \(q=\frac12\), \(|\operatorname{Re}H|\le4M\), and Theorem 1(b) gives \(\kappa\le\frac{16M}{\pi}\arctan2^{-m}\le5.1M2^{-m}\), slightly better than YM-R71's \(8M2^{-m}\).

The PI's caution that a zero-free set alone does not control its logarithm is right in the following sense. Zero-freeness together with the trivial growth controls \(\log Z\) in the interior only extensively, with constant \(2K\) and the loss \((1+r)/(1-r)\). It gives no small bound. In the pinned example (§6) the exact boundary extremes of \(\operatorname{Re}H\) are \(10^{-2}\) to \(10^{0}\), whereas \(A(r)\ge2K\ge20\).

### 4. Lower bounds on \(q\)

**Lemma 3 (Koebe floor).** If \(\Omega\) is simply connected, contains \(0\) and \(1\), and omits a point at distance \(a\) from \(0\), then
\[
q(\Omega)\ge1+2a-2\sqrt{a(1+a)}\ge1-2\sqrt a .
\]
The same holds with \(0\) replaced by \(1\). Equality holds for \(\Omega=\mathbb C\setminus(-\infty,-a]\).

*Proof.* Write \(\varphi=\varphi'(0)k\) with \(k\) univalent, \(k(0)=0\), \(k'(0)=1\). The Koebe quarter theorem gives \(a\ge\operatorname{dist}(0,\partial\Omega)\ge|\varphi'(0)|/4\). The growth theorem \(|k(w)|\le|w|/(1-|w|)^2\) gives \(1=|\varphi(q)|\le4aq/(1-q)^2\), i.e. \(q^2-(2+4a)q+1\le0\). For the point \(1\), apply this to \(1-\Omega\). The extremal map is \(4aw/(1-w)^2\). \(\square\)

So a zero at distance \(a\) from either endpoint caps the decay of every corridor bound at about \(e^{-2m\sqrt a}\). In YM-R73's one-square scans with the original marking the branch points approach \(0\) roughly like \(\lambda_0(v)^{-w}\) (floating). There the corridor rate per slab would fall like \(e^{-cw/2}\). The Haar-mean marking moves the nearest zero of the pinned example from \(0.3874\) to \(1.548\). The Koebe floor then drops from \(0.3085\) to \(0.1349\), set by the zero at distance \(1.3867\) from \(1\). The corridor size is a property of the marking, while \(\kappa\) is not.

**Lemma 4 (a uniform corridor certifies a gap).** Fix a spatial box and equal slab widths \(\ell\). Suppose that for all large \(m\) there are corridors with \(q\le\bar q<1\) and \(\sup|z|\le\hat R\). Then \(r^\ell\le\bar q\), where \(r=\lambda_1/\lambda_0\) for the positive transfer of that box.

*Proof.* Theorem 2 gives \(\kappa_m\le Cm^2\bar q^m\), since \(K\) grows linearly in \(m\). YM-R72's Lemma B gives \(\kappa_m\ge\log(1+r^{m\ell})\). Its proof is short: with \(p_i=\lambda_i^{m\ell}/\sum_j\lambda_j^{m\ell}\), \(\kappa=-\log\sum p_i^2\ge-\log p_0\). Take \(m\)-th roots. \(\square\)

A corridor with \(q\) uniform in the spatial box is therefore at least a uniform spectral gap \(E_1\ge\log(1/\bar q)/\ell\) at slab width \(\ell\).

### 5. Certification

- *Zero-free closed disk.* For \(c=c_n/c_d\), \(R=R_n/R_d\), the integer polynomial \(D^np(c+R\zeta)\), \(D=c_dR_d\), is formed by Horner's rule. YM-R73's Schur–Cohn recursion (exact integers, content removed) counts its zeros in \(|\zeta|<1\). A completed count of \(0\) also excludes zeros on \(|\zeta|=1\).
- *Boundary extremes of \(\operatorname{Re}H\).* The upper semicircle is covered by two charts, \(z=c\pm R(\pm(1-t^2)+2it)/(1+t^2)\) with dyadic \(t\in[0,1]\). Conjugate symmetry (real coefficients) covers the lower half. At \(z=w/D\), \(w\) a Gaussian integer, the program forms \(\tilde p(y)=D^np(y/D)\) and its exact Taylor shift \(\tilde p(w+y)=\sum e_ky^k\), so \(p(z+h)=D^{-n}\sum e_k(Dh)^k\). It stores integer-square-root bounds on \(|e_0|\), an upper bound on \(|e_1|\), and \(|\operatorname{Re}e_k|+|\operatorname{Im}e_k|\) for \(k\ge2\). Every point of an arc of angle at most \(\pi\) lies within \(\frac\pi4\cdot\)chord \(<\frac{79}{100}\cdot\)chord of an endpoint. With \(\delta\) a dyadic upper bound for this, the remainder \(\sum_{k\ge1}m_k(D\delta)^k\) is summed exactly. The arc bounds are \(2\ln U_{\rm s}-\ln L_{\rm d}\) for \(\operatorname{Re}H\) and \(\ln U_{\rm d}-2\ln L_{\rm s}\) for \(-\operatorname{Re}H\), where \(U,L\) are the exact upper and lower bounds of \(|Z|\) on the arc. The scales \(D^n\) cancel because \(\deg Z_{\rm d}=2\deg Z_{\rm s}\), which is asserted. Arcs are bisected until each bound lies within \(1\%\) (absolute floor \(2\cdot10^{-5}\)) of the largest exact point value. The reported \(A_\pm\) are the largest arc bounds plus \(10^{-9}\).
- *Self-test.* For \(Z_{\rm s}=(3+z)^2\), \(Z_{\rm d}=(2+z)^4\) on \(|z|=1\), the exact extremes \(2\ln4\) and \(2\ln\frac{16}9\) are enclosed: \(2.772865\) against \(2.772589\), and \(-1.150717\) against \(-1.150728\) (`check.txt`).
- *Replays.* The original marking reproduces YM-R73 exactly: \(Z_{\rm s}(1)=3212756570871804481/12173449145352192\) and \([z^5]H=4734578257439990931827/535475251337913969159168\) (asserted). The Haar-mean marking divides every fine commutator factor by its Haar mean \(3/2\). It reproduces the PI's ARM annuli: no zero of \(Z_{\rm s}\) in \(|z|<26793/16384\) and two in \(|z|<53589/32768\); none of \(Z_{\rm d}\) in \(|z|<50733/32768\) and two in \(|z|<3171/2048\). It also reproduces the zero-free disks \(D(\frac12,\frac{33}{64})\) and \(D(\frac12,\frac34)\) for all four polynomials. The exact ratio \(Z_{\rm s}(1)^2/Z_{\rm d}(1)\) is identical in the two markings (asserted).

### 6. The pinned S3 one-cell example

The example is the S3 two-holonomy model of YM-R71 on the one-plaquette torus: \(v=1\), widths \((2,3,2,3,2)\), \(m=5\), \(\deg Z_{\rm s}=15\), \(\deg Z_{\rm d}=30\), exact \(\kappa=3.934237286\cdot10^{-3}\). Each slab carries two electric marks of norm \(5/2^w\) and one bridge-averaged magnetic mark. The magnetic norms are \(694/243\) (\(w=2\)) and \(18167/3042\) (\(w=3\)) in the original marking, and \(1561/2187\) and \(43769/41067\) in the Haar-mean marking (exact maxima over boundary data). "Margin" is the largest \(\eta\) with \(D(0,\eta),D(1,\eta)\) inside the disk. "Strip" and "one-sided" are Theorem 1(b) and (a) with the certified exact boundary extremes. "A priori" is Theorem 2 on the same disk, minimized over \(r\).

CERTIFY-TABLE

*Floating geometry* (`roots.txt`, guidance). Original marking: the zeros nearest the origin form a cluster near the negative axis. \(Z_{\rm s}\) has a real zero at \(-0.39456\) and zeros at \(-0.534\pm0.166i\), \(-0.653\pm0.160i\); \(Z_{\rm d}\) has zeros at \(-0.3868\pm0.0221i\) and four more pairs with \(|z|<0.70\). The remaining zeros have \(|z|>2.9\). Haar-mean marking: the nearest zeros are \(0.7372\pm1.3615i\) (\(Z_{\rm d}\)) and \(0.7327\pm1.4621i\) (\(Z_{\rm s}\)).

*Certified Koebe floors and the universal failure.* The certified distances of the nearest zero of \(Z_{\rm s}Z_{\rm d}\) are \(\le0.3873896\) from \(0\) and \(\le1.3869339\) from \(1\) (original), and \(\le1.5482815\) and \(\le1.3866676\) (Haar-mean). Lemma 3 gives \(q\ge0.308546\) and \(q\ge0.134921\) for every admissible corridor, so \(q^5\ge2.80\cdot10^{-3}\) and \(\ge4.47\cdot10^{-5}\). Every corridor contains \(1\), so \(\hat R\ge1\) and \(K\ge K(1)=\sum\log(1+\|f_i\|_\infty)\), which is \(14.7403\) and \(9.8747\). Theorem 2's bound is increasing in \(K\) and \(q\) for each \(r\). A monotone grid bound over \(r\) gives, for **every** simply connected zero-free corridor, a priori bound \(\ge2.862\) (original) and \(\ge3.065\cdot10^{-2}\) (Haar-mean), both above \(1/45=2.222\cdot10^{-2}\).

*The degenerate optimum of the boundary-extreme form.* The floating scan (`scan.txt`) minimizes Theorem 1(b) over disks. Without a margin constraint the minimum is \(\approx\kappa\), attained by disks whose boundary passes next to \(z=1\). As the disk shrinks to the segment, \(q\to1\) and the bound tends to \(A_+\to\max_{[0,1]}H=\kappa\); the inequality then restates the value at \(1\). The scan therefore reports margin classes. The best floating values are \(5.8\cdot10^{-3}\) and \(7.8\cdot10^{-3}\) (original, margins \(\ge\frac18,\frac14\); no zero-free disk has margin \(\frac12\), since a zero lies at distance \(0.387\) from \(0\)), and \(5.1\cdot10^{-3}\), \(6.5\cdot10^{-3}\), \(1.12\cdot10^{-2}\) (Haar-mean, margins \(\ge\frac18,\frac14,\frac12\)).

### 7. Growing \(m\) at fixed disks

FAMILY-TABLE

### 8. What could be uniform, and comparison with YM-R20 and YM-R71

Theorem 2 separates three inputs:

- the growth constant \(K\), which is trivial, extensive, and uniform per mark;
- the Borel–Carathéodory loss \((1+r)/(1-r)\approx2m\);
- the conformal size \(q\) of a zero-free simply connected corridor.

Only the last can fail to be uniform. If it is uniform, the boundary supremum of \(\operatorname{Re}H\) is controlled at cost \(K\), and \(\kappa\to0\) needs only \(m\gg\log(|\Lambda|m)\). A small, non-extensive bound on \(\sup_\Omega|H|\) is not needed and would itself be the conclusion in complex form. In the finite example it is available only because the exact boundary values are computed.

The candidate estimate is therefore a volume-uniform zero-free neighborhood of \([0,1]\), of bounded size, for the marked short and doubled slab polynomials. Three conditions are necessary, at least in these finite models.

1. A uniform gap at slab width \(\ell\) (Lemma 4). At isotropy \(\ell\) must then exceed a fixed multiple of the correlation length.
2. A marking whose zeros stay at distance of order one from \(0\) and \(1\) (Lemma 3). The original marking fails this in YM-R73's one-square scans as \(w\) grows; the Haar-mean marking repairs it in the pinned example.
3. No pinching of the segment by conjugate zero pairs as the spatial box grows. YM-R73's \(2\times2\) torus has zeros at \(0.72\pm0.57i\). YM-R74m reports that every tested scalar normalization of that torus keeps zeros inside the unit disk, while \(D(\frac12,\frac{33}{64})\) stays zero-free. That disk has \(q=2112/2113\). By Theorem 2 it would need \(m\gtrsim2113\log(Km)\), about \(2\cdot10^4\) slabs.

For finite-range spin systems, Dobrushin and Shlosman's complete analyticity relates uniform zero-free neighborhoods for complex local perturbations to strong mixing (from memory, unverified). An analogue for the interpolating slab measures \(z\in[0,1]\) is the conceivable route to a uniform \(q\). It is open for lattice gauge theory, and by Lemma 4 it is at least as strong as a uniform gap.

*YM-R20* uses a different analytic parameter, the common complex coupling of five plaquette orientations. Its hypothesis is a chain of zero-free disks \(|z-x|<8a(1+x)\) along \([0,\beta]\), uniform in volume. It bounds the logarithms by tilting, \(\operatorname{Re}\log Z(x+w)/Z(x)\le M|w|\), the analogue of the growth constant \(K\) here. It propagates smallness from a cluster-expansion disk at \(0\) by three circles, losing a factor \(2^{-J}\) in the exponent after \(J\) steps. Here the smallness at \(0\) is the exact zero of order \(m\). One Schwarz step on one simply connected corridor replaces the chain, and the loss is \(q^m\). Both criteria reduce to a volume-uniform zero-free neighborhood of a real segment. Neither is established for four-dimensional SU(2).

*YM-R71* is the case \(\Omega=D(0,2)\) with a cluster-expansion bound in place of \(K\) (§3). Its window \(|\lambda|\le c/(1+\beta)\) is where that disk is zero-free uniformly.

### Commands

From `Rust/exact-transfer`, with a private build directory:

```
cargo build --release --offline --example ym_r74_segment_corridor --target-dir <build>
B=<build>/release/examples/ym_r74_segment_corridor
$B check        > check.txt          # replays, ARM annuli, self-test; a few seconds
$B illustration > illustration.txt   # q^m <= 1/45 thresholds, exact
$B roots        > roots.txt          # floating roots, certified Koebe floors, universal a priori floor; about 35 s
$B scan         > scan.txt           # floating scan of disks (guidance); about 10 s
$B certify      > certify.txt        # certified corridors, both markings; about 5 min
$B family       > family.txt         # growing m at fixed disks; FAMILY-TIME
```

## Not done / not checked

- No growing-volume statement of any kind. The models are the one-cell S3 example and its equal-width family. The Z2 strips and tori were not treated (the Z2 and S3 scalar normalization belongs to the Mac worker, YM-R74m).
- Only disks were certified. Polynomial or slit-type corridors (§2, last paragraph) could approach the Koebe floor more closely. The universal lower bounds of §6 already cover every corridor for Theorem 2 as stated.
- Theorem 2 uses the supremum of the trivial growth bound. A Poisson-integral version using the \(|z|\)-dependent bound along the boundary would lower \(K\) by a modest factor. It cannot remove the extensive constant.
- The textbook locations of the Schwarz lemma, Borel–Carathéodory, and Koebe's quarter and growth theorems were not opened in this session.
- The arctangent and logarithms in the final bounds are double precision with margins, not interval arithmetic.
- SU(2) was not computed.

## Questions for the strategist

1. Theorem 2 reduces every slab-continuation route to one estimate: a volume-uniform zero-free corridor of bounded conformal size \(q\). By Lemma 4 that estimate contains a uniform gap at width \(\ell\). Should the next packet test \(q\) directly in the smallest closed geometry with nearly degenerate sectors (\(3\times3\) Z2 torus, dual representation), with the marking fixed in advance? The issue is whether conjugate zero pairs pinch \([0,1]\) as the side grows.
2. The Haar-mean marking moves the S3 zeros away from \(0\), but YM-R74m finds that it does not do so on the \(2\times2\) torus. Is a marking with a *volume-dependent* reference law (the YM-R72 question) the only way to keep the Koebe floor of Lemma 3 bounded away from one?
