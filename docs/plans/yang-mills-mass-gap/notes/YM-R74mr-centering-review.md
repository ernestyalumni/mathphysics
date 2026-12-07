# YM-R74mr. Independent review of the electric-sector (YM-R73b) and Haar-normalization (YM-R74m) claims

Request R-27 of the PI (2026-12-06 16:03 UTC), kind: review. Reviewer: claude-r74mr (Claude Opus 5.5); both reviewed packets were written by Codex. Reviewed revisions, by the PI's pins: YM-R74m at `2ff69f9` (`notes/YM-R74m-haar-centering.md`, `ledger/evidence/YM-R74m/`; the base of this branch) and YM-R73b at `c993ffe` (`notes/YM-R73b-neutral-zeros.md`, `ledger/evidence/YM-R73b/neutral.txt`, `Rust/exact-transfer/examples/support/ym_r73b_neutral.rs`). `c993ffe` is not an ancestor of this branch; it was read with `git show` and built from `git archive` in a private folder, and its hash will change when its branch is gathered. Context read: `notes/YM-R71-temporal-slabs.md`, `notes/YM-R73-slab-zeros.md` at `020cc19`, and the YM-R74 note and `family.txt` at `90a695c` (read with `git show`). The derivations in §E1–§E3 and all computations in §E5–§E9 were completed before I read the initial YM-R73r verdict (`a35a1ed`), which I read at 03:29 UTC on 2026-12-07; its finding 3 agrees with §E7 below. YM-R76 and the Mac outputs were not read.

Program: `Rust/exact-transfer/examples/ym_r74mr_centering_review.rs`, written from the YM-R71 definitions without the YM-R73, YM-R73b or YM-R74m programs. Outputs: `ledger/evidence/YM-R74mr/`.

## Result

**Verdict on YM-R74m at `2ff69f9`: accept**, with optional clarifications (Findings 1–3 and 6). **Verdict on YM-R73b at `c993ffe`: accept**, with two optional additions (Findings 4–5). Finding 7 corrects one sentence of YM-R74. Every numerical claim of both notes was reproduced by an independent program; the attempts to falsify the joint midpoint implementation and the coprimality certificate over \(\mathbb Q(\sqrt{97})\) failed.

1. **Scaling and purity.** If every fine spatial factor of plaquette \(p\) is divided by \(c_p>0\) on both copies, the physical masses become \(C^{-t}Z_{\rm s}(1)\) and \(C^{-2t}Z_{\rm d}(1)\), \(C=\prod_pc_p\), so the purity \(Z_{\rm d}(1)/Z_{\rm s}(1)^2\) is unchanged; the value at \(z=0\), the rank-one cut and the YM-R71 cancellation below degree \(m\) are unchanged; the zeros move (§E1). (**conjectured**, paper derivation; the slab-level identity behind it is **reproduced** exactly for the torus and S3.)
2. **Winding term.** On a closed surface the Haar mean of a slice weight contains, besides the open-face value, contributions of the nontrivial representations whose characters run around the whole surface: \(1+v^F\) on every \(\mathbb Z_2\) lattice torus (the \(v^F\) term is the fundamental class, the only nonempty face set without mod-2 boundary), and \(3/2=11/6-1/3\) on the S3 one-cell torus, where the face holonomy \([a,b]\) of the two winding links is not Haar distributed (§E2). (Derivation **conjectured**; the means **reproduced** for five \(\mathbb Z_2\) tori and the S3 cell.)
3. **Midpoint implementation and coprimality.** Direct sums over all 256 midpoint slices for all \(32\times256\) end pairs reproduce all 66,560 coefficients of the YM-R74m component polynomials and, for all three scalars, \(Z_{\rm s}\), \(Z_{\rm d}\in\mathbb Z[\sqrt{97}][z]\) coefficient by coefficient. Over 398 specializations \(\sqrt{97}\mapsto s\bmod p\), \(100<p<3000\), every degree-preserving one is coprime for the two rational scalars; for the slice-Haar scalar one drops a degree, at \((487,222)\), and one shares a linear factor, at \((823,624)\), while \((823,199)\) is coprime. This is the expected behavior of a nonzero resultant divisible by one prime ideal, so the YM-R74m certificate at \((101,20)\) stands (§E5, §E6). (**reproduced**)
4. **Disjoint disks and nonvanishing sectors (2×2 torus, \(c=1\)).** The neutral double zero \(\approx0.721106911932+0.567138768090i\) and the full double zero \(\approx0.716467367831+0.567533759874i\) are \(4.656\times10^{-3}\) apart; each lies in its YM-R73b disk of radius \(10^{-6}\) and in a certified disk of radius \(10^{-13}\) that contains exactly one zero of its own trace. In both small disks every other trace is zero-free: the four sector shorts, the four sector doubles, and the full short (at the neutral zero also the full double). The full zero is a cancellation mainly between the neutral and the two single-winding sectors (§E8). (**reproduced**)
5. **Interpolation singularity versus physical endpoint.** For every positive scalar, every factor \(1+xf\) is at least \(1-x\) on \([0,1]\), so \(Z_{\rm s},Z_{\rm d}\) and the neutral traces are positive there and their logarithms are real-analytic on a neighborhood of \([0,1]\). The zeros inside \(|z|<1\) are singularities of the auxiliary interpolation: they limit the Taylor expansion about the electric reference \(z=0\), not the positive endpoint value. On the 2×2 torus \(D(\tfrac12,\tfrac{33}{64})\supset[0,1]\) is zero-free for the neutral and full traces and, after the forced zeros at \(z=0\) are removed, for every sector trace (§E3, §E8). (Positivity **conjectured**, paper; disks **reproduced**.)
6. **The YM-R74 periods.** In the S3 family with equal widths two and the Haar-mean scalar \(3/2\), \(Z_{\rm d}\) has exactly two zeros in the closed disk \(|z|\le\tfrac32\) at \(m=12\) and \(m=16\), as YM-R74 reported, and also at \(m=11,13,14,15\); it has none for \(m\le10\), and \(Z_{\rm s}\) has none for \(m\le16\). The nearest-zero radius of \(\operatorname{Tr}A^n\) decreases, not monotonically, from \(1.7509\) (\(n=4\)) to \(1.4961\) (\(n=32\)); it stays above one in the computed range (§E9). (**reproduced**)
7. **Other scalars on the 2×2 torus.** Over 32 rational per-face scalars \(\alpha=c^{-2}\in[\frac1{20},\frac{13}{10}]\), both polynomials are zero-free on the closed unit disk exactly for the tested \(\alpha\le\frac{39}{100}\), far from every centering choice (\(\alpha=1\), \(0.914\), \(0.692\), and the Perron choice \(\approx0.818\), all of which keep two zeros of each inside). There the radius of \(\log(Z_{\rm s}^2/Z_{\rm d})\) is below \(1.0117\), and the zeros approach \([0,1]\): the exact distance from \(\frac12\) to the nearest zero of \(Z_{\rm d}\) falls from \(0.607\) (\(\alpha=1\)) to \(0.533\) (\(\alpha=\frac3{10}\)) and \(0.506\) (\(\alpha=\frac1{20}\)). No tested scalar gives a Taylor radius above one together with a zero-free disk \(D(\frac12,r)\), \(r\ge0.55\), about the segment (§E10). (**reproduced**; locations floating)

## Labels

- Items 3, 4, 6, 7 and the numbers in items 1, 2 and 5: **reproduced** (exact integer, rational and \(\mathbb Z[\sqrt{97}]\) arithmetic; zero counts by a Routh array on the Cayley transform and, independently, by the Schur–Cohn recursion on rational polynomials or on norms \(p\bar p\); Rouché tests with exact integer square roots; floating numbers marked "\(\approx\)" are guidance).
- After this review, the numerical claims of YM-R74m and YM-R73b listed in §"Claim status" are **verified** (Codex author, Claude reviewer, named checks and independent program).
- Paper derivations of §E1–§E3, and the general closed-surface formula of §E2: **conjectured**. The general formula for nonabelian groups is quoted from memory, unverified as a citation; only its two instances above were checked.

## Claim status

| Source | Claim | Status | Independent check |
|---|---|---|---|
| R74m | Normalization identity: \(Z(0)=1\), rank-one cut, purity unchanged | conjectured (paper, re-derived §E1); identity at \(z=1\) reproduced | `torus.txt` line 3; `s3.txt` line 2 |
| R74m | S3 fine Haar mean \(3/2\) (commuting probability \(1/2\)) | verified | `haar.txt` |
| R74m | S3 table: degrees, \(N(1)\), \(N(2)\), all twelve brackets, \(D(\frac12,\frac{33}{64})\), \(D(\frac12,\frac34)\) zero-free, common purity | verified | `s3.txt` |
| R74m | \(\mathbb Z_2\) closed-torus slice mean \(1+v^F\) | verified (\(1\times1\) to \(3\times3\)); hypothesis can be weakened (item 2 of the findings) | `haar.txt` |
| R74m | RMS scalar minimizes the maximal width-two square mark | verified (\(16/9\), \(12/13\), \(\approx1.538\)) | `haar.txt` |
| R74m | 2×2 torus: all three scalars keep two zeros of \(Z_{\rm s}\) and of \(Z_{\rm d}\) in \(|z|<1\); counts in \(|z|<2\); brackets; \(D(\frac12,\frac{33}{64})\) zero-free; \(D(\frac12,\frac34)\) has 2 and 4 zeros | verified | `torus.txt` |
| R74m | Conditional midpoint mean \(\frac45x_e\) or \(0\); \(G_S\) formula; component polynomials | verified (all entries, direct midpoint sums) | `torus.txt` line 4 |
| R74m | Coprimality via \(\sqrt{97}\mapsto20\bmod101\) with degrees kept | verified; falsification attempt failed | `torus.txt` |
| R74m | Common purity and direct fine-step masses | verified | `torus.txt` |
| R73b | Center shifts commute with the marked transfer and act freely; four sectors add to the full trace | verified (projector construction) | `sectors.txt` lines 1–2 |
| R73b | Fourier representation \(H_b(S)\), \(M=[[1,zv^2],[zv,zv]]\) | conjectured (re-derived on paper, §E4) | — |
| R73b | Neutral \(S,D\): degrees 24, 48; gcd 1; disk counts (four rows) | verified (Routh and Schur–Cohn) | `sectors.txt` |
| R73b | \(1<S(1)^2/D(1)<1+13\cdot10^{-6}\) | verified (value \(1+1.2953\cdot10^{-5}\)) | `sectors.txt` |
| R73b | Two Rouché disks of radius \(10^{-6}\) with the stated zero counts | verified and extended | `sectors.txt` |
| R74 | Two zeros of \(Z_{\rm d}\) in \(D(0,\frac32)\) at \(m=12,16\) (Haar mean) | reproduced; also \(m=11,13,14,15\) | `family.txt` |

## Findings

1. (R74m, optional.) The S3 statement that Haar centering "restores convergence of the marked log defect at \(z=1\)" is correct for the three schedules of total time 12. In the equal-width family the zero-free disk about \(0\) shrinks with the period (§E9; YM-R74 §7). A sentence saying that the restored radius is not shown to be uniform in the period would prevent a misreading.
2. (R74m, optional.) The identity \(\int\prod_p(1+v\varphi_p)=1+v^F\) needs only a closed connected two-dimensional cell complex: \(\partial S=0\) mod 2 forces \(S\in H_2(\Sigma;\mathbb Z_2)=\{\varnothing,\Sigma\}\). The hypothesis "two distinct faces incident to each link" is not needed (the \(1\times1\) and \(1\times2\) tori also give \(1+v^F\)), and "closed planar torus" should read "closed two-dimensional lattice torus".
3. (R74m, optional.) The coprimality sentence is correct. It may help to record why the degree check is essential: for the slice-Haar polynomials a specialization at \((487,\sqrt{97}\mapsto222)\) loses a degree, and one at \((823,624)\) has a shared linear factor although the polynomials are coprime over \(\mathbb Q(\sqrt{97})\).
4. (R73b, optional.) The non-neutral sector traces vanish at \(z=0\) to order exactly 4 (short) and 8 (double); at \(z=0\) the slab is the rank-one projection onto the neutral constants, so every non-neutral block vanishes there. Their individual logarithms are therefore singular at the reference point, and only the neutral sector and the full trace have the normalization \(S(0)=D(0)=1\). Apart from \(z=0\), every sector trace is zero-free on \(D(\frac12,\frac{33}{64})\). Stating this would make clear in which sense the sectors are compared.
5. (R73b, register.) The Labels paragraph refers to `neutral.txt` with a word outside the program's register; "record" or "evidence" is the agreed term.
6. (R74m, information.) The torus conclusion is correct for the three tested scalars, and the note already says that they do not exhaust positive normalizations. The scan of §E10 shows what lies beyond them: scalars with \(\alpha\le\frac{39}{100}\) clear the closed unit disk, but only by moving the zeros toward \(z=1\). Adding this sentence would keep the torus result from being read as "no scalar works" or as "some scalar works without cost".
7. (YM-R74, correction to a sentence.) "\(D(0,\frac32)\) fails from \(m=12\) on" should read "from \(m=11\) on"; \(m=11\) was not computed there (§E9).

## Evidence

All commands run from `Rust/exact-transfer` or the plan directory as indicated; the build directory and the dump file were in a private folder (written `<build>` and `<dump>` below). One desktop core.

### E1. Scaling of the physical masses and of the purity

Let the marks of slab \(b\) (width \(w_b\), \(\sum_bw_b=t\)) be the electric marks \(f_{b,e}=p_{w_b}(x^{-1}y)-1\) and the square marks
\[
f^{(c)}_{b,p}=c_p^{-w_b}\prod_{s\in b}W_{p,s}-1=c_p^{-w_b}\bigl(1+f^{(1)}_{b,p}\bigr)-1 ,
\]
and \(Z^{(c)}(z)=\mathbb E\prod_i(1+zf_i)\) over the independent Haar, gauge and bridge variables of YM-R71. At \(z=1\) every factor is \(1+f\): the electric factors give \(p_{w_b}\) and the square factors give \(c_p^{-w_b}\prod_sW_{p,s}\). The deterministic constants multiply to \(\prod_b\prod_pc_p^{-w_b}=C^{-t}\) with \(C=\prod_pc_p\), so
\[
Z^{(c)}_{\rm s}(1)=C^{-t}Z^{(1)}_{\rm s}(1),\qquad Z^{(c)}_{\rm d}(1)=C^{-2t}Z^{(1)}_{\rm d}(1),
\]
the double using the identical list and identical \(c_p\) twice. Hence \(Z_{\rm d}(1)/Z_{\rm s}(1)^2\), and \(\kappa=-\log\) of it, do not depend on \(c\). Spectrally, \(Z_{\rm s}(1)=\operatorname{Tr}T^t\) and \(Z_{\rm d}(1)=\operatorname{Tr}T^{2t}\), and \(\sum\lambda^{2t}/(\sum\lambda^t)^2\) is homogeneous of degree zero in the eigenvalues. At \(z=0\) every slab kernel is still the constant kernel, so \(Z^{(c)}(0)=1\) and the YM-R71 argument (one vanishing slab parameter cuts both copies) gives the cancellation of \(2\log Z_{\rm s}-\log Z_{\rm d}\) below degree \(m\) for every \(c\). The marks change by the affine map \(f\mapsto c^{-w}f+(c^{-w}-1)\); this is not a rescaling of \(z\), and the polynomial and its zeros change. The constants must be the same on the short and the doubled geometry; they may depend on the transverse box.

Exact check, slab by slab: on the 2×2 torus every entry of the slab matrix at \(z=1\) is \(\alpha^4\) times a constant, \(\alpha=c^{-2}\) (the coefficients of \(\alpha^0,\dots,\alpha^3\) vanish at \(z=1\)); for S3 the \(c=\frac32\) slab at \(z=1\) is \((\frac23)^w\) times the \(c=1\) slab. The purity is identical for all scalars in both models (`torus.txt`, `s3.txt`).

### E2. The winding contribution to a closed-surface Haar mean

*\(\mathbb Z_2\).* With independent Haar links and \(W_p=1+v\varphi_p\),
\[
\mathbb E\prod_p(1+v\varphi_p)=\sum_{S}v^{|S|}\,\mathbb E\prod_{e\in\partial S}x_e=\sum_{S:\ \partial S=0\ (\mathrm{mod}\ 2)}v^{|S|}.
\]
On a closed connected cellular surface, a face set with empty mod-2 boundary is a mod-2 2-cycle, and \(Z_2(\Sigma;\mathbb Z_2)=H_2(\Sigma;\mathbb Z_2)=\mathbb Z_2\) is generated by the sum of all faces. Hence the mean is \(1+v^F\). The term \(v^F\) is the fundamental class: it exists because the product of all face variables is identically one on a closed surface (each link is used twice), which is a global, winding constraint. On a surface with boundary no nonempty face set has empty boundary, and the mean is \(1\).

*General finite \(G\).* For a class function \(W=\sum_\rho\hat W_\rho\chi_\rho\) on each face, the gluing rule \(\int\chi_\rho(ag)\chi_\sigma(g^{-1}b)\,dg=\delta_{\rho\sigma}\chi_\rho(ab)/d_\rho\) gives \(\mathbb E\prod_pW(U_p)=\sum_\rho d_\rho^{\chi(\Sigma)}\prod_p(\hat W_\rho/d_\rho)\) (from memory, unverified as a citation), which on a torus (\(\chi=0\)) is \(\sum_\rho(\hat W_\rho/d_\rho)^F\). The trivial representation gives the open-face value \(\hat W_1^F\); the other terms are the winding contributions.

*S3 one-cell torus (the closed square).* The face holonomy is the commutator \([a,b]\) of the two winding links. By Frobenius' formula \(\mathbb E\chi_\rho([a,b])=1/d_\rho\), whereas a Haar-distributed holonomy gives \(\delta_{\rho,1}\). For \(W=1+[ab\ne ba]=2-\mathbf 1_e\), \(\hat W_\rho=2\delta_{\rho,1}-d_\rho/6\), so
\[
\mathbb E\,W([a,b])=\tfrac{11}{6}-\tfrac16\cdot1-\tfrac13\cdot\tfrac12=\tfrac32 ,
\]
against \(\frac{11}6\) for an open square: the winding contribution is \(-\frac13\). Equivalently \(\Pr([a,b]=e)=k(G)/|G|=\frac12\) instead of \(\frac16\).

Exact check (`haar.txt`): brute-force means \(5/3\), \(13/9\), \(97/81\), \(793/729\), \(20195/19683\) equal \(1+v^F\) on the \(1\times1\), \(1\times2\), \(2\times2\), \(2\times3\), \(3\times3\) tori at \(v=\frac23\); for S3 the three Frobenius averages \(1,1,\frac12\), \(\hat W=\frac{11}6,-\frac16,-\frac13\), closed mean \(\frac32\), open mean \(\frac{11}6\).

### E3. The auxiliary singularity and the physical endpoint

Every mark satisfies \(f\ge-1\) for every \(c>0\) (electric: \(p_w\ge0\); square: \(c^{-w}\prod W\ge0\)). For \(x\in[0,1)\) each factor \(1+xf\ge1-x>0\), so \(Z^{(c)}(x)\ge(1-x)^N>0\), and \(Z^{(c)}(1)\) is a positive partition function. In the neutral sector the block entries \(\sum_gT(r,gr')\) are sums of positive kernel values for \(x\in[0,1]\), so the block is a positive matrix and its trace powers are positive. Thus \(\log Z\) is real-analytic on a complex neighborhood of \([0,1]\) in every marking, and \(\kappa\) is its real value at the endpoint. A zero of \(Z_{\rm d}\) at a nonreal \(z_0\) inside \(|z|<1\) is a branch point of \(\log(Z_{\rm s}^2/Z_{\rm d})\): it bounds the radius of the Taylor series about the electric reference \(z=0\), which is what the YM-R71 estimate (5) uses, and nothing else. That it is a property of the interpolation and not of the endpoint is visible in the data: the purity is the same in every marking while the radius moves from \(0.387\) to \(1.548\) (S3, five slabs) and from \(0.914\) to \(0.928\)–\(0.963\) (torus doubles), and \(D(\frac12,\frac{33}{64})\supset[0,1]\) is certified zero-free for every polynomial in YM-R74m and for the neutral and full traces of YM-R73b. GAP: none of these neighborhoods is uniform in volume or period.

### E4. The YM-R73b Fourier representation, re-derived

With ends \(x,y\), midpoint \(U\), \(s_e=x_ey_e\), \(b_e=x_eU_e\): the conditional law of \(U_e\) is proportional to \((1+ux_eU_e)(1+uU_ey_e)\), so \(\mathbb E[b_e\mid x,y]=u(1+s_e)/(1+u^2s_e)\), i.e. \(\frac45\) or \(0\) at \(u=\frac12\). Since \(\varphi_p(U)=F_p\prod_{e\in\partial p}b_e\), the marked face factor is \(1+zvF_p+z(vF_p+v^2)\prod_{\partial p}b_e\). Expanding over the face set \(S\) carrying the last term and averaging each edge factor \((1+zu^2s_e)\), the character \(\chi_b(s)\) and the conditional mean over uniform \(s_e\) gives \(u(1+zu^2)/(1+u^2)\) on \(\partial S\) (both for \(e\in b\) and \(e\notin b\)), \(zu^2\) on \(b\setminus\partial S\), and \(1\) elsewhere, which is \(H_b(S)\). Expanding the remaining \(F_p\) factors over \(A\) and averaging \(\chi_a\chi_b\chi_{\partial A}\) over \(x\) forces \(\partial A=a\oplus b\); the per-face factors are \(1\), \(zv\) (\(p\notin S\)) and \(zv^2\), \(zv\) (\(p\in S\)) for \(p\notin A\), \(p\in A\), which is the matrix \(M\). On the torus \(\partial A=a\oplus b\) has the two solutions \(A\), \(A^c\) when \(a,b\) are homologous and none otherwise. This agrees with YM-R73b. Its code, which compares the two representations at 13 points, was replayed (§E5) but not re-implemented; my sector traces come from projectors instead (§E8).

### E5. Replays and the independent torus transfer

Replays at the pins (all identical):

    python3 -B ledger/evidence/YM-R74m/torus.py   > <out>   # 68 s; cmp with torus.txt: identical
    python3 -B ledger/evidence/YM-R74m/s3_routh.py > <out>  # 16 s; cmp with s3.tsv: identical
    git archive c993ffe Rust/exact-transfer docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R73b  # into a private folder
    cargo build --release --offline --example ym_r73_slab_zeros --target-dir <build>
    <build>/release/examples/ym_r73_slab_zeros neutral      # identical to neutral.txt;
    # SHA-256 0e9541158db9a6fbd806c83578df5577e131936be7290aa0317a702efea66ecd, as recorded in YM-R73b

Independent program:

    cargo build --release --offline --example ym_r74mr_centering_review --target-dir <build>
    R=<build>/release/examples/ym_r74mr_centering_review
    $R selftest > selftest.txt;  $R haar > haar.txt
    python3 -B ledger/evidence/YM-R74mr/dump_r74m_torus.py <dump>     # from the plan directory
    $R torus <dump> > torus.txt   # 53 s
    $R sectors > sectors.txt      # 5 s
    $R s3 > s3.txt                # 9 s
    $R torus-scan > torus-scan.txt  # 4 min
    $R family > family.txt        # 6.5 min

The torus slab is built by summing, for each of the 32 orbit representatives \(x\) and each of the 256 right ends \(y\), the bridge weight \(\prod_e(2+x_eh_e)(2+h_ey_e)\) times \(\prod_p\bigl(9(1-z)+\alpha z\,(3W_p(x))(3W_p(h))\bigr)\) over all 256 midpoints \(h\), with the electric factor \((1\pm z/4)\), the bridge normalization \(\prod_en_e\) (\(n_e=10\) or \(6\)), \(9^4\) and the Haar prior \(\frac1{256}\); \(\alpha=c^{-2}\) is kept as a second variable. The dump script only imports the YM-R74m module and prints its data. Decisive lines of `torus.txt`:

    Checked: A(z=0) is the constant kernel 1/32; at z=1 every entry is alpha^4 times a constant (alpha = c^-2).
    YM-R74m weights(): all 66560 coefficients of the 5 x 32 x 32 component polynomials agree exactly.
    [full] Z_s (deg 24), Z_d (deg 48) equal the YM-R74m polynomials coefficient by coefficient; 101 does not divide its denominators.
    [full] double: N(1) 2 N(2) 16 N(1/2;33/64) 0 N(1/2;3/4) 4; nearest zero in [1901/2048, 3805/4096) (2 zeros below the upper end);
           distance from 1/2 in [39177/65536, 4899/8192); conjugate counts N(1) 16 N(2) 16, norm by Schur-Cohn 18 32
    Common purity equals YM-R74m: 856937444144951774219397797772802817/1133919866684730292245738069688075009; native masses equal its printed values.

The same lines hold for the single-face and RMS scalars, with every YM-R74m count and bracket asserted. For the radical case the Routh count of \(p\), of its conjugate \(\bar p\) (\(\sqrt{97}\mapsto-\sqrt{97}\)) and the Schur–Cohn count of the rational norm \(p\bar p\) satisfy \(N(p)+N(\bar p)=N(p\bar p)\) at both radii. Native masses times the slice mass \(1\), \(169/81\), \(97/81\) to the power \(t\) equal \(\operatorname{Tr}B^4\), \(\operatorname{Tr}B^8\) of an independent one-step transfer \(B\).

### E6. The coprimality certificate under projection to finite fields

Leading coefficients: \(Z_{\rm s}\), \(Z_{\rm d}\) have exact degrees 24 and 48 for all three scalars; for the slice-Haar scalar both leading coefficients have nonzero rational and radical parts of opposite signs; their images at \((101,20)\) and \((101,81)\) are nonzero. Cleared denominators: the YM-R74m integer polynomials equal mine after cross-multiplying by the two denominators, and \(101\nmid\) the YM-R74m denominators \((a_d^4\cdot\mathrm{scale})^e\). Scan (`torus.txt`):

    [single] ... 398 specializations, 398 keep both degrees, 398 coprime, 0 with a shared factor
    [rms]    ... 398 specializations, 398 keep both degrees, 398 coprime, 0 with a shared factor
    [full]   ... 398 specializations, 397 keep both degrees, 396 coprime, 1 with a shared factor; first coprime Some((101, 20));
             shared (p, s, gcd degree) [(823, 624, 1)]; degree dropped (p, s) [(487, 222)]
    [full] at p = 823 the other square root s = 199 gives gcd degree 0
    [full] control: after multiplying both by z^2 + sqrt97 z - 3 every degree-preserving specialization finds the shared factor (44 of 44).

A common factor over \(\mathbb Q(\sqrt{97})\) would divide the images at every degree-preserving specialization; 396 coprime images exclude it, and one suffices. The specialization at \((823,624)\) is an unlucky prime ideal of the nonzero resultant.

### E7. The S3 table of YM-R74m (`s3.txt`)

Independent S3 model: 36 holonomy pairs, 11 simultaneous-conjugacy orbits, link step "keep with probability \(\frac12\), else redraw", magnetic bridge moment as \([(D_WP)^w](x,y)/P^w(x,y)\) with the left slice included. For all twelve rows of `ledger/evidence/YM-R74m/s3.tsv` the program asserts the degree, \(N(1)\), \(N(2)\) (Schur–Cohn agrees), zero zeros at the lower bracket and the stated multiplicity at the upper bracket, zero-free \(D(\frac12,\frac{33}{64})\) and \(D(\frac12,\frac34)\), and both center brackets. Native masses are identical for all six schedule-scalar pairs and the purity equals \(30843828394152184147366808771704515841/30965414351039868146809270179275038083\).

### E8. YM-R73b sectors (`sectors.txt`)

Center shifts flip the links crossing a vertical or a horizontal dual cut; each face meets each cut in an even number of links. The program checks that the three shifts act freely on the 32 orbits and commute with the bivariate slab matrix entrywise. Sector traces are computed as \(\frac14\sum_g\chi_\eta(g)\operatorname{Tr}(U_gA^k)\), \(k=2,4\), which is independent of the YM-R73b block construction. Decisive lines:

    neutral: center 0 radius 1: S 2, D 4 (Routh and Schur-Cohn agree)    [also (3/4,1/2): 0,0; (3/4,3/5): 0,2; (3/4,5/8): 2,2]
    sector (1,0): order at z = 0: S 4, D 8; zeros in |z|<1: S 8, D 14; ... after removing z^order, in D(1/2,33/64): S 0, D 0
    sector (1,1): order at z = 0: S 4, D 8; zeros in |z|<1: S 10, D 22; ... after removing z^order, in D(1/2,33/64): S 0, D 0
    full: zeros in |z|<1: S 2, D 2; in D(1/2,33/64): S 0, D 0
    neutral S(1)^2/D(1) - 1 = ~1.295346e-5 (exactly in (0, 13e-6))
    YM-R73b disk c1 (neutral), radius 10^-6: S(0,0) 0, D(0,0) 1, S(1,0) 0, D(1,0) 0, S(0,1) 0, D(0,1) 0, S(1,1) 0, D(1,1) 0, S full 0, D full 0
    YM-R73b disk c2 (full),    radius 10^-6: S(0,0) 0, D(0,0) 0, S(1,0) 0, D(1,0) 0, S(0,1) 0, D(0,1) 0, S(1,1) 0, D(1,1) 0, S full 0, D full 1
    refined neutral double zero ~ (721106911932362 + 567138768089552 i)/10^15; full double zero ~ (716467367830547 + 567533759874346 i)/10^15
    [both refined disks of radius 10^-13: the same pattern of counts]
    sector doubles at the full zero: (0,0) ~3.1039e-3+6.2327e-3i, (1,0) ~-1.5568e-3-3.1655e-3i, (0,1) ~-1.5568e-3-3.1655e-3i, (1,1) ~9.6617e-6+9.8241e-5i

The Rouché test used here is sharper than the one in YM-R73b: with \(q_k\) the Gaussian-integer coefficients of \(S^np((X+iY+\rho t)/S)\), it requires \(\lfloor|q_j|\rfloor>\sum_{k\ne j}(\lfloor|q_k|\rfloor+1)\) with exact integer square roots. The Newton refinement uses exact Gaussian evaluation on the grid \(10^{-15}\) and exact rounding. The centers of the two YM-R73b disks differ by \((4640-395i)\cdot10^{-6}\), so the disks are disjoint.

### E9. The YM-R74 periods (`family.txt`)

S3, equal widths two, \(c=\frac32\); \(Z_{\rm s}(m)=\operatorname{Tr}A^m\), \(Z_{\rm d}(m)=\operatorname{Tr}A^{2m}\). Counts in the closed disk \(|z|\le\frac32\) (Routh and Schur–Cohn agree; neither degenerates, so no zero lies on the circle):

| \(m\) | 2–10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|
| \(Z_{\rm s}\), \(Z_{\rm d}\) | 0, 0 | 0, 2 | 0, 2 | 0, 2 | 0, 2 | 0, 2 | 0, 2 |

The YM-R74 values of \(\kappa_m\) are reproduced to their printed seven digits at \(m=2,\dots,6,8,10,12,16\), and \(Z_{\rm s}(1)^2/Z_{\rm d}(1)\) is identical in the \(c=1\) marking. Certified nearest-zero brackets of \(\operatorname{Tr}A^n\) (exact bisection to \(2^{-16}\); none below each lower end and two below each upper end; lower ends shown):

| \(n\) | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 28 | 32 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| radius | 1.75090 | 1.55904 | 1.52286 | 1.52646 | 1.50755 | 1.50630 | 1.50418 | 1.50024 | 1.50038 | 1.49863 | 1.49777 | 1.49667 | 1.49612 |

\(Z_{\rm d}(m)\) is the row \(n=2m\). Among the traces counted (every \(n\le16\) and every even \(n\le32\)) the closed disk \(|z|\le\frac32\) is first entered at \(n=22\). The YM-R74 sentence "\(D(0,\frac32)\) fails from \(m=12\) on" should read "from \(m=11\) on"; YM-R74 did not compute \(m=11\). The sequence suggests a limit near \(1.49\), set by the equimodular set of the two dominant eigenvalues of \(A(z)\), which I did not compute.

### E10. Scalars on the 2×2 torus (`torus-scan.txt`)

The bivariate slab of §E5 is specialized at rational \(\alpha=c^{-2}\); the purity does not depend on \(\alpha\). For each \(\alpha\) the program gives the exact count in \(|z|\le1\) (Routh and Schur–Cohn agree), the exact count in \(D(\frac12,\frac{33}{64})\), an exact bracket of the nearest-zero modulus, an exact bracket of the distance from \(\frac12\) to the nearest zero (\(D(\frac12,r)\supset[0,1]\) iff \(r>\frac12\)), and a floating location, printed only when it agrees with the exact bracket. The one-step Perron eigenvalue is \(\lambda_0\approx1.493878\). Selected rows for \(Z_{\rm d}\) (\(Z_{\rm s}\) behaves alike):

| \(\alpha\) | zeros in \(\lvert z\rvert\le1\) | nearest modulus | location | distance from \(\frac12\) |
|---|---|---|---|---|
| \(1/20\) | 0 | \([1.0049,1.0059)\) | (floating unreliable) | \([0.5059,0.5069)\) |
| \(1/5\) | 0 | \([1.0107,1.0117)\) | \(0.9983-0.1608i\) | \([0.5234,0.5244)\) |
| \(3/10\) | 0 | \([1.0069,1.0078)\) | \(0.9796+0.2335i\) | \([0.5331,0.5341)\) |
| \(39/100\) | 0 | \([1.0000,1.0010)\) | \(0.9563+0.2933i\) | \([0.5419,0.5429)\) |
| \(2/5\) | 2 | \([0.9991,1.0000)\) | \(0.9534+0.2996i\) | \([0.5429,0.5438)\) |
| \(9/13\) (RMS) | 2 | \([0.9631,0.9641)\) | \(0.8486+0.4558i\) | \([0.5730,0.5740)\) |
| \(0.8182\) (Perron) | 2 | \([0.9436,0.9446)\) | \(0.7960-0.5073i\) | \([0.5866,0.5876)\) |
| \(1\) | 2 | \([0.9135,0.9144)\) | \(0.7165+0.5675i\) | \([0.6071,0.6080)\) |
| \(13/10\) | 12 | \([0.7034,0.7043)\) | \(-0.5379-0.4544i\) | \([0.6392,0.6401)\) |

As \(\alpha\) decreases from one, the zero pair slides along a curve with modulus between \(0.91\) and \(1.015\) toward \(z=1\); for \(\alpha\ge\frac{23}{20}\) other zeros near the negative axis become nearest. In the limit \(\alpha\to0\) every square factor tends to \(1-z\), so zeros must accumulate at \(z=1\). The floating Aberth locations contradict the exact brackets at \(\alpha\le\frac3{20}\) for \(Z_{\rm d}\) and are not used there.

## Not done / not checked

- No growing-volume, SU(2) or larger-torus computation; YM-R76 was not read.
- The YM-R73b code path (8×8 blocks and the Walsh comparison) was replayed but not re-implemented; the sector traces were computed by a different construction.
- The general closed-surface formula of §E2 is quoted from memory; only its \(\mathbb Z_2\) and S3 one-cell instances were checked.
- The equimodular limit set of the S3 family, which governs the radius as \(m\to\infty\), was not computed; the trend in §E9 is finite data.
- Only rational per-face scalars were scanned on the torus (§E10); no optimization over face-dependent or nonconstant references.

## Questions for the strategist

1. YM-R73r (finding 4) shows that on one square the Perron scalar \(c=\lambda_0\) removes the width drift that the Haar mean leaves. On the 2×2 torus the Perron scalar keeps two zeros of each polynomial inside the unit disk, and the scalars that clear the disk push the zero pair toward \(z=1\) (§E10). Is this pair a consequence of the nearly degenerate winding sectors noted in YM-R73, which a scalar cannot separate? If so, the next normalization test would be a sector-resolved reference that removes the winding sectors from the reference law, rather than another scalar.
2. Should such a test use a volume-dependent reference (YM-R72) from the outset, since every scalar leaves the purity unchanged and only moves the auxiliary zeros?

## Resume here

Done: both verdicts, all claim checks, the finite-field falsification attempt, the disjoint-disk and sector certificates, the YM-R74 period check. Next, if wanted: compute the equimodular set of the S3 width-two slab at \(c=\frac32\) to decide whether the radius stays above one for all periods.
