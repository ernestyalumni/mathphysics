# YM-SUSY1r. Red-team review of Xu arXiv:2612.20720v2, Section 7 and Appendices D–E

Reviewed source: Kai Xu, *The Chiral Ring and the Mass Gap in
Four-Dimensional Super Yang–Mills Theory*, arXiv:2612.20720v2,
revised December 17, 2026, 38 pages; TeX source and PDF of v2
from arXiv. Equation and page numbers below are those of the
arXiv PDF. Starting point: the YM-SUSY1 note (07b63102a on master).
Reviewer: Claude Opus 5.5, a different model family from the
author of YM-SUSY1. Paper review with exact symbolic checks; no
measurement, no Lean run, no device.

## Result

1. The super-Yang–Mills claim (1.3) is correctly stated as conditional. Its reduction from (6.5), (7.3), (7.4) to (1.3) holds; its supersymmetric hypotheses are S1–S9 of Evidence §2 (decisive: \(c_X\ne0\), the same-\(q\) identities (4.3)–(4.4) and (4.6) with \(\xi\ne0\), simple root (5.8), the charge bound (3.2)). A gapless product of SYM with free \(U(1)\) SYM satisfies S1–S4, S6, S7 but violates S8, hence (4.4). The curl identity, justified by an operator count in A.4, is where massless sectors are excluded.
2. **E.1** (\(J=0\), \(T\) symmetric, conserved, not traceless) gives \(i[L_R(a),A]=a^\mu\partial_\mu A\) under (T1)–(T3). \(\Pi\) is pairing-symmetric with \(\Pi C=C\), and \(D=\Pi\partial T\) is blind to the trace and to improvement terms. **SOUND AS CONDITIONAL.**
3. **E.2**: every exponent is reproduced (minimal \(N=50\) for the paper's ansatz; its \(N>55\) suffices). Under (T1)–(T3), (P) and (7.4), gap \(\Leftrightarrow B(E)=o(E^5)\). **SOUND AS CONDITIONAL.**
4. **Section 7**: **SOUND AS CONDITIONAL**, given (6.5) and Appendix D (Sections 5–6 and Appendices A–C not audited).
5. Comparators: free massless scalar and Maxwell have \(D\ne0\), \(B(E)=E^5B(1)\), \(B(1)>0\). They fail (7.3) and (D.3) as they must, yet satisfy (7.2), (P) and (7.4) (rate \(CE\tau^4\)); (7.3) carries the whole burden.
6. Bounded native tests cannot supply (7.3)/(7.4) now; the missing implications are (M1)–(M4) of Evidence §7.
7. No inference from the chiral ring to pure Yang–Mills: \(\Pi\) annihilates the trace anomaly, and nothing here bears on a pure-theory gap.

## Labels

- Item 1, the claim is conditional and the reduction from (6.5), (7.3), (7.4) to (1.3) holds: **conjectured** (paper argument followed step by step; natural-language). The list S1–S9: **source-claims** with locations read. The decoupled-product comparator and the role of S5/S8: **conjectured** (the vanishing of \(\mathcal X\) for the free factor is from memory, unverified).
- Item 2, the algebraic identities (\(\Pi^2=\Pi\), rank 16, pairing symmetry, \(\Pi C=C\), (E.2), supports, homogeneity, future limit, blindness to trace and improvement): **reproduced** (exact rational and polynomial arithmetic, `susy1r_checks.rs` Parts A–B). The operator statement (7.2) for a pure theory under (T1)–(T3): **conjectured**.
- Item 3, exponent arithmetic: **reproduced** (Part E). The equivalence gap \(\Leftrightarrow\) (N1 and N2): **conjectured**.
- Item 4: **conjectured** (dependence on Sections 5–6 and Appendices A–C is **source-claims**, not checked).
- Item 5: nonvanishing and conservation of the free \(D\) amplitudes, improvement independence, null-rotation invariants: **reproduced** (Parts C–D). Dilation scaling, the \(CE\tau^4\) bound, the threshold consistency and the saturation of (6.1)–(6.2) by free fields: **conjectured** (paper derivations below).
- Item 6: **conjectured** (analysis of implications; no estimate proved or disproved).
- Item 7: **conjectured** for the structural statement; the \(\Pi\)-blindness to the trace is **reproduced** (A4, A6).
- No statement here is **verified** in the sense of README: this note awaits review by another model family.

## Evidence

### 1. Reading

Read in the TeX source and the PDF: abstract and Section 1
(pp. 1–2), Sections 3–8 (pp. 9–17), Appendix A.1–A.2 (pp. 18–19),
B.1–B.3 (pp. 22–23), C (pp. 24–26), D (pp. 27–30), E (pp. 30–31).
The abstract box (p. 1) states that "the text of this draft was
written entirely by GPT"; the acknowledgment (p. 17) states that
GPT-6.3 helped develop the proof and wrote the original draft. This
slightly sharpens the YM-SUSY1 wording.

### 2. The conditional claim and its hypotheses

The claim (1.3), p. 2: under the local hypotheses of Section 4 and
Appendices A–C, \(P_m\mathcal H=\mathbb C\Omega\) for some \(m>0\), in
the vacuum sector of a pure supersymmetric vacuum, fermionic
states included. Section 8 (p. 17) repeats the conditions and
defers existence to a companion paper in preparation.

General (non-supersymmetric) hypotheses, C.1 p. 24 and Section 8:

- G1. Positive metric, graded local field algebra, cyclic vacuum unique among translation-invariant vectors, joint spectrum in the forward cone, Poincaré covariance (boosts are used throughout Section 6 and Appendix C).
- G2. Local fields as forms on \(\mathcal D_\infty=\bigcap_l\mathrm{Dom}(1+H)^l\) with \(\lVert A\rVert_E\le C(1+E)^m\); compact smears preserve \(\mathcal D_\infty\) and are affiliated with local algebras; products of smears on \(\Omega\) dense in energy norms.
- G3. Translation, rotation and supersymmetry Ward identities on that domain, also after Euclidean continuation.
- G4. A symmetric conserved stress tensor, normalized by its translation Ward identity (used in E.1).
- G5. Short-distance hypotheses: Wilson-coefficient bounds and covariant expansions (A.1, p. 18), the remainder bound (B.5), p. 23, or its reflected sufficient test (D.6), p. 29.

Supersymmetric hypotheses:

- S1. The \(\mathcal N=1\) algebra (3.1), p. 9, in the vacuum sector, and a Poincaré-invariant vacuum preserving supersymmetry (A.1, p. 18).
- S2. Its consequence (3.2): \(\sum_\alpha(\lVert Q_\alpha\psi\rVert^2+\lVert Q_\alpha^\dagger\psi\rVert^2)=4\langle\psi,H\psi\rangle\), hence \(\lVert QP_E\rVert\le2\sqrt E\). Used in (6.2) and in the small-ball estimate (D.4).
- S3. The Ferrara–Zumino equation (4.1), p. 10, with lowest component of \(\mathcal X\) equal to \(c_XS\), \(c_X\ne0\), and the component identities (D.1)–(D.2), p. 27, with real \(\kappa\ne0\), which identify \(Q_bC(z)\) with \(i\kappa(\mathcal R_zD)_b\) for \(c=3/(4i\kappa\lambda_*)\).
- S4. The descent identities (4.3), p. 11: \(qS=0\), \(qa_\mu=\partial_\mu S\), \(\partial_\nu a_\mu-\partial_\mu a_\nu=qb_{\nu\mu}\), with \(a_\mu=-(2c_X)^{-1}\bar Q_zJ_\mu\) from (4.2).
- S5. The curl identity (4.4): \(C(z)=\partial_z^\alpha a_{\alpha z}=qB_*\) (argued from short-distance matching in A.4).
- S6. The chiral-ring operator identity (4.6), p. 11: \(\Phi_0-\xi\mathbf 1=qY\), \(\xi=v^h\ne0\), for the **same** \(q\) as in (4.3); argued in A.2–A.3.
- S7. Simple root: \(f'(v)=hv^{h-1}\ne0\), giving the invertible coefficient \(L_w(k)\) near \(k=0\) in (5.7)–(5.8), p. 13 ("a multiple root would defeat this argument").
- S8. The rotation Ward identity on local \(q\)-cohomology (B.1, p. 22).
- S9. Locality of supervariations of smoothed bounded operators (D.2, p. 28, "domain point").

Which hypotheses carry the infrared content: a decoupled-product
comparator. Take simple-\(G\) SYM tensored with a decoupled free
\(U(1)\) vector multiplet (free photon and photino). The free factor
is superconformal, so its \(\mathcal X\) vanishes (from memory,
unverified). Then \(\mathcal X=c_XS\) with the same \(c_X\ne0\), the
descent \(qq'J=-2c_X\partial S\) holds for the total current, and the
operator identity (4.6) of the SYM factor holds unchanged in the
product, with a simple root. Thus S1–S4, S6 and S7 hold. Yet the
product is gapless, with a massless photon and photino. It violates
S8: the photino \(\lambda_\alpha\) is gauge invariant, \(q\)-closed
(\(\mathcal W_\alpha\) is chiral) and not \(q\)-exact among gauge-invariant
operators, since there is no gauge-invariant local operator of
dimension one. Left rotations move it inside its doublet, so they
do not act trivially on \(q\)-cohomology. B.1 derives S8 from the
\(q\)-exactness of a curl \(\widetilde C=p^\alpha\widetilde a_\alpha\) of the same
type as (4.4) (p. 22, "Since \(\widetilde C\) is \(q\)-exact"). A curl
identity of the type (4.4) must therefore fail for the total supercurrent,
and it does on the argument of A.4 (pp. 20–21). That argument counts
the closed left scalars of weight \(3/2\) and dimension at most
\(9/2\) as "just the line of \(C\)", a count specific to the field
content of simple-\(G\) SYM. In the product there is a second line
from the free summand. Conclusion: besides \(\xi\ne0\), the curl
identity S5, with its consequence S8, is where the paper excludes
decoupled massless sectors. Its justification is an operator count,
not a general principle (**conjectured**).

Where they enter Section 7 and Appendices D–E: (6.5) uses S1–S8; (7.4) follows from (6.5) by dyadic summation; (7.3) uses (6.5), the strict timelike estimate of C.2, the null-cone argument of D.1, the identification S3 and the lift of D.3, whose input (D.4) uses S2 and S9. E.1 uses only G1–G4 (with \(J\ne0\) it also needs S3 for the definition of \(D\), but no conservation of \(J\)). E.2 uses only (7.2)–(7.5), G2 and the bound \(B(E)=O(E^5)\) of (D.3).

### 3. Appendix E.1 with \(J=0\) and a non-traceless \(T\)

Notation of (E.1), p. 30: \(V_\mu=\tfrac16x^2a_\mu\theta(t/R)\),
\(B=dV\), \(w_\beta=\partial^\alpha B_{\alpha\beta}\),
\(C_{\alpha\beta\gamma}=\tfrac12(3\partial_\gamma B_{\alpha\beta}-g_{\alpha\gamma}w_\beta+g_{\beta\gamma}w_\alpha)\),
\(\chi_R=\chi(\mathbf x/R)\) with \(\chi=1\) on \(|\mathbf x|\le2\), \(0\) on \(|\mathbf x|\ge3\).
Let \(\Pi\) be the projection of (7.1): antisymmetrize in the first
two indices, then remove the trace and the totally antisymmetric part.

Facts checked exactly (Parts A–B):

- \(\Pi^2=\Pi\), \(\operatorname{rank}\Pi=16\) (the \((\tfrac12,\tfrac32)\oplus(\tfrac32,\tfrac12)\) component of \(\Lambda^2\otimes V\)), and \(\langle X,\Pi Y\rangle=\langle\Pi X,Y\rangle\) for \(\langle X,Y\rangle=X^{\alpha\beta\gamma}Y_{\alpha\beta\gamma}\).
- \(\Pi(v_\alpha g_{\beta\gamma})=0\), \(\Pi(k_\alpha k_\beta k_\gamma)=0\), hence \(\Pi\partial(g\,\Theta)=0\) and \(\Pi\partial[(\partial\partial-g\square)X]=0\): \(D=\Pi\partial T\) depends only on the traceless part of \(T\) and not on improvement terms.
- \(C_{\alpha\beta\gamma}=-C_{\beta\alpha\gamma}\), \(g^{\alpha\gamma}C_{\alpha\beta\gamma}=0\), \(\Pi C=C\); \(\partial^\alpha C_{\alpha\beta\gamma}=\partial_\gamma w_\beta\); \(\partial^\gamma C_{\alpha\beta\gamma}=\square B_{\alpha\beta}=\partial_\alpha w_\beta-\partial_\beta w_\alpha\) (both identities of (E.2)).
- \(C\) and \(\Delta w=w-a\,\theta(t/R)\) contain only \(\theta',\theta'',\dots\): they vanish outside \(|t|\le R\). In the future \(C=0\), \(w=a\). Every term of \(C\) and \(w\) has polynomial degree equal to its order in \(\theta\), so both are functions of \(x/R\) with no extra power of \(R\); hence \(\lVert\chi_RC\rVert_{L^1}=R^4\lVert\chi c\rVert_{L^1}\).

The identity. For any symmetric \(T\) (as a smeared field),
\[
\begin{aligned}
L_R(a)&:=-\int\chi_R\,C^{\alpha\beta\gamma}(\Pi\partial T)_{\alpha\beta\gamma}
       =-\int\chi_R\,C^{\alpha\beta\gamma}\partial_\alpha T_{\beta\gamma}\\
&=\int dt\,R^{-1}\theta'(t/R)\,Q_\chi(a;t)
 +\int(\partial_\alpha\chi_R)\,C^{\alpha\beta\gamma}T_{\beta\gamma}
 -\int(\partial^\gamma\chi_R)\,\Delta w^\beta T_{\beta\gamma}
 -\int\chi_R\,\Delta w^\beta\,\partial^\gamma T_{\beta\gamma},
\end{aligned}
\]
with \(Q_\chi(a;t)=\int d^3x\,\chi_R(\mathbf x)\,a^\beta T_{\beta0}(t,\mathbf x)\).
Steps: pairing symmetry and \(\Pi C=C\); one integration by parts
(no boundary term, \(\chi_RC\) has compact support); \(\partial_\alpha C^{\alpha\beta\gamma}=\partial^\gamma w^\beta\);
\(w=a\theta(t/R)+\Delta w\) with \(\partial^\gamma\theta(t/R)=\delta^\gamma_0R^{-1}\theta'(t/R)\) in signature \(+{-}{-}{-}\);
a second integration by parts for \(\Delta w\). The trace of \(T\) appears nowhere.

Operator statement. Conservation removes the last term. Both
middle terms are supported in \(S_R=\{|t|\le R,\ 2R\le|\mathbf x|\le3R\}\).
If \(A\) is localized in \(O_r=\{|t|+|\mathbf x|<r\}\) with \(r\le R\),
then every point of \(S_R\) is spacelike to \(O_r\), since \(|\mathbf x-\mathbf y|\ge2R-|\mathbf y|>R+|s|\ge|t-s|\).
For \(|t|\le R\), \(\chi_R=1\) on the causal shadow \(\{|\mathbf x|<r+|t|\}\).
Hence, with \(\int R^{-1}\theta'(t/R)\,dt=1\),
\[
  i[L_R(a),A]=a^\mu\partial_\mu A\qquad(R\ge r),
\]
up to the sign convention for translations, provided:

- (T1) \(T_{\mu\nu}=T_{\nu\mu}=T_{\mu\nu}^*\) is a local operator-valued distribution, forms on \(\mathcal D_\infty\), with \(\partial^\mu T_{\mu\nu}=0\);
- (T2) the local translation Ward identity: \(i[\int h(t)Q_\chi(a;t)\,dt,A]=a^\mu\partial_\mu A\) whenever \(\int h=1\), \(\operatorname{supp}h\subset[-R,R]\) and \(\chi=1\) on \(\{|\mathbf x|\le r+R\}\);
- (T3) the products \(L_RA\), \(AL_R\) are defined on \(\mathcal D_\infty\) (polynomial energy bounds, G2).

No tracelessness, no supersymmetry and (for \(J\ne0\)) no conservation
of \(J\) are used. A corollary: \(\Pi\partial T\not\equiv0\) in any
theory with (T1)–(T3) and a nonconstant local field, since otherwise
\(L_R\equiv0\). This confirms the corresponding paragraph of YM-SUSY1.

### 4. Appendix E.2

Setting (p. 31): \(E_n=\tfrac e2(1+2^{-n})\), \(h_n=E_n-E_{n+1}\),
\(R_n=L2^{2n}/e\), \(b_n=B(E_n)/e^5\), \(B(E)=\max_I\lVert P_ED_IP_E\rVert\).
Steps checked:

- \(h_n=e2^{-n-2}\) and \(R_nh_n=L2^{n-2}\ge1\) for \(L\ge4\) (E1).
- Intermediate states below \(E_n\): \(\lVert P_{E_{n+1}}L_{R_n}P_{E_n}\rVert\le\lVert\chi_RC\rVert_{L^1}B(E_n)=O(R_n^4)B(E_n)\), so the commutator contributes \(CR_n^4B(E_n)^2\), and \(R_n^4B(E_n)^2/e^6=L^42^{8n}b_n^2\) (E2).
- Above \(E_n\): energy transfer at least \(h_n\); the Schwartz high-pass of the fixed test \(\chi c\) at frequency \(R_nh_n\) has \(L^1\) cost \(C_NR_n^4(R_nh_n)^{-N}\) (E.4). With \(B(2^{\ell+1}e)\le Ce^52^{m(\ell+1)}\), the dyadic tails sum for \(N>2m\) to \(C_NL^{4-N}2^{(8-N)n}\) after division by \(e^6\).
- (7.5): \(b\lesssim s^{3/2}+g/s\). Here \(s^{3/2}\) is (7.4) normalized by \(E^5\), and \(g/s\) is division by a transfer component of size at least \(\tau\) on angular patches, summed dyadically. At \(s=g^{2/5}\) both terms are \(g^{3/5}\) (E3), and \(2\cdot\tfrac35=\tfrac65>1\) (E4).
- (E.5) then follows from \((x+y)^{3/5}\le x^{3/5}+y^{3/5}\). The normalization by \(e\) instead of \(E_{n+1}\) costs at most \(2^6\).
- Induction \(b_n\le c_0L^{-12}2^{-25n}\): the first term is \(Cc_0^{6/5}L^{-12}2^{-126n/5}\) (E5). It is at most half of \(c_0L^{-12}2^{-25(n+1)}\) if \(c_0\le2^{-130}C^{-5}\) (worst case \(n=0\); \(-126/5<-25\), E6). The second term needs \((24-3N)/5\le-25\), i.e. \(N\ge50\), and \(N>24\) for the power of \(L\) (E7). The paper's choice \(N>\max(55,2m)\) suffices. The order of choices (\(c_0\), then \(L\), then \(e\) by (7.3)) is consistent, because \(C\) and \(C_N\) do not depend on \(L\), \(n\) or \(e\).
- Conclusion: \(b_n\to0\). Since \(B\) is nondecreasing and \(E_n\downarrow e/2\), \(P_{e/2}D_IP_{e/2}=0\), which is (7.6).

Pure-theory version (\(J=0\), \(D=\Pi\partial T\)). Assume (T1)–(T3),
uniqueness of the vacuum, and

- (P) \(B(E)\le C_PE^5\) for \(E\le1\) and \(B(E)\le C_PE^m\) for \(E\ge1\);
- (N2) \(\lVert(D_I)_{\le\tau}\rVert_E\le C_2E^{7/2}\tau^{3/2}\) for \(0<\tau\le E\le e_*\).

Then there is \(b_*>0\), depending only on \(C_P,C_2,m\) and the
fixed test, such that \(B(e)\le b_*e^5\) for one \(e\le e_*\) implies
\(P_dH=\mathbb C\Omega\) for every \(d<e/2\). Hence (N1)
\(B(E)=o(E^5)\) implies a gap. Conversely, a gap \(m\) gives
\(P_E=|\Omega\rangle\langle\Omega|\) for \(E<m\) and \(\langle\Omega,D_I\Omega\rangle=0\)
(\(D\) is a derivative), so (N1) and (N2) hold with \(e_*<m\). Thus,
under (T1)–(T3) and (P): gap \(\Leftrightarrow\) (N1 and N2).

Section 7 end step (p. 16), checked: (7.6) gives \(P_{e/2}L_RP_d=0\),
so \(\lVert L_RP_d\rVert+\lVert L_R^*P_d\rVert\le C_NR^4(R(e/2-d))^{-N}\cdot\)poly\(\to0\).
For a product \(A\) of compact smears, \(HP_dA\Omega=\lim_RP_d\,i[L_R^{(0)},A]\Omega=0\),
using \(L_R\Omega=L_RP_d\Omega\to0\) in energy norms. Density gives
\(HP_d=0\), and the spectrum condition gives \(\ker H=\mathbb C\Omega\).
Lorentz covariance converts this to a gap in invariant mass.

### 5. How (7.3) is obtained (Appendix D)

- D.1 (p. 27): the identification of \(Q_bC(z)\) with the hook components of \(D\) uses S3. **Not checked** (supersymmetric component algebra). The null-cone argument was checked in its group theory (Part D). The null rotations fixing \(p\) are a 2-dimensional nilpotent algebra. Their invariants are \(\mathrm{span}\{p\}\) on vectors and \(\mathrm{span}\{p\otimes p,g^{-1}\}\) on symmetric tensors. Conservation removes \(g^{-1}\), and \(\Pi(p\otimes p\otimes p)=0\). Invariant two-forms are 2-dimensional (\(p\wedge e_{1,2}\)); this does not matter, since a null amplitude of \(J\) is \(\propto p\) and \(d\) of it vanishes. Control C10: a collinear pair (null total momentum) gives zero \(D\) amplitude.
- (D.3): \(\lVert P_ED_I\Omega\rVert=o(E^5)\) follows from shellwise strict vacuum improvement of (6.5) by dominated convergence over the summable weights \(s^{3/2}\). The strictness at fixed \(s\) is inherited from the C.2 timelike estimate applied to the error terms \(Z\), \(Y_>\) (fixed fields) and \(M_r\) (fixed \(r\), dominated in \(dr/r^2\)), as stated in Section 6 ("Taking the curl", p. 14). Followed, not audited in detail.
- D.2 (D.4): \(\lVert P_E(A-\omega(A))P_E\rVert\le CEr\) for all even contractions in a ball of radius \(r\). The proof uses a Hermitian odd charge with \(Q_0^2\) a null translation, \(\lVert Q_0P_L\rVert\lesssim\sqrt L\), \(\partial_nA=i\{Q_0,[Q_0,A]\}\), and the anticommutator bound \(\tau^{3/2}\). Summing \(\tau^{3/2}\sqrt e/\tau\) over \(\tau\lesssim e\) gives \(Ce\). Followed. This is the essential supersymmetric input of the lift. It is consistent with unitarity: in conformal comparators the leading term is \((Er)^{\Delta_{\min}}\) with \(\Delta_{\min}\ge1\).
- D.3 (lift): the argument via \(L_i=\mathbf 1_{(\lambda,\infty)}(A_iA_i^*)\), \(\omega(L_i)\le\lambda^{-1}\lVert A_i^*\Omega\rVert^2\), \(\lVert P_1L_i\rVert^2\le C\eta+o(1)\), \(\lVert(1-L_i)A_i\rVert\le\sqrt\lambda\) is correct given (D.4) and the stated approximation hypotheses. Its application to \(X_E=E^{-5}D_I\) in units \(H/E\) needs (D.3), both halves.

### 6. Comparators

Free massless scalar, \(T^{\rm can}=\partial\phi\partial\phi-\tfrac12g(\partial\phi)^2\)
(trace \(-(\partial\phi)^2\ne0\)) and \(T^{\rm imp}=T^{\rm can}-\tfrac16(\partial\partial-g\square)\phi^2\).
Up to a nonzero normalization, for null \(p_1,p_2\) and \(k=p_1+p_2\),
\[
\langle p_1p_2|T_{\beta\gamma}(0)|\Omega\rangle\propto-(p_{1\beta}p_{2\gamma}+p_{2\beta}p_{1\gamma})+g_{\beta\gamma}\,p_1\!\cdot p_2-\xi(-2k_\beta k_\gamma+2g_{\beta\gamma}k^2),
\]
\[
\langle p_1p_2|D_{\alpha\beta\gamma}(0)|\Omega\rangle\propto-\tfrac12\,\Pi\big[(p_1\wedge p_2)_{\alpha\beta}(p_1-p_2)_\gamma\big]\neq0\quad(p_1\nparallel p_2),
\]
the same for \(\xi=0\) and \(\xi=\tfrac16\) (C1–C5). For Maxwell, with
\(F_i=p_i\wedge\varepsilon_i\),
\(T(F_1,F_2)_{\beta\gamma}=F_{1\beta\lambda}F_{2\gamma}{}^{\lambda}+F_{2\beta\lambda}F_{1\gamma}{}^{\lambda}-\tfrac12g_{\beta\gamma}F_1\!\cdot F_2\)
is conserved and traceless, and \(\Pi(k\otimes T)\ne0\) for all four
polarization pairs tested (C6–C8).

Scaling. Unitary dilations act with \(U_\lambda P_EU_\lambda^*=P_{\lambda E}\)
and \(U_\lambda^*D_I(0)U_\lambda=\lambda^5D_I(0)\) (dimension five), so
\[
  B(\lambda E)=\lambda^5B(E),\qquad \lVert P_{\lambda E}D_I\Omega\rVert=\lambda^5\lVert P_ED_I\Omega\rVert,
\]
and \(b(E)\equiv b(1)\ge\lVert P_1D_I(0)\Omega\rVert>0\). Hence (7.3)
and (D.3)'s \(o(E^5)\) fail for both comparators. There is no strict
scaling improvement, as there must not be.

Low-transfer bound in the free scalar. The one-particle-preserving
part of \(D\) has a kernel bounded by \(c\,|k|\sqrt{\omega\omega'}\), and the pair creation and
annihilation parts have kernels bounded by \(c\,|k|\sqrt{\omega_1\omega_2}\)
with both momenta \(\le\tau\). The Fock bounds
\(\int\!\!\int\mathbf 1_{|p-p'|\le\tau}F(p')G(p)\le|B_\tau|\lVert F\rVert_2\lVert G\rVert_2\)
and \(\int\omega\lVert a(p)\Psi\rVert^2=\langle H\rangle\le E\) give
\[
  \lVert(D_I)_{\le\tau}\rVert_E\le C\,E\,\tau^4\le C\,E^{7/2}\tau^{3/2}\qquad(0<\tau\le E).
\]
The same holds for Maxwell. So the free theories satisfy (7.2), (P) and (7.4). E.2
then gives only \(b(1)\ge b_*\), which is consistent with exact scale invariance.

Boost bounds (6.1)–(6.2) against free fields. In a free massless
chiral multiplet, which is supersymmetric so that (6.2) applies, the scalar \(\phi\) (\(j=0\))
attains the even bound \(E^{j+1}s^{1/2}\). On an \(n\)-particle
state of one soft mode of momentum \(\sim\tau\) with \(n\tau\le E\),
\(\lVert a(f)|n\rangle\rVert=\sqrt n\,|\langle f,\psi\rangle|\sim\sqrt{E/\tau}\,\tau=E\,s^{1/2}\).
The Weyl fermion (\(j=\tfrac12\)) attains the odd bound \(E^{j+1}s^{3/2}=\tau^{3/2}\),
since \(\lVert b(f)\rVert=\lVert f\rVert_2\sim\tau^{3/2}\). Both bounds are
therefore sharp. Their vacuum vectors are one-particle, with null
support, so the strict improvement claimed in C.2 for *timelike*
vacuum support does not apply to them. For composites with timelike
vacuum support (e.g. \(:\!\phi^2\!:\), vacuum norm \(\sim\tau^2=E^2s^2\)),
the strict improvement holds trivially. This is consistent with
the unitarity bound \(\Delta\ge j_1+j_2+2>j+1\) for \(j_1j_2\ne0\). No
counterexample to the stated scalings was found (paper derivation).

Supersymmetric free comparator (from memory, unverified):
free \(U(1)\) \(\mathcal N=1\) super Yang–Mills (Maxwell plus a Weyl
photino) satisfies S1–S2 and has a supercurrent multiplet. It is
superconformal (\(c_X=0\)), and \(S=\lambda^\alpha\lambda_\alpha\) obeys \(S^2=0\)
classically (no simple root with \(\xi\ne0\)). Its \(D\) contains the
Maxwell part, which is nonzero (C8), so it is gapless with \(b\equiv b(1)>0\).
The paper's chain must therefore fail exactly at S3/S6/S7, and it
does: \(a_\mu\) needs \(c_X^{-1}\), and (5.7) divides by \(L_w(0)=f'(v)\).

### 7. Bounded native tests and the pure-theory estimate

Needed (pure theory, \(J=0\)): (T1)–(T3), (P), (N1) and (N2).
"Bounded native tests" in this program are bounded continuous
gauge-invariant marks \(b\), \(|b|\le1\), on fixed physical boxes of
the Wilson lattice, with cutoff-uniform estimates of reflected
correlations \(C_b(j)=\mathbb E[(\Theta b_c)\tau_{jt}b_c]\) or
conditional variances (YM-R552ac (1), notes/YM-R552ac-native-local.md
lines 43–49 at master 365c97ce9; YM-R552an (1)–(2),
notes/YM-R552an-coarse-output-decay.md lines 20 and 30). By reflection
positivity they control spectral measures of vacuum vectors
\(b_c\Omega\) only. Missing implications:

- (M1) A stress tensor with (T1)–(T3) and (P) in the continuum theory. YM-O10 (notes/YM-O10-november-submission.md line 45) records that the November source *claims* a symmetric conserved stress tensor with Ward identities and an operator product expansion (**source-claims**). Whether its Ward identity has the operator form (T2), and whether its compressions obey (P), has not been checked. \(D\) is an unbounded dimension-five composite, not a native mark.
- (M2) A vacuum-to-operator lift. (N1) bounds \(P_EDP_E\) between *arbitrary* low-energy states. The paper's lift (D.3) needs the uniform small-ball estimate (D.4), whose proof uses supercharges (S2, S9). No pure-theory replacement is known. The paper itself notes that fixed-scale vacuum separation does not give the uniform statement (subsection D.3, p. 28). For its separate short-distance hypothesis (B.5) it also notes that the sign of the beta function alone does not suffice (subsection D.4, p. 30).
- (M3) The rate. With (T1)–(T3), (P) and (N2), (N1) is equivalent to the gap (Evidence §4). A bounded-test route to (N1) would therefore have to deliver a statement of the same strength as the gap, weakened only from "zero" to "\(o(E^5)\) for one field". Conversely, cutoff-uniform exponential decay of \(C_b(j)\) for *all* marks in one fixed box would already give the gap by Reeh–Schlieder density, without E.2, provided the continuum limits of the marks generate the local algebra of the box. On the vacuum side, (N1) asks \(\lVert P_ED\Omega\rVert^2\) to vanish faster than the conformal rate \(E^{10}\). The trace estimate of YM-R102 (notes/YM-R102-trace-infrared-moment.md lines 5–9) concerns \(\Theta\), which \(\Pi\) annihilates (A4), so it does not bear on (N1).
- (M4) (N2). In the paper it comes from two supercharges and a curl (\(\sqrt E\cdot\sqrt E\cdot\tau\), (6.5)). The free comparators satisfy it, but no non-supersymmetric mechanism is offered, and bounded tests do not see transfer-localized operator norms.

Answer: no. As the program stands, bounded native tests do not supply the pure-theory stress-curl estimate. The exact missing implication is
\[
\{\text{cutoff-uniform bounded-mark estimates}\}\Rightarrow\{(T1)\text{–}(T3),(P)\}\wedge(N1)\wedge(N2),
\]
which needs (M1)–(M4).

### 8. No inference to pure Yang–Mills

Pure Yang–Mills has no gluino, no \(S\propto\operatorname{tr}\lambda\lambda\), no supercharges
and no chiral ring. (1.2), (3.1)–(3.2) and (4.1)–(4.6) have no
counterpart. A gluino mass breaks (3.1)–(3.2) and \(q\)-exactness, and the
paper gives no continuity argument in that mass. The pure-theory
trace anomaly \(\Theta\propto\beta(g)\operatorname{tr}F^2/g\) sits in the trace of \(T\), so
\(\Pi\partial(g\Theta)=0\) (A4). Even formally, the anomaly cannot
reach \(D\). In SYM the route from \(S\) to \(D\) runs through the
supercurrent descent, not through the trace.

### 9. Commands

From the worktree root, the checker is standard-library Rust:

    rustc --edition 2021 -O -C overflow-checks=on -C codegen-units=1 \
      -o <build-dir>/susy1r_checks \
      docs/plans/yang-mills-mass-gap/ledger/evidence/YM-SUSY1r/susy1r_checks.rs
    nice -n 19 taskset -c 0 <build-dir>/susy1r_checks \
      > docs/plans/yang-mills-mass-gap/ledger/evidence/YM-SUSY1r/susy1r_checks.txt

Output: `ledger/evidence/YM-SUSY1r/susy1r_checks.txt`, 42 PASS lines,
0 failures, including three negative controls (B12: coefficient 2
for 3 in (E.1) is detected; C9: a non-conserved \(T\) is detected;
C10: collinear pair). Run time under one second on one core, peak
resident memory a few megabytes. rustc 1.97.1.

## Not done / not checked

- Section 2 was not read beyond 2.5. Sections 4–6 and Appendices A–C were read but not audited. The derivation of (6.5) from S1–S9, including the boost estimates (6.1)–(6.2), the finite-part argument for (5.4), the key identity (5.7) and the gradient removal of C.3, is **not audited**. The conditional claim is confirmed only as far as the reduction (6.5), (7.3), (7.4) \(\Rightarrow\) (1.3).
- The supersymmetric component identities (D.1)–(D.2), including the value of \(c\) and the reality of \(\kappa\), were not recomputed.
- The operator count of A.4 for simple-\(G\) SYM (the closed left scalars of weight \(3/2\) up to dimension \(9/2\)) and the free-symbol computation that follows it were not re-derived. The decoupled-product comparator shows only that this count is load-bearing.
- The domain argument of D.2 (unitary group generated by \(T_0=i\Gamma Y\)) and the density argument of D.3 were followed, not checked in detail.
- The free-field bound \(\lVert(D)_{\le\tau}\rVert_E\le CE\tau^4\) is a paper derivation without explicit constants. The free \(U(1)\) super-Yang–Mills facts are from memory.
- The November stress tensor (M1) was not opened in the source; only the YM-O10 record was read.
- No attempt was made to prove (N1) or (N2) for any interacting non-supersymmetric theory, or to find a gapless counterexample to E.2. None is expected, given the equivalence.
- Independent review by another model family is required before any of this is relied on.

## Questions for the strategist

1. Should a short task check whether the November stress tensor satisfies the operator Ward identity (T2) and the polynomial bounds (P)? That would settle (M1). The remaining inputs, (N1) and (N2), are then equivalent to the gap, so the route would be a reformulation that is ready to use, but not a reduction.

## Resume here

Done: verdicts for Section 7, E.1 and E.2 (all SOUND AS
CONDITIONAL); exact checks in `susy1r_checks.rs`; comparators;
answer on bounded native tests. Next concrete step, if the lane
continues: audit Section 6 and Appendix C (the boost estimates and
strictness), since (6.5) carries the supersymmetric content.
Otherwise leave the lane: the pure-theory bootstrap is equivalent to
the gap given (N2), so it is a reformulation, not a reduction.
