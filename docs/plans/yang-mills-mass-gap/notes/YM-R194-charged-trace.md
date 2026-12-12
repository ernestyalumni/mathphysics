# YM-R194 | Opposite-slice information and the charged Wilson trace

## Result

For the fundamental \(SU(2)\) Wilson law on a finite periodic box, let \(p_{\rm ch}(m)\) be the thermal probability of all seven nontrivial spatial center characters together at the original time period \(m\). Let \(I_{\rm tab}\) be the mutual information of the two **unsigned tables** of YM-R191, with all eight entries of each table retained. The finite comparison is
\[
 K_m\ \le\ 2 I_{\rm tab}+\frac83\log(7)\,p_{\rm ch}(m)
                         +2(\varepsilon_X+\varepsilon_Y).             \tag{1}
\]
The two errors are zero for YM-R186 and of arbitrarily high inverse polynomial order in the mesh denominator for YM-R188. The charged term is at the same period as the cost. There is no multiplicity factor from shorter neutral spectra.

This comparison works directly on the physical central slices. The stronger form in Sections 7 and 9 is
\[
 K_m\le 2 I(B_X;B_Y)+6\log(2)(1-r_1)+2(\varepsilon_X+\varepsilon_Y),
\]
where each \(B\) is just one independently sampled table entry, and \(r_1\) is the ratio of the partition function with one temporal twist to the ordinary partition function. The two measurements of smallness are still missing. We also give upper and lower estimates on YM-R191's seven **conditional** sign correlations themselves. Their direct upper bound uses a shorter charged trace. The distinction matters when a table carries information about propagation inside its collar.

## Labels

**conjectured**. Paper proof from a parallel Codex calculation using the deterministic encoders of YM-R191 and their one-sided guarantees from YM-R186 or YM-R188. The entropy comparison and sector estimates below are finite arguments. No numerical measurement or formal replay. The physical smallness estimates are open.

## Evidence

### 1. Transfer, seams and orbit information

Use probability Haar on all spatial links, spatial periods \(2m\), even time period \(m\) and coupling \(t\ge0\). Normalize the physical symmetric transfer by its largest eigenvalue and denote the result by \(T\). This normalization cancels from \(K_m\). The kernel includes the site gauge projection and equal half magnetic weights at the two ends. It is strictly positive pointwise and positive semidefinite as an operator. For example the electric kernel before gauge averaging is a positive multiple of \(\exp(t\sum_\ell x_\ell\cdot y_\ell)\) in real quaternion coordinates. Expand the exponential in tensor monomials, multiply by the magnetic factors and apply the commuting site average on both sides. This gives positive rank-one summands of summable trace on every fixed box. The same representation gives the diagonal integrals for traces. The top eigenfunction can be chosen positive and is unique up to scale, since taking absolute values strictly improves the Rayleigh quotient of any real sign-changing top eigenfunction.

Let \(H=\{\pm1\}^3\) act on a slice by multiplying the links across one fixed seam in each chosen spatial direction by \(-1\). It preserves Haar and acts simultaneously on all slices by a symmetry of the Wilson law. Write \(U_h f(x)=f(hx)\). These operators commute with \(T\). For the eight real characters \(e\), with \(0\) denoting the trivial character and addition denoting multiplication of characters, set
\[
 P_e=\tfrac18\sum_{h\in H} e(h) U_h,\quad
 S_e(j)=\operatorname{Tr}(T^jP_e),\quad S(j)=\sum_e S_e(j),\quad
 S_{\rm ch}(j)=\sum_{e\ne0}S_e(j),\quad p_{\rm ch}(j)=S_{\rm ch}(j)/S(j).
\]
The \(P_e\) are orthogonal projections resolving the identity by character orthogonality. The positive top eigenfunction is invariant, so \(S_0(j)\ge1\). Gauging the sites does not remove the seven spatial flux sectors.

For the opposite full spatial slices \(X,Y\) the joint law \(\mu\) has density \(Q^2\), where
\[
 Q(x,y)=T^{m/2}(x,y)/\sqrt{S(m)},\qquad
 K_m=2\log S(m)-\log S(2m)=-\log\operatorname{Tr} Q^4 .
\]
Here \(Q^2\) as a density means the pointwise square. In the trace we use operator powers. All logarithms of probabilities and entropies use nats. One has \(K_m\le2 I_\mu(X;Y)\). Indeed for the unit vectors \(f,g\) given by square roots of the marginal densities, Jensen gives
\[
 e^{-I_\mu(X;Y)/2}\le\langle f,Qg\rangle
            \le\|Q\|_{\rm op}\le(\operatorname{Tr} Q^4)^{1/4}.
\]

Let \(\mu_h\) be the law of \((X,hY)\), and \(\bar\mu\) their uniform average. Both marginals stay fixed. By simultaneous symmetry this is also the law after two independent uniform seam changes. Writing \([X],[Y]\) for the two \(H\)-orbits, we have
\[
 I_{\bar\mu}(X;Y)=I_\mu([X];[Y]),\qquad
 I_\mu(X;Y)=I_{\bar\mu}(X;Y)+D_{\rm KL}(\mu\Vert\bar\mu).            \tag{2}
\]
For the first identity the orbit maps are measurable, and independent uniform draws within the two known orbits reconstruct the averaged law. For the second, integrate the log density of the averaged law relative to the product of the marginals. It is invariant under the separate seam changes, so its integral against either law is the same.

### 2. Screening without extra conditioning

Use the disjoint deterministic collars from YM-R191. Write \(\mathcal T_X,\mathcal T_Y\) for their tables and \(\sigma_X,\sigma_Y\) for the sign triples. Each original string \(S_X^\ast\) is a function of \(D_X=(\mathcal T_X,\sigma_X)\), and likewise for \(Y\). The only screening input is
\[
 I(X;U\mid S_X^\ast)\le\varepsilon_X
\]
for any observation \(U\) of the exterior, and its counterpart at \(Y\). This is the original one-sided bound of YM-R191 sections 1–2, with YM-R188 (7) in the approximate case. A central slice may be extracted from a screened crossing.

By simultaneous seam symmetry \(\sigma_X\) is uniform independent of the pair \((\mathcal T_X,[Y])\). The same argument makes \(\sigma_Y\) uniform independent of \((\mathcal T_X,\mathcal T_Y)\). The chain rule now gives
\[
 \begin{aligned}
 I_\mu([X];[Y])
 &\le I(S_X^\ast;[Y])+\varepsilon_X\\
 &\le I(D_X;[Y])+\varepsilon_X
      = I(\mathcal T_X;[Y])+\varepsilon_X\\
 &\le I(\mathcal T_X;S_Y^\ast)+\varepsilon_X+\varepsilon_Y\\
 &\le I(\mathcal T_X;D_Y)+\varepsilon_X+\varepsilon_Y
      = I_{\rm tab}+\varepsilon_X+\varepsilon_Y .                    \tag{3}
 \end{aligned}
\]
Here \(I_{\rm tab}=I(\mathcal T_X;\mathcal T_Y)\). The observations \([Y]\) and \(\mathcal T_X\) are exterior to the respective screening collars. There is no use of screening conditioned on a full table or on its joint value with its signs.

### 3. The cost of restoring the relative seam

At fixed \(x,y\) put
\[
 a(x,y)^2=\tfrac18\sum_h Q(x,hy)^2,\qquad
 q_h=Q(x,hy)/a(x,y),\qquad r=1-(\mathbb E_H q)^2.
\]
The density of \(\bar\mu\) is \(a^2\), and \(\mathbb E_H q^2=1\). Write \(\operatorname{Ent}(v)=\mathbb E(v\log v)-\mathbb E v\log(\mathbb E v)\). Averaging within the orbit and using the Hilbert–Schmidt norm gives
\[
 \begin{aligned}
 D_{\rm KL}(\mu\Vert\bar\mu)&=\int \operatorname{Ent}_H(q^2)\,d\bar\mu,\\
 \int r\,d\bar\mu&=1-\|QP_0\|_{\rm HS}^2=p_{\rm ch}(m).
 \end{aligned}
\]
The average in the second identity acts on the **amplitude**, with kernel \(QP_0(x,y)=\tfrac18\sum_h Q(x,hy)\). In particular
\[
 -\log(1-p_{\rm ch}(m))
 \ \le\ D_{\rm KL}(\mu\Vert\bar\mu)\
 \le\ \tfrac43\log(7)\,p_{\rm ch}(m).                               \tag{4}
\]
The lower bound follows by Jensen under weights \(q_h^2/8\), giving \(\operatorname{Ent}_H(q^2)\ge-2\log\mathbb E_H q\), then Jensen once more over \(\bar\mu\). Equations (2)–(4) imply (1).

Here is an elementary proof of the upper bound in (4). On eight equally weighted points, every \(f\ge0\) satisfies
\[
       \operatorname{Ent}(f^2)\le C\operatorname{Var}(f),
                \qquad C=\tfrac43\log 7 .
\]
Normalize \(\mathbb E f^2=1\) and maximize the difference on this compact set. If the maximum is positive, the maximizer is nonconstant and has no zero coordinates. Increasing one zero coordinate has a strictly positive first derivative from \(C(\mathbb E f)^2\), and renormalizing has zero first derivative. At an interior maximum each entry solves
\[
             z\log z^2+c z+C\mathbb E f=0
\]
for the same real multiplier \(c\). The left side is strictly convex on \(z>0\), so there are at most two distinct entries.

For two values \(x,1\) after rescaling, give \(x\) the smaller mass \(p\in[1/8,1/2]\) and write \(u=1-p\). For \(p<1/2\) set \(C_p=\log(u/p)/(u-p)\). This is between \(2\) and \(C\) by the power series of \(2\operatorname{artanh}(u-p)/(u-p)\). It suffices to prove
\[
 F(x)=p x^2\log x^2-(p x^2+u)\log(p x^2+u)
                     -C_p p u(x-1)^2\le0.
\]
Both \(F,F'\) vanish at \(1,u/p\), and \(F''\) there equals \(2pu(2-C_p),2p^2(2-C_p)\), respectively. Also
\[
             F'''(x)=\frac{4pu(u-px^2)}{x(p x^2+u)^2}.
\]
Thus \(F''\) has at most two zeros on \(x>0\), and \(F'\) at most three. The two indicated strict maxima of \(F\) have a critical point strictly between them, leaving no further critical points. This proves the bound. Continuity covers \(p=1/2\) and \(x=0\). The extremal two-value shape for eight uniform points is one entry seven times the other seven entries. This sharpness concerns the elementary entropy inequality only.

### 4. The conditional signs themselves

Given the table pair \(\mathcal T=(\mathcal T_X,\mathcal T_Y)\), let \(p\) be the conditional law of \(\sigma_X\sigma_Y\) on \(H\). Simultaneous symmetry gives the joint conditional mass \(p(xy)/8\). Put
\[
 c_e(\mathcal T)=\mathbb E[e(\sigma_X)e(\sigma_Y)\mid\mathcal T],
            \qquad C_{\rm sign}=\sum_{e\ne0}\mathbb E c_e^2 .
\]
Then \(C_{\rm sign}=\mathbb E(8\sum_h p(h)^2-1)\) by Parseval. For \(u\) uniform,
\[
 I(D_X;D_Y)=I_{\rm tab}+\mathbb E D_{\rm KL}(p\Vert u)
                     \le I_{\rm tab}+\log(1+C_{\rm sign})
\]
by Jensen, first under \(p\) then over \(\mathcal T\). Thus these seven squares give a sufficient test in their own right.

Let \(b\) be the time length of each collar and \(d=m/2-b\ge1\). Place them by translation through \(m/2\) so that both exterior arcs have length \(d\). For **any** invariant tables on these collars and equivariant sign triples,
\[
 \begin{split}
 S(m) C_{\rm sign}
 &\le 2S_{\rm ch}(d)+
          \min\left\{6S_{\rm ch}(2d),\tfrac67 S_{\rm ch}(d)^2\right\}\\
 &\le 8S_{\rm ch}(d).                                                \tag{5}
 \end{split}
\]
The denominator on division is the original \(S(m)\). No short-period neutral trace has to be small.

To prove this put \(A=T^d\), \(A_e=T^dP_e\), and order the outer slices \(u_1,x,y,u_2\), with collars \(u_1\) to \(x\) and \(y\) to \(u_2\). For each collar separately divide its ordinary path weight, including the two half magnetic factors per step, by \(\lambda_0^b\), where \(\lambda_0\) is the top eigenvalue of the raw transfer. Multiply the resulting two weights by
\[
                           A(x,y) A(u_2,u_1).
\]
Each collar weight integrates at fixed ends to the corresponding \(T^b\) kernel. For each \(\chi\ne0\), the expectation of
\[
              c_\chi(\mathcal T)\chi(\sigma_X)\chi(\sigma_Y)
\]
is exactly \(\mathbb E c_\chi^2\). This test has absolute value at most one and picks up the factor \(\chi(h)\) under a seam change of the entire second collar. Change variables there and average the eight integrals. The exterior product becomes
\[
 \tfrac18\sum_h \chi(h) A(x,hy) A(u_2,hu_1)
             =\sum_e A_e(x,y) A_{e+\chi}(u_2,u_1).                  \tag{6}
\]
In particular the two arcs can **both** carry nontrivial flux. The factor \(1/8\) in each projector is already included in the Fourier coefficients in (6).

Take absolute values, discard the test and integrate the two collar interiors. For any ordered pair \(e,f\) occurring in (6), use \(|A_f|\le A_0\) pointwise by positivity and averaging. Convolving on that arc leaves
\[
 \iint |A_e(x,y)|(T^{d+2b}P_0)(x,y)\,dx\,dy\ \le\ S_e(d).
\]
Indeed \(|A_e(x,y)|\le\sqrt{A_e(x,x)A_e(y,y)}\) by positive semidefiniteness. The remaining operator has norm one, and the squared norm of the diagonal square root is \(S_e(d)\). Either arc may be used. Alternatively the two absolute kernels, separated by two contractions \(T^b\), give the Hilbert–Schmidt bound
\[
              \sqrt{S_e(2d) S_f(2d)}\ \le\ S_e(d) S_f(d).
\]
Absolute values here are pointwise and leave the Hilbert–Schmidt norms unchanged. Summing over \(\chi\ne0\) counts each ordered pair \(e\ne f\) once. The pairs containing \(0\) cost at most \(2S_{\rm ch}(d)\). For the others, the sum of geometric means is at most \(6S_{\rm ch}(2d)\), while the sum of products at time \(d\) is at most \((6/7)S_{\rm ch}(d)^2\). This proves (5). The same Hilbert–Schmidt argument for the pairs containing \(0\), now after convolution with the nonnegative \(A_0\), gives the alternative
\[
 C_{\rm sign}\le 2\sqrt{7R}+6R,\qquad
               R=S_{\rm ch}(2d)/S(m),
\]
since \(S_0(m+2b)\le S(m)\). These bounds control the **averaged** cost even if particular rare table values have large conditional correlations.

### 5. A converse at the original period

For the actual YM-R191 encoders the following reverse estimate holds:
\[
 \sqrt{p_{\rm ch}(m)}\le
 \sqrt{\frac{C_{\rm sign}}{1+C_{\rm sign}}}
                        +\sqrt{\varepsilon_X}+\sqrt{\varepsilon_Y}.  \tag{7}
\]
In particular exact screening implies \(C_{\rm sign}\ge p_{\rm ch}(m)/(1-p_{\rm ch}(m))\). There is no neutral information penalty in this necessity.

For each \(h\), let \(\nu_h\) be the law of \((hD_X,D_Y)\), with \(h\) acting on the sign triple only. Let \(R\) index each table by the supplied signs and independently reconstruct each slice by its original one-string conditional law. This is the **same** kernel for all \(h\). Null strings may be given any fixed reconstruction since both one-string marginals are unchanged. With \(H_2(P,Q)=\|\sqrt P-\sqrt Q\|_2\) relative to any common dominating measure, we claim
\[
            H_2(\mu_h,\nu_h R)\le \sqrt{\varepsilon_X}
                                           +\sqrt{\varepsilon_Y}.
\]
First retain \((S_X^\ast,hY)\) and replace \(X\) by its one-string law. The KL divergence before discarding the string is \(I(X;hY\mid S_X^\ast)\le\varepsilon_X\). By simultaneous symmetry the retained pair has the law of \((\operatorname{index}(hD_X),Y)\). Now apply screening at \(Y\) against the first coordinate of this last pair, which is an exterior observation. Replacing \(Y\) by its one-string law costs at most \(\varepsilon_Y\) in KL before discarding the auxiliary string. The independent reconstruction on the first side is a common processing step. The triangle inequality and \(H_2^2\le D_{\rm KL}\) prove the claim. Simultaneous symmetry is used before the second replacement, without requiring equivariance of the one-string kernel.

For a family of laws \(P_h\) write
\[
 V(P)=\mathbb E_h\|\sqrt{P_h}-\mathbb E_k\sqrt{P_k}\|_2^2
     =1-\mathbb E_{h,k}\int\sqrt{dP_h\,dP_k}.
\]
Independent group indices are uniform. This is half the mean pairwise squared \(H_2\) and decreases under common processing by Cauchy–Schwarz. Centering in the group index is an orthogonal projection, so the claim gives
\[
        \sqrt{V(\mu)}\le\sqrt{V(\nu)}
                            +\sqrt{\varepsilon_X}+\sqrt{\varepsilon_Y}.
\]
The amplitude identity of section 3 gives \(V(\mu)=p_{\rm ch}(m)\). Equivalently, the affinity of \(\mu_1,\mu_h\) is exactly \(\operatorname{Tr}(T^m U_h)/S(m)\). For the records,
\[
           V(\nu)=\mathbb E\left[1-\frac{(\sum_g\sqrt{p(g)})^2}{8}\right].
\]
For \(z(g)=\sqrt{8p(g)}\), Hölder gives
\(1=\mathbb E_u z^2\le(\mathbb E_u z)^{2/3}(\mathbb E_u z^4)^{1/3}\).
Thus the squared affinity with \(u\) is at least \(1/(8\sum_g p(g)^2)\). Jensen over the table pair proves (7).

### 6. Why the direct sign estimate uses a shorter time

There is a finite Wilson obstruction to replacing the right side of (5), after dividing by \(S(m)\), by a universal constant times \(p_{\rm ch}(m)\) for arbitrary invariant tables. Fix \(m,b,d\) with \(b,d\ge1\), \(m=2(b+d)\) and spatial period \(N=2m>14\). Take \(t\downarrow0\) at fixed geometry. Then
\[
     p_{\rm ch}(m)=O(t^{Nm}),\qquad
     C_{\rm sign}\ \ge\ c t^{2Nd}                                   \tag{8}
\]
for suitable signs or a one-bit invariant enlargement on each side. All constants in this section may depend on the geometry.

For the first estimate let \(w_t(x)\) denote the half magnetic weight and \(P\) the site projection. The one-step expansion of section 1 expresses \(T\) as a positive scalar tending to one times
\[
 \sum_{\alpha}\frac{t^{|\alpha|}}{\alpha!}
       |P(w_t x^\alpha)\rangle\langle P(w_t x^\alpha)| .
\]
The coordinates are the four real entries of each quaternion. The normalization tends to one since the unnormalized positive kernel tends uniformly to one. All feature functions are bounded by one. On site-invariant functions, flipping a seam in any chosen spatial direction has the same action as flipping any parallel seam in that direction. The difference is a site center transformation in the intervening slab. Each monomial already has a definite parity on each seam, and \(w_t,P\) commute with these flips. Thus a feature surviving in a nontrivial sector must have odd degree across each of the \(N\) disjoint parallel seams in some direction. Its total degree is at least \(N\). Consequently \(S_{\rm ch}(1)=O(t^N)\) by the exponential series, and \(S_{\rm ch}(j)\le S_{\rm ch}(1)^j\) for integer \(j\ge1\).

On a straight winding loop of length \(N\) take \(W(x)\) to be the real part and \(F(x)=\operatorname{sgn} W(x)\), defined arbitrarily at zero. The latter event has Haar measure zero. The multilinear polynomial \(W\) is a fixed linear combination of degree \(N\) monomials. Since \(W\) is gauge invariant, Cauchy–Schwarz on those finitely many features gives
\[
                  T\succeq c_1 t^N |w_t W\rangle\langle w_t W|.
\]
The positive unit top eigenfunction \(\phi_t\) tends to \(1\) in \(L^2\) by convergence of the kernel to one and \(T\phi_t=\phi_t\). Hence \(\langle F\phi_t,w_t W\rangle\to\int|W|>0\). For the two facing ends \(x,y\) separated by \(d\), multiplication by \(F\) denoted by \(M_F\), positivity and spectral Jensen give
\[
 \begin{aligned}
 S(m)\mathbb E[F(x)F(y)]
 &=\operatorname{Tr}(M_F T^d M_F T^{m-d})\\
 &\ge\langle F\phi_t,T^d F\phi_t\rangle
 \ge\langle F\phi_t,T F\phi_t\rangle^d
 \ge c_2 t^{Nd}.
 \end{aligned}
\]
Here the first inequality retains the top eigenvector on the longer arc. Also \(S(m)\to1\) by the diagonal trace or kernel convergence.

If the specified sign times are the facing ends on the two collars, the square of this correlation lower-bounds \(C_{\rm sign}\) by Jensen. With any fixed sign times, append the relative bit \(\sigma_{X,1} F(x)\) on the first table and \(\sigma_{Y,1} F(y)\) on the second, taking the loop in direction one. These bits are gauge and center invariant, hence functions of the short data by YM-R191 sections 3–4. They form a bounded table test pairing the sign product with the same two facing signs. Cauchy–Schwarz gives the same lower bound. This proves (8), since \(2d<m\). We do not claim that the original, identically positioned YM-R191 tables already reveal these bits.

In fact \(C_{\rm sign}=O(t^{2Nd})\) at this fixed geometry for **every** choice of invariant tables. The feature estimate bounds the kernels \(TP_e\), \(e\ne0\), uniformly by \(O(t^N)\) and their \(d\)-th powers by \(O(t^{Nd})\). In (6) every term has a charged factor, while the original exterior product tends uniformly to one. Restricting the collar integral to any table event gives an absolute bound \(O(t^{Nd})\) times its probability for the corresponding signed integral. Hence the conditional coefficients have this bound almost surely. This is a fixed-box example at small \(t\). It does not address the physical trajectory at growing \(t\).

### 7. One sampled entry and one temporal twist

The neutral term of (1) admits a further reduction. Draw two independent uniform sign triples independently of the full path. Let \(B_X,B_Y\) be the sampled entries of the two tables at those indices. Then
\[
 I_\mu([X];[Y])\le I(B_X;B_Y)+\varepsilon_X+\varepsilon_Y,\qquad
                 I(B_X;B_Y)\le I_{\rm tab}.                         \tag{9}
\]
Indeed the law of \((S_X^\ast,[Y])\) equals that of \((B_X,[Y])\) by uniformity of the actual signs given \((\mathcal T_X,[Y])\). Next \(B_X\) is an exterior observation with independent randomness for screening at \(Y\). The law of \((B_X,S_Y^\ast)\) equals that of \((B_X,B_Y)\) by the same symmetry. Applying the two screening steps of (3) in that order proves (9). Sampling depends only on the unordered multiset of entries, including multiplicities. Its information is bounded above by the information of the two multisets, itself at most \(I_{\rm tab}\). There is no claim for an arbitrary fixed entry. Equivalently the sampled pair has the original pair of strings' law after independent uniform seam changes on the two collars.

For \(h_i\) flipping just direction \(i\), let
\[
 r_i=\operatorname{Tr}(T^m U_{h_i})/S(m).
\]
This is the ratio of the singly twisted to the ordinary partition integral. In the trace, identify the last spatial slice with the flipped first slice. The magnetic weight stays fixed and the corresponding time-space plaquettes in the last step acquire the center sign. By the projectors in section 1, \((1-r_i)/2\) is exactly the spectral probability that the electric character contains \(i\), with sector weights \({\rm Tr}(T^m P_e)/S(m)\). Thus
\[
 \tfrac12(1-r_1)\le p_{\rm ch}(m)
 \le \tfrac12\sum_{i=1}^3(1-r_i)=\tfrac32(1-r_1)
\]
by spatial symmetry, without independence of the three charge bits. In particular
\[
 K_m\le 2I(B_X;B_Y)+4\log(7)(1-r_1)+2(\varepsilon_X+\varepsilon_Y).   \tag{10}
\]
The single-twist ratio concerns the full unconditioned Wilson law. No table-dependent twist estimate is required.

### 8. Frequency and physical scope

Use \(m=LM\) even, \(t/\log M\to a>0\) and either collar construction with \(b=o(m)\). Fix the desired error order in YM-R188 in advance. For example any one of
\[
 \begin{aligned}
 I_{\rm tab}+\tfrac43\log(7)\,p_{\rm ch}(m)&\le1/80,\\
 I(B_X;B_Y)+2\log(7)(1-r_1)&\le1/80,\\
 I_{\rm tab}+8S_{\rm ch}(d)/S(m)&\le1/80
 \end{aligned}                                                       \tag{11}
\]
at frequent hits with a single fixed positive integer \(L\) implies the six-percent test eventually on those hits. Indeed (1), (10) or the sign estimate (5) with YM-R191 gives \(K_m\le1/40+o(1)<\log(53/50)\).

Conversely, start at six-percent hits \(m_0=L_0 M\ge512\). At the same coupling take \(m=3600m_0,\ v=m/3\). Eventually \(v\le d\) and YM-R134L with YM-R168 gives \( (1699/100)K_v(t)\le1/400^2\) as in YM-R191 section 6. Here \(K_v(t)\) uses spatial periods \(2v\). YM-R165 and YM-R183 (17) give
\[
     \log S(d)\le 125 K_v(t),\qquad I_{\rm tab}\le 250 K_v(t).
\]
The latter applies because each table is generated separately from its pair of outer slices. Since \(S_0(d)\ge1\),
\[
 p_{\rm ch}(m)\le S_{\rm ch}(d)/S(m)
         \le S(d)-1\le e^{125K_v(t)}-1\le250 K_v(t).
\]
Together with \(1-r_1\le2p_{\rm ch}(m)\), these inequalities imply all three tests in (11), using \(2250/[(1699/100)400^2]<1/80\). This changes the multiplier once before taking frequent hits. It is not a same-size converse.

### 9. A basis of three seams

Use the hypotheses of sections 1–3, with the one-sided record guarantees of section 2 only when replacing \(I_{\bar\mu}(X;Y)\) by (9). For any \(h\in H\) put \(R(h)=\operatorname{Tr}(T^m U_h)/S(m)\). For **every** basis \(h_1,h_2,h_3\) of \(H\) over the field of two elements, set \(s_i=1-R(h_i)\). Then
\[
 \begin{aligned}
 D_{\rm KL}(\mu\Vert\bar\mu)
    &\le \sum_{i=1}^3 \psi(s_i)
     \le \sum_{i=1}^3 (s_i-s_i^2/6),\\
 K_m &\le 2 I_{\bar\mu}(X;Y)
      +2\log(2)\min\left\{\sum_{i=1}^3 s_i,\ \tfrac{24}{7}p_{\rm ch}(m)\right\}.
                                                                    \tag{12}
 \end{aligned}
\]
Here \(0\le s_i\le1\), \(z=\sqrt{s(2-s)}\) and
\[
        \psi(s)=\tfrac12\big[(1+z)\log(1+z)+(1-z)\log(1-z)\big]
                   \qquad (0\le s\le1),
\]
with \(0\log0=0\). In particular the coordinate seams, spatial symmetry and (9) sharpen (10) to
\[
 K_m\le 2 I(B_X;B_Y)+6\log(2)(1-r_1)+2(\varepsilon_X+\varepsilon_Y). \tag{13}
\]
The basis in (12) is common to all \(x,y\) for the integrated bounds. One may minimize over bases at the given box and coupling. A general basis can involve multiple simultaneous twists and its three ratios need not coincide.

**Orbit normalization.** Keep \(a,q\) from section 3 and write
\[
 c=(\mathbb E_H q)^2,\qquad
 \rho(h)=\mathbb E_{k\in H}[q_k q_{kh}].
\]
Nonnegativity and \(\mathbb E_H q^2=1\) give \(1/8\le c\le1\) and \(0\le\rho(h)\le1\) by summing squares and Cauchy–Schwarz. These functions depend on \(x,y\). We have
\[
     \int \rho(h)\,d\bar\mu=R(h),\qquad
     \int(1-c)\,d\bar\mu=p_{\rm ch}(m).
\]
Indeed the factor \(a^2\) in the density cancels the two amplitude denominators. Changing \(y\) to \(ky\) in the first integral yields the Hilbert–Schmidt pairing of \(Q\) with \(QU_h\), which equals \(R(h)\). The second identity is the trivial projection in section 3.

**The entropy bound.** Identify the eight elements with the three binary coordinates of the chosen basis. For the probability law having density \(q^2\) relative to the uniform law, its divergence from uniform is at most the sum of the three mean coordinate divergences from a fair bit given **all other coordinates**. Indeed it is three times \(\log 2\) minus the joint Shannon entropy. Expanding the joint probability into successive conditional probabilities expresses joint entropy as the sum of entropies given preceding coordinates. Conditioning instead on all other coordinates can only decrease each entropy by concavity of \(-u\log u\), since the less conditioned probabilities are mixtures of the more conditioned ones. This proves the comparison even for dependent coordinates.

For coordinate \(i\), hold the other two fixed, and denote the two amplitudes by \(v,w\). The density of the two fixed coordinates relative to their uniform reference is \(M=(v^2+w^2)/2\). The normalized binary probabilities are \(v^2/(2M),w^2/(2M)\). Set
\[
 \sigma=\frac{(v-w)^2}{v^2+w^2}=1-\frac{vw}{M}
\]
when \(M>0\), with zero contribution when \(M=0\). The absolute difference of the probabilities is \(\sqrt{\sigma(2-\sigma)}\), so the contribution to the conditional divergence, weighted by the two-coordinate density, is \(M\psi(\sigma)\). Averaging over the other two uniform bits gives \(\mathbb E M=1\) and \(\mathbb E M\sigma=1-\rho(h_i)\).

For \(0<s<1\), differentiation gives
\[
   \psi'(s)=(1-s)\frac{\operatorname{artanh}z}{z},\qquad
   \psi''(s)=\frac{z-\operatorname{artanh}z}{z^3}\le-\tfrac13 .
\]
Indeed \(z'=(1-s)/z\), \(1-z^2=(1-s)^2\), and integrating \(1/(1-u^2)\ge1+u^2\) from zero to \(z\) proves the last inequality. The continuous endpoint values are \(0,\log 2\). The right derivative at zero equals one by \(\operatorname{artanh}z/z\to1\). The left derivative at one equals zero since \(\operatorname{artanh}z=\log[(1+z)/(1-s)]\) and \((1-s)\log(1-s)\to0\). Therefore \(\psi\) is concave on the closed interval and integrating the curvature bound gives \(\psi(s)\le s-s^2/6\). Jensen with weight \(M\) over both the other two uniform bits and the orbit law \(\bar\mu\) bounds the \(i\)-th integrated contribution by \(\psi(1-R(h_i))\). This proves the first line of (12).

**A direct bound for the transfer cost.** Let \(f,g\) be the square roots of the marginal densities as in section 1. They are individually seam invariant by simultaneous symmetry. Hence averaging \(Q\) over shifts of the second argument and applying Jensen yields
\[
 \begin{aligned}
 e^{-K_m/4}
   &\ge\langle f,Qg\rangle
    =\int \frac{f(x)g(y)}{a(x,y)}\sqrt c\,d\bar\mu(x,y),\\
 K_m&\le2I_{\bar\mu}(X;Y)+2\int(-\log c)\,d\bar\mu .
 \end{aligned}
\]
The norm inequality in the first line follows because the fourth power of the largest eigenvalue of the positive \(Q\) is at most the sum of the fourth powers. In the second line \(\int\log(fg/a)\,d\bar\mu=-I_{\bar\mu}(X;Y)/2\). All these kernels and marginals have strictly positive continuous densities at fixed finite coupling, so the logarithms are integrable.

The chord of the convex function \(-\log c\) between \(1/8\) and \(1\) gives \(-\log c\le(24/7)\log(2)(1-c)\). For the other bound we prove the pointwise inequality specific to three bits
\[
             -\log c\le\log(2)\sum_{i=1}^3[1-\rho(h_i)].            \tag{14}
\]
Write \(\widehat q(e)=\mathbb E_k q_k e(k)\) and \(|e|\) for the number of the chosen generators on which \(e\) is negative. The characters are an orthonormal basis since their pairwise products average to zero for distinct characters and there are eight of them. Expanding both copies gives
\[
  \rho(h)=\sum_e\widehat q(e)^2 e(h),\quad
  \sum_e\widehat q(e)^2=1,\quad
  c=\widehat q(0)^2,\quad
  D:=\sum_e |e|\widehat q(e)^2
       =\tfrac12\sum_i[1-\rho(h_i)] .
\]
Three lower bounds on \(D\) suffice.

* Every nontrivial character has weight at least one, so \(D\ge1-c\).
* Since \(\rho(h_1 h_2 h_3)\ge0\), the mass of the odd weights is at most \(1/2\). Every nonzero even weight is at least two, so \(D\ge2(1-c)-1/2\).
* All eight \(\rho(h)\) are nonnegative, \(\rho(1)=1\) and their sum is \(8c\). Thus \(\sum_i\rho(h_i)\le8c-1\), or \(D\ge2-4c\).

On \([1/2,1]\), \([1/4,1/2]\), \([1/8,1/4]\), respectively, the three right sides multiplied by \(2\log 2\) are exactly the chords of \(-\log c\). Convexity proves (14). Each endpoint can be realized for this elementary inequality by the normalized indicator of a coordinate subcube of the appropriate size. This asserts no attainability for Wilson kernels. Integrating both chord estimates proves the second line of (12). No smallness of the seam costs or of the remaining neutral information is deduced.

Consequently in the second sufficient test in (11) the coefficient \(2\log 7\) may be reduced to \(3\log 2\). The stated converse to the stronger requirement already implies the converse to this weaker one.

## Not done / not checked

GAP: the arguments prove no required smallness of the ordinary spatial flux probability or the neutral record information along the physical trajectory. The latter is total dependence of two large, potentially nonlocal outputs. Erasing the three signs does not force the remaining variables to mix. The site projection estimate of YM-R172 concerns a different complement. Neither the continuum limit nor the mass gap follows here.

## Resume here

Test the two inputs of (13) separately. For the neutral part the exact target is the law after independent uniform sampling from the two multisets, with no table values revealed to the observer. For the charged part even one untwisted versus singly twisted partition ratio at the physical period suffices if controlled with the stated margin.
