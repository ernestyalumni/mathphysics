# YM-R113. The eight statements to place, taken from the program notes

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. The first session extracted S1–S8 from the program notes and opened no external paper. The second session opened the pages listed in `ledger/evidence/YM-R113/sources.md`, including Kanazawa, arXiv:0808.3442, and Kovács–Tomboulis, hep-lat/0108017. The third session opened the body of 't Hooft, Nucl. Phys. B153 (1979) 141–160. No statement S1–S8 receives a "known" verdict. The four statuses of the program are unchanged. The seed, uniqueness across volumes, and the mass gap remain open. A row that names a seed or a cost threshold is conditional on that hypothesis. S1, the exchange identity in S2, and Lemma A in S4 do not use the seed.

The table of YM-R07 is used and not repeated. The extra session opened the body of Tomboulis–Yaffe, Commun. Math. Phys. 100 (1985) 313–341. The Wilson bounds are in the section on that body. They are not S7.

## Result

The eight statements named in the queue, in the form the program notes state them, are the following. The argument that is doubled is a lattice side. It is not the gauge coupling.

1. **(S1)** For the periodic partition function $Z$, the doubling cost $p_i(x)=2\log Z(x)-\log Z(D_ix)$ is nonnegative, because $Z$ is the trace of a power of a nonnegative trace-class operator. `YM-R112-seed-area-law-all-sides.md`, lines 43–45, citing Lemma 1 of `YM-R107-twisted-tube-seed.md`, lines 48–50, read without the twist.
2. **(S2)** The exchange identity is $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$ for $i\ne j$. `YM-R112-seed-area-law-all-sides.md`, line 47. Two recurrences are stated for the short-side cost $\kappa(n)=p_1(n,2n,2n,2n)$: $\kappa(2n)\le 40\kappa(n)^2$ when $\kappa(n)\le 1/80$, and $\kappa(2n)\le 44\kappa(n)^2$ when $\kappa(n)\le 1/45$. They are not the same theorem.
3. **(S3)** The seed is a bound on that cost at one finite box: $\kappa(n)\le 1/45$ in the November form used by YM-R107b, and $\kappa(n)\le 1/80$ in the form used by YM-R112. Equivalently, $\kappa(n)=-\log\bigl(Z(2n,2n,2n,2n)/Z(n,2n,2n,2n)^2\bigr)$. The ratio is a purity of the normalized state of the transfer operator at time extent $n$. The symbol $\beta$ in the queue's phrase $Z(2\beta)/Z(\beta)^2$ is that time extent, not the gauge coupling.
4. **(S4)** Write $A_e$ for the trace of the transfer operator in the electric-flux sector $e\in\{0,1\}$, and $\rho=A_1/A_0$. Lemma A of YM-R107b states $A_1>0$ on every finite box at every $\beta>0$. The abstract statement at lines 56–58 of that note assumes the two-direction package and $\kappa^{(0)}(n)\le 1/19$. Its conclusion is $-\log\rho(B_m)\ge 4^m\big(v-(17/25)\kappa\big)$, where $v$ is a lower bound on the gap at the box $(n,2n)$. The factor $4^m$ multiplies the gap after the loss $(17/25)\kappa$ has been subtracted. It is not the inequality $-\log\rho(B_{m+1})\ge 4\big(-\log\rho(B_m)\big)$ with no loss. The explicit form with $c(\kappa)$ is S5.
5. **(S5)** If $\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le 1/19$, then on the lattices $2^mn\times 2^{m+1}n\times\ell_3\times\ell_4$ one has $-\log\rho(B_m)\ge 4^m c(\kappa)$ with $c(\kappa)=\log(2/y)-\log(1+y^2)-(17/25)\kappa$ and $y=e^\kappa-1$. Theorem 1 (a) of YM-R107b.
6. **(S6)** Under the same hypothesis, $0<1-Z^v/Z\le 2e^{-4^m c(\kappa)}$, where $Z^v$ is the vortex partition function of that note. Theorem 1 (b) of YM-R107b, line 66. The identity used is $1-Z^v/Z=2\rho/(1+\rho)$.
7. **(S7)** Under the same hypothesis, a rectangular Wilson loop in the large plane, of sides $T\le L$ and $R\le L/2$ with $L=2^{m+1}n$, satisfies $\langle W(R\times T)\rangle\le 9^{T/L}\exp\bigl(-c(\kappa)\,RT/(2n^2)\bigr)$. Theorem 2 of YM-R107b, lines 91–94. The factor $9^{T/L}$ comes from the charged-transfer bound in Step 1 of that proof, not from the vortex ratio.
8. **(S8)** With no smallness assumption, the cost of doubling the first side grows at most like the transverse area: $p_1(n,2n,\ell_3,\ell_4)\le(\ell_3/n-1)(\ell_4/n-1)\kappa(n)$ for dyadic $\ell_3,\ell_4$. If $\kappa(t)\le 1/80$, Lemma 2 of YM-R112 continues the recurrence with the transverse sides held fixed. Corollary 4 of that note then gives an area-law coefficient for every dyadic transverse side between $2t$ and $\Lambda$. Corollary 4 (b), with $\theta=40\kappa_0$, gives at least $0.44\,\log^2(1/\theta)\big/\big(t^2\log^2(\Lambda^2/(2t^2))\big)$ when $\Lambda^2\ge 2t^2/\theta$. Corollary 4 (c) improves the denominator to one logarithm: $\log^2(1/\theta)\big/\big(16\,t^2\log(\Lambda^2/(2t^2))\big)$ when $\Lambda^2\ge 2t^2/\sqrt\theta$. The inverse square of a logarithm is (b) only. Line 120 of that note states the decay in (c), which is the inverse of one logarithm. The November threshold $1/45$ is not substituted.

On the pages opened in the second session, and on the 1979 body opened in the third session, none of S1–S8 is the statement of a theorem, an equation, or a section. The nearest statements, and the differences of hypotheses, are in the table below. No page opened here proves the seed, a mass gap, or confinement for four-dimensional $SU(2)$ at weak coupling.

The extra session opened Appendix I, journal pages 330–333. The displayed Wilson bounds are (A1.1) and (A1.3)–(A1.9). Equation (A1.4) lower-bounds the loop. Equation (A1.7) upper-bounds a timelike loop of time extent at most half the lattice by the Wilson-line correlator. Equation (A1.8) upper-bounds that correlator, at half the spatial length, by the electric-flux free energy. Equation (A1.9) lower-bounds the static potential. Neither later display $(1-r)^{f}$ nor $2((1-r)/2)^{f}$ is printed there. Conclusion 4 of YM-R107b is not a special case of these displays and is not a consequence of them. The comparison in that section assumes $\kappa\le 1/19$, the identification $\langle\tau[S_{01}]\rangle=Z^{v}/Z$, even $L_{t}$ and $L_{s}$, and $I\le L_{t}/2$, $J\le L_{s}/2$. Under those assumptions the resulting upper bound has prefactor $2^{2I/L_{t}+2f}$ and exponent $4^{m}c(\kappa)\,f$, with $f=IJ/(L_{t}L_{s})$. The input $E\le\exp(-4^{m}c(\kappa))$ is Theorem 1 (b) on the face whose sides are $2^{m}n$ and $2^{m+1}n$, in either order. Only on that face is the exponent equal to $c(\kappa)\,IJ/(2n^{2})$. On the square of side $L=2^{m+1}n$ the same formal substitution produces $c(\kappa)\,IJ/(4n^{2})$. Equal area does not determine the side pair: at $m=0$, $n=6$ the area $72$ is both $6\times 12$ and $8\times 9$, and only the first pair is the face of $B_{0}$. The check is `ledger/evidence/YM-R113/face_check.txt`. The bound is not a mass gap, and it does not prove the seed.

## Labels

| Statement | Label |
|---|---|
| S1–S8 as sentences about what the named notes state | read from those notes in this session |
| Nonnegativity of the doubling cost, the exchange identity, and the two recurrences, as abstract statements | kernel-checked in the files those notes name; this session did not rebuild the proofs |
| The seed $\kappa\le 1/45$ or $\kappa\le 1/80$ for four-dimensional periodic $SU(2)$ Wilson theory | open. Not claimed |
| Any of S1–S8 as a theorem of an external paper | not claimed. No opened page states the sentence |
| Nearest statements on the pages opened for this note | read from those pages; quotations are in `ledger/evidence/YM-R113/sources.md` |
| Equations (5.4), (6.3), (7.1)–(7.3), (8.8)–(8.12), (9.1)–(9.6), and (10.1)–(10.15) of 't Hooft, Nucl. Phys. B153 (1979) | read from the repository PDF, journal pages 148–150, 153, and 155–158 |
| The OSTI abstract of Münster, Phys. Lett. B 95 (1980) 59–62 | source-claims of that record. The article body was not opened. Not S5 or S6 |
| The sentence in §11 that simultaneous electric and magnetic confinement is impossible | source-claims. It is the dichotomy of §7.1 under a no-massless-particle assumption. It does not say that the confinement mode occurs |
| (A1.1) and (A1.3)–(A1.12) of Tomboulis–Yaffe, Commun. Math. Phys. 100 (1985), pages 330–333 | source-claims of the opened PDF. Read from the page images in the extra session |
| The bound $W_{I,J}\le 2^{2I/L_{t}+2f}E^{f}$ obtained from (A1.7), (A1.8), and the printed monotonicity of $G_{J}$ | algebra on those displays. Checked by `ty_prefactor.rs`. Replacing $E$ by the vortex bound assumes the identification $\langle\tau[S_{01}]\rangle=Z^{v}/Z$ and the face of $B_m$. The square face is checked in `face_check.txt` and does not give the exponent of Theorem 2 |
| $(1-r)^{f}$ and $2((1-r)/2)^{f}$ as equations of the 1985 paper | not claimed. They are the later displays already in special question A |
| A mass gap, or confinement at all couplings, for four-dimensional $SU(2)$ or $SU(3)$ | not claimed |

## Where each sentence sits

| ID | Place read | Hypotheses kept | What was not read as part of the sentence |
|---|---|---|---|
| S1 | `YM-R112-seed-area-law-all-sides.md`, lines 43–45; `YM-R107-twisted-tube-seed.md`, Lemma 1, lines 48–50 | Periodic $SU(2)$ Wilson theory, $\beta>0$, reflection positivity as that lemma states it | The twisted case. The manuscript proposition `ym:sc-prop:positivity` was not re-opened |
| S2 | `YM-R112-seed-area-law-all-sides.md`, line 47; Lemma 2, lines 12–16; `YM-R107b-seed-implies-tube-area-law.md`, line 85; `formal/MAP.md`, line 53; `PI-BRIEFING-2026-11-30.md`, line 35 | The $40\kappa^2$ form assumes $\kappa\le 1/80$. The $44\kappa^2$ form assumes $\kappa\le 1/45$. The exchange identity assumes only the definition of $p_i$ | The Lean proofs were not replayed |
| S3 | `YM-R107b-seed-implies-tube-area-law.md`, lines 83–85; `YM-R112-seed-area-law-all-sides.md`, lines 7 and 12 | One finite periodic box. The bound is a hypothesis | No measurement and no proof of the numerical bound |
| S4 | `YM-R107b-seed-implies-tube-area-law.md`, Lemma A, line 48, and the abstract statement, lines 56–58 | $A_1>0$ at every $\beta>0$ is stated for every finite box. The area recursion assumes the two-direction package `TwoDir` and $\kappa^{(0)}(n)\le 1/19$ | The character expansion in the proof of Lemma A was not re-derived |
| S5 | Theorem 1 (a), lines 62–64 of the same note | $\kappa\le 1/19$ on the box $(n,2n,\ell_3,\ell_4)$. The transverse sides stay fixed | Infinite transverse volume |
| S6 | Theorem 1 (b), line 66, and the identity in the proof at line 77 | Same as S5. The factor $2$ is $2\rho/(1+\rho)\le 2\rho$ | The identification of this $Z^v$ with the $Z^{(-)}$ of the secondary Wilson bounds is not in this note. YM-R07 records that identification as unchecked |
| S7 | Theorem 2, lines 91–94 | $1\le T\le L$, $1\le R\le L/2$, periodic theory on $L\times L\times\ell_3\times\ell_4$ | A matching lower bound. The comparison with the normalized-trace bound $K$ and Kanazawa's bound $N$ is in `YM-R07-literature-table.md` and is not repeated |
| S8 | `YM-R112-seed-area-law-all-sides.md`, lines 9–22 and Corollary 4, lines 104–120 | Lemma 1 has no smallness hypothesis. Lemma 2, Theorem 3, and Corollary 4 assume $\kappa(t)\le 1/80$ and dyadic transverse sides at least $2t$. Theorem 3 needs the right-hand side of $(\star)$ at most $1/19$. Corollary 4 (a) reaches that by a bound of $1/20$. The inverse-square coefficient is (b). The single-logarithm coefficient is (c) | The dilute-gas picture in Section 5 of that note is marked there as a heuristic and is not part of S8 |

## The two recurrences

`PI-BRIEFING-2026-11-30.md`, line 35, states the kernel-checked short-side recurrence $\kappa(2n)\le 40\kappa(n)^2$ for $\kappa(n)\le 1/80$, with $\kappa(n)=2\log Z(n,2n,2n,2n)-\log Z((2n)^4)$. `formal/MAP.md`, line 53, states that `YMFormal.CollisionSeed` proves a $44\kappa^2$ recurrence for $\kappa\le 1/45$. YM-R107b, line 85, cites the second of these and says it scales all four sides. YM-R112, lines 12–16, uses the first, with threshold $1/80$, and then holds transverse sides fixed. A literature comparison has to say which recurrence it is talking about. This note does not identify either constant with a constant in an external paper.

## Pages opened for this note

A "known" verdict would need a theorem, an equation, or a section that states the sentence. None of the pages does. "No prior statement found" means none was found on the pages opened for this note, which are listed in the evidence file. It is not a claim that none exists. Rows S4, S5, and S6 use the 1979 body opened in the third session. The other rows are unchanged from the second session.

| ID | Nearest statement on a page opened here | Place | Difference | Verdict |
|---|---|---|---|---|
| S1 | Fröhlich–Israel–Lieb–Simon systematize reflection positivity for statistical mechanical models | abstract, Commun. Math. Phys. 62 (1978) 1 | Spin models. The body was not read. Nonnegativity of $2\log Z-\log Z(D_ix)$ is not stated | No prior statement of S1 found |
| S2 | None | — | The exchange identity and both recurrences, $40\kappa^2$ at $1/80$ and $44\kappa^2$ at $1/45$, were searched for and not found | No prior statement of S2 found |
| S3 | Simon, Theorem 1.3: a bound on a spin correlation by coefficients on a finite set, with the coefficients summing to less than $1$, implies a positive mass gap. Dobrushin–Shlosman announce that a finite-volume condition $C_V$ implies uniqueness of the Gibbs state. Martinelli–Olivieri discuss finite-size conditions for Gibbs measures | Simon, Theorem 1.3, page 113 of the extraction. Dobrushin–Shlosman, abstract only; $C_V$ was not read. Martinelli–Olivieri, abstract only | Two-point decay, uniqueness, and mixing. None is $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$. The symbol doubled in S3 is a lattice side | No prior statement of the purity seed found |
| S4 | 't Hooft (5.4): the Boltzmann weight of a state with fixed electric flux $e$ and magnetic flux $m$ is the Fourier transform, in $e$, of the twisted integrals $W\{k,m\}$. Equation (6.3) is the exact duality of the free energies. de Forcrand–von Smekal (10)–(13) is the same kind of relation for $SU(2)$ on the lattice | (5.4), page 148; (6.3), page 149; (10)–(13) | A relation between free energies, obtained by a Euclidean rotation. No inequality forcing $-\log\rho$ to multiply by four when a sector cost is small. This note does not match (5.4) term by term with (10)–(13) | The Fourier relation is in (5.4). Lemma A is not |
| S5 | 't Hooft (8.11b), in the confinement mode and for large sides: $E_1(m_1,a)=R(m_1)\,a_1\,e^{-\rho a_2 a_3}$. Kovács–Tomboulis alternative (c) has the same shape. Tanizaki–Ünsal (1.2) is semiclassical | (8.11), page 153, under the assumptions of §7.2 and (7.4); after (2); equation (1.2) | (8.11) assumes the confinement mode and factorization. It is not a derivation from $\kappa\le 1/19$. (c) is a classification. (1.2) is not a theorem | No prior statement of S5 found |
| S6 | 't Hooft (8.11), as in the S5 row. Kovács–Tomboulis (3) remains the identity $\exp(-F_{\mathrm{el}})=1-\exp(-F_{\mathrm{mg}}(-1))$ | (8.11), page 153; (3) of hep-lat/0002004 | (8.11) is an asymptotic energy of a magnetic flux. It is not the bound $2e^{-4^m c(\kappa)}$. (3) is an identity of free energies | The area-law shape for the magnetic energy is in (8.11), conditional on that mode. The bound of S6 was not found |
| S7 | (A1.7) and (A1.8) of Tomboulis–Yaffe, pages 331–332. The later displays remain Kovács–Tomboulis (4) and Kanazawa's Theorem 1 (4) | (A1.7), (A1.8); (4) of each later paper | (A1.7) bounds a loop by $G_{J}$, for time extent at most $L_{t}/2$. The factor $9^{T/L}$ is in none of them. Conclusion 4 allows $T\le L$ | S7 was not found as a prior statement. The 1985 displays were read and are a different bound |
| S8 | None | — | No bound of a doubling cost by the transverse area, and no recurrence with the transverse sides held fixed | No prior statement of S8 found |

Mack and Petkova's abstract says that confinement of static quarks in their $SU(2)$ model holds whenever it holds for the corresponding $Z_2$ model, and that the phases are distinguished by the 't Hooft disorder parameter. The inequality was not read. It is not S5 or S7.

't Hooft's 1981 paper, in the partial extraction, constructs classical twisted self-dual solutions on a hypertorus. It does not state a quantum gap of order $1/\ell$, an area law, or a weak-coupling limit of a doubling cost. Tanizaki and Ünsal, §2.2, state that perturbative fluctuations are completely gapped in the presence of the 't Hooft flux, and equation (1.2) is a semiclassical string tension. The abstract calls adiabatic continuity to $\mathbb{R}^{4}$ a conjecture. These are the nearest statements found to the twisted-torus picture of YM-R107. They are not theorems of that note, and the lattice theorems of YM-R107 were not re-derived here. The comparison of constants with YM-R107 is not made: the opened pages do not state a gap of order $1/\ell$ in each flux sector as a theorem.

## The 1979 body

The repository PDF of 't Hooft, Nucl. Phys. B153 (1979) 141–160, was read through the appendix. Equations (6.1)–(6.3), (7.1)–(7.3), and (8.6)–(8.12) were read from the page images of journal pages 149, 150, and 153. Equations (9.1)–(9.6) and (10.1)–(10.15) were read from the page images of journal pages 155–158. Equations (5.1)–(5.4) are the forms recorded in the evidence file from the page image of journal page 148. Nothing in this section is S1–S8. Nothing in it proves the seed, a mass gap, or that the confinement mode occurs.

Equation (5.4), page 148, writes the Boltzmann weight of a state with electric flux $e$ and magnetic flux $m$ as a Fourier transform, in $e$, of the twisted functional integrals $W\{k,m;a_\mu\}$, with the Euclidean time extent $a_4$ equal to $\beta$. Equation (6.3), page 149, is exact, with no approximation. In the notation of that page, a tilde marks the first two components of a vector and a hat interchanges those two components. With $k_i=n_{4i}$ and $n_{ij}=\varepsilon_{ijk}m_k$,
$$
\begin{aligned}
&\exp\bigl\{-\beta F(\tilde e,e_3,\tilde m,m_3;\tilde a,a_3,\beta)\bigr\}\\
&\qquad=N^{-2}\sum_{\tilde k,\tilde l}\exp\Bigl\{\frac{2\pi i}{N}\bigl[-(\tilde k\cdot\tilde e)+(\tilde l\cdot\tilde m)\bigr]-a_3 F(\tilde l,e_3,\tilde k,m_3;\hat a,\beta,a_3)\Bigr\}.
\end{aligned}
$$
The two sides differ by a Fourier transform and a dual interchange in $\tilde e$ and $\tilde m$ only. The page states a complete dual symmetry under interchange of all electric flux with all magnetic flux. This is a relation between free energies. It is not the inequality of Lemma A, and it does not force $-\log\rho$ to multiply by four.

Section 7.1 assumes that no massless particles are present. Exactly $N^2$ of the $N^4$ pairs $(\tilde e,\tilde m)$ are then light, in the sense $F\to 0$, and the rest are heavy, in the sense $F\to\infty$. The printed sentence is: "In SU(2) and SU(3) it follows that either all electric or all magnetic fluxes are light." That is a dichotomy under the assumption. It does not decide which case occurs. If $(e,m)$ is light, then $(0,m)$ is light, because $W$ in (5.4) is positive. Equation (7.1) is a pairing condition on light fluxes. It is not Lemma A.

Equation (7.2) states the Abelian comparison. The energy of an Abelian flux in the $x$-direction behaves as $E\to C a_1/(a_2 a_3)$. The same paragraph says that a heavy non-Abelian flux cannot spread in that way. This is the step of the paper that holds for the Abelian flux and fails for the heavy flux. It is not a weak-coupling argument, it is not a lattice statement, and it does not bound the purity $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$. It does not pass a filter aimed at the seed: the seed is a bound on that purity for periodic $SU(2)$ Wilson theory, and (7.2) does not produce it.

From §7.2 on, the paper assumes the confinement mode: magnetic fluxes light, electric fluxes heavy. The other case is the interchange $e\leftrightarrow m$. Equation (7.3) then says that a heavy electric flux in the $x$-direction has zero-temperature energy $F(\beta)\to E=\rho a_1$, with $\rho$ the string constant. Factorization (7.4) is assumed as the sides tend to infinity, and only for $\beta$ large compared with the sides. Under that mode, and after $\beta\to\infty$ first, page 153 gives
$$
E_1(m_1,a)=R(m_1)\,a_1\,e^{-\rho a_2 a_3},\qquad R(m)=\lambda\bigl(2-\delta_{N2}\bigr)\Bigl(1-\cos\frac{2\pi m}{N}\Bigr),
$$
which is (8.11b) and (8.11d), for sufficiently large sides. The companion formulas are (8.11a) and (8.11c). The constant $\lambda$ is described as an elementary constant in a single-string Boltzmann factor and is not evaluated. For $N=2$ one has $\delta_{N2}=1$, so $R(1)=2\lambda$. Diagonal strings are dropped because (8.12) and (8.14) decay faster. This is an asymptotic area law for the energy of a magnetic flux, conditional on the confinement mode. It has the shape of alternative (c) of Kovács–Tomboulis. It is not the bound $0<1-Z^v/Z\le 2\exp(-4^m c(\kappa))$, which is derived from a small doubling cost and does not assume the mode.

Section 9 says that massless particles make the light/heavy separation impossible. For an $SU(2)$ theory with an isospin-one Higgs field and an unbroken $U(1)$, called there the Georgi–Glashow mode, the electric flux energy at large sides is the Coulomb expression
$$
F_{\mathrm{e}1}(k;a,\beta)=\frac{g^{2}a_{1}k^{2}}{8a_{2}a_{3}},
$$
which is (9.2). This is the shape (7.2), with $C=g^{2}k^{2}/8$. The normalized weight of one unit of electric flux is the ratio of two bilateral sums, (9.4), with coefficient $\beta g^{2}a_{1}/(2a_{2}a_{3})$. The magnetic weight (9.5) is the same ratio with $g$ replaced by $4\pi/g$, and the printed coefficient is $8\pi^{2}a_{1}/(g^{2}a_{2}a_{3})$. The two formulas pass into each other as $g$ varies. Both fluxes spread. Neither is an area law, and neither is a bound on the purity.

Section 10 writes a ratio $W$ of twisted functional integrals, (10.2), for $N=3$ and one unit of twist in the $12$-plane. With $\Sigma_{1}=a_{1}a_{2}$ and $\Sigma_{2}=a_{3}a_{4}$, the three phases are printed as follows. In the Higgs phase, (10.5) sets $\gamma=\lambda\Sigma_{1}e^{-\rho\Sigma_{2}}$ and (10.4) sets $W=(1-e^{-3\gamma})/(1+2e^{-3\gamma})$. In the confinement phase, (10.6) sets $W=e^{-\lambda\Sigma_{2}}\exp(-\rho\Sigma_{1})$. In the Georgi–Glashow phase, (10.7) is a ratio of bilateral sums with coefficient $\lambda$. The limit $\Sigma_{1}\to\infty$ first gives $W\to 1-\mathrm{const}\cdot e^{-\Sigma_{1}f(\Sigma_{2})}$, with $f(\Sigma_{2})=3\lambda e^{-\rho\Sigma_{2}}$ in the Higgs phase, $f(\Sigma_{2})=\rho$ in the confinement phase, and $f(\Sigma_{2})=\pi^{2}/(\lambda\Sigma_{2})$ in the Georgi–Glashow phase, equations (10.9)–(10.11). The opposite order, (10.13)–(10.15), exchanges the first two rates and leaves a Coulomb rate $\lambda/(9\Sigma_{1})$ in the third. These are asymptotic forms under the phase that has been assumed. They are not derived from a doubling cost. The Coulomb rate is the step that survives for the unbroken $U(1)$ and that the confinement-mode formulas replace. It does not produce the seed.

Section 11 says that simultaneous electric and magnetic confinement is impossible, and that if electric confinement is assumed then the magnetic-flux energy vanishes exponentially with the size of the box. The same page says that the attempt to compute the string constant from the perturbation series of $W$ in (5.4) was stopped by artifacts of the residual $90^{\circ}$ Euclidean symmetry. The appendix says that the gauge fixing used for (A.7) is invariant under permutations of the Euclidean coordinates, and that this property is what the derivation of (6.3) uses. The purity of a transfer operator does not appear. The symbol $\beta$ in (5.4) is the Euclidean time extent $a_{4}$. It is not the gauge coupling, and it is not the lattice side that the seed doubles.

## Münster 1980, abstract only

The record at the OSTI address in the evidence file was opened on 2026-12-10. It is the abstract of G. Münster, Phys. Lett. B 95 (1980) 59–62, not the article. The abstract states high-temperature expansions through order $g^{-24}$ for the vortex free energy and the string tension, for $SU(2)$ and $\mathbb{Z}_{2}$ in three and four dimensions. It says that an intermediate-coupling region is seen in which the string tension interpolates between strong and weak coupling. That sentence describes the series. It is not a theorem, and it is not S5 or S6. The body of Nucl. Phys. B180[FS2] (1981) 23–60 was not opened. A search returned the abstract of the ADS record for that article, and a direct retrieval of the record failed. The returned abstract says that a high-temperature cluster expansion gives an area law for the vortex free energy in $SU(2)$ and $\mathbb{Z}_{2}$, in three and four dimensions, with the coefficient equal to the string tension, through twelfth order, and that the four-dimensional $SU(2)$ series agrees with Creutz's Monte Carlo data at strong and intermediate coupling. That is a strong-coupling statement. It is not the bound $2e^{-4^{m}c(\kappa)}$, and it is not a theorem at weak coupling.

## Special question A

The 1985 inequality is stated from Appendix I in the next section. The paragraphs below compare the later displays with each other and with Theorem 2. They were written before that body was opened, and they are not a transcription of it.

Kovács and Tomboulis, hep-lat/0002004, state that their trace includes a factor $1/N$. Their equation (4) bounds that normalized trace. Greensite, hep-lat/0301023, equation (48), prints $\langle\mathrm{Tr}\,[U(C)]\rangle\le\bigl\{\exp[-F_{\mathrm{el}}]\bigr\}^{{\cal A}(C)/(L_x L_y)}$, with $\exp(-F_{\mathrm{el}})=1-\exp(-F_{\mathrm{mg}})$ in (47), and cites the 1985 paper as reference [15]. The page does not say that this $\mathrm{Tr}$ includes a factor $1/2$. The right-hand side tends to $1$ as the area fraction tends to $0$. The un-normalized trace of the identity in $SU(2)$ is $2$. This note does not decide whether the HTML dropped a factor.

Kanazawa, arXiv:0808.3442, Theorem 1, equation (4), prints
$$
\langle W(C)\rangle\le 2\left\{\frac12\left(1-\frac{Z_\Lambda^{(-)}}{Z_\Lambda}\right)\right\}^{A_C/(L_\mu L_\nu)},
$$
where $W(C)=\frac12\mathrm{Tr}\prod_{b\in C}U_b$. The sentence that introduces the inequality cites his references [1] and [22]. Reference [1] is Tomboulis and Yaffe, Commun. Math. Phys. 100 (1985) 313. Reference [22] is Kovács and Tomboulis, Phys. Rev. D 65 (2002) 074501, which is hep-lat/0108017. On that page, equation (6) sets $\exp(-F_{\mathrm{el}})=\bigl\langle\frac12\bigl(1-\mathcal{O}[\mathcal{V}]\bigr)\bigr\rangle$, and equation (11) is $\langle W[C]\rangle\le 2\bigl(\exp(-F_{\mathrm{el}})\bigr)^{|A_C|/|A_{12}|}$. The sentence that introduces (11) cites their reference [9], and the bibliography identifies [9] as the 1985 paper. These are attributions. They are not the 1985 text.

Write $r=Z^{(-)}/Z$ and write $w$ for the normalized loop. With the $1/N$ convention, hep-lat/0002004 (4) gives $w\le(1-r)^{f}$. Kanazawa's (4) and hep-lat/0108017 (11) give $w\le 2\bigl((1-r)/2\bigr)^{f}=2^{1-f}(1-r)^{f}$. The two right-hand sides agree at $f=1$ and differ by $2^{1-f}$ when $f<1$. As $f\to 0$, Kanazawa's right-hand side tends to $2$, above the range of the normalized trace, and the normalized form of hep-lat/0002004 (4) tends to $1$, the normalized trace of the identity.

Kanazawa's Theorem 4, equation (46), states the analogous bound for a $U(1)$ Wilson loop. The relation between a loop and a twisted partition function is printed for both groups. It does not give the smallness of the twisted ratio.

What was opened first is Kovács–Tomboulis, hep-lat/0002004. For $N=2$ and a reflection-positive plaquette action they print
$$
\exp(-F_{\mathrm{el}})=1-\exp(-F_{\mathrm{mg}}(-1)),
$$
$$
\langle\mathrm{tr}\,U[C]\rangle\le\bigl(\exp(-F_{\mathrm{el}})\bigr)^{A_C/A},
$$
their (3) and (4), with $\exp(-F_{\mathrm{mg}}(\tau))=Z_{\Lambda}(\tau)/Z_{\Lambda}$ in (2) and $A_C/A$ the fraction of the plane. The sentence before (4) attributes the bound to Tomboulis–Yaffe, Commun. Math. Phys. 100 (1985) 313. That attribution is not a reading of the 1985 text.

YM-R07, on its own branch, already compared this display with Kanazawa's display and with the three formulas in the program notes. That table is not copied here. The comparison in the paragraphs above is taken from the pages opened in this session. The next paragraph relates equation (4) to Theorem 2 of YM-R107b.

Write $r=\exp(-F_{\mathrm{mg}}(-1))$ and $f=A_C/A\in(0,1]$. Equation (4) is then $\langle\mathrm{tr}\,U[C]\rangle\le(1-r)^{f}$. Theorem 1 (b) of YM-R107b gives $0<1-Z^v/Z\le 2\exp(-4^{m}c(\kappa))$ when $\kappa\le 1/19$. On the lattices of that theorem the plane has area $2^{2m+1}n^{2}$, so $4^{m}c(\kappa)=c(\kappa)\,A_{\mathrm{plane}}/(2n^{2})$. If one assumes $r=Z^v/Z$, which was not checked in the 1985 text and is not identified in YM-R107b, then $1-r\le 2e^{-\sigma A_{\mathrm{plane}}}$ with $\sigma=c(\kappa)/(2n^{2})$, and (4) gives
$$
(1-r)^{f}\le 2^{f}e^{-\sigma\,RT}\le 2e^{-\sigma\,RT}
$$
for a rectangle of area $RT=f A_{\mathrm{plane}}$. Theorem 2 of YM-R107b gives $\langle W(R\times T)\rangle\le 9^{T/L}\exp\bigl(-c(\kappa)\,RT/(2n^{2})\bigr)$ for $1\le T\le L$ and $1\le R\le L/2$. The exponent agrees. The prefactor does not: $9^{T/L}$ is not $2^{f}$. The note of YM-R107b says the factor $9^{T/L}$ comes from the charged-transfer bound in Step 1 of its proof, not from a vortex ratio. The geometries also differ. Equation (4) uses one vortex sheet through the plane that contains the loop. Theorem 2 is a loop on an $L\times L$ face of a tube.

Theorem 2 is therefore not a special case of (4), and it is not a consequence of (4). Inserting Theorem 1 (b) into (4), read as a bound on the normalized loop, produces a different bound, with the same exponent, a prefactor $2^{f}$, the hypotheses of Theorem 1 (b), reflection positivity as (4) requires, and the unproved identification $r=Z^v/Z$. Inserting the same vortex bound into Kanazawa's (4) replaces that intermediate factor by $2^{1-f}\cdot 2^{f}=2$, so the loose prefactor is again $2$. The two routes agree only after that estimate. They are still not Theorem 2.

## The 1985 body

The archived Project Euclid PDF of Tomboulis and Yaffe, Commun. Math. Phys. 100 (1985) 313–341, was opened on 2026-12-10. It has 30 pages. Postal addresses on page 313 are omitted. Appendix I occupies journal pages 330–333. The formulas in this section were read from the page images of those pages. The mono-notes display at `documents/mono-notes/topics/yang-mills-lattice.tex`, lines 1210–1228, and the check in `YM-O08-literature-review.md`, line 5, were read in the same session. They quote Kanazawa's form. They are not a transcription of Appendix I.

Page 313, statement A, says that in two or more space dimensions there is a finite temperature above which static quarks cannot be confined. Page 314 says that Appendix I describes inequalities relating Wilson loops, 't Hooft loops, the static quark potential, and the electric and magnetic flux free energies. Section II assumes, for technical convenience, that $L_{t}$ and $L_{s}$ are powers of two. The halves in (A1.6) and (A1.8) need those lengths to be even.

Equation (A1.1), page 330, defines
$$
W[C]=\Bigl\langle\frac12\operatorname{tr}\Bigl(\prod_{l\in C}U[l]\Bigr)\Bigr\rangle.
$$
Equation (A1.3) is $W_{1,1}\le W_{1,J}^{1/J}$. Equation (A1.4), page 331, is $W_{1,1}\le W_{I,J}^{1/(IJ)}$. The sentence under it says that the zero-temperature quark potential cannot rise faster than linearly. Rearranged, (A1.4) is $W_{I,J}\ge W_{1,1}^{IJ}$. It is a lower bound on the loop and an upper bound on the growth of the potential. It is not an area-law upper bound on $W$. The reference list on page 341 prints reference [24] as Seiler, Phys. Rev. D 18, 482–483 (1978). That article was not opened.

Equation (A1.5) sets $e^{-F^{q\bar q}(x,x')/T}=G(x,x')$, the expectation of the product of two factors $\frac12\operatorname{tr}\,\Omega$. The same page says that $(G_{J})^{1/J}$ is monotonically increasing for $1\le J\le L_{s}/2$, and that $F^{q\bar q}(|x-x'|)/|x-x'|$ is monotonically decreasing. Equation (A1.6) is $W_{L_{t}/2,J}\le 2G_{J}^{1/2}$. Equation (A1.7) is
$$
W_{I,J}^{1/I}\le(4G_{J})^{1/L_{t}}
$$
for timelike loops with time extent $I\le L_{t}/2$. The factor $4$ is the square of the factor $2$ in (A1.6), since $(2G_{J}^{1/2})^{2/L_{t}}=(4G_{J})^{1/L_{t}}$. That identity is one of the checks in `ledger/evidence/YM-R113/ty_prefactor.rs`.

Page 332 defines $\exp(-F_{A}^{\mathrm{elec}}/T)=\bigl\langle\frac12(1-\tau[S_{01}])\bigr\rangle_{A}$. Equation (A1.8) is $G_{L_{s}/2}\le 2\exp(-F_{A}^{\mathrm{elec}}/(2T))$. Equation (A1.9) is
$$
\frac{F_{A}^{q\bar q}(|x-x'|)}{|x-x'|}\ge\frac{F_{A}^{\mathrm{elec}}}{L_{s}}-\frac{2T}{L_{s}}\ln 2
$$
for $|x-x'|\le L_{s}/2$. This is a lower bound on the static potential. It is not an upper bound on a Wilson loop. Equations (A1.10)–(A1.12), pages 332–333, bound 't Hooft loops by the magnetic flux free energy. The last paragraph of the appendix says that the bounds extend from $SU(2)$ to any gauge group with a nontrivial center, with factors of two replaced by the dimension of the fundamental representation and/or the dimension of the center.

Page 337 says that $F_{<}^{(\alpha)}-F_{>}^{(\alpha)}$ does not remain bounded as $L_{t}\to\infty$, and that the bounds on the confinement criteria consequently have no uniform limit in that direction. Appendix IV, beginning on the same page, bounds partition functions. Appendix V, on page 340, computes a one-dimensional fermion integral. The displayed formulas on pages 336–341 were not transcribed: the text extraction mangles them, and those pages were not the Wilson bounds. No section heading on those pages returns to a Wilson loop.

The two later displays are not these equations. Write $r$ for a twisted ratio and $f$ for an area fraction. Kovács–Tomboulis (4) is $(1-r)^{f}$ for the normalized trace. Kanazawa's Theorem 1 (4), and the mono-notes display, are $2((1-r)/2)^{f}$. YM-Q07, line 22, writes the second formula and marks it unverified. YM-R12, line 95, writes the first; line 106 of that note says the 1985 paper was not opened. YM-O08, line 5, says the mono-notes display agrees with Kanazawa's equation (1). None of the three is a displayed equation of Appendix I. The printed upper bound on a loop is (A1.7), whose right-hand side is a power of $G_{J}$.

If $\langle\tau[S_{01}]\rangle=r$, the definition on page 332 gives $\exp(-F^{\mathrm{elec}}/T)=(1-r)/2$. Kovács–Tomboulis (3) sets $\exp(-F_{\mathrm{el}})=1-r$. The two free energies differ by that factor $1/2$ and by the placement of $T$.

### What (A1.7) and (A1.8) give under the vortex bound

Assume $\kappa\le 1/19$ and the other hypotheses of Theorem 1 of YM-R107b, and assume $\langle\tau[S_{01}]\rangle=Z^{v}/Z$. That identification is not proved in YM-R107b and is not an equation of the 1985 paper. Theorem 1 (b) gives $0<1-Z^{v}/Z\le 2\exp(-4^{m}c(\kappa))$. The definition on page 332 then gives
$$
\exp(-F^{\mathrm{elec}}/T)=\frac{1-Z^{v}/Z}{2}\le\exp(-4^{m}c(\kappa)).
$$
The factor $2$ in Theorem 1 (b) cancels the factor $1/2$ in the definition. Write $E$ for the left-hand side and $\alpha=4^{m}c(\kappa)$, so $E\le e^{-\alpha}$.

The monotonicity of $(G_{J})^{1/J}$ gives $G_{J}\le G_{L_{s}/2}^{2J/L_{s}}$ for $1\le J\le L_{s}/2$. Insert (A1.8), then (A1.7), for $1\le I\le L_{t}/2$:
$$
W_{I,J}\le(4G_{J})^{I/L_{t}}\le 2^{2I/L_{t}+2f}E^{f},\qquad f=\frac{IJ}{L_{t}L_{s}}.
$$
Hence $W_{I,J}\le 2^{2I/L_{t}+2f}\exp(-\alpha f)$. The exponent of $2$ is at most $3/2$, with equality only at $I=L_{t}/2$ and $J=L_{s}/2$. At time extent $I=L_{t}/2$ the prefactor is $4^{f}$ times $2$, so the bound is $4^{f}$ times the Kanazawa expression $2E^{f}$. These comparisons are the checks in `ty_prefactor.rs`. The transcript ends with `ALL CHECKS PASSED`.

On the tube face of area $2^{2m+1}n^{2}$, one has $\alpha f=c(\kappa)\,IJ/(2n^{2})$. The exponent then agrees with the exponent in Theorem 2 of YM-R107b. The agreement uses the identification, the direction of Theorem 1 (b), and that face. The sides must be $2^{m}n$ and $2^{m+1}n$. The swapped rectangle has the same vortex ratio by the exchange symmetry (S) of YM-R107b, line 46, so the order does not matter. The product alone is not enough: at $m=0$ and $n=6$ the area $72$ is also $8\times 9$, and Theorem 1 is not stated for that rectangle. On the square of side $L=2^{m+1}n$ one has $L^{2}=2\cdot 2^{2m+1}n^{2}$, so the same $\alpha$ gives $\alpha f=c(\kappa)\,IJ/(4n^{2})$. `face_check.rs` checks both exponent identities in integers. It does not remove the restrictions $I\le L_{t}/2$ and $J\le L_{s}/2$.

### Comparison with conclusion 4

Conclusion 4 of YM-R107b is Theorem 2, item 4 of that note: $\langle W(R\times T)\rangle\le 9^{T/L}\exp(-c(\kappa)\,RT/(2n^{2}))$ for $1\le T\le L$ and $1\le R\le L/2$, on $L\times L\times\ell_{3}\times\ell_{4}$ with $L=2^{m+1}n$. Line 145 of that note says the factor $9^{T/L}$ comes from the charged-transfer bound in the proof, and that the Tomboulis–Yaffe bound recorded in YM-Q07 would replace it by $2$. The formula in YM-Q07 is not displayed in Appendix I, so that replacement is not a consequence of (A1.7) and (A1.8).

Conclusion 4 is not a special case of (A1.4), which bounds the loop from below. It is not a special case of (A1.7): the right-hand side of (A1.7) is a power of $G_{J}$, and (A1.7) stops at time extent $L_{t}/2$, while conclusion 4 allows $T$ up to $L$. It is not a special case of (A1.9), which lower-bounds a potential. It is not a consequence of the chain above. That chain is a different upper bound. It needs the identification $\langle\tau[S_{01}]\rangle=Z^{v}/Z$, even sides, and $I\le L_{t}/2$, $J\le L_{s}/2$. Its prefactor is $2^{2I/L_{t}+2f}$. The squares of $9^{1/2}$ and $2^{3/2}$ are $9$ and $8$, so the printed prefactors are not equal. The first corner is $T=R=L/2$ on the square torus of item 4. The second is $I=L_{t}/2$ and $J=L_{s}/2$ on the face of the chain. They are not the same loop, and $9\ne 8$ does not rank the two bounds.

The three prefactors in the program notes are these. YM-Q07, line 22, and the mono-notes, lines 1216–1218, carry $2((1-r)/2)^{f}$. YM-R12, line 95, carries $(1-r)^{f}$. YM-R107b, item 4, carries $9^{T/L}$ in front of the exponential. The first two differ by $2^{1-f}$, as the preceding section records, and neither is printed in Appendix I. The third is the charged-transfer bound.

The extension sentence on page 333 includes every gauge group with a nontrivial center. Kanazawa's Theorem 4, recorded above, prints a bound of the same shape for $U(1)$. The displayed inequalities do not supply a step that is true for $SU(2)$ and false for $U(1)$. They do not prove the seed.

The displayed equations are source-claims of the opened PDF. The chain from (A1.7) and (A1.8) to the prefactor $2^{2I/L_{t}+2f}$ is algebra on those displays, under the identification named above. It is not kernel-checked. It is not an area law for the Wilson theory. No opened page states S7.

## Special question B

`YM-R06-tomboulis-ito-seiler.md` and findings 18 and 20 of its review were read. They are not repeated. The 2007 articles were not re-opened. What follows uses only that digest.

Tomboulis represents $Z$ and $Z^{+}=(Z+Z^{(-)})/2$ by separate interpolations and asks for one common interpolation parameter so that the ratio on the fine lattice equals the ratio on the coarse lattice. The digest calls this the passage to T (5.14). Ito and Seiler say that the common value is not proved. The review confirms that exact preservation of each partition function separately does not supply that step: a ratio may be transported, and transport gives no uniform strong-coupling bound.

The objects of YM-R107b and YM-R112 are not that ratio. The ratio Tomboulis transports is $R=Z^{(-)}/Z$ for one center twist. The ratio in S5 and S6 is $\rho=A_1/A_0$, with $1-Z^v/Z=2\rho/(1+\rho)$. The seed is a bound on the untwisted doubling cost $\kappa$, not a bound on $R$. The recurrence with the transverse sides held fixed, and the growth of $p_1$ with the transverse area, are inequalities for the untwisted costs $p_i$ under the exchange identity. They do not move a twisted partition function from one blocking scale to the next.

No step of YM-R107b, of YM-R112, or of the short-side recurrence in `formal/YMFormal/ShortSide.lean`, as those files are described in the notes read for S2, equates two interpolation parameters of a twisted and an untwisted free energy. The parallel that does exist is only this: both discussions use a ratio of partition functions, and both ask whether a bound at one scale controls a larger scale. The mechanism is different. The program's step is an inequality for traces of powers of a nonnegative operator. Tomboulis's step is a common parameter in a Migdal–Kadanoff interpolation.

The recurrence does not distinguish $SU(2)$ from $U(1)$. That is a separate fact, already the reason for the abelian filter. It is not the step Ito and Seiler object to. The conditional theorems do not assert the seed at weak coupling.

## Special question C

The quantity searched for is $2\log Z(n)-\log Z(2n)=-\log\bigl(\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^{n})^{2}\bigr)$, with $n$ a lattice side. It is not a doubling of the gauge coupling, and it is not the entanglement entropy of a spatial region.

No opened page uses that purity as a finite-size criterion. Kanazawa's abstract says that his inequalities guarantee a nonzero mass gap for a system in a box that is sufficiently insensitive to boundary conditions. That sentence describes the vortex bound he prints. It is not the purity, and it is not a square recurrence. Simon's Theorem 1.3 is a criterion for the mass gap of a spin correlation, from a bound on a finite separating set. The Dobrushin–Shlosman abstract announces a finite-volume condition for uniqueness and does not print the condition. The Martinelli–Olivieri abstract discusses finite-size mixing conditions for Gibbs measures and Glauber dynamics. Lieb's abstract says that his refinement gives a finite algorithm for the transition temperature. Zohar and Burrello compute a second Rényi entanglement entropy of a spatial region from a transfer operator of a tensor-network state. Ignatyuk and Moina apply a Rényi $q$-ensemble to finite-size effects in the one-dimensional Ising model. None of these is the thermal purity, and none states a recurrence of the form "small at one scale implies the square at the doubled scale."

No prior statement of that recurrence was found on the pages opened. The list of those pages is the evidence file. The search did not include a systematic pass over every use of the words "Rényi" and "purity."

The 1979 body was checked for the same quantity. It is not there. The symbol $\beta$ in (5.1) and (5.4) is the Euclidean time extent of the box, set equal to $a_4$. Doubling it is not the operation in S2 or S3, and the paper does not state a square recurrence for a free energy.

## Evidence

`ledger/evidence/YM-R113/sources.md` records every address opened on 2026-12-10, the quotation, and the claim it supports. The sentences S1–S8 are taken from the repository files named in the first table. The extra session added `ledger/evidence/YM-R113/ty_prefactor.rs` and `ty_prefactor.txt`. The transcript ends with `ALL CHECKS PASSED`. The program checks the arithmetic of the comparison. It does not test a gauge theory. The hostile re-read added `ledger/evidence/YM-R113/face_check.rs` and `face_check.txt`, compiled with `rustc -O` and run with `nice -n 19`. The transcript ends with `ALL CHECKS PASSED`. It checks the two exponent identities in integers. It does not test a gauge theory.

## Not done, not checked

The extra session quoted Appendix I. Special question A is answered from those pages. No statement S1–S8 has a "known" verdict. The task stays partial: the leads below are still unread.

- The 1979 body was read through the appendix, including (9.1)–(10.15) from the page images. The 1978 article body was not opened.
- Münster, Nucl. Phys. B180[FS2] (1981) 23, the article body. The 1980 letter was opened only as the OSTI abstract recorded above.
- The condition $C_V$ of Dobrushin–Shlosman, the body of Lieb's refinement, and Martinelli–Olivieri past the opening page.
- Yaffe, Phys. Rev. D21 (1980) 1574, past the abstract. The abstract was read and says that blocking the spread of $Z(N)$ magnetic flux implies nonconfining behavior.
- Seiler's lecture notes; Lüscher on the small-volume spectrum, and van Baal, Commun. Math. Phys. 85 (1982) 529; González-Arroyo. Greensite's reference [49], Lüscher, Nucl. Phys. B180 (1981) 317, is the string correction and was not opened. The 1981 Münster article is already listed above.
- A replay of the Lean files named by the notes.
- The manuscript proposition cited for positivity of the kinetic kernel.
- Whether the November seed $\kappa\le 1/45$ can be fed into the frozen-side recurrence of YM-R112. That note says this was not worked out.
- Whether $r=Z^v/Z$ in the sense of Kovács–Tomboulis (2), and whether $\langle\tau[S_{01}]\rangle=Z^{v}/Z$. The comparison with conclusion 4 assumes the second identification and says so.
- The displayed formulas on journal pages 336–341. The section headings were read. The text extraction of the formulas is not reliable, and those formulas were not transcribed from page images.
- Seiler, Phys. Rev. D 18 (1978) 482, cited as reference [24] for (A1.4). The reference line was read. The article was not opened.
- Simon's Theorem 1.3 was read from a partial text extraction. The description of the set $B$ in that extraction is garbled.

## Questions for a reviewer

1. For S3, is the right literature object the purity $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$ of a transfer operator, or a bound obtained by doubling the gauge coupling? This note treats only the first.
2. Should the $40\kappa^2$ recurrence at $1/80$ and the $44\kappa^2$ recurrence at $1/45$ be placed separately? This note keeps them separate.
3. Does the 1985 body print the normalized bound of hep-lat/0002004 (4), the prefactor of Kanazawa's Theorem 1, or another formula? Answered from Appendix I: neither later display is printed. The upper bound on a loop is (A1.7), and the electric-flux input is (A1.8). The two later displays still differ by $2^{1-f}$.
4. Is the garbled description of the set $B$ in the extraction of Simon's Theorem 1.3 faithful to the printed hypothesis?
5. Does (5.4) of the 1979 paper match de Forcrand–von Smekal (10)–(13) term by term? This note records only that both are Fourier relations between a flux weight and twisted integrals, and it does not make the match.
6. The displays (9.4), (9.5), and (10.4)–(10.15) are now taken from the page images. A reviewer who checks one sign should check the coefficient $8\pi^{2}/g^{2}$ in (9.5) and the exchange of (10.10) with (10.14).

## Self-review

- Each Result sentence names the note and the restriction that sentence uses. The seed is a hypothesis in S3, S5, S6, S7, and S8, and it is labeled open.
- The gauge coupling $\beta$ was not substituted for the side that the purity doubles. The queue's notation $Z(2\beta)/Z(\beta)^2$ is recorded as that side, in the sentence that says so.
- The constants $40$ and $44$, and the thresholds $1/80$, $1/45$, and $1/19$, were copied from the lines named. They were not converted into one another.
- Before the extra session, the unopened 1985 body was not treated as read. The section "The 1985 body" supersedes that restriction for Appendix I and for the headings on pages 336–341. The three later displays remain attributed to the later pages.
- The factor $2^{1-f}$ between hep-lat/0002004 (4), read with the printed $1/N$ convention, and Kanazawa's (4) was checked by writing both right-hand sides. They agree at $f=1$. The trivial-loop limits, $1$ and $2$, were checked against the normalized trace of the identity. Greensite's $\mathrm{Tr}$ was left undecided.
- Kanazawa's Theorem 4 was not turned into an infrared mechanism. It states the same shape of bound for $U(1)$, and the note says that the smallness of the twisted ratio is not supplied.
- The dilute-gas sentences of YM-R112 were left out of S8.
- The comparison $(1-r)^{f}\le 2^{f}e^{-\sigma RT}$ was checked against the area $2^{2m+1}n^{2}$ and the factor $4^{m}$. It uses $4^{m}c(\kappa)=c(\kappa)\,A_{\mathrm{plane}}/(2n^{2})$, which matches the exponent already printed in Theorem 2. It was not checked on a numerical grid in this session. It assumes $r=Z^v/Z$, which is stated as an assumption.
- A counterexample to the verdicts was attempted by asking whether Simon's finite-set criterion, or the Dobrushin–Shlosman abstract, could be read as S3. Both concern spin correlations or uniqueness of a Gibbs state, not the purity of a transfer operator. They were not promoted to "known."
- Tanizaki–Ünsal equation (1.2) was not entered as a theorem. The abstract calls the continuum connection a conjecture, and the note says so.
- No step of the short-side recurrence was identified with T (5.14). The only parallel recorded is the use of a ratio and a change of scale, and the note says the mechanisms differ.
- Equations (6.3), (7.2), (7.3), and (8.11) were checked against the page images of journal pages 149, 150, and 153. The sign in the exponent of (6.3) is minus $(\tilde k\cdot\tilde e)$ and plus $(\tilde l\cdot\tilde m)$. Equation (5.4) is quoted from the evidence file, which records the image of page 148. Equation (8.11) was not identified with Theorem 1 (b) of YM-R107b. The confinement mode is an assumption of §7.2, and the note says so.
- The sentence in §11 on simultaneous confinement was not rewritten as a proof that the confinement mode occurs, or as a proof of the seed. It is the dichotomy already stated in §7.1.
- Equation (7.2) was not turned into an infrared mechanism. It distinguishes an Abelian flux, which spreads, from a heavy non-Abelian flux. It does not bound the purity.
- The coefficient in (9.5) was checked against the replacement $g\to 4\pi/g$ in (9.4). One has $(4\pi/g)^{2}/2=8\pi^{2}/g^{2}$, which is the coefficient printed in (9.5). The rates (10.9)–(10.11) and (10.13)–(10.15) were read from the images of pages 157 and 158. The confinement rate was not identified with $c(\kappa)$.
- The Münster abstract was not read as a weak-coupling theorem. The interpolation sentence is the record's description of a strong-coupling series.
- Equation (A1.4) was not read as an upper bound on $W$. The rearrangement is $W_{I,J}\ge W_{1,1}^{IJ}$.
- The factor $4$ in (A1.7) was checked against (A1.6) by the identity $(2G^{1/2})^{2/L}=(4G)^{1/L}$, and by `ty_prefactor.rs`.
- The cancellation of the factor $2$ in Theorem 1 (b) against the factor $1/2$ in the definition of $F^{\mathrm{elec}}$ was checked in the same program. It uses the identification $\langle\tau[S_{01}]\rangle=Z^{v}/Z$, which was not promoted to an equation of either paper.
- Kovács–Tomboulis's $\exp(-F_{\mathrm{el}})=1-r$ was not identified with $\exp(-F^{\mathrm{elec}}/T)$.
- The squares $9$ and $8$ were used to separate $9^{1/2}$ from $2^{3/2}$. The program checks that inequality on the integers $9$ and $8$.
- The chain was not entered as a "known" prior statement of S7. Conclusion 4 was not called a special case or a consequence.
- The extension sentence on page 333 was not turned into an infrared mechanism. Kanazawa's $U(1)$ bound remains the reason the shape does not distinguish $SU(2)$ from $U(1)$.
- Page 337 was not read as a proof that (A1.7) fails for large $L_{t}$. It is the authors' statement that their confinement-criteria bounds have no uniform limit as $L_{t}\to\infty$.

## Corrections after self-review

This section records the hostile re-read of 2026-12-10. The note remains an unreviewed draft. No statement S1–S8 is given a "known" verdict. The task stays partial. The seed, uniqueness, and the mass gap remain open. The number $|\beta|<1/48$ was not converted. The purity remains the transfer-operator ratio.

The opening sentence said that every consequence below is conditional on the seed. S1, the exchange identity in S2, and Lemma A in S4 do not use the seed. The sentence now says so.

S4 said that a small cost forces $-\log\rho$ to multiply by four, up to a loss. The abstract statement at lines 56–58 of YM-R107b is $-\log\rho(B_m)\ge 4^m\big(v-(17/25)\kappa\big)$ under $\kappa^{(0)}(n)\le 1/19$. The loss is subtracted before the factor $4^m$. The inequality $-\log\rho(B_{m+1})\ge 4\big(-\log\rho(B_m)\big)$ with no loss is not that statement. S4 now says this, and S5 remains the explicit form.

S8 said that the area-law coefficient decays like the inverse square of a logarithm of $\Lambda$. That is Corollary 4 (b) of YM-R112, lines 108 and 20. Corollary 4 (c), lines 110 and 21–22, has one logarithm in the denominator, and line 120 of that note states the decay as the inverse of one logarithm. S8 now states both, and it does not substitute the November threshold $1/45$. The row for S8 in the table of places now names Corollary 4 and the two thresholds $1/19$ and $1/20$.

The Result listed $\kappa\le 1/19$, the identification $\langle\tau[S_{01}]\rangle=Z^v/Z$, even sides, and $I\le L_t/2$, $J\le L_s/2$, and then stated the exponent $4^m c(\kappa)\,f$. Those hypotheses do not name the face. Theorem 1 (b) supplies $E\le\exp(-4^m c(\kappa))$ on the face of sides $2^m n$ and $2^{m+1}n$. Only there is $4^m c(\kappa)\,f$ equal to $c(\kappa)\,IJ/(2n^2)$. On the square of side $L=2^{m+1}n$ the same substitution produces $c(\kappa)\,IJ/(4n^2)$. The product of the sides is not a substitute for the pair: at $m=0$ and $n=6$ the area $72$ is both $6\times 12$ and $8\times 9$. `face_check.txt` records the integer checks and ends with `ALL CHECKS PASSED`. The squares $9$ and $8$ still separate $9^{1/2}$ from $2^{3/2}$. Those corners lie on different tori, so the inequality does not rank the bounds. The earlier self-review checked the product identity $4^m=A/(2n^2)$ and said it was not put on a numerical grid. The new check is that identity, the square, and the side pair. It was not used to derive the prefactor $2^{2I/L_t+2f}$, which remains the check in `ty_prefactor.rs`.

No counterexample was found to the cancellation of the factor $2$ in Theorem 1 (b) against the factor $1/2$ in the definition of $F^{\mathrm{elec}}$, once the identification and the face are assumed. The page images were not opened again. The identification $\langle\tau[S_{01}]\rangle=Z^v/Z$ was not proved. The unread leads in "Not done, not checked" are unchanged. The task is not marked done.
