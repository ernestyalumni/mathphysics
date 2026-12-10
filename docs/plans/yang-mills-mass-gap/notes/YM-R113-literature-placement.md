# YM-R113. The eight statements to place, taken from the program notes

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. The first session extracted S1–S8 from the program notes and opened no external paper. The second session opened the pages listed in `ledger/evidence/YM-R113/sources.md`, including Kanazawa, arXiv:0808.3442, and Kovács–Tomboulis, hep-lat/0108017. No statement S1–S8 receives a "known" verdict. The four statuses of the program are unchanged. The seed, uniqueness across volumes, and the mass gap remain open. Every consequence below is conditional on the seed hypothesis named in that row.

The table of YM-R07 is used and not repeated. The 1985 article body was not opened there and was not opened here.

## Result

The eight statements named in the queue, in the form the program notes state them, are the following. The argument that is doubled is a lattice side. It is not the gauge coupling.

1. **(S1)** For the periodic partition function $Z$, the doubling cost $p_i(x)=2\log Z(x)-\log Z(D_ix)$ is nonnegative, because $Z$ is the trace of a power of a nonnegative trace-class operator. `YM-R112-seed-area-law-all-sides.md`, lines 43–45, citing Lemma 1 of `YM-R107-twisted-tube-seed.md`, lines 48–50, read without the twist.
2. **(S2)** The exchange identity is $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$ for $i\ne j$. `YM-R112-seed-area-law-all-sides.md`, line 47. Two recurrences are stated for the short-side cost $\kappa(n)=p_1(n,2n,2n,2n)$: $\kappa(2n)\le 40\kappa(n)^2$ when $\kappa(n)\le 1/80$, and $\kappa(2n)\le 44\kappa(n)^2$ when $\kappa(n)\le 1/45$. They are not the same theorem.
3. **(S3)** The seed is a bound on that cost at one finite box: $\kappa(n)\le 1/45$ in the November form used by YM-R107b, and $\kappa(n)\le 1/80$ in the form used by YM-R112. Equivalently, $\kappa(n)=-\log\bigl(Z(2n,2n,2n,2n)/Z(n,2n,2n,2n)^2\bigr)$. The ratio is a purity of the normalized state of the transfer operator at time extent $n$. The symbol $\beta$ in the queue's phrase $Z(2\beta)/Z(\beta)^2$ is that time extent, not the gauge coupling.
4. **(S4)** Write $A_e$ for the trace of the transfer operator in the electric-flux sector $e\in\{0,1\}$, and $\rho=A_1/A_0$. Lemma A of YM-R107b states $A_1>0$ on every finite box at every $\beta>0$. Under the trace structure, the one-doubling estimate, and that lemma, a small cost in the sector $e=0$ forces $-\log\rho$ to multiply by four when the area of the large plane is multiplied by four, up to a loss fixed by the cost.
5. **(S5)** If $\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le 1/19$, then on the lattices $2^mn\times 2^{m+1}n\times\ell_3\times\ell_4$ one has $-\log\rho(B_m)\ge 4^m c(\kappa)$ with $c(\kappa)=\log(2/y)-\log(1+y^2)-(17/25)\kappa$ and $y=e^\kappa-1$. Theorem 1 (a) of YM-R107b.
6. **(S6)** Under the same hypothesis, $0<1-Z^v/Z\le 2e^{-4^m c(\kappa)}$, where $Z^v$ is the vortex partition function of that note. Theorem 1 (b) of YM-R107b, line 66. The identity used is $1-Z^v/Z=2\rho/(1+\rho)$.
7. **(S7)** Under the same hypothesis, a rectangular Wilson loop in the large plane, of sides $T\le L$ and $R\le L/2$ with $L=2^{m+1}n$, satisfies $\langle W(R\times T)\rangle\le 9^{T/L}\exp\bigl(-c(\kappa)\,RT/(2n^2)\bigr)$. Theorem 2 of YM-R107b, lines 91–94. The factor $9^{T/L}$ comes from the charged-transfer bound in Step 1 of that proof, not from the vortex ratio.
8. **(S8)** With no smallness assumption, the cost of doubling the first side grows at most like the transverse area: $p_1(n,2n,\ell_3,\ell_4)\le(\ell_3/n-1)(\ell_4/n-1)\kappa(n)$ for dyadic $\ell_3,\ell_4$. If $\kappa(t)\le 1/80$, the same recurrence continues after the transverse sides are held fixed, and the area-law conclusions of YM-R107b then hold at every dyadic transverse size between $2t$ and a cutoff $\Lambda$, with a coefficient that decays like the inverse square of a logarithm of $\Lambda$. Lemma 1, Lemma 2, and Theorem 3 of YM-R112.

On the pages opened in the second session, none of S1–S8 is the statement of a theorem, an equation, or a section. The nearest statements, and the differences of hypotheses, are in the table of that session. No page opened here proves the seed, a mass gap, or confinement for four-dimensional $SU(2)$ at weak coupling.

## Labels

| Statement | Label |
|---|---|
| S1–S8 as sentences about what the named notes state | read from those notes in this session |
| Nonnegativity of the doubling cost, the exchange identity, and the two recurrences, as abstract statements | kernel-checked in the files those notes name; this session did not rebuild the proofs |
| The seed $\kappa\le 1/45$ or $\kappa\le 1/80$ for four-dimensional periodic $SU(2)$ Wilson theory | open. Not claimed |
| Any of S1–S8 as a theorem of an external paper | not claimed. No opened page states the sentence |
| Nearest statements on the pages opened in the second session | read from those pages; quotations are in `ledger/evidence/YM-R113/sources.md` |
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
| S8 | `YM-R112-seed-area-law-all-sides.md`, lines 9–20 | Lemma 1 has no smallness hypothesis. Lemma 2 and Theorem 3 assume $\kappa(t)\le 1/80$ and dyadic transverse sides at least $2t$. The coefficient requires the right-hand side of $(\star)$ to be at most $1/19$ | The dilute-gas picture in Section 5 of that note is marked there as a heuristic and is not part of S8 |

## The two recurrences

`PI-BRIEFING-2026-11-30.md`, line 35, states the kernel-checked short-side recurrence $\kappa(2n)\le 40\kappa(n)^2$ for $\kappa(n)\le 1/80$, with $\kappa(n)=2\log Z(n,2n,2n,2n)-\log Z((2n)^4)$. `formal/MAP.md`, line 53, states that `YMFormal.CollisionSeed` proves a $44\kappa^2$ recurrence for $\kappa\le 1/45$. YM-R107b, line 85, cites the second of these and says it scales all four sides. YM-R112, lines 12–16, uses the first, with threshold $1/80$, and then holds transverse sides fixed. A literature comparison has to say which recurrence it is talking about. This note does not identify either constant with a constant in an external paper.

## Pages opened in the second session

A "known" verdict would need a theorem, an equation, or a section that states the sentence. None of the pages does. "No prior statement found" means none was found on the pages opened for this note, which are listed in the evidence file. It is not a claim that none exists.

| ID | Nearest statement on a page opened here | Place | Difference | Verdict |
|---|---|---|---|---|
| S1 | Fröhlich–Israel–Lieb–Simon systematize reflection positivity for statistical mechanical models | abstract, Commun. Math. Phys. 62 (1978) 1 | Spin models. The body was not read. Nonnegativity of $2\log Z-\log Z(D_ix)$ is not stated | No prior statement of S1 found |
| S2 | None | — | The exchange identity and both recurrences, $40\kappa^2$ at $1/80$ and $44\kappa^2$ at $1/45$, were searched for and not found | No prior statement of S2 found |
| S3 | Simon, Theorem 1.3: a bound on a spin correlation by coefficients on a finite set, with the coefficients summing to less than $1$, implies a positive mass gap. Dobrushin–Shlosman announce that a finite-volume condition $C_V$ implies uniqueness of the Gibbs state. Martinelli–Olivieri discuss finite-size conditions for Gibbs measures | Simon, Theorem 1.3, page 113 of the extraction. Dobrushin–Shlosman, abstract only; $C_V$ was not read. Martinelli–Olivieri, abstract only | Two-point decay, uniqueness, and mixing. None is $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$. The symbol doubled in S3 is a lattice side | No prior statement of the purity seed found |
| S4 | de Forcrand–von Smekal (10)–(13): the $SU(2)$ Fourier relation between twist-sector partition functions and electric-flux partition functions. 't Hooft's 1979 abstract asserts an exact duality equation and does not print it | (10)–(13); 1979 abstract | A numerical paper's identities, and an unread equation. No inequality forcing $-\log\rho$ to multiply by four when a sector cost is small | The Fourier relation is in their equations. Lemma A is not |
| S5 | Kovács–Tomboulis, alternative (c) after (2): the confinement signature $\exp(-F_{\mathrm{mg}})\sim\exp(-cL\,e^{-\rho A})$. Tanizaki–Ünsal (1.2): a semiclassical string tension | After (2); equation (1.2), stated as semiclassical | (c) is a classification, not a derivation from $\kappa\le 1/19$. (1.2) is not a theorem and does not use a doubling cost | No prior statement of S5 found |
| S6 | Kovács–Tomboulis (3): $\exp(-F_{\mathrm{el}})=1-\exp(-F_{\mathrm{mg}}(-1))$. de Forcrand–von Smekal's summary: below $T_c$ the electric-flux free energy diverges linearly in $L$ | (3); the summary paragraph | (3) is an identity of free energies. The linear divergence is a numerical conclusion. Neither is the bound $2e^{-4^m c(\kappa)}$ | The identity is related. The bound was not found |
| S7 | Kovács–Tomboulis (4) in hep-lat/0002004, and a different prefactor in Kanazawa's Theorem 1 (4) and in hep-lat/0108017 (11). All three citations point at the 1985 paper | (4) of each paper, with the bibliography lines named in the evidence file | The factor $9^{T/L}$ is in none of them. The 1985 body was not opened, so none of the three displays is a quotation of 1985 | The later displays were read. S7 was not found as a prior statement |
| S8 | None | — | No bound of a doubling cost by the transverse area, and no recurrence with the transverse sides held fixed | No prior statement of S8 found |

Mack and Petkova's abstract says that confinement of static quarks in their $SU(2)$ model holds whenever it holds for the corresponding $Z_2$ model, and that the phases are distinguished by the 't Hooft disorder parameter. The inequality was not read. It is not S5 or S7.

't Hooft's 1981 paper, in the partial extraction, constructs classical twisted self-dual solutions on a hypertorus. It does not state a quantum gap of order $1/\ell$, an area law, or a weak-coupling limit of a doubling cost. Tanizaki and Ünsal, §2.2, state that perturbative fluctuations are completely gapped in the presence of the 't Hooft flux, and equation (1.2) is a semiclassical string tension. The abstract calls adiabatic continuity to $\mathbb{R}^{4}$ a conjecture. These are the nearest statements found to the twisted-torus picture of YM-R107. They are not theorems of that note, and the lattice theorems of YM-R107 were not re-derived here. The comparison of constants with YM-R107 is not made: the opened pages do not state a gap of order $1/\ell$ in each flux sector as a theorem.

## Special question A

The 1985 body was not opened, so the inequality is not stated from that body. Later pages that cite it do not print one formula.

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

## Evidence

`ledger/evidence/YM-R113/sources.md` records every address opened on 2026-12-10, the quotation, and the claim it supports. The sentences S1–S8 are taken from the repository files named in the first table. No program was run.

## Not done, not checked

- The 1985 body, so special question A still does not quote Tomboulis–Yaffe. The same is true of the 1979 body, whose duality equation was not read, and of the 1978 body.
- The condition $C_V$ of Dobrushin–Shlosman, the body of Lieb's refinement, and Martinelli–Olivieri past the opening page.
- Yaffe, Phys. Rev. D21 (1980) 1574, past the abstract. The abstract was read and says that blocking the spread of $Z(N)$ magnetic flux implies nonconfining behavior.
- Münster, Nucl. Phys. B180[FS2] (1981) 23, cited for the strong-coupling behavior of the vortex ratio, and the 1980 letter; Seiler's lecture notes; Lüscher on the small-volume spectrum, and van Baal, Commun. Math. Phys. 85 (1982) 529; González-Arroyo. Greensite's reference [49], Lüscher, Nucl. Phys. B180 (1981) 317, is the string correction and was not opened.
- A replay of the Lean files named by the notes.
- The manuscript proposition cited for positivity of the kinetic kernel.
- Whether the November seed $\kappa\le 1/45$ can be fed into the frozen-side recurrence of YM-R112. That note says this was not worked out.
- Whether $r=Z^v/Z$ in the sense of Kovács–Tomboulis (2). The comparison in special question A assumes it and says so.
- Simon's Theorem 1.3 was read from a partial text extraction. The description of the set $B$ in that extraction is garbled.

## Questions for a reviewer

1. For S3, is the right literature object the purity $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$ of a transfer operator, or a bound obtained by doubling the gauge coupling? This note treats only the first.
2. Should the $40\kappa^2$ recurrence at $1/80$ and the $44\kappa^2$ recurrence at $1/45$ be placed separately? This note keeps them separate.
3. Does the 1985 body print the normalized bound of hep-lat/0002004 (4), the prefactor of Kanazawa's Theorem 1, or another formula? This note does not answer that. The two later displays differ by $2^{1-f}$.
4. Is the garbled description of the set $B$ in the extraction of Simon's Theorem 1.3 faithful to the printed hypothesis?

## Self-review

- Each Result sentence names the note and the restriction that sentence uses. The seed is a hypothesis in S3, S5, S6, S7, and S8, and it is labeled open.
- The gauge coupling $\beta$ was not substituted for the side that the purity doubles. The queue's notation $Z(2\beta)/Z(\beta)^2$ is recorded as that side, in the sentence that says so.
- The constants $40$ and $44$, and the thresholds $1/80$, $1/45$, and $1/19$, were copied from the lines named. They were not converted into one another.
- The unopened 1985 body was not treated as read. The three later displays that cite it are attributed to those later pages.
- The factor $2^{1-f}$ between hep-lat/0002004 (4), read with the printed $1/N$ convention, and Kanazawa's (4) was checked by writing both right-hand sides. They agree at $f=1$. The trivial-loop limits, $1$ and $2$, were checked against the normalized trace of the identity. Greensite's $\mathrm{Tr}$ was left undecided.
- Kanazawa's Theorem 4 was not turned into an infrared mechanism. It states the same shape of bound for $U(1)$, and the note says that the smallness of the twisted ratio is not supplied.
- The dilute-gas sentences of YM-R112 were left out of S8.
- The comparison $(1-r)^{f}\le 2^{f}e^{-\sigma RT}$ was checked against the area $2^{2m+1}n^{2}$ and the factor $4^{m}$. It uses $4^{m}c(\kappa)=c(\kappa)\,A_{\mathrm{plane}}/(2n^{2})$, which matches the exponent already printed in Theorem 2. It was not checked on a numerical grid in this session. It assumes $r=Z^v/Z$, which is stated as an assumption.
- A counterexample to the verdicts was attempted by asking whether Simon's finite-set criterion, or the Dobrushin–Shlosman abstract, could be read as S3. Both concern spin correlations or uniqueness of a Gibbs state, not the purity of a transfer operator. They were not promoted to "known."
- Tanizaki–Ünsal equation (1.2) was not entered as a theorem. The abstract calls the continuum connection a conjecture, and the note says so.
- No step of the short-side recurrence was identified with T (5.14). The only parallel recorded is the use of a ratio and a change of scale, and the note says the mechanisms differ.
