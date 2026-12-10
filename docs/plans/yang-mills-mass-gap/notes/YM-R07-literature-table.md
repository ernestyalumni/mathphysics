# YM-R07. Literature baseline: what was opened, and the three Wilson-loop prefactors

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. This is the first session of the two-session box on `PLAN/tasks/YM-R07.md`. The packet was not edited. `ARM/provenance.md` is not in this repository and was not sought outside it. The task is not finished: most of the required articles have not been opened. Nothing below changes the four statuses of the program. The seed, uniqueness, and the mass gap remain open. No statement in this note is a proof of confinement for four-dimensional $SU(2)$ or $SU(3)$ at all couplings.

## Result

1. The Springer landing pages of Tomboulis–Yaffe, Commun. Math. Phys. 100 (1985), 313–341, and of Borgs–Seiler, Commun. Math. Phys. 91 (1983), 329–380, were opened. The article bodies were not. The Tomboulis–Yaffe abstract states absence of confinement for pure $SU(2)$ at sufficiently high temperature. It does not display a Wilson-loop inequality. The Borgs–Seiler abstract states a weak-coupling regime without confinement at nonzero temperature in three or more space dimensions. It does not state the $2+1$-dimensional claim withdrawn in `YM-R109-layer-reduction.md`.
2. Two secondary sources were opened in HTML. Kanazawa, arXiv:0808.3442v3, Theorem 1, equation (4), and arXiv:0805.2742v3, equation (1), state
   $$\langle W(C)\rangle\le 2\left\{\frac12\bigl(1-r\bigr)\right\}^{f},\qquad W(C)=\frac12\mathrm{Tr}\prod_{b\in C}U_b,$$
   with $r=Z^{(-)}/Z$ and $f=A_C/(L_\mu L_\nu)$. Kovács–Tomboulis, hep-lat/0002004, equations (3)–(4), state $\langle\mathrm{tr}\,U[C]\rangle\le(1-r)^{f}$ for the normalized trace. For $0\le r<1$ and $0<f\le 1$ the first right-hand side equals $2^{1-f}$ times the second, and the two agree at $f=1$. This identity was checked numerically. Which of the two formulas is printed in the 1985 article is not known.
3. If the ratio in those formulas is the ratio of `YM-R107b-seed-implies-tube-area-law.md` and item 2 of that note is used as an upper bound on $1-r$, both formulas return a Wilson loop bounded by $2\exp(-c(\kappa)\,RT/(2n^2))$ or by a smaller power of $2$ times the same exponential. That is the arithmetic of the sentence "replace $9^{T/L}$ by $2$" in that note. It is not a special case of the charged-transfer bound that produces the factor $9^{T/L}$. The identification of the two ratios was not checked in the 1985 article.
4. Shen–Zhu–Zhu, arXiv:2204.12737v1, state a strictly positive mass gap for lattice $SU(N)$ and $SO(N)$ when their coupling satisfies Assumption 1.1. For $SU(N)$ that assumption is $|\beta|<1/(16(d-1))$ in the action $\mathcal S=N\beta\,\mathrm{Re}\sum\mathrm{Tr}(Q_p)$. In four dimensions this is $|\beta|<1/48$. This $\beta$ is theirs, not the $\beta$ of YM-R107b, until the traces are identified. Chatterjee, arXiv:2006.16229v5, Theorems 2.2 and 2.4, gives confinement from unbroken center symmetry, and area law from exponential decay under arbitrary boundary conditions. He states that four-dimensional $SU(3)$ at weak coupling remains open. Cao–Nissim–Sheffield, arXiv:2505.16585, Theorem 1.1, state an area law for $U(N)$ in every dimension $d\ge 2$, for all $N\ge 1$, when $\beta\le\beta_0(d)$ for some $\beta_0(d)>0$ that is not given as a number. They say the threshold does not decay with $N$. They do not treat $SU(N)$ in the theorem. The remaining names in the packet are still leads.

## Labels

| Statement | Label |
|---|---|
| Bibliographic identity of the 1985 and 1983 papers (journal, volume, pages, DOI landing page) | source-claims of the opened Springer pages |
| Abstracts of those two papers, as quoted in the evidence file | source-claims of those abstracts; bodies not read |
| Kanazawa's equations (4) and (1), and Kovács–Tomboulis's equations (3)–(4) | source-claims of those HTML pages; this note does not reprove them |
| The identity $2[(1-r)/2]^{f}=2^{1-f}(1-r)^{f}$, and the numerical check | reproduced (`ledger/evidence/YM-R07/prefactor_check.txt`) |
| Feeding item 2 of YM-R107b into either displayed bound | algebra on the displayed formulas; the match of $Z^v$ with $Z^{(-)}$ is not verified in the 1985 paper |
| Shen–Zhu–Zhu, Assumption 1.1, Theorem 1.2, and the mass-gap sentence in the abstract | source-claims of arXiv:2204.12737v1; the proof was not read line by line |
| Chatterjee, Theorems 2.2 and 2.4 | source-claims of arXiv:2006.16229v5; the proofs were not read |
| Chatterjee's attributions to Guth, Fröhlich–Spencer, and Osterwalder–Seiler | source-claims of those sentences in Chatterjee; the cited papers were not opened |
| Cao–Nissim–Sheffield, Theorem 1.1 | source-claims of arXiv:2505.16585; the proof was not read. The group in the theorem is $U(N)$ |
| Mack–Petkova, Osterwalder–Seiler's article, Seiler's notes, and every unopened row | leads, not verified |
| A mass gap, or confinement at all couplings, for four-dimensional $SU(2)$ or $SU(3)$ | not claimed |

## Opened rows

Columns follow the packet. "Pages read" means the part of the opened page that was used. $\beta$-ranges below are those stated on the opened page.

| Authors | Year | Reference opened | Group | Dimension | Action | Statement read | Range of $\beta$ | Method, as described | What it does not give |
|---|---|---|---|---|---|---|---|---|---|
| Tomboulis, Yaffe | 1985 | Springer `10.1007/BF01206134`. Abstract and references through item 32. Body not read. | $SU(2)$ | not fixed in the abstract | not read | Absence of confinement for the pure theory at sufficiently high temperature; absence of spontaneous chiral symmetry breaking at high temperature with massless fundamental fermions. | "sufficiently high temperature"; no number | not read | The Wilson-loop inequality. Any zero-temperature mass gap. |
| Borgs, Seiler | 1983 | Springer `10.1007/BF01208780`. Abstract and references through item 45. Body not read. | lattice Yang–Mills; the group is not named in the abstract | three or more space dimensions | extensions are announced in the abstract and were not read | Inequalities between Wilson, Polyakov and 't Hooft string tensions; a weak-coupling regime without confinement at nonzero temperature in three or more space dimensions. | a lower bound on a critical coupling is announced; no number was on the page | spin-model analogy and infrared bounds, as named in the abstract | A theorem in two space dimensions. The body. |
| Kanazawa | 2008, v3 posted later | arXiv:0808.3442v3, HTML, Theorem 1, (4); §2.2 | $SU(2)$ in Theorem 1; an $SU(N)$ extension is announced | the lattice of the theorem; the text discusses four periodic directions | any one-plaquette action that is site-reflection positive. The partition function in (5) uses $\beta/N$ | Equation (4), quoted in the Result | no numerical window. Area law only if $1-r$ is exponentially small in the transverse area | reflection positivity, as the author states; the proof was not read line by line | A proof that $1-r$ is small at weak coupling. The 1985 text. |
| Kanazawa | 2008 | arXiv:0805.2742v3, HTML, (1) | $SU(2)$ in (1); Theorem 2 states an $SU(N)$ form whose proof is deferred | as above | not re-derived on this page | Equation (1), the same displayed bound as Theorem 1 of the previous row, with $e^{-F_v}$ in place of $r$ | none | called rigorous on the lattice by the author; this page is not a proof of (1) | The 1985 text. A mass gap. |
| Kovács, Tomboulis | 2000 | hep-lat/0002004, HTML, through (4) | $SU(2)$ for (3)–(4); the setup is written for $SU(N)$ | $d$-dimensional periodic hypercubic lattice | reflection-positive plaquette action; Wilson action $A_p=-\beta\,\mathrm{Re}\,\mathrm{tr}\,U_p$ with $\mathrm{tr}$ normalized by $1/N$ | Equations (3)–(4): $\langle\mathrm{tr}\,U[C]\rangle\le(1-r)^{A_C/A}$ | the bound is an inequality at the couplings where the action is reflection positive. No strong-coupling threshold is stated in the lines read | attributed to reference [6], not opened. The rest of the paper is a Monte Carlo measurement | A theorem that the vortex free energy tends to zero. The 1985 text. |
| Shen, Zhu, Zhu | 2022 | arXiv:2204.12737v1, HTML, abstract, (1.1)–(1.3), Theorem 1.2 | $SU(N)$ and $SO(N)$ | any $d>1$; the threshold below is for that $d$ | $\mathcal S=N\beta\,\mathrm{Re}\sum_{p}\mathrm{Tr}(Q_p)$, equation (1.2). $\mathrm{Tr}$ is the matrix trace | Abstract, under Assumption 1.1: unique infinite-volume measure, log-Sobolev and Poincaré inequalities, and a strictly positive mass gap. Theorem 1.2, as read: unique invariant measure, convergence of the finite-volume measures, and exponential ergodicity in a Wasserstein distance. The numbered decay theorem was not reached | $SU(N)$: $|\beta|<1/(16(d-1))$, equation (1.3). In $d=4$, $|\beta|<1/48$. $SO(N)$: the smaller bound in (1.3). Uniform in $N$ for $SU(N)$ | Langevin dynamics and a Bakry–Émery condition, as the authors describe it. The proof was not read line by line | Weak coupling. A continuum limit. Their $\beta$ is not yet the program's $\beta$. |
| Chatterjee | 2021 (v5 of arXiv:2006.16229) | HTML, Theorems 2.2 and 2.4, definitions 2.1 and 2.3, Hamiltonian (2.1) | compact matrix group; $SU(3)$ and $U(1)$ are discussed | the lattice $\mathbb Z^d$; four dimensions are the open case he names | $H=-\sum_p\mathrm{Re}\,\mathrm{Tr}(\omega_p)$, weight $e^{-\beta H}$. No factor of $N$ | Theorem 2.2: unbroken center symmetry and a representation nontrivial on the center give $|\langle W_\ell\rangle|\le e^{-V(R)T}$ for rectangles with $R\le T$, with $V(R)\to\infty$. Theorem 2.4: exponential decay under arbitrary boundary conditions gives unbroken center symmetry and Wilson's area law (2.3) | He says the decay holds for small $\beta$ by Dobrushin–Shlosman. No numerical $\beta$ | The proofs occupy the rest of the paper and were not read | Area law or mass gap at large $\beta$ for four-dimensional $SU(3)$. He writes that this case remains open. |
| Cao, Nissim, Sheffield | 2025 | arXiv:2505.16585, HTML, Theorem 1.1, Figure 1, Remark 1.2 | $U(N)$ in the theorem. $SU(N)$ is only an expectation in Remark 1.2 (4) | every $d\ge 2$, including four | Their $\beta$ is the eigenvalue-sum convention. The normalized-trace coupling is $\tilde\beta=N\beta$, Figure 1. Section 2's formula was not read | Theorem 1.1: for $\beta\le\beta_0(d)$, $|\langle W_\ell\rangle|\le C_{1,d} C_N^{|\ell|}\exp(-C_{2,d}\,\mathrm{area}(\ell))$ for rectangular loops on a finite lattice, all $N\ge 1$ | Some $\beta_0(d)>0$. No number. Figure 1: Osterwalder–Seiler is $\beta\ll_d 1/N$; this paper is $\beta\ll_d 1$ | Master loop equation and a truncated model, as described. The proof was not read | A mass gap. An $SU(2)$ or $SU(3)$ theorem. A numerical $\beta_0$. Area law at large $\beta$. |

## Unverified leads

The packet and the queue name these. They are not rows of the table above. A bibliographic line seen on an opened reference list is marked "cited by"; that is not an opening of the work.

| Lead, as named | What was seen | What is missing |
|---|---|---|
| Osterwalder–Seiler 1978 | Cited by both opened reference lists as Ann. Phys. 110, 440 (1978). | The article. No $\beta$ threshold was read. |
| Seiler, Lecture Notes in Physics 159 (1982) | Cited by Borgs–Seiler's reference 45, with that title. | The notes. Which theorems they contain is unknown. |
| Fröhlich 1979, center confinement implies confinement | Nothing. | The article. |
| Mack–Petkova 1979 | Cited by Tomboulis–Yaffe's reference 11 as Ann. Phys. 123, 442 (1979), title as in the evidence file. Kanazawa describes an inequality for a thick vortex. | The article. Kanazawa's description is not a substitute. |
| Mack–Petkova 1980 | Nothing. | The article was not located. |
| Bałaban, endpoint only | Nothing in this session. | The papers. Locators in `YM-R110-twisted-uv-reading.md` were not re-opened. |
| Magnen–Rivasseau–Sénéor 1993 | Nothing in this session. | The paper. |
| Chatterjee's survey (cited by Shen–Zhu–Zhu as Cha19b) | Nothing. The mechanism paper arXiv:2006.16229v5 is a row above, not this survey. | The survey. |
| Cao 2020, finite groups | Nothing. Chatterjee discusses finite groups as a different case and was not used as a substitute. | The paper. |
| Adhikari–Cao | Nothing. | The paper. |
| Cao–Nissim–Sheffield, the $SU(N)$ case | Theorem 1.1 is a row above and is for $U(N)$. Remark 1.2 (4) says the method should work for $SU(N)$ after adjustments, and those adjustments are not in the paper. | An $SU(N)$ theorem. |
| Chandra–Chevyrev–Hairer–Shen, 2D and 3D | Nothing. | Both papers. |
| Guth on four-dimensional $U(1)$ | Borgs–Seiler's reference 23 prints Phys. Rev. D 23, 347 (1981), not 1980. Chatterjee's introduction attributes non-confinement at weak coupling to Guth and to Fröhlich–Spencer. | Both articles. Chatterjee's sentence is not those papers. The queue's year 1980 is not the year on the reference line. |
| Fröhlich–Spencer 1982 | Named by Chatterjee, with no journal page read. | The article. |
| Göpfert–Mack 1982 | Nothing. | The article. |
| Brydges–Fröhlich–Seiler | Part I is cited by Tomboulis–Yaffe's reference 9 as Ann. Phys. 121, 227–284 (1979). | The articles. |
| Forsström–Lenells–Viklund | Nothing. | The papers. |
| Yaffe 1980, Phys. Rev. D 21, 1574 | Cited by Tomboulis–Yaffe's reference 12. | The article. Not in the packet's list; recorded because it is on the opened page. |

No lead was found not to exist, except the year 1980 for Guth, which is not the year printed in the opened reference list. The 1981 paper was not opened, so this is a discrepancy of the lead's year, not a statement that no such paper exists.

## Prefactors

Write $r=Z^{(-)}/Z\in[0,1)$ and $f=A_C/(L_\mu L_\nu)\in(0,1]$. On the two opened pages the normalized $SU(2)$ loop is bounded by
$$K(r,f)=(1-r)^{f},\qquad N(r,f)=2\left(\frac{1-r}{2}\right)^{f}=2^{1-f}(1-r)^{f}.$$
$K$ is Kovács–Tomboulis (4), using $\exp(-F_{\mathrm{el}})=1-r$ from their (3) and the normalized trace from the sentence after the Wilson action. $N$ is Kanazawa's (4) and (1), with $W=\frac12\mathrm{Tr}$. Then $N=2^{1-f}K$, and $N=K$ at $f=1$. For $f<1$ and $r<1$, $N>K$: Kanazawa's upper bound is the weaker one. Both are $0$ at $r=1$, which does not force an area law. An area law from either inequality needs $1-r$ exponentially small in the transverse area. Neither opened page gives that smallness at weak coupling.

The comparison program `ledger/evidence/YM-R07/prefactor_check.rs` evaluates the identity on a grid of $r$ and $f$, including $f=1$ and the point $r=0$, $f=\frac12$ (where $K=1$ and $N=\sqrt{2}$). The run printed `ALL CHECKS PASSED`.

Edge. The normalized trace of an $SU(2)$ loop has absolute value at most $1$. As $f\to 0$, $K\to 1$ and $N\to 2$. So $N$ is worse than the trivial bound $1$ whenever $2^{1-f}(1-r)^{f}\ge 1$. That does not falsify $N$ as an upper bound. It does say that the outer factor $2$ is useless for loops that occupy a small fraction of the plane unless $1-r$ is small.

### The three program formulas

The notes were not edited.

- `YM-R12-symmetry-sectors.md`, line 95, quotes $\langle\mathrm{tr}\,U[C]\rangle\le(1-Z(-1)/Z)^{A_C/(L_1 L_2)}$ from Kovács–Tomboulis (4) and cites Commun. Math. Phys. 100 (1985) 313. The formula matches the opened HTML, including the normalized trace, which line 95 says was not checked. The attribution of that formula to the 1985 paper is not verified. Line 106 says the 1985 paper was not opened; that remains true of the body.
- `YM-Q07-topology-double-check-codex.md`, line 22, writes $2[(1-r)/2]^{A/A_\parallel}$ and marks it "from memory, unverified." That expression is $N(r,f)$. It matches Kanazawa's statement of the inequality. It was not read in the 1985 article.
- `YM-R107b-seed-implies-tube-area-law.md`, lines 144–145, and `YM-R107br-grok-review.md`, line 148, speak of a bound by $1-Z^v/Z$ and of replacing $9^{T/L}$ by $2$. The phrase "by $1-Z^v/Z$" is neither displayed formula, except at $f=1$, where both equal $1-r$. The factor $2$ is the outer coefficient of $N$, which is the formula written on line 22 of YM-Q07.

Item 2 of YM-R107b gives $0<1-Z^v/Z\le 2\exp(-c(\kappa)\,|B_m|/(2n^2))$ under its hypotheses, which include $\kappa\le\frac1{19}$. Item 4 gives $\langle W(R\times T)\rangle\le 9^{T/L}\exp(-c(\kappa)\,RT/(2n^2))$ for $1\le T\le L$ and $1\le R\le L/2$. Suppose $r=Z^v/Z$ is the ratio in $N$ and $K$, and suppose $1-r\le 2e^{-\sigma A}$ with $\sigma=c(\kappa)/(2n^2)$ and $A$ the area of the plane, and $f=RT/A\le 1$. Then
$$N(r,f)\le 2\left(e^{-\sigma A}\right)^{f}=2e^{-\sigma\, RT},$$
because the $2$ in item 2 cancels the $\frac12$ inside $N$, and the outer $2$ remains for every $f$. The same input gives $K(r,f)\le 2^{f}e^{-\sigma\, RT}\le 2e^{-\sigma\, RT}$. So both opened bounds, fed with item 2, replace the factor $9^{T/L}$ by a factor at most $2$, with the same exponent that item 4 already has. This uses the hypotheses of item 2, reflection positivity as required by the opened inequalities, and the identification of the ratios. It does not use the Hölder argument that YM-R107b names as the source of $9^{T/L}$. The geometries differ: item 4 is a loop on an $L\times L$ torus in a tube, while the opened inequalities use a vortex sheet through every plane parallel to the loop.

The program's own Wilson bound is conditional on the seed (or on $\kappa\le\frac1{19}$ in YM-R107b). It is not a reading of Tomboulis–Yaffe.

## Citation audit

Search: `Tomboulis`, `Yaffe`, and `Borgs` under `PLAN/notes`. For each hit, whether the cited statement is in a source opened for this note.

| File:line | What the note says | In an opened source? |
|---|---|---|
| `YM-PI-2026-12-08-second-pi.md:46` | The 1985 and 1983 papers are cited and were never opened; three prefactors. | A task sentence, not a theorem. The bodies are still unopened. The three prefactors are reconciled above as far as the secondary pages allow. |
| `YM-Q07-topology-double-check-codex.md:22` | The bound $N(r,f)$, from memory. | Matches Kanazawa (1) and (4). Not read in the 1985 body. |
| `YM-R12-symmetry-sectors.md:95` | Kovács–Tomboulis (4), cited to the 1985 paper; trace normalization unchecked. | (4) matches the opened HTML, and the trace is normalized there. The 1985 attribution does not. |
| `YM-R12-symmetry-sectors.md:106` | The 1985 paper was not opened. | Still true of the body. |
| `YM-R107b-seed-implies-tube-area-law.md:144` | A bound by $1-Z^v/Z$, recorded in YM-Q07; literature not searched. | The compression drops the power and the factors of $2$. YM-Q07's displayed formula is $N$. |
| `YM-R107b-seed-implies-tube-area-law.md:145` | Using the YM-Q07 bound, item 2 would replace $9^{T/L}$ by $2$. | The algebra above supports that sentence for $N$, under the ratio identification. Not checked in the 1985 body. Theorem 2 of YM-R107b does not use it, as that line says. |
| `YM-R107br-grok-review.md:148` | The same compression, marked memory and not evidence; also that Borgs, Seiler and Tomboulis bound vortex free energies. | The compression is the same finding. The vortex-free-energy sentence is not in either opened abstract. |
| `YM-R109-layer-reduction.md:182` | A high-temperature deconfining transition in $2+1$ dimensions, attributed to Borgs–Seiler 1983 from memory. | Not in the opened abstract, which requires three or more space dimensions. |
| `YM-R109-layer-reduction.md:202` | That attribution is withdrawn. | The withdrawal stands. |
| `YM-R109r-codex-review.md:158` | Volume 91, page 329; a secondary source does not supply the $2+1$ theorem. | Volume 91 and page 329 match the opened Springer page. The abstract does not supply the $2+1$ theorem. The body was not read. |
| `YM-R109r-codex-review.md:163,165` | The attribution is inconclusive; the original paper was outside the verified set. | Still true of the body. |
| `YM-O08-literature-review.md:5` | A manuscript's displayed bound agrees with Kanazawa, arXiv:0805.2742, equation (1), including two factors of two. | Equation (1) has that shape. The manuscript was not opened here, so the agreement was not rechecked. |
| `YM-O08-literature-review.md:7` | Tomboulis's decimation argument and the Ito–Seiler objection. | Not the 1985 inequality. Those papers were not opened in this session. |
| `YM-R06-tomboulis-ito-seiler.md` (header and the table of arXiv numbers) | The 2007 confinement claim and the objection. | A different paper. Not opened here. |
| `YM-R04-R06-codex-review.md:8` | Tomboulis (5.14), the ratio equation on an interpolation curve. | The 2007 argument, not opened here. |
| `mass-gap-reading-and-topology.md:60` | arXiv:0707.2179. | Not the 1985 paper. Not opened here. |
| `YM-R108-hosted-leads-and-layer-reduction.md:9,24` | The gap in Tomboulis's argument. | The 2007 argument, not opened here. |
| `YM-R11-rh-techniques-transfer.md:97` | Tomboulis's decimation sandwich. | Not the 1985 inequality. Not opened here. |
| `YM-Q01-topological-field-theory-and-the-seed.md:75,112` | Names the 1985 inequality, Borgs–Seiler, and the 2007 dispute as work to verify. | A list of leads, not a theorem. |
| `YM-R111g-grok-pinned-layer.md:354` | Borgs–Imbrie and Borgs–Waxler. | Not Borgs–Seiler. Not opened. |

## Frontier

The only explicit numerical threshold read for a mass gap of $SU(N)$ is Shen–Zhu–Zhu's Assumption 1.1. For $SU(N)$ it is $|\beta|<1/(16(d-1))$ in the action (1.2), hence $|\beta|<1/48$ in four dimensions, uniformly in $N$. Equation (1.2) multiplies the matrix trace by $N\beta$. YM-R107b writes the action as $\beta\sum_p a_0(U_p)$ with $a_0=\frac12\mathrm{tr}\,U$. Chatterjee's Hamiltonian (2.1) is $-\sum\mathrm{Re}\,\mathrm{Tr}$, with weight $e^{-\beta H}$ and no factor $N$. These are three conventions. This note does not convert $1/48$ into the program's $\beta$. The program's window $\beta<0.17$ was not read in these sources.

Shen–Zhu–Zhu describe Osterwalder–Seiler as a strong-coupling cluster expansion which, in 't Hooft scaling, needs $\beta N$ small, and they say a mass gap follows from that expansion. That is their description. Osterwalder–Seiler's article was not opened, so it is not a row.

Chatterjee states that a mass gap at every coupling, and an area law at weak coupling, for four-dimensional $SU(3)$ remain open. His Theorems 2.2 and 2.4 are conditional. He attributes the failure of confinement for four-dimensional $U(1)$ at weak coupling to Guth and to Fröhlich–Spencer; those papers were not opened. Cao–Nissim–Sheffield, Theorem 1.1, is an area law for $U(N)$, not a mass gap and not an $SU(N)$ theorem, and $\beta_0(d)$ is not a number. No opened source states a mass gap for $SU(2)$ or $SU(3)$ in four dimensions outside a strong-coupling neighborhood, and the only neighborhood with a number attached is Shen–Zhu–Zhu's.

The abelian filter is not applied to a new mechanism, because this note proposes none. The opened negative statements are the reason the filter exists: Borgs and Seiler's abstract already records a weak-coupling regime without confinement at nonzero temperature, and the queue's $U(1)$ leads, which would separate $SU(2)$ from $U(1)$ at zero temperature, were not opened.

## Evidence

- `ledger/evidence/YM-R07/sources.md`: each URL, the date, the quotation, and the claim.
- `ledger/evidence/YM-R07/prefactor_check.rs`, compiled with `rustc -O` into `grok-desk/build/` (that binary is not part of the repository) and run with `nice -n 19`. Output: `ledger/evidence/YM-R07/prefactor_check.txt` (the tree ignores `*.out`), last lines `r=0 f=1/2 kovacs=1.000000000000 kanazawa=1.414213562373` and `ALL CHECKS PASSED`.

## Not done, not checked

- The bodies of Tomboulis–Yaffe 1985 and Borgs–Seiler 1983.
- Every lead in the unverified table, including Osterwalder–Seiler's article, Seiler's notes, Fröhlich 1979, both Mack–Petkova papers, the Bałaban endpoint, Magnen–Rivasseau–Sénéor, Chatterjee's survey, Cao, Adhikari–Cao, Cao–Nissim–Sheffield for $SU(N)$, Chandra–Chevyrev–Hairer–Shen, Guth, Fröhlich–Spencer, Göpfert–Mack, Brydges–Fröhlich–Seiler, and Forsström–Lenells–Viklund.
- The proofs of Shen–Zhu–Zhu and of Chatterjee's Theorems 2.2 and 2.4.
- The locators already printed in `YM-R110-twisted-uv-reading.md` were not re-opened.
- Kanazawa's proofs were not read line by line. Theorem 2 of arXiv:0805.2742 was not checked to see whether $N=2$ reproduces equation (1) from the definition of $Z^g$.
- Whether the program's $Z^v$ is the $Z^{(-)}$ of the opened formulas.
- This note is not marked done.

## Questions for a reviewer

1. Which of $K$ and $N$, if either, is in Tomboulis–Yaffe 1985, and at which equation?
2. Does the body of Borgs–Seiler 1983 contain a two-space-dimension statement that the abstract does not?
3. Is Kovács–Tomboulis's reference [6] the 1985 paper, and does that paper use the normalized trace?

## Self-review

- The identity $N=2^{1-f}K$ was expanded by hand and then checked on a grid that was not used to invent it, including $f=1$, $r$ near $0$ and near $1$, and $r=0$, $f=\frac12$. The program fails if $N<K$ or if the $f=1$ values differ.
- The cancellation that leaves the prefactor $2$ uses item 2's factor $2$ and Kanazawa's factor $\frac12$. Dropping either factor changes the conclusion. For $K$, the prefactor is $2^{f}$, which is $2$ only at $f=1$; the note uses $\le 2$ and says so.
- $N\le 2e^{-\sigma RT}$ requires $1-r\le 2e^{-\sigma A}$ and $(1-r)/2\le e^{-\sigma A}$. If the item-2 bound exceeds $1$, the input to the inequality is $\min(1,1-r)$, and the exponential form applies only when the item-2 bound is at most $1$.
- A bound that tends to $2$ for small loops is not a counterexample, because the claim is an upper bound and the normalized trace is at most $1$. It was recorded so that "the constant $2$" is not read as a sharp small-loop estimate.
- The 1985 body was not treated as opened. Search extracts of the Project Euclid files were not quoted.
- The number $1/48$ was not converted into the $\beta$ of YM-R107b. The three actions displayed in Shen–Zhu–Zhu (1.2), Chatterjee (2.1), and YM-R107b are not the same formula.
- No Result item uses a hypothesis that is only in a later paragraph. The ratio identification is stated as a hypothesis in Result item 3 and is listed as unchecked.
