# YM-R115. The missing ultraviolet lemma, restated

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. This note restates the missing ultraviolet lemma in the section "Remaining gap" of `notes/YM-R110-twisted-uv-reading.md`, lines 37–51, and checks that restatement against `notes/YM-R107-twisted-tube-seed.md` (Theorem 8 and lines 33–42, 65–70, 84–95, 133–155, and 182), both read for this draft. It does not prove the lemma. The external pages opened for the estimate list are recorded in `ledger/evidence/YM-R115/sources.md`. The four statuses of the program are unchanged. The seed, uniqueness across volumes, and the mass gap remain open.

## Result

Conditional on the seed hypothesis of YM-R107 only where that note is cited below, and conditional on the ultraviolet budget stated here, nothing in this draft is a continuum theorem. The four-dimensional seed is not claimed.

The missing lemma, as YM-R110 states it, is the following budget. Fix a sufficiently small physical width $s$. For every sufficiently fine mesh $a=s/\ell$, use one tuned bare coupling on the box $B=(3\ell,6\ell,\ell,\ell)$ and on its double $D$ in the first direction. Write $Z_a$ for the partition function with the small-plane twist and $Z_b$ for the partition function with the additional large-plane twist, and set $r_X=Z_b(X)/Z_a(X)$. On a fixed coarse pair of the same shapes, let $G_X$ be the Theorem 8 Gaussian sector masses of YM-R107, including the orbit volumes, the normal determinants, and the flux-projection factor $1/2$, at one common effective inverse coupling, and set
$$
k=2\log G_B-\log G_D.
$$
The coarse input used by YM-R110 is $k<1/19$. YM-R110 records an example $k=0.01942160\ldots$ for coarse small side $2$, citing lines 133–155 and 182 of `notes/YM-R107-twisted-tube-seed.md`. Those lines were read, and the decimal is the enclosure recorded below.

Set $d_X=\log\bigl(Z_a(X)/(2G_X)\bigr)$. The identity $A_e=(Z_a+(-1)^e Z_b)/2$ is line 41 of YM-R107, and line 151 records $A_e=\frac12 Z_a\bigl(1+(-1)^e r\bigr)$. Under that identity, the weakest one-sided error budget named by YM-R110 is $0\le r_B,r_D<1$ together with
$$
2d_B-d_D+\max_{t=\pm1}\log\frac{(1+t r_B)^2}{1+t r_D}<\frac1{19}-k.
$$
A sufficient estimate is $2d_B-d_D\le h$ and $r_B,r_D\le q<1$, with
$$
h+2\log(1+q)-\log(1-q)<\frac1{19}-k.
$$
Only that combination of field-independent constants enters. A common scalar per site cancels. The first uncontrolled scalar at a blocking step is $2c_B-c_D$, where $c_X$ is the log normalization of box $X$. YM-R110 says the November source retains each such scalar.

The lines of YM-R107 cited for the decimal were read. Line 182 and the enclosure file `ledger/evidence/YM-R107/kappa_gauss_interval.report.txt`, line 4, place $\kappa_G(6;12,2,2)$ in
$$
[0.019421608955962923550345584370,\ 0.019421608955962923550345584371].
$$
That box is $(3\ell,6\ell,\ell,\ell)$ at $\ell=2$, so the printed decimal is $k$ for this one coarse shape. It is the limit $\beta\to\infty$ of the sector cost (Theorem 8), not a value at finite effective coupling. The same shape at $\ell=1$ has $\kappa_G(3;6,1,1)=0.136609586183>1/19$, computed by the program below, so it is not an admissible coarse target: $1/19-k$ would be negative. Theorem 9's example $(4,1,1)$ lies under $1/19$, but its aspect ratio is $4$, not $3$, and it is a different box.

The factor $2$ in $d_X=\log\bigl(Z_a(X)/(2G_X)\bigr)$ and the flux projection $1/2$ inside $G_X$ are the same factor, read from Theorem 8 (e)–(g). The Laplace leading term of $Z_a$ carries a $2$, from four orbits whose gauge fibers have two points (lines 141–147). Doubling then produces
$$
\frac{Z_a(2L_1,L_2)}{Z_a(L_1,L_2)^2}\longrightarrow\frac12\,\frac{\det\Delta_0(L_1)^2}{\det\Delta_0(2L_1)},
$$
while $A_e=\frac12 Z_a\bigl(1+(-1)^e r\bigr)$ cancels that $1/2$, and the sector ratio tends to the determinant ratio alone (lines 148–152). The sentence after (h) states that the factor $1/2$ in (f) is the two flux sectors. Defining $G_X$ as the sector Gaussian, so that the $1/2$ sits inside $G_X$, and setting $d_X=\log\bigl(Z_a/(2G_X)\bigr)$ rebuilds $Z_a=2G_X e^{d_X}$ and
$$
A_e(X)=G_X e^{d_X}\bigl(1+(-1)^e r_X\bigr).
$$
There is no second factor. With $t=(-1)^e$ and $k=2\log G_B-\log G_D$, the sector cost on the fine box is exactly
$$
\kappa^{(e)}=k+2d_B-d_D+\log\frac{(1+t r_B)^2}{1+t r_D},
$$
so the maximum over $t=\pm1$ is the maximum over the two electric sectors. It is not a further comparison of the boxes. The pair $(h,q)$ remains only a sufficient majorant. For $0\le r_B,r_D\le q<1$ the sign term is at most $\max\bigl(2\log(1+q),-\log(1-q)\bigr)$, which is strictly smaller than $2\log(1+q)-\log(1-q)$.

Conditional on the budget at one bare coupling, on every sufficiently fine mesh $a=s/\ell$, and on the trace structure in Lemmas 1, 1′, and 2 of YM-R107 (the positivity of the kinetic kernel is that note's claim C23), the lattice conclusions of Proposition 4 and Theorem 7 apply to the dyadic enlargements of $B$ in the two large directions. In particular $\kappa^{(e)}<1/19$ for both sectors, $(\lambda_2/\lambda_1)^n\le 12/95$ on every circle of length $2^{k+1}n$ with $n=3\ell$, and $-\log\rho$ obeys the area law of Theorem 7. One lattice step has physical length $a$, and $na=3s$, so the gap is at least $\log(95/12)/(3s)$ in physical units, uniformly in the mesh and in the number of doublings. This is a gap of order $1/s$ on the Kaluza–Klein torus. It is not a mass gap on $\mathbb{R}^4$, and it does not stay bounded below as $s\to\infty$.

The explicit lattice lower bound is Theorem 7 (b), lines 93–95:
$$
\sigma\ \ge\ \frac{e^{-2\beta\ell_3\ell_4}}{8n^2\max\{1,(\beta\ell_3\ell_4)^2\}}.
$$
On $B$ one has $n=3\ell$ and $\ell_3=\ell_4=\ell$. The corresponding physical quantity $\sigma/a^2$, with $a\ell=s$, is at least
$$
\frac{e^{-2\beta\ell^2}}{72\,s^2\max\{1,(\beta\ell^2)^2\}}.
$$
For any bare coupling bounded below by a positive constant, and along any trajectory with $\beta\ell^2\to\infty$, this lower bound tends to $0$ as $\ell\to\infty$. No positive continuum string tension follows. Theorem 10's area-law upper bound on rectangular Wilson loops uses the same tension in the exponent, so its explicit rate per physical area tends to $0$ for the same reason. The prefactor $9^{T/L}$ depends on the aspect ratio of the loop only.

What the budget still does not give is stated in YM-R110 and remains part of the result. The public Wilson family, the construction, and the continuum limit fix a periodic law and a single period. A continuum statement on $\mathbb{R}^{2}\times T^{2}$ would need twisted rectangular rows, their limits with two compact directions, and Wilson-loop limits. The Gaussian cost of the fine shape $(3\ell,6\ell,\ell,\ell)$ at $\beta\to\infty$ is a different number, already controlled for each fixed $\ell$ by Theorem 9 once $\kappa_G<1/19$, with a non-effective $\beta_0$. Computing it does not prove the budget at the running coupling.

The estimates that would prove the budget are listed below as E1–E5. None of the pages opened in this draft supplies them. The nearest stability bound that was opened, Corollary 1 of arXiv:1304.0705v1, controls one partition function by an extensive multiple of the volume. That does not bound the combination $2d_B-d_D$. The four-dimensional seed would require the separate list F1–F5 below, at a box of several correlation lengths. No opened page gives that bound. This draft does not claim a positive continuum string tension, a continuum limit, or the four-dimensional seed.

## Labels

| Statement | Label |
|---|---|
| The budget displayed above, as a sentence about what YM-R110 states | read from that note, lines 37–51 |
| The enclosure of $k=\kappa_G(6;12,2,2)$ and the match to the shape $(6,12,2,2)$ | reproduced, against the enclosure file and the independent program below. The enclosure itself is an archived computation of YM-R107, not rerun at higher precision here |
| The identity of the two factors of $1/2$, and the exact formula for $\kappa^{(e)}$ | read from Theorem 8 (e)–(h) and line 41. Paper proof there. Checked algebraically by the program on six samples |
| The transfer of Proposition 4 and Theorem 7 to a fine mesh, and the physical gap $\log(95/12)/(3s)$ | conditional on the budget, on Lemmas 1, 1′, and 2, and on claim C23. The abstract recurrence and the area-law lower bound are kernel-checked in YM-R107; the transfer lemmas are paper proofs there |
| The physical lower bound tending to $0$ | read from Theorem 7 (b). The factor $72=8\cdot3^2$ is arithmetic in this note, checked against lines 93–95 |
| $\kappa_G(3;6,1,1)>1/19$ | reproduced by the program below. Not an enclosure |
| The sharpened majorant $\max\bigl(2\log(1+q),-\log(1-q)\bigr)$ | proved in this note from $0\le r\le q<1$, and tested on a grid |
| E1–E5, as a list of what a proof of the budget would need | stated in this note. Not proved |
| Dimock's Corollary 1 is an extensive bound and does not give $2d_B-d_D$ | read from arXiv:1304.0705v1, (225), opened in this session |
| The Bałaban and Magnen–Rivasseau–Sénéor sentences in the estimate list | source-claims, from the pages named in the evidence file. Equation numbers that were not on those pages are not claimed |
| Equations (1), (30), and (42) of arXiv:2201.06166v2, and the perturbative spacing $2\pi/(NL)$ | source-claims, semiclassical or perturbative in that paper. Not theorems of the Wilson theory |
| The adiabatic-continuity sentence in that abstract | a conjecture there. Not a theorem |
| F1–F5, the list for the four-dimensional seed | stated in this note. Not proved. The seed remains open |
| The lemma as a theorem of this note | not claimed. No proof is given |
| A continuum mass gap on $\mathbb{R}^{4}$, a positive physical string tension, or a limit of the measures on $\mathbb{R}^{2}\times T^{2}$ | not claimed |
| The four-dimensional seed | open. Not claimed |

## The budget, written out

The symbol $k$ is a doubling cost of the Gaussian masses $G_X$, not a doubling of the gauge coupling. The threshold $1/19$ is the hypothesis of the tube theorem that YM-R110 is feeding. This draft does not re-derive that theorem and does not change the threshold.

The two twist ratios $r_B$ and $r_D$ are required to be strictly less than $1$, and the error allows them only through the maximum over the two signs $t=\pm1$. Dropping either sign, or replacing the strict inequality $r<1$ by $r\le1$, is not the statement in YM-R110. At $r=1$ the sector $e=1$ has vanishing partition function on that box and its cost is undefined. A bound on $h$ alone, or a bound on $q$ alone, is not enough.

**Majorant.** Let $0\le r_B,r_D\le q<1$. Then
$$
\max_{t=\pm1}\log\frac{(1+t r_B)^2}{1+t r_D}\ \le\ \max\bigl(2\log(1+q),-\log(1-q)\bigr)\ \le\ 2\log(1+q)-\log(1-q).
$$
For $t=+1$, $2\log(1+r_B)-\log(1+r_D)\le 2\log(1+q)$, because $r_B\le q$ and $r_D\ge0$. For $t=-1$, $2\log(1-r_B)-\log(1-r_D)\le-\log(1-q)$, because $r_B\ge0$ and $r_D\le q$. Both one-sign bounds are nonnegative on $[0,1)$, so their maximum is at most their sum. The first corner is attained at $t=+1$, $r_B=q$, $r_D=0$; the second at $t=-1$, $r_B=0$, $r_D=q$. The sum that YM-R110 prints is therefore sufficient, and it is not sharp. A proof of the lemma may aim at the maximum of the two one-sign bounds.

**Physical conversion.** Theorem 7 (b) prints the factor $8$ in the lattice lower bound. With $n=3\ell$ and $a\ell=s$,
$$
\frac{\sigma}{a^2}\ \ge\ \frac{e^{-2\beta\ell^2}}{8\,n^2 a^2\max\{1,(\beta\ell^2)^2\}}=\frac{e^{-2\beta\ell^2}}{8\cdot9\,s^2\max\{1,(\beta\ell^2)^2\}},
$$
since $na=3s$. The product $8\cdot9$ is $72$. The factor $8$ was not recomputed from the series in the proof of Theorem 7; a doubt about $72$ should start there. The same reading gives the gap. Proposition 4, under $\kappa\le1/19$, gives $(\lambda_2/\lambda_1)^n\le12/95$, hence $\log(\lambda_1/\lambda_2)\ge\log(95/12)/n$ per lattice step. Division by $a$, with $na=3s$, produces $\log(95/12)/(3s)$. The constant does not fall below this value when the budget margin tends to zero, so long as $\kappa\le1/19$. The hypothesis of Proposition 4 is closed at $1/19$.

The comparison masses $G_X$ are the Gaussian masses of the twisted $SU(2)$ complex in Section 6 of YM-R107. Line 16 of that note records the step that fails for $U(1)$: a center twist is not absorbed by a flat connection, and the neutral photon keeps its zero modes. The budget is a comparison with those masses. It is not a group-blind estimate, and this draft adds no new infrared mechanism.

YM-R110's negative reading of the November source is not repeated. The Result of that note is that the November construction does not give the flux-resolved comparison, even if its stability bounds are reproduced on twisted rectangles. This draft uses that conclusion as a premise it does not re-audit. The locators in that note are checked only to the extent of the pages listed in the evidence file.

## Estimates the lemma asks for

Each item is an estimate, not a mechanism. The step that distinguishes $SU(2)$ from $U(1)$ is E2. Line 16 of YM-R107 records that a center twist is not absorbed by a flat $U(1)$ connection and that the neutral photon keeps its zero modes. An estimate that holds for both groups does not prove E2.

**E1. One bare coupling.** The partition functions of $B$ and of $D$ are taken at the same bare coupling. A running coupling along a single renormalization sequence is not this comparison. The nearest opened statement is the abstract of Bałaban, Communications in Mathematical Physics 109 (1987), 249–301: the analysis is restricted to a small-field approximation, and a coupling-constant renormalization is defined by recursive equations. The distance is that those equations renormalize one sequence. They do not compare two rectangles. Equations (0.1) and (0.2) on pages 251–252 were not in the text returned for that article.

**E2. Expansion about the four twist-eating orbits, uniform in the cutoff.** After a common factor per site, the singly twisted density on each fixed coarse grid is $\exp(-t f_X+R_X)$, with $t\to\infty$ as $s\downarrow 0$. The four orbits of Section 6 of YM-R107 sit at height zero. In tubes whose radius does not shrink with the cutoff, the Taylor remainder is cubic and the Hessian is bounded below by a positive multiple of the identity on the normal space. On that normal space, $e^{-u}H_W\le H_{f_X}\le e^{u}H_W$ with $H_W=d_1^*d_1/4$ and with $u$ small, uniformly in the cutoff. This is the sufficient shape written in YM-R110, line 49. The opened small-field statement in E1 does not say that the expansion is about a twist-eating background. An expansion about the identity misses the four orbits, and for $U(1)$ those orbits are absent.

**E3. Gaps outside the tubes, including the doubly twisted density.** Outside the tubes, $f_X\ge c>0$ uniformly in the cutoff. The doubly twisted density, with the same bulk factor and a bounded remainder, has a uniform positive gap, and that gap forces $q=o(1)$. Two opened statements sit near this and do not give it. The abstract of Bałaban, Communications in Mathematical Physics 119 (1988), 243–285, says that the complete effective densities, including large-field domains, are controlled for superrenormalizable models. Four-dimensional Yang–Mills is not superrenormalizable, and the abstract does not treat a doubly twisted rectangle. The first page of Bałaban, Communications in Mathematical Physics 122 (1989), 355–392, states Theorem 1: if the effective couplings lie in a sufficiently small interval $(0,\gamma]$, the effective densities have the form and the bounds of Section 2 of the cited part [III]. The same page says that Theorem 2 of [I] removes the small-coupling assumption by inequality (0.31) of [II]. That inequality was not opened. Theorem 1 is ultraviolet stability of one sequence of densities. It is not a gap for the doubly twisted Wilson density. Equation (2.23), Corollary 3, and equation (0.1) were not in the text returned.

**E4. A ratio of normalizations, not an extensive bound.** The combination that must lie under $1/19-k$ is $2d_B-d_D$ together with the sign term. In particular the log-normalizations contribute only through $2c_B-c_D$, and that contribution has to be part of $h$. The nearest opened bound is Corollary 1 of Dimock, arXiv:1304.0705v1, equation (225), for the three-dimensional scalar $\phi^4$ theory on a torus, after a choice of counterterms, with $\bar\mu=1$ and $\lambda$ small:
$$
\exp\bigl(-\lambda^{\eta}\mathrm{Vol}\bigr)\ \le\ \frac{Z_{M,N}}{Z_{M,N}(0)}\ \le\ \exp\bigl(\lambda^{\eta}\mathrm{Vol}\bigr).
$$
The same HTML identifies $Z_{M,N}(0)$ as the theory with $\lambda_0=0$ and no counterterms. The bound is extensive. Applied separately on $B$ and on $D$, with the volume of $D$ equal to twice the volume of $B$, it controls $2\log(Z_B/Z_B(0))-\log(Z_D/Z_D(0))$ only by a constant times the volume. A quantity of order the volume does not lie under the threshold $1/19-k$, which is a positive constant for the coarse box $(6,12,2,2)$. The model is a scalar theory in three dimensions, on one torus, with no twist and no second box. Page numbers 1 and 33 were not present in the HTML. Theorem 2 and equations (221)–(225) are in section 3.6 of that HTML.

**E5. The axial-gauge ultraviolet limit is a different object.** The abstract of Magnen, Rivasseau, and Sénéor, Communications in Mathematical Physics 155 (1993), 325–383, states a basis for the Schwinger functions of pure $SU(2)$ Yang–Mills in four dimensions, in the trivial topological sector, with a fixed infrared cutoff and no ultraviolet cutoff, in a regularized axial gauge. The budget needs two Wilson partition functions with center twists, on rectangles, at one bare coupling, with the small torus of fixed physical size $s$. A fixed infrared cutoff and the trivial sector are not that geometry. Pages 325–328 beyond the abstract, and the 1992 announcement, were not opened.

If E1–E5 held, the lattice conclusions in the Result would apply at every fine mesh, and the physical gap of order $1/s$ would follow. The explicit string-tension bound would still tend to zero after division by $a^2$. Twisted continuum limits and Wilson-loop limits would still be missing. No page opened here supplies those limits.

## One semiclassical comparison

The comparison in this section is with arXiv:2201.06166v2, opened as HTML. Every formula below is semiclassical or perturbative in that paper. None of them is a theorem of this program, and none is kernel-checked. The actions are not identified: equation (5) of that paper is a continuum Yang–Mills action normalized by $1/g^2$, while YM-R107 uses the Wilson action with $a_0=\frac12\operatorname{tr} U$ and coupling $\beta$. No conversion between $g^2$ and $\beta$ is made.

The opened abstract conjectures that the weak-coupling vacuum on small $T^2\times\mathbb{R}^2$ is adiabatically connected to the strong-coupling regime on $\mathbb{R}^4$, with no phase transition. YM-R107, Section 10, item 1, recorded that expectation as unverified. The conjecture is now located. It remains a conjecture there.

**Gap.** The opened HTML says that the spacing of the perturbative spectrum is controlled by $2\pi/(NL)$, and that the gluons are gapped by the 't Hooft flux. For a square torus of side $L$ this is of order $1/L$. YM-R107's Theorem 9, under $\kappa^{(e)}\le 1/19$, gives a transfer gap at least $\log(95/12)/n$ per lattice step in a large direction. On the boxes of the budget, with $na=3s$, that is at least $\log(95/12)/(3s)$, of order $1/s$. The two statements name the same scale, the inverse size of the small torus. They are not the same constant and not the same operator: one is a perturbative mode spacing, the other is a lower bound on a transfer gap, and the lower bound needs the seed. The budget would carry the lower bound to every fine mesh. It would not produce the constant $2\pi/(NL)$.

**String tension and flux splitting.** Equation (1) of the opened paper, at $\theta$ generic, gives branch energies
$$
E_k(\theta)\ \sim\ -\Lambda^2(\Lambda L)^{5/3}\cos\Bigl(\frac{\theta-2\pi k}{N}\Bigr),
$$
with $L\ll\Lambda^{-1}$. Equation (42), at $\theta=0$, gives the string tension of a representation $\mathcal{R}$ as
$$
T_{\mathcal{R}}\ \sim\ \Lambda^2(\Lambda L_s)^{5/3}\sin^2\frac{\pi|\mathcal{R}|}{N}.
$$
For $SU(2)$ and the fundamental representation the sine is $1$, so the tension is of order $\Lambda^2(\Lambda L)^{5/3}$. The classical action of the center vortex is stated as $8\pi^2/(Ng^2)$, equation (30) and the sentence at the vortex, and the paper says that analytic solutions are not known and that the configuration is numerically established in works it cites. Those numerical works were not opened. YM-R107's Theorem 7 (b) gives a lattice lower bound whose physical form, recorded above, is $\exp(-2\beta\ell^2)$ over a polynomial in $\beta\ell^2$ and in $s$. That bound tends to $0$ as $\ell\to\infty$. It is weaker than the semiclassical power of $\Lambda L$, and the note of YM-R107 already says that the floor is not of the expected order. The opened power is the expected order in that paper's semiclassics. It is not a lower bound proved for the Wilson theory, and the budget does not promote it to one.

**Aspect ratio.** The opened paper takes one small length $L$ for the square torus and a large plane. It does not discuss the ratio $3$ of the seed box $(3\ell,6\ell,\ell,\ell)$, nor the doubling cost $k$. No numerical match of aspect ratios is claimed.

The fractional charge $1/N$ and the action $8\pi^2/(Ng^2)$ use the center of $SU(N)$. They are the distinction from $U(1)$ in this semiclassical picture. YM-R107's proved floor $\exp(-2\beta\ell_3\ell_4)$ does not use that distinction: it uses $a_0\le 1$ on the vortex stack. The abelian filter says that the floor alone cannot be the mechanism, which agrees with its being the wrong order.

## What a proof of the four-dimensional seed would have to contain

The seed, as STATE records it, is an upper bound on the short-side cost $\kappa(n)=p_1(n,2n,2n,2n)$ at one physical length, uniform in the lattice spacing and for all large volumes, on the periodic theory. The box is several correlation lengths long, so the effective coupling is of order one. This section lists the estimates. It does not prove them. The program's abelian filter is applied to each item: the estimate must use a step that is false for compact $U(1)$. No page opened in this session contains a theorem of the four-dimensional $U(1)$ Coulomb phase, so that phase is not re-proved here. It is used only as the filter stated in STATE.

**F1. The cost itself, at the crossover scale.** A proof must bound $\kappa(n)$ at a physical size of several correlation lengths, uniformly in the mesh. The strong-coupling seeds recorded in STATE are at $\beta<0.17$, which is not that scale. No page opened here gives a bound of the form $\kappa\le 1/80$ or $\kappa\le 1/45$ at a coupling of order one. The filter: the same bound for compact $U(1)$ at weak coupling in four dimensions is the statement the filter forbids. An estimate that never uses a step false for $U(1)$ does not prove F1.

**F2. All four directions, and the sector without flux.** The cost is a purity of the periodic transfer operator in one direction, on a box that is large in the other three. Nonnegative costs in every direction are part of the setup in STATE. The twisted theory of YM-R107 does not supply them: Section 9 of that note records that a twisted direction cannot be doubled. The flux ratio measured on one box, as STATE summarizes from YM-N13, does not include the sector without flux. A proof must bound the full cost. The filter: reflection positivity and a trace of a nonnegative operator hold for $U(1)$ as well, so F2's positivity is not the step that distinguishes the groups.

**F3. A ratio of normalizations at coupling of order one.** The same obstacle as E4 appears here, at the wrong scale for an ultraviolet expansion. Dimock's Corollary 1 controls one free-field ratio by an extensive constant, in three-dimensional scalar $\phi^4$. Bałaban's Theorem 1, on the page returned from Communications in Mathematical Physics 122 (1989), 355–392, controls one sequence of effective densities when the effective couplings are small. The seed is not a small-coupling statement and not a statement about one sequence. The filter: those opened bounds do not isolate a step false for $U(1)$. Small-field estimates that hold for both groups are not F3.

**F4. No fixed infrared cutoff.** Magnen, Rivasseau, and Sénéor, on the abstract that was returned, construct Schwinger functions in the trivial sector with a fixed infrared cutoff. The seed lets the volume grow at a fixed physical correlation length. A cutoff that freezes the volume does not let the three long sides become several correlation lengths. The filter: the trivial sector and an axial gauge do not, on the opened abstract, use a step false for $U(1)$.

**F5. The small-torus semiclassics are not this estimate.** arXiv:2201.06166v2 gives a string tension of order $\Lambda^2(\Lambda L)^{5/3}$ on a small torus, by a dilute gas, and conjectures adiabatic continuity to $\mathbb{R}^4$. The seed is a statement at $L$ of several correlation lengths, where that gas is not the opened approximation ($L\ll\Lambda^{-1}$ is the hypothesis of equation (1) there). Importing the fractional vortex as a proof of F1 would be a new mechanism. The step in it that is false for $U(1)$ is the fractional charge $1/N$. That step is not an estimate of the periodic purity at the crossover, and this draft does not propose it as one.

The missing estimate, in a form a specialist would recognize, is an upper bound on the periodic short-side purity $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^{n})^2$ at a single scale where the box is several correlation lengths on a side and the effective coupling is of order one, uniform in the lattice spacing. Every opened substitute is either at strong coupling, or ultraviolet and small-field, or extensive, or semiclassical on a torus that is small compared with the correlation length.

## Evidence

The formulas of the budget are taken from `notes/YM-R110-twisted-uv-reading.md`, lines 37–51, read on 2026-12-10. The factor, the gap, and the string-tension bound are taken from `notes/YM-R107-twisted-tube-seed.md`, lines 16, 33–42, 65–70, 84–105, 133–161, and 182, read the same day. The enclosure is `ledger/evidence/YM-R107/kappa_gauss_interval.report.txt`, line 4. External pages, with the quotation and the access, are in `ledger/evidence/YM-R115/sources.md`.

The program `ledger/evidence/YM-R115/kappa_budget_check.rs` recomputes $\kappa_G$ in double precision by the stable form $\log\bigl((y^n+1)/(y^n-1)\bigr)$, with $y=e^{\omega}$, and checks the sector identity on six explicit samples and the majorant on a $21\times21$ grid for four values of $q$. It was compiled with `rustc -O` and run once, single-threaded. The output is `ledger/evidence/YM-R115/kappa_budget_check.report.txt`, which ends with `ALL CHECKS PASSED`. The repository ignores `*.out`, so the output is stored as a report. The double-precision value of $\kappa_G(6;12,2,2)$ differs from the lower endpoint of the enclosure by about $5\times10^{-15}$. The note quotes the enclosure. The value $\kappa_G(3;6,1,1)=0.136609586183$ is double precision only; it lies about $0.08$ above $1/19$, so the inequality does not depend on the rounding.

## Not done, not checked

- The rest of the physics literature named in the task: 't Hooft (1979, 1981), Lüscher, van Baal, González-Arroyo, and the later center-vortex papers other than arXiv:2201.06166v2. Not opened.
- The seed list F1–F5 uses only pages opened for this note and the program's own STATE and YM-R107. It does not reopen the table of YM-R07. Rows of that table that were not opened again support nothing in F1–F5.
- Equation numbers named by YM-R110 that were not on the pages returned: (0.1) and (0.2) of Communications in Mathematical Physics 109 (1987); (2.23) and Corollary 3 of volume 119 (1988); (0.1) of volume 122 (1989); sections I–II.A of volume 155 (1993) past the abstract. Direct fetches of the Project Euclid files were blocked or empty. The 1992 announcement was not opened.
- The factor $8$ inside Theorem 7 (b) was read from the displayed inequality and was not recomputed from the constants $0.85$ and $0.15$.
- The enclosure was not rerun. Double precision is not a certificate.
- $\beta_0$ remains non-effective. Nothing here makes it effective.

## Questions for a reviewer

1. The two factors of $1/2$ are read as one factor. A reviewer who defines $G_X$ as the full Gaussian for $Z_a$, with the leading $2$ already included, would be using a different normalization from the one adopted here.
2. The physical denominator $72$ inherits the factor $8$ from Theorem 7 (b). The series that produces $0.15$ and then $8$ was read and not recalculated.

## Self-review

- The Result repeats the hypotheses that the budget uses: one bare coupling, the shapes $B$ and $D$, sufficiently small $s$ and sufficiently fine $a=s/\ell$, $0\le r_B,r_D<1$, $k<1/19$, and the maximum over both signs. The transfer adds Lemmas 1, 1′, and 2 and claim C23. The sufficient pair $(h,q)$ is stated with the same combination YM-R110 prints, and the sharp majorant is stated beside it.
- The direction of the inequality was checked against the source line: the error must be smaller than $1/19-k$, not larger.
- A common additive constant per site is recorded as canceling, and the first uncontrolled scalar is recorded as $2c_B-c_D$. The draft does not drop that scalar.
- The explicit lower bound on the string tension is kept, and the sentence that it tends to zero is about that bound after division by $a^2$. The draft does not say that the tension itself tends to zero.
- The decimal for $(6,2)$ was compared with the enclosure. The shape check is $3\cdot2=6$ and $6\cdot2=12$. The aspect ratio $4$ of the example $(4,1)$ was not substituted for it.
- A counter-reading in which the fine-lattice limit $\beta\to\infty$ proves the budget was written down and rejected in the Result. Theorem 9 has a non-effective $\beta_0$ at each fixed $\ell$.
- The identity was tested on samples that were not used to derive it, including a negative $d_B$, a vanishing ratio, and both signs. The majorant was tested on a grid, including the two corners.
- The gap constant was checked at the closed endpoint $\kappa=1/19$: Proposition 4 still gives $12/95$. A shrinking margin does not weaken the printed constant.
- No new infrared mechanism is proposed. The abelian distinction used above is the one in line 16 of YM-R107. It is applied to E2 in the estimate list. The seed page, where the filter has to be applied item by item, is not written.
- The extensive character of Dimock's Corollary 1 was checked against a doubling: the volume of $D$ is twice the volume of $B$, so separate applications of (225) leave an error of order the volume. No cancellation is present in the opened statement.
- A counter-reading that would call Bałaban's Theorem 1 a proof of the budget was rejected: the opened page states a form for one sequence of effective densities, under a small-coupling hypothesis that it attributes to an inequality that was not opened.
- The semiclassical formulas were not promoted to theorems. For $SU(2)$ and the fundamental representation, $\sin(\pi/2)=1$ was checked before writing "the sine is $1$." The continuum action (5) was not converted into the Wilson $\beta$.
- F1–F5 were checked against the filter one item at a time. F2's positivity was not allowed to count as the distinguishing step. F5 was not turned into a proposed mechanism. The hypothesis $L\ll\Lambda^{-1}$ of equation (1) was kept, so the dilute gas was not applied at the crossover.
