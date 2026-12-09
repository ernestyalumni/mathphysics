# YM-R107br. Review of YM-R107b

Reviewer `grok-r107br` (Grok 4.7), of `notes/YM-R107b-seed-implies-tube-area-law.md` at commit `fb8c5b0` (author tracker `claude-fable52-mq7x`). The companion note YM-R107 was not reviewed again. Its Lemmas 1, 1′, 2 and 3 and its Theorem 10 were read far enough to check that YM-R107b calls them inside their hypotheses.

## Verdict

Accept with corrections. In the vocabulary of the agent protocol this is `changes`, with the two minor items below. There is no fatal finding and no substantive finding.

The claim stands. For the periodic SU(2) Wilson theory at any \(\beta>0\), if
\[\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le\frac1{19},\]
then on every lattice \(2^mn\times 2^{m+1}n\times\ell_3\times\ell_4\) one has \(-\log\rho\ge 4^m c(\kappa)\), with
\[c(\kappa)=\log\frac2y-\log(1+y^2)-\frac{17}{25}\kappa,\qquad y=e^\kappa-1.\]
The flux energy grows linearly in the length, and the Wilson loops obey the stated bound with constant 9. At the seed \(\kappa\le 1/45\) and \(\ell_3=\ell_4=2n\), the coefficient is at least \(2.2/n^2\) in lattice units, for the tube of width \(2n\). The lower bound uses a seed in the sector without flux only, once both sectors are nonnegative traces. The result is conditional on the seed and is not uniform in the width. Section 6 is right about that obstruction.

## Findings

### Minor

1. Section 6 says that the floor (1) for \(\rho\) is attained to within \(0.15\%\). In the committed table the smallest ratio \(\rho/\mathrm{bound}\) is \(0.9982534\), at \(\beta=12\), \(n=4\). The shortfall is \(1.7466\times 10^{-3}\), about \(0.175\%\). The next value, \(0.99851055\) at \(\beta=3\), \(n=2\), is about \(0.149\%\). The sentences "at most \(0.0225\)" and "at most \(2.4\times 10^{-4}\) when \(\kappa\le 10^{-3}\)" match the table (\(0.0224817\) and \(0.000234895\)).

   Repair: replace "within \(0.15\%\)" by "within \(0.18\%\)" (the smallest ratio in the table is \(0.9982534\), at \(\beta=12\), \(n=4\)).

2. Section 6 says that the seed gives \(q_j^v\le q_j^0+\delta(D_jx)\). That inequality is the doubling identity rearranged, and it holds whether or not the seed holds. The rest of the paragraph is right: the identity cannot be used as an upper bound on the increment, and this strategy does not produce an area law uniform in the width.

   Repair: attribute \(q_j^v\le q_j^0+\delta(D_jx)\) to the identity, and keep the conclusion that the estimate is circular.

### Substantive

None.

### Fatal

None.

## Derivation

Write \(A_0=\tfrac12(Z+Z^v)\), \(A_1=\tfrac12(Z-Z^v)\), \(\rho=A_1/A_0\), and \(F_e=\log A_e\). The purity cost of a positive function \(F\) is \(p_i(x)=2F(x)-F(D_ix)\). The full short-side cost \(\kappa\) is the same expression with \(F=\log Z\), not a sector cost.

**Hypotheses used on the two sectors.** For each large direction, and for the length of the other large direction held fixed, \(Z=\operatorname{Tr}\mathsf T^{L_i}\) and \(A_e=\operatorname{Tr}(\mathsf P_e\mathsf T)^{L_i}\), with \(\mathsf T\) nonnegative and trace class and \(\mathsf P_e\) the center projection. This is YM-R107, Lemmas 1, 1′ and 2, in the periodic theory: the small-plane twist of that note enters those proofs only as multiplication by a positive function, and here that factor is \(1\). Symmetry in the two large directions preserves the vortex stack. Both sectors are therefore traces of powers of one nonnegative trace-class operator. Consequently \(b_e\le a_e^2\), where \(a_e=A_e(n,2n)\) and \(b_e=A_e(2n,2n)\) are computed with the same transfer (the other large side is \(2n\) in both boxes), and the doubling costs of both sectors are nonnegative. Lemma A of YM-R107b gives \(A_1>0\). The integrand of \(Z^v\) is positive, so \(\rho<1\). No hypothesis \(\ell_3=\ell_4\), and no minimum side \(3\), enters. The sides are at least \(1\), \(\beta>0\) and \(n\ge 1\).

Smallness is required only for the sector without flux. The flux-sector costs appear in the scale step with a positive sign. The Lean statement still asks for the full `TwoDir` package on \(F_1\), whose doubling clause is an implication ("if the cost is at most \(1/9\), then the doubled cost is at most \((29/50)\) times its square"), not a seed. That implication is Lemma 3 of YM-R107 and does not need \(\kappa^{(1)}\le 1/19\). The proof of `area_law_at` uses only the nonnegativity of the costs of \(F_1\).

**Floor at \((n,2n)\).** From \(b_e\le a_e^2\),
\[e^{-\kappa}=\frac{b_0+b_1}{(a_0+a_1)^2}\le\frac{1+\rho^2}{(1+\rho)^2}.\]
Hence \(2\rho\le y(1+\rho^2)\). If \(\kappa=0\), then \(\rho=0\), which contradicts \(A_1>0\). So \(\kappa>0\). On the range \(\kappa\le 1/19\) one has \(y=e^\kappa-1<1\). Combined with \(0<\rho<1\), the quadratic inequality forces \(\rho\le y\) and then
\[\rho\le\frac y2(1+y^2).\]
The same comparison gives \(b_0/a_0^2\ge e^{-\kappa}\), because it reduces to \(\rho\le 2/y\), and \(\rho\le y\le 1\le 2/y\). Therefore
\[\kappa^{(0)}(n)=-\log(b_0/a_0^2)\le\kappa.\]
The root of \(2\rho=y(1+\rho^2)\) that lies in \((0,1)\) is \(\rho=y/(1+\sqrt{1-y^2})\), which agrees with \((y/2)(1+y^2)\) through order \(y^3\). The floor used in the note is the convenient closed form, and it is admissible.

**Propagation.** One doubling of both large sides is the identity
\[U(2m,4m)=4\,U(m,2m)-(2\kappa^{(0)}+s^{(0)})+(2\kappa^{(1)}+s^{(1)}),\]
where \(U=F_0-F_1\) and \(s^{(e)}\) is the direction-2 cost of the square. The flux terms are nonnegative, so they may be dropped for a lower bound. Lemma 3, fed by \(\kappa^{(0)}\le 1/19\le 1/9\), gives \(s^{(0)}\le(29/50)(\kappa^{(0)})^2\), and the scalar inequalities in `TwoDirectionAt.lean` give \(\kappa^{(0)}(2n)\le(12/5)(\kappa^{(0)}(n))^2\). Iterating,
\[\kappa^{(0)}(2^jn)\le\frac5{12}q^{2^j},\qquad q=\frac{12}5\kappa^{(0)}(n)\le\frac{12}{95}.\]
At a scale where \(2\kappa^{(0)}\le(5/6)Q\) and \(Q\le 12/95\),
\[2\kappa^{(0)}+s^{(0)}\le\frac56 Q+\frac{29}{288}Q^2.\]
The rational bound \(Q^2\le(12/95)Q\) produces
\[\frac56+\frac{29}{288}\cdot\frac{12}{95}=\frac{1929}{2280}<\frac{17}{20}=\frac{1938}{2280}.\]
The difference is \(9/2280\). Thus each scale step loses at most \((17/20)Q\). Freezing every later loss at the first scale and summing \(\sum_{i\ge 1}4^{-i}=1/3\) subtracts \((17/60)Q\). With \(Q=(12/5)\kappa\) this is \((17/25)\kappa\). Therefore
\[U(B_m)\ge 4^m\Big(\log\frac2y-\log(1+y^2)-\frac{17}{25}\kappa\Big)=4^m c(\kappa).\]
This is \(-\log\rho(B_m)\). The factor \(4^m\) is the area ratio \(|B_m|/(2n^2)\).

The constant \(17/25\) is valid and is not the best the method gives. The first step alone contributes \((17/20)\cdot(12/5)\kappa/4=(51/100)\kappa\), and the sharp form of that step is \(\kappa/2+O(\kappa^2)\). Later losses are doubly exponential in the scale. Freezing them at the first scale replaces the factor \(1/4\) by \(1/3\). Replacing \(34/25\) by \(33/25\) in `area_law_seed` is rejected by the author's transcript; that shows that this packaging of the frozen estimate does not close, and it does not show that \(34/25\) is optimal.

**Flux energy.** On \(B_m\) the time extent is \(t=L/2\) with \(L=2^{m+1}n\). For a nonnegative trace-class operator, \(A_1(t)\ge(\lambda^{(1)})^t\) and \(A_0(t)=(\lambda^{(0)})^t(1+u_0)\) with \(1+u_0\le e^{\kappa^{(0)}(2^mn)}\). The iteration above gives \(\kappa^{(0)}(2^mn)\le\kappa\), so \(\rho(B_m)\ge e^{-t\epsilon(L)}e^{-\kappa}\). Combined with the area lower bound and with \(4^m\ge 1\),
\[t\,\epsilon(L)\ge 4^m c(\kappa)-\kappa\ge 4^m(c(\kappa)-\kappa),\]
and dividing by \(t\) produces \(\epsilon(L)\ge(c(\kappa)-\kappa)\,L/(2n^2)\).

**Wilson loops.** Step 1 is the Hölder bound of Theorem 10 of YM-R107: \(\langle W(R\times T)\rangle\le(4\langle P(0)P(R)\rangle)^{T/L}\). The factor \(4\) was checked as follows. The spatial line has \(\operatorname{tr}(B^\dagger B)=2\), the normalization \(a_0=\tfrac12\operatorname{tr}\) cancels one \(2\), and \(\langle PP\rangle\) is a trace of the charged transfer divided by \(4Z\). Signs on spatial plaquettes would enter only through a positive multiplication; in the periodic theory there are none. The charged kernel is nonnegative because the character coefficients of \(e^{\beta a_0}\) are positive and class functions commute with gauge transformations. The Schatten-norm inequality itself was not re-proved from an operator-theory source.

Step 2 uses only the vacuum seed. With \(X=(1+u_0)\rho(B_m)\), \(R\le L/2\) and \(X<1\),
\[\langle P(0)P(R)\rangle\le(2+u_0)(1+u_0)\,\rho(B_m)^{2R/L},\]
and \(4(2+u_0)(1+u_0)\le 4(1+e^{1/19})e^{1/19}\). The enclosures below give \(4(1+e^{1/19})e^{1/19}<9\) and \(e^{1/19}e^{-c(1/19)}<1\), so \(X<1\) throughout the range. Inserting \(4^m=L^2/(4n^2)\) produces the exponent \(c\,RT/(2n^2)\). The argument uses integer sides \(1\le T\le L\) and \(1\le R\le L/2\), and \(L\) is even. The comparison of exponents uses \(X<1\) and \(R\le L/2\) in an essential way. Both endpoints of that range are covered: nothing is divided by a vanishing quantity.

**Seed coefficient.** The function \(c\) is strictly decreasing on \((0,\infty)\): \(y=e^\kappa-1\) increases, and each of \(\log(2/y)\), \(-\log(1+y^2)\) and \(-(17/25)\kappa\) decreases. Thus \(c>0\) on \((0,1/19]\) once \(c(1/19)>0\). The enclosures give \(c(1/45)\ge 22/5\) and \(c(1/45)-1/45\ge 22/5\). Hence \(-\log\rho\ge(22/5)4^m=(11/(5n^2))|B_m|\), the energy per unit length is at least \(11/(5n^2)=2.2/n^2\), and the Wilson coefficient \(c/(2n^2)\) has the same lower bound. The unit is one lattice spacing.

The corollary's comparison \(c(x)\ge\log(1/x)+\log 2-3x\) for \(0<x\le 1/45\) was checked from \(e^x-1\le x e^x\), \(y^2\le x\), and \(17/25<1\). The iteration \(\kappa(2^jn)\le(1/44)(44\kappa(n))^{2^j}\) follows algebraically from \(\kappa(2n)\le 44\kappa(n)^2\), and \(44/45^2<1/45\), so a seed \(\kappa\le 1/45\) persists under that recurrence. Then \(\log 2-3/45+\log 44>0\) gives \(c(\kappa(N))\ge 2^j\log(1/(44\kappa(n)))\). The constant \(44\) is a citation of a kernel-checked recurrence elsewhere in the program. It was not replayed here. The tension at width \(2N=2^{j+1}n\) is at least the maximum of \(11/(5N^2)\) and \((1/(2nN))\log(1/(44\kappa(n)))\), and both terms tend to \(0\) as \(N\to\infty\).

**Section 6.** The transverse identity was expanded from the definitions. If \(q_j^0=2\log Z-\log Z\circ D_j\) and \(q_j^v=2\log Z^v-\log Z^v\circ D_j\), then
\[\delta(D_jx)=2\delta(x)+q_j^v(x)-q_j^0(x).\]
An upper bound \(\delta(D_jx)\le C\,\delta(x)\) by this route needs \(q_j^v-q_j^0\) of order \(\delta\). The identity rearranges to a bound that contains \(\delta(D_jx)\) on the right-hand side. In a transverse slicing, \(A_1\) is a difference of traces of two different nonnegative transfers, so the two-direction theorem does not apply to it. Applied to \((\log Z,\log Z^v)\), `area_law_at` lower-bounds the vortex free energy; a uniform area law needs an upper bound. Open question O1 is a precise statement of this gap. It is open for this strategy. The note does not claim that every proof is blocked.

The informal Lüscher reading \(n\epsilon(2n)\ge 4.4\) and \(n\sqrt\sigma\gtrsim 1.57\) is marked in the note as quoted from memory. The arithmetic \(2n^2\sigma\ge 4.4+\pi/6\) gives \(n\sqrt\sigma\ge\sqrt{(4.4+\pi/6)/2}\approx 1.569\). It is not a theorem and it is not a finding.

## Lean statements

The files `TwoDirection.lean` and `TwoDirectionAt.lean` were read. They were not compiled. `TwoDir` has five fields, all quantified over positive sides: symmetry; nonnegativity of \(p_1\) and of \(p_2\); and the two doubling implications. `kappa F n` is \(p_1\) at \((n,2n)\).

| Declaration | Statement | Hypotheses | Match |
|---|---|---|---|
| `YMR107.recurrence` | \(\kappa(F,2n)\le(12/5)\kappa(F,n)^2\) | `TwoDir`, \(n\ge 1\), \(\kappa(F,n)\le 1/19\) | Proposition 4, first bound. No lattice content. |
| `YMR107.iterate` | \(\kappa(F,2^kn)\le(5/12)\big((12/5)\kappa(F,n)\big)^{2^k}\) for every \(k\ge 0\) | same | Proposition 4, second bound. Used for \(1+u_0\le e^\kappa\). |
| `YMR107.area_law` | \(4^{m-k}\big(v-(17/60)q^{2^k}\big)\le U(2^mn,2^{m+1}n)\) | `TwoDir` for both; \(\kappa(F_e,n)\le 1/19\) and \((12/5)\kappa(F_e,n)\le q\le 12/95\) for both \(e\); \(v\le U\) on every positive box; \(k\le m\) | The proof clears the smallness hypotheses on \(F_1\). The floor on every box is stronger than Theorem 1. The note does not cite this declaration for Theorem 1. |
| `YMR107.area_law_at` | the same conclusion | `TwoDir` for both; \(\kappa(F_0,n)\le 1/19\); \((12/5)\kappa(F_0,n)\le q\le 12/95\); \(k\le m\); \(v\le U\) at the single box \((2^kn,2^{k+1}n)\) | Exactly the abstract step of Theorem 1(a). No smallness on \(F_1\). |
| `YMR107.area_law_seed` | \(4^m\big(v-(34/25)\kappa\big)\le U(B_m)\) | `TwoDir` for both; \(n\ge 1\); \(\kappa\le 1/38\); \(\kappa(F_0,n)\le 2\kappa\); \(v\le U(n,2n)\) | With the note's \(\kappa\) equal to twice the Lean parameter, the subtraction is \((17/25)\kappa\) and the threshold \(1/38\) is \(1/19\) on that \(\kappa\). Exactly Theorem 1(a). The identity \((34/25)\kappa=(17/60)\cdot(24/5)\kappa\) is the `ring` step in the proof. |

Nothing in these declarations is a theorem of lattice gauge theory. Positivity and the trace-class property of \(\mathsf T\), the identification of \(A_e\) with the sector traces, symmetry, Lemma A, the deduction of \(\kappa^{(0)}\le\kappa\) and of the floor from the full \(\kappa\), the bound \(1+u_0\le e^{p}\), monotonicity of \(A_0(t)/\lambda^t\), and the Hölder step are hypotheses or paper arguments. They rest on YM-R107 and on Lemma A of YM-R107b. The cross identity used by `recurrence` is proved in Lean by `ring` from the definitions of \(p_1\) and \(p_2\).

The author's transcript, which was read and not rerun, records Lean 4.35.0, axioms `propext`, `Classical.choice` and `Quot.sound` for the five theorems, and a rejection of the proof when \(34/25\) is replaced by \(33/25\). The line "Sandbox disabled" in that transcript is described there as a toolkit isolation warning.

## Replay and the exact check

**Replay.** `seed_constants_interval.py` and `twod_exact_check.py` were run with the project virtualenv interpreter. Stdout matched `seed_constants_interval.report.txt` and `twod_exact_check.report.txt` byte for byte. The seed report encloses
\[
\begin{align*}
c(1/45)&\in[4.473062054785339600382945260970,\ 4.473062054785339600382945260971],\\
c(1/45)-1/45&\in[4.450839832563117378160723038748,\ 4.450839832563117378160723038749],\\
c(1/19)&\in[3.572449279449159712306272450708,\ 3.572449279449159712306272450709],
\end{align*}
\]
and \(4(1+e^{1/19})e^{1/19}<9\), \(e^{1/19}e^{-c(1/19)}<1\), with the printed endpoints. All of its assertions hold. The two-dimensional report has 45 cases with \(10^{-60}\le\kappa\le 1/19\), 2 skips below \(10^{-60}\), and no failure. Its largest margin is \(0.0224817\); its largest margin among cases with \(\kappa\le 10^{-3}\) is \(0.000234895\).

**Independent check.** `ledger/evidence/YM-R107br/twod_check.rs` uses outward decimal intervals with 48 significant digits, implemented in the file, with the Rust standard library only. Modified Bessel functions are partial sums of \((x/2)^{2m+n}/(m!(m+n)!)\), with the tail charged to the upper endpoint. Logarithms are \(2\operatorname{atanh}\) series after reduction by powers of \(2\) and of \(10\). The grid is \(\beta\in\{1/2,1,3/2,2,5/2,3,4,5,6,7,8,10,12,14,16,20\}\), \(n\in\{1,2,3,4,5,8\}\), and \(m\le 4\) for \(n\le 3\), \(m\le 3\) otherwise.

Internal certificates, agreeing with the seed report on every printed digit: \(\ln 2\), \(e\), \((I_0-I_2)\beta/(2I_1)=1\) at \(\beta=1\) and at \(\beta=5\), the three values of \(c\), the factor \(8.66017673470509299064902<9\), and \(e^{1/19}e^{-c(1/19)}=0.029604831621940855933329<1\).

On this grid, 213 cases have a resolved \(\kappa\le 1/19\). All 213 satisfy the floor, \(\kappa^{(0)}\le\kappa\), and \(-\log\rho\ge 4^m c(\kappa)\). 47 cases were skipped because \(\kappa>1/19\). The smallest margin per unit of \(4^m\) is \(9.21134786958\times 10^{-19}\), at \(\beta=2\), \(n=5\), \(m=3\), where \(\kappa=1.35460993612\times 10^{-18}\). The margin is small because \(\kappa\) is small. The ratio of the margin to \(4^m\cdot(17/25)\kappa\) is at least \(1\) at the printed eight digits in every case; the smallest printed lower bound is \(1.0000000\), at \(\beta=6\), \(n=8\), \(m=3\). The slack is the loss term itself, and the floor is essentially attained. At \(\beta=1/2\), \(n=1\), where the floor is not saturated (\(\rho/\mathrm{bound}=0.99225567\)), that ratio is about \(1.37\).

Overlap with the author's table, to the author's printed places (one last-digit rounding is possible):

| \(\beta\) | \(n\) | \(\kappa\) here | \(\kappa\) author | \(\rho/\mathrm{bound}\) here | margin at \(m=0\) | author maximum margin |
|---|---|---|---|---|---|---|
| 1 | 2 | \(2.21573922782\times 10^{-5}\) | \(2.2157392\times 10^{-5}\) | \(0.99999949\) | \(1.55732535797\times 10^{-5}\) | \(1.55733\times 10^{-5}\) |
| 2 | 2 | \(2.47430569186\times 10^{-3}\) | \(0.0024743057\) | \(0.99991253\) | \(1.76999310217\times 10^{-3}\) | \(0.00176999\) |
| 2 | 5 | \(1.35460993612\times 10^{-18}\) | \(1.3546099\times 10^{-18}\) | \(1.00000000\) | \(9.21134786958\times 10^{-19}\) | \(9.21135\times 10^{-19}\) |
| 3 | 2 | \(2.14350799087\times 10^{-2}\) | \(0.02143508\) | \(0.99851054\) | \(1.60664176979\times 10^{-2}\) | \(0.0160664\) |
| 6 | 8 | \(1.75472895428\times 10^{-15}\) | \(1.754729\times 10^{-15}\) | \(1.00000000\) | \(1.19321568928\times 10^{-15}\) | \(1.19322\times 10^{-15}\) |
| 12 | 4 | \(3.04905257254\times 10^{-2}\) | \(0.030490526\) | \(0.99825339\) | \(2.24816877912\times 10^{-2}\) | \(0.0224817\) |

The author's minimum margin at \(\beta=12\), \(n=4\) is the per-unit margin after the first doubling, \(0.0224663\). The value here at \(m=1\), divided by \(4\), is \(0.0224663049\).

The two-dimensional model has a diagonal nonnegative transfer and depends on the area only, so it satisfies the abstract `TwoDir` hypotheses. It is not a case of the four-dimensional theorem. The run tests the floor, \(\kappa^{(0)}\le\kappa\), and Theorem 1(a). It does not test Theorem 1(c) or the constant 9.

## Answers to the attack list

**Positivity of \(c\).** Yes on the whole of \((0,1/19]\). The function is strictly decreasing and \(c(1/19)\ge 3.57\), by the enclosure above, reproduced by both the replay and the Rust checker.

**The coefficient \(17/25\).** It is \((17/20)\cdot(1/3)\cdot(12/5)\): the frozen one-step loss \((17/20)Q\), times \(\sum_{i\ge 1}4^{-i}=1/3\), times \(Q=(12/5)\kappa\). The method yields \(\kappa/2+O(\kappa^2)\) if the later losses are summed at their own scales. The two-dimensional model shows that the leading expression \(\log(2/y)-\log(1+y^2)\) is essentially sharp, so an abstract theorem of this form cannot be improved by more than \(O(\kappa)\). The note claims that, and it does not claim that \(17/25\) is the best constant the method can produce. The phrase "the only loss is the term \((17/25)\kappa\)" means that the observed margin tracks that term. The ratio computed here supports that reading, once the \(0.15\%\) wording is corrected.

**Wilson range.** The bound holds for all integers \(1\le T\le L\) and \(1\le R\le L/2\), with \(L=2^{m+1}n\), under the two numerical inequalities certified above. Outside \(R\le L/2\), or without \(X<1\), the comparison of the two exponents does not go through.

**Transverse sides.** Nothing is assumed beyond \(\ell_3,\ell_4\ge 1\). Equality of the two sides is used only when the corollary specializes to the seed \(\ell_3=\ell_4=2n\).

**The constant \(2.2/n^2\).** It follows at the seed, because both \(c\) and \(c-\kappa\) are at least \(22/5\), and each of \(-\log\rho\), \(\epsilon(L)/L\) and the Wilson exponent reduces to \(11/(5n^2)\). The unit is the lattice spacing. If \(n\) sites equal a physical length \(\ell_s\), the same arithmetic is a tension of at least \(2.2/\ell_s^2\) for a tube of width \(2\ell_s\). "String tension" is the right name for the energy per unit length of one unit of electric flux on the long cycle of that tube, and for the area-law coefficient of Wilson loops in the tube. It is the tension of a torelon of fixed transverse torus. The note's own phrase is "in the tube of width \(2n\)", and Section 6 says the bound tends to zero as the width grows. No correction is required.

**Section 6.** The obstruction is correctly described, apart from minor finding 2. The bound at width \(2N\) tends to zero for the reason the note gives: the floor at the doubled transverse scale grows like the gap times the length, while the area grows like the square of the length, and the transverse purity costs are not controlled at the precision of the vortex free energy.

**Related results, from memory, unverified.** No literature search was made. The following are remembered and are not evidence. 't Hooft's electric and magnetic free energies (1978, 1981) are the quantities \(-\log\rho\) and \(\delta\). The Tomboulis–Yaffe bound of a Wilson loop by \(1-Z^v/Z\) is the source claim recorded in YM-Q07; the note does not use it, and using it would replace \(9^{T/L}\) by \(2\). Strong-coupling area laws were proved by cluster expansions (Osterwalder–Seiler and later polymer expansions). Chessboard estimates (Fröhlich–Israel–Lieb–Simon) and the work of Borgs, Seiler and Tomboulis bound vortex free energies. The two-dimensional theory is solvable by the character expansion (Migdal, Rusakov, Witten). A mass gap for four-dimensional Yang–Mills at weak coupling is open. The note disclaims a literature search and claims no priority. Nothing in this review contradicts that disclaimer.

## Labels

| Statement | Label |
|---|---|
| Theorem 1 and Theorem 2, as paper arguments from YM-R107 (Lemmas 1, 1′, 2, 3 and Theorem 10) and from Lemma A | **verified** by this rederivation, conditional on those inputs. The inputs that are paper proofs remain **conjectured** in the sense of the README until a kernel check or a named human expert accepts them. |
| `area_law_at` and `area_law_seed` as formal statements matching Theorem 1(a) | read and compared. The kernel run is the author's transcript (**kernel-checked** there). It was not rebuilt here. |
| Constants \(c(1/19)\), \(c(1/45)\), \(c(1/45)-1/45\), the factor \(9\), and \(X<1\) | **reproduced**: the author's interval script matched its report, and the Rust checker enclosed the same digits. |
| Theorem 1(a), the floor, and \(\kappa^{(0)}\le\kappa\), on the two-dimensional model | **reproduced**: the author's 200-digit report matched, and the 48-digit grid held on 213 cases. |
| The constant \(44\) and the Schatten inequality of Theorem 10 | not replayed. The factor arithmetic that sits on top of them was checked. Relative to this review they are **source-claims** (the companion note and its kernel citations). |
| The seed, a uniform area law, and question O1 | **conjectured** / open, as the note says. |
| The Lüscher reading in Section 6 | not a labeled theorem. The note already marks it as memory. |

## Not done, not checked

- Lean was not rebuilt. Docker was not used.
- The Schatten inequality in Theorem 10 of YM-R107 was not re-proved. The SU(2) factors in the application were checked.
- The program recurrence with constant \(44\) was not opened and not replayed. The algebra from that inequality to \(c(\kappa(N))\ge 2^j\log(1/(44\kappa(n)))\) was checked.
- Theorem 1(c) and Theorem 2 were not evaluated numerically on the two-dimensional model.
- No Monte Carlo test was run.
- The seed was not tested. Nothing here bears on it.
- No literature search. The related-results paragraph is memory.
- The hosted reading recorded in Section 8 of YM-R107b was not repeated. The weak-coupling part of YM-R107 (Theorems 8 and 9) was not reviewed.
- Infinite-volume convergence, stated as unproved in the note, was not taken up.
- The character formula \(\alpha_j=2(2j+1)\beta^{-1}I_{2j+1}(\beta)\) was used as the standard expansion. The recurrence \((I_0-I_2)\beta/(2I_1)=1\) was checked at two values of \(\beta\). The angular integral that identifies \(\alpha_j\) was not re-derived line by line.

## Questions for the strategist

1. The corollary is a conditional consequence of the seed at fixed width. A line in the strategy list would not change the open step.
2. Question O1 is a real obstruction to the doubling strategy. This review did not search the December notes for another form of it.
