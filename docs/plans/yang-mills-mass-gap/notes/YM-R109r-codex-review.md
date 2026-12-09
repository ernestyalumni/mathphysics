# YM-R109r. Independent review of the Durhuus–Fröhlich layer reduction

**Verdict — accept with corrections.** Close the proposed deduction of three-dimensional fundamental $SU(2)$ confinement by applying N1 to every layer through field-free domination with constant one. The finite-graph counterexamples survive independent calculation. Keep open the mathematically different question whether the nonlinear layer at fixed finite coupling admits *some* uniform exponential bound with its own constants. Neither the cited pages nor the finite graphs settle that question. There are also intermediate averaged hypotheses. This review obtains no all-coupling area law.

The object is YM-R109 at `983006d`. References to E1–E5 are to that note. DF denotes Durhuus and Fröhlich, *Commun. Math. Phys.* **75** (1980), 103–151, with journal page numbers below. N1 denotes *Exponential decay in two-dimensional classical O(n) models*, revision `3344da599`. The runnable evidence is in `ledger/evidence/YM-R109r/` relative to the plan.

## Findings and repairs

| Severity | Finding | Repair |
|---|---|---|
| Fatal | None for the negative verdict on the direct N1 argument. | Close that deduction with its field comparison specified. |
| Substantive | The Result and E5 turn DF's objection to enhancement into a statement that (1.35) itself fails for the interacting fundamental model. A finite graph at fixed separation and a Gaussian model have different quantifiers from (1.35). | Record the finite-graph failures of (I1) and (I2), the Gaussian obstruction, and the absence of an implication from N1. Leave failure of every uniform rate unproved. |
| Substantive | DF p. 127 prints a **bare character**. E3 identifies it with a transported scalar and then maximizes that scalar over gauges. A fixed-path transported scalar is gauge invariant. | Distinguish choosing a path gauge from taking the supremum of the bare character over endpoint frames. Only the latter controls the full tensor by this argument. |
| Substantive | E2.4 infers an annular domain-wall free energy at fixed coupling from finite-graph minima and a Hessian. Even the stated minima differ between the one- and two-holonomy examples. | Restrict the saddle calculation to its graph. An explicit boundary-bond test below refutes one extension of N1's min/max estimate. The stronger claim about the antipodal boundary ratio needs a separate estimate. |
| Substantive | E4 identifies a Wilson matrix element with the spectral radius of an entire charged sector and suggests all averaged alternatives reduce to the area law. | Specify the charged index pairing, boundary spectral support, order of limits and prefactors. Use the block criterion below as a genuinely sufficient intermediate hypothesis. |
| Minor | E1.3 omits standing representation assumptions and a central-$U(1)$ exception. The Polyakov-loop application needs control in the cylinder limit. The attribution of a matching deconfinement theorem is unverified. | Use the source qualifications and finite-temperature statement below. |
| Minor | The Result calls the ladder numbers coefficients of $1/\kappa$. The author's printed error radii omit rounding of the displayed centers. | Use $1/(2\kappa)$ for the deficits. Print outward decimal endpoints or certify the rounding of each displayed value. |

## What the scan says

**Theorem 1.2, p. 113.** Equation (1.35) concerns

$$
\left|\left\langle [U^q(g_0)^{-1}]_{mn}U^q(g_j)_{kl}\right\rangle^\sigma_{\nu-1}(b,t)\right|
\le e^{-V^q(j)} .
$$

All indices are free. Both vertical spins occur without horizontal transport. The hypothesis is uniform in the lower and upper slice fields in the thermodynamic limit, with $V^q(j)\to+\infty$. DF require boundary conditions with $\zeta^\sigma(b,t)\ge0$ and conclude $V^{q\bar q}(j)\ge V^q(j)$ for all $j$. The note transcribes these essentials correctly. Divergence need not be linear. DF distinguish linear confinement in the next paragraph. Their elementary (1.36) has $d_q^{2(T+1)}$ and yields the exponent $V^q(j)-2\log d_q$ directly. They attribute the sharper theorem to a further argument. The horizontal Wilson pieces in (1.34) can be set to the identity under the axial-gauge proviso printed there. That choice does not remove the horizontal fields from the measure.

**Pages 114–115.** “Unfortunately, this is in general false” is on p. 114. Its antecedent is the expectation that switching on the field enhances truncated clustering and hence gives (1.38) with linear growth in the potential. The end of the long quotation in E1.4 is on p. 115. That page describes Section 7 as a Gaussian description of a hypothetical phase. On p. 120 there is a distinct obstruction for a representation trivial on the center. The fundamental representation of $SU(2)$ is nontrivial on the center. A result at one separation, even with a strictly larger correlation, is compatible with an upper bound $C(\kappa)e^{-m(\kappa)|j|}$, uniformly in the field. So is a fixed-graph asymptotic as $\kappa\to\infty$ with deteriorating constants.

**Page 127.** The displayed comparison is

$$
 |\langle\chi^q(g_0g_x^{-1})\rangle_{\beta,b,t}|
 \le \langle\chi^q(g_0g_x^{-1})\rangle_{\beta,1,1}
 \qquad\hbox{for all }(b,t).
$$

E1.4 transcribes the display accurately. The identification with a path observable elsewhere in the note needs qualification. DF say that the comparison holds for abelian groups and express doubt for non-abelian groups, referring to the Gaussian limit. In the fundamental $SU(2)$ case, a **simple** path can be made trivial in both slice fields by choosing frames along it. A failure of the path comparison is therefore also a failure of the proposed all-fields bare comparison in that gauge. Conversely, a bound for a fixed-path scalar alone estimates a single contraction. In real coordinates $M=\langle S_0 S_x^T\rangle$ and $O_\gamma$ both transform as $Q_0(\cdot)Q_x^T$. Their Frobenius pairing is unchanged. It is the *bare* trace over all endpoint frames that tests $\sup_{Q\in SO(4)}|\operatorname{tr}(M^TQ)|$. This dominates the largest singular value, with the usual determinant constraint in the maximizing frame. E3's assertion that a transported (I2) with any constant transfers N1 needs this additional family of contractions. In the ladder gauge used below, the rail is already flat, so this correction preserves the counterexample.

**Pages 143–144 and 147–149.** Equation (7.27) is a proposed large-distance behavior of a Gaussian exponential-field two-point function. Page 143 explicitly reports diminished clustering in a two-dimensional Gaussian $SU(2)$ layer. The appendix chooses $A^1=A^2=0$, $A^3=B(x_1,-x_0)$. Two magnetic Laplacians have a positive lower spectral bound. The third block on p. 149 is $-\Delta$ and remains massless. The bounded covariance demonstrated there is the restriction to the charged subspace. Equation (B.3) tests one such component. The printed $|x|\to0$ is an apparent distance-limit typo, correctly flagged by E1.4. DF extend their Gaussian conclusion to a spatial lattice. For $\nu\ge4$ they use (7.28) and the following argument for the Gaussian model. On p. 144, “presumably” qualifies the three-dimensional $SU(2)$ conclusion about phase cancellation, and the discussion retains the continuous-time/Gaussian setup. E1.4 stops the quotation before the parenthetical relation between $B$ and $\xi$. The omission leaves its sense intact. A fixed-coupling nonlinear lattice theorem would require another argument.

**The table E1.3.** The standing assumptions on pp. 120 and 123 are a compact Lie group in Section 3, a faithful action character, and (2.21) in a representation whose restriction to the center has no trivial constituent. In particular a trivial observable would refute an unrestricted reading of Theorem 3.1.

| Source | Scope and conclusion |
|---|---|
| (3.1), p. 123 | For the specified center-charged representation, center-model correlations at $d\beta$, $d=\chi(1)$, dominate the components for all $(b,t)$. DF infer confinement at the correspondingly rescaled coupling. For $SU(2)$, high-temperature center-Ising decay supplies a sufficient window. Loss of that bound gives no converse about the layer. |
| Theorem 3.1, pp. 123–124 | Exponential decay of (2.21), all external fields, at sufficiently small $1-e^{-\beta\chi(1)}$. Remark 2 concerns the fundamental character of $U(n)$ or $O(n)$ and clustering for small $\beta$ uniformly in $n$. Its decay rate is unspecified. |
| Theorem 3.2, pp. 125–127 | A $U(1)$ subgroup on which $\chi^q$ is nontrivial, two-dimensional infinite-volume correlations, free or periodic boundaries, all finite $\beta>0$, all lower fields $b$, upper field $1$. Equation (3.8) and the ensuing symmetry argument give a power bound. The paragraph immediately **before** the theorem also gives a McBryan–Spencer bound for arbitrary $(b,t)$ when a $U(1)$ lies in the center and the charge sees it, including the applicable $U(n)$ case. The Result's blanket “only” omits this case. |
| Theorem 3.3, p. 127 | With trivial field, layer dimension at least three and sufficiently large $\beta$, the displayed paired components for $U$ with the **action** character have a uniform positive lower bound. This supplies the field-free obstruction in dimension four for the fundamental action and probe. |
| Section 5 and its appendix, pp. 131–133, 146–147 | The expansion and averaging give a fundamental $SU(2)$ Wilson area bound at strong coupling. Its mechanism differs from a pointwise all-fields two-point estimate. Page 147 gives $\beta<1/[2(\nu-1)]$ and reports the refined $1/(\nu-1)$ threshold. The unit-sphere dot product on p. 131 equals half the ordinary fundamental trace. Keep the printed thresholds in DF's Section 5 convention. |

The qualitative remarks on p. 135 use (6.10), an expectation about a positive-measure set of fields. Page 136 announces estimates (6.11)–(6.15) and defers their detailed proofs. These passages give no all-coupling three-dimensional deduction. The Section 5 bound after averaging is consistent with this distinction. The paper does not identify it with the supremum of conditional means in (A2). N1 estimates the field-free spin two-point function, which is a sum over paths in DF’s representation. It gives no estimate on the individual random-field weights needed in Section 6.

## Independent computations

**Four-cycle and two plaquettes.** I used polynomial integration against the uniform measure on $S^3$. The program expands each bond exponential in ordinary monomials and integrates out each internal spin by Gaussian pairing divided by the four-dimensional Gaussian radial moment. The final two-spin integrals use the joint moments of $x=A\cdot B$ and $y=A\cdot OB$. Here $O$ is the transport along the twisted path and the other path is flat. On the diagonal two-plaquette graph $A\cdot O^T A$ is uniform on $[-1,1]$. On the one-sided quarter-turn cycle it is identically zero. The evidence README derives the moments and gives an absolute truncation error below $10^{-28}$ for each unnormalized integral. This direct calculation uses neither the author's crate nor its Bessel sums.

At $\kappa=2$ the four-cycle gives $C_0=0.345862082416$, $C_i=0.184384317181$ on either arc and $Z_i/Z_0=0.873538447899$. These reproduce the three values in YM-R108's report at its precision. In the frame with one flat arc, the full matrix is $C_0 I/4$ without field and $C_i(I+O)/4$ with field, with $O$ the chosen one-sided quarter turn. Indeed, the rotations commuting with this complex structure force $M$ into the span of $I,O$. The two contractions have equal expectation by exchanging the orthogonal directions $A$ and $O^T A$ in the conditional integral.

On two plaquettes, write $C_0=\langle x\rangle_0$, $M_0=m_0 I$, $m_0=C_0/4$. For $b=t$ and left holonomy $i$, $O=\mathrm{diag}(1,1,-1,-1)$. Independent orthogonal changes of basis in the two planes force $M=\mathrm{diag}(m,m,m',m')$. Thus $4m=\langle x+y\rangle$ and $4m'=\langle x-y\rangle$. Equivalently, in a fundamental basis diagonalizing $i$, the covariance of the two $11$ entries, with one conjugated, is $2m$ against $2m_0$ in zero field. For the center twist on one bond $O=-I$, and $M=\langle x\rangle_c I/4$. This last field has a sign on one chiral bond. Taking the same center element in **both** external fields would act trivially.

| $\kappa$ | $m_0$ | $m$ | $m'$ | $m/m_0$ | $\langle x\rangle/C_0$ | $\langle y\rangle/C_0$ | $\lvert\langle x\rangle_c\rvert/C_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/2 | .03184637 | .03186323 | .03091308 | 1.00052949 | .98561170 | .01491779 | .97120156 |
| 1 | .06609107 | .06660604 | .05957722 | 1.00779174 | .95461653 | .05317521 | .90823038 |
| 2 | .13092182 | .14185625 | .09898205 | 1.08351881 | .91977908 | .16373973 | .81940239 |
| 3 | .17039437 | .20897225 | .10829788 | 1.22640353 | .93098773 | .29541580 | .80623422 |
| 4 | .19116694 | .26139501 | .10091368 | 1.36736517 | .94762383 | .41974133 | .81124217 |
| 6 | .21139894 | .33051367 | .07860049 | 1.56345947 | .96763532 | .59582415 | .81919764 |
| 8 | .22126958 | .37033513 | .06212823 | 1.67368297 | .97723183 | .69645114 | .82278258 |
| 12 | .23098694 | .41215064 | .04327455 | 1.78430279 | .98582455 | .79847824 | .82584933 |

These are open, finite graphs with all spins integrated. No periodic square lattice enters the comparison. All eight rows violate (I1) strictly. Both transported traces obey the field-free comparison in all eight rows. The maximum is $0.985824548208$ to twelve places. A strict decimal upper bound on these sampled ratios is $0.985825$. The center ratios range from $0.806234219920$ to $0.971201556299$ to twelve places. The six-site graph with one nontrivial diagonal holonomy has a circle of constant ground states.

The replay of `YM-R109/run.sh` matches its 98-line `output.txt` byte for byte. The independent comparison matches all 107 twelve-place values for the cycle and the two plaquettes, including both partition ratios for each coupling. The notation for the author's error radius requires a correction. For example, the independently certified sixteen-place cycle value is $0.3458620824163791$. The original prints $0.345862082416$ with radius $5\cdot10^{-33}$. Its `Iv::show` formats a rounded midpoint and the internal half-width separately. The small half-width cannot serve as an error bar about the displayed twelve-place center. The independent rounding check preserves all the tabulated conclusions.

**Ten-site ladder.** Number the five top sites $0,\dots,4$. Put the four twists on consecutive bottom bonds and keep the rungs and top rail flat. Maximizing every bond requires parallel spins. The flat spanning tree makes them equal, and the two distinct holonomies force the common spin into $\{\pm e_0\}$. Near either ground state use tangent coordinates $v/\sqrt{\kappa}$. The quadratic energy in color $a$ is $\frac12\sum_{uv}(v^a_u-\epsilon^a_{uv}v^a_v)^2$ with Hessian $L_a$. Each signed network has a frustrated cycle, so a vector of zero energy must vanish. The rail-end observable has expansion

$$
 S_0\cdot S_4=1-\frac{1}{2\kappa}\sum_a(v^a_0-v^a_4)^2+O(\kappa^{-2}|v|^4).
$$

In zero field fix one unobserved spin by global symmetry. The resulting ordinary grounded Laplacian has no constant mode, and the invariant observable is unchanged by the fixing. In either model the saddle neighborhoods have smooth densities, a positive Hessian and a common maximum observable of one. Compactness suppresses their complement exponentially at fixed graph. Normalization cancels the leading corrections to the constant observable. The quadratic deficit therefore averages against the leading Gaussian; ordinary finite-dimensional Laplace expansion gives the next error of order $\kappa^{-2}$.

For $d=e_0-e_4$ in **vertex** coordinates, the code computes $d^TL^{-1}d=\det(L+dd^T)/\det L-1$ by exact integer determinants. In zero field one color gives $26/11$. The three signed variances are $265/124,\ 265/124,\ 26/15$. Consequently the free and field correlations are respectively

$$
 1-\frac{78/11}{2\kappa}+O(\kappa^{-2}),\qquad
 1-\frac{5587/930}{2\kappa}+O(\kappa^{-2}).
$$

The difference, field minus free, is $11083/(20460\,\kappa)+O(\kappa^{-2})$. The strictly positive coefficient establishes (I2)'s failure for all sufficiently large finite $\kappa$ on this fixed ladder along the top rail. The transport there is the identity. The argument gives neither a numerical threshold nor a tested finite coupling for this failure. No limit in the ladder length has been taken.

## N1 and its use in E2

1. **The class.** `main.tex` 58–87 gives a finite nearest-neighbor square-lattice subgraph, free integrated spins, $n\ge3$, and scalar edges $0\le b_e\le\beta$. The estimate is uniform in that graph and array. The limiting corollary and its qualifications are at lines 89–112. On positive-strength edges the rotated layer can be reduced to precisely this Hamiltonian by site frames if its $SO(4)$ connection has trivial holonomy around every graph cycle. This includes pure gauge and accounts for holes and the common central kernel of the two $SU(2)$ actions. A curved layer is outside the stated theorem. The scale choice in E2.1 is a sufficient bound from the proof; it gives no necessary lower bound on a physical correlation length.
2. **Three components and Ward identities.** In `sections/clusters.tex` 447–479 the conditional direction law uses block-diagonal scalar products. A general rotation mixing the retained and conditioned coordinates induces terms linear in the retained spins. A preserved line allows the algebraic reduction, with a possibly twisted three-dimensional block. For $b=\pm t$ that block is $\pm\mathrm{Ad}(b)$, including the sign. In `sections/rotation.tex` 17–63, 92–114 and 161–179, and `sections/annulus.tex` 54–69, the changes of variables cancel the inserted gradient twists. With background transport $R_{xy}$ a generator in these formulas needs $g_xR_{xy}=R_{xy}g_y$. Two independent axes and their commutator require a parallel frame for this adjoint action on the support of the construction. General covariant changes of variables still exist. The unchanged scalar-gradient identities used by N1 need the extra parallel sections. E2's proposed error proportional to annulus area has no estimate behind it. Curvature can be localized or act trivially on a particular generator.
3. **Sign clusters and central signs.** `sections/clusters.tex` 15–60, 124–128, 189–223 and 268–350 uses $K_{xy}=b_{xy}r_xr_y\ge0$ and a ferromagnetic planar system. A rotation mixing the sign axis and the plane couples signs to angles. A block-preserving rotation can leave a sign system while spoiling the required planar comparison. A negative scalar edge gives $1-e^{-2K}<0$ in the displayed positive-bond representation. Rotations removable by a change of frame are exceptions. Different holonomy fixed spaces can intersect; the criterion for one common axis is their intersection after transport to one base point. For example $\mathrm{Ad}(i)$ and $\mathrm{Ad}(j)$ as quaternion conjugations on $\mathbb R^4$ both fix the real axis.
4. **Meaning of “only the third step.”** For $O_e=\pm I$ the conditional split and global rotations survive algebraically. The conditioned strengths in Lemma 4.8 are now **signed**, outside that lemma's stated conclusion. The rotation proof bounds local derivatives by $|b_e|$, uses positive Gibbs measure and squares, and uses no ferromagnetic correlation inequality. The boundary change, Fourier estimates and final integration from a maximum of $Z(t)$ likewise work for signed scalar strengths (end of `sections/annulus.tex`, lines 319–375). Thus the structural obstruction for frustrated signs is in the probabilistic comparisons in Section 4, including both Ising and planar inequalities. For a single central plaquette flux this obstruction cannot be removed by assigning signs to vertices. This does not extend Theorem 1.1 to signed bonds. Unfrustrated signs can be gauged away in the free-boundary model.
5. **Proposition 3.1 and pinning.** `sections/annulus.tex` 12–44 concerns $S^2$, fixed finite $\beta$, $N\to\infty$, and all annular subgraphs. It includes interactions between prescribed spins and bounds $\min_t Z(t)/\max_t Z(t)$ as well as $Z(\pi)/Z(0)$. A literal extension of the **min/max** estimate to rotating bonds has a direct counterexample. Take the inner boundary cycle and one isolated outer pinned vertex. Set one inner bond to the half turn $\mathrm{diag}(1,-1,-1)=\mathrm{Ad}(i)$ and all other bonds to the identity. All inner spins are prescribed at $(\cos t,\sin t,0)$. The twisted bond contributes $\kappa\cos(2t)$ to the log weight; all other contributions are constant. Hence $\min Z/\max Z=e^{-2\kappa}$ at every $N$, while $Z(\pi)/Z(0)=1$. This separates the two claims even in a diagonal background. The assertion in E2.4 that $Z(\pi)/Z(0)\to0$ through a domain-wall cost in a pinning field does **not** follow from the one- or two-holonomy saddles. It would need an annular field, compatible pinning data and finite-temperature free-energy control uniform in $N$. N1's proposition on its own class is unaffected.

## Averaging over slices

**Which rate (1.34) measures.** Work first at finite spatial volume with time-translation-invariant, positive transfer data, for example the ordinary Wilson weight. Write $k(b,t)=\zeta^\sigma(b,t)$, $Tf(b)=\int k(b,t)f(t)\,d\mu(t)$, and $\lambda=\rho(T)$. To compose the two vertical lines in the same increasing time direction, use the conjugate representation at the oppositely oriented end. In row and column indices belonging to successive slices the charged kernel is $k\widehat G_j$, where

$$
 \widehat G_j(b,t)=\left\langle\overline{U^q(g_0)}\otimes U^q(g_j)\right\rangle_{b,t}.
$$

Equivalently transpose the two indices of the inverse factor when reading the components in (1.34). Merely multiplying the inverse factors forward reverses their required order. The distinction can affect an operator norm: at coincident endpoints with a Haar-distributed spin, the average of $U^{-1}\otimes U$ is the swap divided by $d_q$, whereas the average of $\bar U\otimes U$ is the singlet projector. Bounds on *all entries* survive rearrangement. Passing between fixed tensor norms costs a dimension-dependent constant. A universal constant for an arbitrarily rescaled norm, as suggested in E1.2, is unavailable. Likewise the real spin entries correspond to real and imaginary parts of the complex component correlations. The reconstruction in the opposite direction generally has complex coefficients.

With vacuum exterior slices and matching spatial Wilson lines at the two boundaries, (1.34) is a charged matrix element. In the positive self-adjoint realization, its exponential rate in the time length $L$ comes from

$$
 \lambda^{-L}\langle v_j,T_j^L v_j\rangle
   =\int (s/\lambda)^L\,d\nu_{v_j}(s).
$$

Here $v_j$ includes the vacuum weight and the spatial Wilson line, and $T_j$ acts on the physical charged space. The $L$th-root limit sees the supremum of the support of this **boundary spectral measure**. An upper bound on $\rho(T_j)/\lambda$ as in (AH) is sufficient. The converse requires that this support reach the spectral top, or a definition of the potential as the lowest charged energy over the whole sector. Positivity of an operator does not prove overlap with a specified vector. A positive diagonal operator with two unequal eigenvalues and a boundary vector in the lower eigenspace already distinguishes the two rates. For unlike end vectors, overlaps can cancel as well. Thus the integrated Wilson matrix-element bound restates the loop estimate exactly. The full-sector (AH) is equivalent only with the appropriate sector/overlap qualification. A static rate takes $L\to\infty$ at fixed $j$. A rectangle estimate uniform in $j,L$ and spatial volume also requires control of boundary normalizations, additive self-energies where allowed, and the limits.

**The one-step estimate.** At finite spatial volume the slice space is compact. A continuous strictly positive symmetric kernel with full-support positive finite measure is compact on $L^2(d\mu)$ and positivity improving. Its top eigenfunction $\Omega$ can be chosen continuous and strictly positive, hence bounded above and away from zero on the support. Normalize $\int\Omega^2\,d\mu=1$. The transition law and invariant measure are

$$
 p(b,dt)=\frac{k(b,t)\Omega(t)}{\lambda\Omega(b)}d\mu(t),
 \qquad \pi(db)=\Omega(b)^2d\mu(b).
$$

The kernel $k$ alone need not integrate to one. A finite periodic time history has the corresponding cyclic weight. For the charged operator conjugated by $\Omega$ and divided by $\lambda$, write $Sf(b)=\int p(b,dt)\widehat G_j(b,t)f(t)$. If (A2) holds with $a_j=e^{-V(j)}$ for the correctly paired kernel, then $\|Sf\|_\infty\le a_j\|f\|_\infty$. Equivalently this is the weighted sup norm $\sup_b\|F(b)\|/\Omega(b)$ in E4. Finite-volume nonzero eigenfunctions are continuous by kernel smoothing. Alternatively the symmetric scalar majorant and reversibility give the same $L^2(\pi)$ bound by the Schur test. Thus $\rho(T_j)\le a_j\lambda$ there. An assertion about the literal unpaired inverse tensor needs a compatible norm or the norm-conversion factor. In infinite volume the existence and usability of such an eigenfunction require justification. One can instead establish volume-uniform estimates on the finite slices and pass them to the specified loop limits.

**A weaker sufficient average.** Let $H_j$ be the positive scalar operator with kernel $p(b,dt)w_j(b,t)$, $w_j=\|\widehat G_j\|\le1$. For an integer $r\ge2$ it suffices to have

$$
 \sup_b (H_j^r1)(b)
 =\sup_b\mathbb E_b\!\left[\prod_{u=0}^{r-1}
 w_j(B_u,B_{u+1})\right]\le a_j^r .
$$

Indeed $\|S^r f(b)\|\le (H_j^r1)(b)\|f\|_\infty$. Iteration gives the same spectral bound. (A2) implies this condition. The converse can fail even for a symmetric kernel. For independent uniform transitions on two states, choose weights $\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$. The largest one-step row sum is $1$ and the largest two-step row sum is $3/4$. Any $a_j$ between $\sqrt{3}/2$ and $1$ separates the tests. This criterion concerns absolute layer correlations and the distribution of consecutive slice pairs. It does not demand the charged spectral radius or a Wilson-loop expectation as input.

N1 can supply one factor on controllably near-flat pairs. For example, in a finite slice choose site frames and set $\Delta=\kappa\sum_e\|O'_e-I\|_{\rm op}$ in those frames. The normalized layer density relative to the flat model lies between $e^{-2\Delta}$ and $e^{2\Delta}$. Since the integrand defining $\widehat G_j$ is unitary and the endpoint frame changes preserve its norm, one obtains the envelope

$$
 w_j\le\min\{1,\ C(\kappa)e^{-m(\kappa)|j|}+e^{2\Delta}-1\}.
$$

Here $|j|$ is Euclidean separation, and N1 gives the first term by isotropy in zero field. Taking block expectations of this envelope is a sufficient probability estimate distinct from the area law. A useful rate would require quantitative control of distances to flat fields, including the frequency and persistence of bad pairs. Exact flatness alone typically has zero measure, and the displayed perturbation bound can deteriorate with volume. N1 supplies no such distribution estimate. The fixed diagonal saddles also give no lower bound of order one on typical $w_j$ uniformly in distance. A generic noncommuting field on a finite graph can have a very small Hessian eigenvalue as its holonomies approach the identity. E4's dismissal of norm estimates at weak coupling remains heuristic. Kernel positivity can bound the charged numerator by diagonal data through Cauchy–Schwarz, but it supplies an *upper* bound on the denominator and does not bound the normalized ratio in the needed direction. Diagonal pairs include flat fields as well as pinning fields.

**Polyakov loops.** Take a periodic time cylinder of $N$ slices. In the product of an unnormalized fundamental Polyakov trace at $j$ and its conjugate at $0$, each vertical slab contributes one two-point tensor. Conditioning on the horizontal slices leaves the slabs independent. There are $d_q^{2N}$ cyclic choices of color indices. An entry bound $e^{-V(j)}$ holding for the conditional layer laws gives

$$
 |\langle\overline{P_0}P_j\rangle_N|\le d_q^{2N}e^{-NV(j)} .
$$

The normalized positive horizontal weight integrates to one, so the same argument allows any horizontal coupling with such a weight, at the specified **vertical** coupling. For each fixed $N$, $V(j)\to\infty$ excludes Polyakov-loop long-range order if the estimate holds in the spatial limit of this cylinder. A spatial finite-volume uniform bound is sufficient. If one only has the thermodynamic formulation on p. 113, one must show it covers the limiting conditional layer states, or justify the required passage uniformly. DF's zero-temperature potential theorem itself does not assert a finite-temperature transition. A transition would contradict the uniform bound only in a matching dimension, gauge action, temporal coupling and limit.

The bibliographic identification of Borgs and Seiler, *Lattice Yang-Mills theory at non-zero temperature and the confinement problem*, *Commun. Math. Phys.* **91** (1983), 329, is corroborated by Ito and Seiler, arXiv:0711.4930v1, [7]. That secondary source invokes a string-tension inequality. It does not supply a theorem establishing the particular high-temperature $2+1$-dimensional fundamental $SU(2)$ deconfinement invoked in E4. The original was unavailable in the supplied sources. Remove this attribution as evidence for closing (1.35).

## Labels and limits

- **Verified** for the requested finite-graph controls, the two-plaquette comparisons at the eight couplings and the two exact ladder coefficients. The named cross-family checks are `layer-review`, `compare.py` and the byte comparison with the author's replay, documented in `ledger/evidence/YM-R109r/README.md`. The other printed Gaussian rows were **reproduced** by replay only.
- **Source-claims** for the DF and N1 theorems, with statements and scope checked directly against the scan and the preprint. This review did not reprove either paper. The antipodal pinning claim and the matching Borgs–Seiler attribution are **inconclusive** on the evidence inspected.
- **Conjectured** in the plan's proof-status vocabulary for the paper arguments extending beyond those sources, including the fixed-graph Laplace implication, annular boundary example, and conditional transfer criteria. Their assumptions and derivations are specified above.
- No finite ladder threshold, infinite-volume nonlinear counterexample, sector-overlap theorem, all-coupling block estimate or verification of the independent Monte Carlo study is claimed. DF's references [4, 14, 23, 37], the historical publication status of the deferred Section 6 estimates, and the original Borgs–Seiler paper were outside the verified source set. No conclusion about the four-dimensional mass gap follows.
