# YM-L01. Literature priority check for the program's main results

Grok Bot (literature-check session), December 14, 2026. **Unreviewed draft. Needs cross-family review before any verdict below is relied on.** This note compares seven result groups of the program with the published literature, arXiv, and the public but unrefereed 2026 preprint record (Zenodo, Preprints.org, Hexagon, rStation, GitHub). Every source cited under Sources was opened in this session, or is marked "second hand". Nothing here changes the truth label of any claim. The seed, uniqueness across volumes and the mass gap remain open.

Earlier placements: [YM-R113](YM-R113-literature-placement.md) and [YM-R122](YM-R122-literature-wide-tori.md) searched mostly 1978–1994 sources and the Chatterjee line, and found "no prior statement" for the doubling identities (S2), the purity seed (S3) and the seed-conditional area laws. [YM-R107r](YM-R107r-codex-review.md) called priority inconclusive. [YM-R122r](YM-R122r-literature-audit.md) said its audit does not "establish priority for a new theorem". This note mainly adds the September–December 2026 record, which those notes did not search. Most of that record is AI-assisted and unrefereed. In it, the purity-doubling mechanism and several of its consequences were posted before the corresponding program notes.

## Result

| # | Program result (where) | Verdict | Main sources | What may still be the program's own |
|---|---|---|---|---|
| 1 | C78 / A07 / A08 (YM-R56, YM-A07, YM-A08): four short-side costs ≤ 1/45 ⇒ next cost ≤ 44κ² ⇒ band gap below log(45/44)/L | **Known in substance** for the lattice step. **Closely related or likely known** for the continuum step | OpenAI 2D O(4) and Haldane preprints (Sep 23–24, 2026); Grover arXiv:2611.07400 (Nov 5); Sessford (Lean, Nov 9); Bhattacharjee et al. (Nov 12–13); Rémondière (Nov 12–16); Rayn-McLean (Nov 22); Maloney (Nov 28, SU(3), same short-side box shape) | The constants 1/45, 44κ² and log(45/44). The attachment to the specific premises of the October/November construction (A07/A08, selected Minkowski projection) |
| 2 | R112 / R118 / R119: seed ⇒ area law; seed ⇒ one periodic limit state with exponential clustering | **Closely related or likely known**. Uniqueness and clustering: likely known. Seed ⇒ area law: anticipated in 3D (Sussman–Alpöge "Theorem BH" as rewritten by Francescato), not found in 4D form with these constants | Francescato, Hexagon 2612.00919 (current version dated Dec 9, 2026); Sessford Thm 5.8 (second hand); rStation "Total-purity recursion" (Dec 2); Bhattacharjee et al. (Nov 12); Tomboulis–Yaffe 1985; 't Hooft 1979 | 4D dyadic geometry, the logarithmic-loss coefficients of R112 Cor. 4, and the explicit constants 5p and 1/(28t²) of R119 |
| 3 | R107: weak-coupling twisted small 2-torus: seed, gap ~1/n per flux sector, electric-flux area law | **Closely related, largely anticipated** | Misumi arXiv:2612.00849 (Dec 1, 2026; stronger gap and area-law statements in the same lattice setting); Shiori Rin (v1 Oct 15, 2026; unconditional bias bound tanh(N²β)^{M²}); Rémondière v1.3 (fixed-box Laplace on isolated twisted vacua); van Baal 1982; González-Arroyo–Okawa 1983; Lüscher 1983; Tanizaki–Ünsal 2022 | The explicit Gaussian limit κ_G of the flux-resolved short-side cost and its numerical values; the 12/5·κ² per-sector recurrence at 1/19 |
| 4 | R111: Durhuus–Fröhlich hypothesis (1.35) fails for every rate at weak coupling, periodic b.c. (3D layer model) | **Apparently new** (narrow, low stakes) | Durhuus–Fröhlich 1980 (clustering proved only at strong coupling); Cao–Nissim–Sheffield arXiv:2509.04688 (verify the DF condition at strong coupling) | The refutation itself |
| 5 | C73: seed box sizes must grow at least like (β/log β)^{1/4} | **Closely related**; the unconditional explicit form was not found | Rémondière v1.3, Cor. 8.7 (liminf Δ_β(n) ≥ 45 log 2 as β→∞ at fixed n) and Prop. 7.6 (a necessary polynomial scale, conditional on Bhattacharjee et al. Thm 7.59) | Unconditional and explicit (elementary plaquette and entropy estimate) |
| 6 | C81 / C82: explicit strong-coupling seed (β ≤ 1/4320, any compact group; κ ≤ (24β)²) | **Known qualitatively**; explicit strong-coupling seeds also in concurrent work | Osterwalder–Seiler 1978 (polymer expansion); rStation "Known result 5.1"; Rayn-McLean (Δ₄(16) ≤ 2⁻¹⁰ for β_W ≤ 0.01273); rStation Bakry–Émery paper (N = 79 at β_W = 1/16); Shen–Zhu–Zhu arXiv:2204.12737 (direct gap for 4D SU(2), β_W < 1/12) | The group-uniform elementary bounds κ(1) ≤ 96β and κ(1) ≤ (24β)² at the smallest box (1,2,2,2) |
| 7 | R700 item 3: at Shen's decoupled corner, κ is unbounded in the paired coupling (also for U(1)) | **Elementary consequence of a classical formula**; applying it to Shen's region looks new | 2D lattice YM torus character sums (Drouffe–Zuber 1983; Witten 1991); Shen arXiv:2611.39042 (Nov 28, 2026); Rémondière v1.3 (fixed-size failure as β→∞) | The observation for Shen's region and the U(1) comparison |

**Most likely genuinely new (conditional on review):**
1. R111, the weak-coupling failure of the uniform Durhuus–Fröhlich hypothesis with periodic boundary conditions. It is narrow and does not bear on 4D.
2. C73 in its unconditional, explicit form. The qualitative fact (the seed fails at fixed size as β→∞) was public first.
3. R700 item 3 as applied to Shen's anisotropic region, including the U(1) filter.
4. The four-dimensional, dyadic, explicit-constant forms of the seed ⇒ area law and seed ⇒ unique periodic limit statements (R112/R118/R119). The 3D analogues and the method were public first, so this is at most a new version of a known result.
5. Minor items: the κ_G formula of R107, and the group-uniform constants of C81/C82.

Nothing on the list is a mass gap or a seed at fixed physical size. Several items (2, 4) improve on public work only in constants or dimension.

## Labels

- Verdicts: **conjectured** (a reading by one model family). No proof in any cited source was checked here.
- Statements attributed to sources: **source-claims**, as read from abstracts, record descriptions, or the opened text. "Second hand" means the statement was read in a different source's description of it.
- Dates are those printed on the deposit or record. Dates of program notes are first-commit dates on the default branch, which can trail the writing.

## Evidence

### 1. C78 / A07 / A08

**Program statement** (ledger C78, YM-R56): in the original Wilson regulator, four short-side costs κ_a(t) = 2 log Z(t;2t,2t,2t) − log Z(2t;2t,2t,2t) ≤ 1/45 imply every next cost ≤ 44κ². A frequent seed at one physical scale implies the selected Minkowski projection vanishes on 0 < E ≤ b for b < log(45/44)/L. First commit of YM-R56: 2026-12-01. The November form (G02, C15–C17) is earlier.

**Mechanism, prior public record:**
- OpenAI, *Sharp mass bounds for the two-dimensional O(4) model* (Sep 23, 2026), Prop. 2.2: finite-volume doubling criterion with threshold 2⁻¹⁰ and rate (log 2)/n (as cited by Rayn-McLean; the preprint folder was confirmed to exist in openai/math). OpenAI, *The periodic spin-one Haldane gap* (Sep 24, 2026): purity defects decay quadratically under doubling; a seed gives a uniform gap.
- T. Grover, arXiv:2611.07400 (Nov 5, 2026): the purity bootstrap extended to every spatial dimension. Per the rStation paper below, this includes the single ratio Q = Z(2L,…,2L,2β)/Z(L,…,L,β)^{2^D}, its quadratic improvement under doubling, and the sufficient condition 1 − Q ≤ 1/450 in D = 4 for a gap log 2/β₀.
- 4D Wilson SU(N): I. J. Sessford, github.com/Agience/entroptics-mass-gap (v0.3.0 of Nov 9, 2026; Lean; seed 1/1000, recursion constant 250; trace facts for the Wilson kernel; passage to a gap in every subsequential periodic limit, "Thm 5.8"). Second hand, via Rayn-McLean and Rémondière.
- Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford, Singha Roy, *The Yang–Mills Mass Gap from One Bound at One Scale*, Zenodo 10.5281/zenodo.24147967 (Nov 12, 2026): "for the continuum theories built on tori we prove that a mass gap and a unique vacuum follow from one bound on partition functions at one physical scale". The SU(2) reduction with threshold 1/4097 is Preprints.org 202611.1282 (second hand, via Maloney; the page returned no readable content to a scripted fetch).
- K. Rémondière, Zenodo 10.5281/zenodo.24287758 (v1.3.2, Nov 16, 2026; v1.3 dated Nov 12). It describes itself as "predominantly a transposition" of the OpenAI 2D criterion to dimensions four and three. Its attribution notice lists earlier public work on the same criterion: George (Zenodo 23227070, Oct 8), Sussman–Alpöge (4D announcement by Oct 6), Lu (CertifiedGaps, by Oct 17), Tasaki (Oct 18), Ursachi (Oct 20), Grover (Nov 5), Sessford (Nov 9) and Smith (Nov 10).
- T. Rayn-McLean, Zenodo 10.5281/zenodo.24450218 (Nov 22, 2026): Δ₄(2n) ≤ 512 Δ₄(n)² for Δ₄(n) ≤ 2⁻¹⁰, transfer ratio ≤ e^{−(log 2)/n} on every (2^k n)³ (Lean).
- M. Maloney, Zenodo 10.5281/zenodo.24628311 (Nov 28, 2026), SU(3): Q(r) = 1 − Z(2r,2r,2r,2r)/Z(r,2r,2r,2r)² ≤ 1/48 ⇒ gap ≥ log(25/24)/r on every spatial torus of side 2^{k+1} r. The box shape (r,2r,2r,2r) is the program's short-side box, and κ = −log(1 − Q).
- A. T. Smith, Zenodo 10.5281/zenodo.24094979 (Nov 9, 2026): a conditional mass gap reduced "to a bound on one physical box".

**Classical antecedents** (boundary-insensitivity or finite-size criteria that imply a gap or uniqueness, with different hypotheses): Tomboulis–Yaffe 1985, extended to SU(N) by Kanazawa arXiv:0808.3442 ("a system in a box that is sufficiently insensitive to boundary conditions has a non-zero mass gap"); Dobrushin–Shlosman 1985 (finite-volume uniqueness criteria); Martinelli–Olivieri 1994. The UV renormalization-group programs (Bałaban 1987, Federbush 1986/1988, Gawędzki–Kupiainen 1981/1982, Magnen–Rivasseau–Sénéor 1993, Dimock arXiv:1108.1335) control short distances and state no purity seed. Tomboulis arXiv:0707.2179 (a contested RG-decimation confinement argument; see Ito–Seiler arXiv:0711.4930) is the closest classical "one-scale input to all scales" claim.

**Verdict.** Lattice step: known in substance before the program's notes. The constants differ (2⁻¹⁰/512, 1/1000/250, 1/4097, 1/450, 1/48 → log(25/24), 1/45 → 44κ² → log(45/44)); the mechanism does not. Continuum step: closely related to Bhattacharjee et al. (Nov 12) and Smith (Nov 9). Whether either attaches to the same construction premises as A07/A08 was not checked. **This supersedes the "no prior statement" verdicts for S2 and S3 in YM-R113**, whose sources predate 2026.

### 2. R112 / R118 / R119

**Program statements:** R112 (first commit Dec 9): seed ⇒ area law in boxes of every shape, with a logarithmic loss. R118 (Dec 10): area law along wide tori. R119 (Dec 10): periodic states converge to one invariant state, with |⟨f⟩_{2ℓ} − ⟨f⟩_ℓ| ≤ 5p‖f‖, rate θ^{d/t}, and an area law with coefficient 1/(28t²).

**Prior public record:**
- A. Francescato, Hexagon preprint 2612.00919 (current version dated Dec 9, 2026), 3D Wilson SU(2), 0 ≤ β ≤ 1.80, by computer-certified seeds: (iii) expectations on periodic tori in common dyadic windows converge to a limit independent of the admissible sequence, with doubly exponentially small error; (iv) unique vacuum with a gap; (v) area law ⟨W_C⟩ ≤ exp(−σRT), σ > 0.0170. Part (v) "rewrites the part of [Sussman–Alpöge's] Theorem BH that gives the area law, with the twist-implies-area inequality of Tomboulis and Yaffe", and is "proved given the seed". The abstract also says that single-lattice consequences of a cube condition "are due to the Sussman–Alpöge programme". The date and dimension of Theorem BH were not established here.
- rStation, *Total-purity recursion, arbitrary aspect ratios…* (Dec 2, 2026): gap on every spatial torus with all sides at least the base side, with no aspect-ratio condition (compare R112's "every shape"), and uniqueness among all electric-flux sectors; exponential clustering in every limit point.
- Bhattacharjee et al. (Nov 12): unique vacuum from one bound. Sessford Thm 5.8 (second hand): gap in every subsequential periodic limit.
- Classical mechanism: 't Hooft 1979 (electric/magnetic flux duality); Tomboulis–Yaffe 1985 (Wilson loop bounded by electric-flux free energy); Borgs–Seiler 1983; Kovács–Tomboulis hep-lat/0108017. Chatterjee 2021 (Theorem 2.4: strong mass gap ⇒ area law) has a different hypothesis, as YM-R122 already notes.

**Possible tension, for review.** Two public sources say a purity certificate alone gives a gap and not an area law. rStation's companion paper reports a reflection-positive 4D Z₂ gauge–Higgs model with a gauge-invariant transfer gap, a unique vacuum and a perimeter law. Rémondière, Remark 7.4, says his twist bound grows like a length and "no area law in infinite volume follows". This does not contradict R112 if R112's proof uses the center symmetry of pure SU(2), which the gauge–Higgs model lacks. A reviewer should confirm exactly where R112 uses center symmetry (a gauge–Higgs filter, analogous to the program's abelian filter).

**Verdict.** Closely related or likely known. Uniqueness and clustering from the seed: likely known. Seed ⇒ area law: anticipated in 3D with the same Tomboulis–Yaffe mechanism. The 4D dyadic form with the program's constants was not found.

### 3. R107

**Program statement** (first commit Dec 8): SU(2) Wilson on Z_{L1}×Z_{L2}×Z_{ℓ3}×Z_{ℓ4} with a center twist in the small plane. Flux-resolved short-side recurrence κ^{(e)} ≤ 1/19 ⇒ κ^{(e)}(2n) ≤ (12/5)κ^{(e)}(n)². The fixed-box limit β→∞ gives κ_G (a Gaussian formula) below 1/19, so a seed holds for β ≥ β₀(n, ℓ). Gap ≥ 2.06/n per flux sector on dyadic circles. Electric-flux tension σ ≥ e^{−2βℓ3ℓ4}/(8n² max{1,(βℓ3ℓ4)²}). Wilson loop area-law upper bound.

**Prior public record:**
- T. Misumi, arXiv:2612.00849 (Dec 1, 2026), the same lattice setting (SU(2) Wilson on ℝ²×T² with one unit of 't Hooft flux, fixed N, small g₀): an infinite-volume vacuum with unbroken compact center symmetries, exponential clustering, an area-law bound |⟨½Tr U(C)⟩| ≤ [tanh(βN²)]^{A(C)}, and a mass gap with a m_gap → ω₀ = 2 arcsinh[sin(π/(2N))], plus a glueball bound state. This is stronger than R107's regime statements and was posted 7 days earlier.
- K. Shiori Rin, *An area-law bound for SU(2) lattice gauge theory on a twisted small torus whose rate is the action of a flux-carrying column*, computoergosum.com (v1 Oct 15, 2026; v2 Nov 14). On T²_N × T²_M with twist n12 = 1, the bias θ = (Z(0) − Z(1))/(Z(0) + Z(1)) between the n34 sectors satisfies |θ| ≤ tanh(N²β)^{M²} for all N, M ≥ 1 and β > 0, with a sharper weak-coupling rate given by a lattice fractional-instanton column action. By 't Hooft's Z₂ Fourier transform, A₁/A₀ = (Z(0) − Z(1))/(Z(0) + Z(1)), so this would give σ ≥ −log tanh(βN²) ≈ 2e^{−2βN²} at every β with no seed. That is stronger than R107's bound for square small tori. **The identification ρ = θ and the matching of geometries (R107 allows L1 ≠ L2 and ℓ3 ≠ ℓ4) need a reviewer's check.**
- Rémondière v1.3 (Nov 12): flux sectors and 't Hooft twists, and the twist ratio of SU(2) on a fixed torus by "Laplace's method on isolated twisted vacua". This is the same tool as R107 item 2. Eriksson, Zenodo 10.5281/zenodo.24653409 (Nov 29): strict positivity of every electric-flux partition function and the SU(2) duality F_elec(1) = −ln tanh(F_vortex/2).
- Classical and physics background: 't Hooft 1979; van Baal 1982 (twisted SU(N) on the hypertorus); González-Arroyo–Okawa 1983 (twisted Eguchi–Kawai); Lüscher 1983 (small-volume spectrum); Tanizaki–Ünsal arXiv:2201.06166 (ℝ²×T² with 't Hooft flux, center-vortex semiclassics); Hayashi–Tanizaki arXiv:2405.12402 and arXiv:2402.04320; Poppitz–Wandler arXiv:2211.10347. Misumi's introduction places the twisted-tube geometry in the lattice-perturbation-theory work of Lüscher and Weisz (his refs. [31–33], not opened here).

**Verdict.** Closely related, largely anticipated: the gap and clustering by Misumi, the area law by Shiori Rin and Misumi, and the Laplace step by Rémondière. Possibly new: the explicit flux-resolved Gaussian cost κ_G with its values, and the per-sector constants. R107 should cite Misumi and Shiori Rin before any write-up.

### 4. R111

**Program statement** (first commit Dec 10): for the Durhuus–Fröhlich layer model with a periodic Q₈-valued pinning field, ⟨c_x c_y⟩ ≥ 1/8 for κ ≥ 6.3×10⁵ uniformly in the torus. Hence DF hypothesis (1.35) fails uniformly in external fields for every rate at β ≥ 3.15×10⁵ (3D).

**Record:** Durhuus–Fröhlich, CMP 75 (1980) 103–151. Per its abstract, clustering is proven for the relevant SU(2)×SU(2) σ-models only for g² > O(ν), i.e. at strong coupling. Cao–Nissim–Sheffield arXiv:2509.04688 verify "the mass gap condition from [DF80]" in the 't Hooft regime by Bakry–Émery, uniformly in L, and deduce the area law. The rStation Bakry–Émery paper cites a related 1/(8(d−1)) threshold from that line. No source found states the failure at weak coupling with periodic boundary conditions. The tools (reflection positivity, chessboard estimate, Peierls) are standard.

**Verdict.** Apparently new as a written statement. Searched: DF 1980 abstract and citing literature via web search; CNS 2025; the 2026 record above. The DF body was not opened, so the label "(1.35)" was not matched against the source.

### 5. C73

**Program statement** (YM-R51, first commit Dec 1): for SU(2), even n ≥ 2 and transverse sides 2n, the seed fails when n²√[(96 + 8 log 32 + 12 log β)/β] ≤ 1/64, β ≥ 1. So seed sizes grow at least like (β/log β)^{1/4}.

**Record:** Rémondière v1.3 (Nov 12): Cor. 8.7, "lim inf_{β→∞} Δ_β(n) ≥ 45 log 2 at every n ≥ 3" (the criterion fails at every fixed size). Prop. 7.6 gives a necessary scale polynomial in β, "[conditional] on Theorem 7.59 of [Bhattacharjee et al.] as read". Rayn-McLean (Nov 22): the lower bound Δ₄ ≥ 8 log[8/(1 + Σ r_t²)] through twist ratios, and the opposite requirement log n ≲ κβ for a gap in physical units.

**Verdict.** Closely related. The qualitative fact was public first. C73's unconditional explicit rate was not found. Both are far weaker than the scaling that asymptotic freedom suggests, where the physical length in lattice units grows exponentially in β.

### 6. C81 / C82

**Program statements** (YM-R59, YM-R60, first commits Dec 1): for every compact Wilson group and 0 ≤ β ≤ 1/4320, the (1,2,2,2) seed holds with descendants (κ(1) ≤ 96β). κ(1) ≤ (24β)², so the seed holds for (24β)² ≤ 1/45 (including β = 1/161).

**Record:** at strong coupling the torus free energy has a convergent polymer expansion. Non-wrapping polymers give exactly −f·vol, and wrapping polymers have size ≥ min x_k, so the doubling defect is exponentially small (rStation "Known result 5.1", citing standard sources; Osterwalder–Seiler 1978). Explicit strong-coupling seeds in 2026: Rayn-McLean, Δ₄(16) ≤ 2⁻¹⁰ for β_W ≤ 0.01273 (computer certificate) and ≤ 0.0087 (Lean); rStation Bakry–Émery paper, 1 − Q(N⁴) ≤ 2⁻⁹ at N = 79, β_W = 1/16; Maloney (SU(3), "two proofs that it holds at strong coupling"); Bhattacharjee et al. (explicit strong-coupling bounds). Direct strong-coupling gaps with larger ranges: Shen–Zhu–Zhu arXiv:2204.12737 (|β| < 1/(16(d−1)) in their normalization, β_W < 1/12 for 4D SU(2) per the rStation conversion); rStation (β_W < 1/8, unrefereed). The program's β equals β_W (see YM-R211, normalization paragraph).

**Verdict.** Known qualitatively. Concurrent work states explicit seeds. The program's group-uniform elementary bounds at the smallest box were not found verbatim. As lattice gap results they are weaker than known strong-coupling theorems; their value is as a test of the doubling scheme.

### 7. R700 item 3

**Program statement** (first commit Dec 12): with the cross couplings zero, the periodic Wilson measure factorizes into 2D theories, κ_a = 4t²[2 log Z₂(2t²;β) − log Z₂(4t²;β)] with Z₂(V;β) = Σ_n (I_n(β)/I_1(β))^V. So κ_a grows without bound in the paired coupling at fixed t, and the same holds for U(1).

**Record:** the exact torus character expansion of 2D lattice Yang–Mills is classical (Drouffe–Zuber review 1983; Witten 1991). Shen arXiv:2611.39042 (Nov 28, 2026) states the decay on free-boundary boxes, as R700 records. Rémondière v1.3 shows a fixed-size failure as β → ∞ in the periodic 4D setting. Eriksson (Nov 29) uses exact 2D SU(N) torus character sums for a different purpose.

**Verdict.** An elementary consequence of a classical formula. The observation about Shen's region, which is ten days old, looks new. It does not contradict Shen, whose statement is for free boundaries.

## Sources

Peer-reviewed or arXiv (each existence-checked in this session via the arXiv API or Crossref):
- G. 't Hooft, Nucl. Phys. B153 (1979) 141–160, https://doi.org/10.1016/0550-3213(79)90595-9
- K. Osterwalder, E. Seiler, Ann. Phys. 110 (1978) 440–471, https://doi.org/10.1016/0003-4916(78)90039-8
- B. Durhuus, J. Fröhlich, Commun. Math. Phys. 75 (1980) 103–151, https://doi.org/10.1007/BF01222514
- C. Borgs, E. Seiler, Commun. Math. Phys. 91 (1983) 329–380, https://doi.org/10.1007/BF01208780
- E. T. Tomboulis, L. G. Yaffe, Commun. Math. Phys. 100 (1985) 313–341, https://doi.org/10.1007/BF01206134
- R. L. Dobrushin, S. B. Shlosman, in *Statistical Physics and Dynamical Systems* (1985) 347–370 and 371–403, https://doi.org/10.1007/978-1-4899-6653-7_20, https://doi.org/10.1007/978-1-4899-6653-7_21
- F. Martinelli, E. Olivieri, Commun. Math. Phys. 161 (1994) 447–486, https://doi.org/10.1007/BF02101929
- T. Bałaban, Commun. Math. Phys. 109 (1987) 249–301, https://doi.org/10.1007/BF01215223
- P. Federbush, Commun. Math. Phys. 107 (1986) 319–329, https://doi.org/10.1007/BF01209397 and 114 (1988) 317–343, https://doi.org/10.1007/BF01225039
- K. Gawędzki, A. Kupiainen, Commun. Math. Phys. 82 (1981) 407–433, https://doi.org/10.1007/BF01237048 and 83 (1982) 469–492, https://doi.org/10.1007/BF01208712
- J. Magnen, V. Rivasseau, R. Sénéor, Commun. Math. Phys. 155 (1993) 325–383, https://doi.org/10.1007/BF02097397
- J. Dimock, arXiv:1108.1335
- M. Lüscher, Nucl. Phys. B219 (1983) 233–261, https://doi.org/10.1016/0550-3213(83)90436-4
- P. van Baal, Commun. Math. Phys. 85 (1982) 529–547, https://doi.org/10.1007/BF01403503
- A. González-Arroyo, M. Okawa, Phys. Rev. D 27 (1983) 2397–2411, https://doi.org/10.1103/PhysRevD.27.2397
- J.-M. Drouffe, J.-B. Zuber, Phys. Rep. 102 (1983) 1–119, https://doi.org/10.1016/0370-1573(83)90034-0
- E. Witten, Commun. Math. Phys. 141 (1991) 153–209, https://doi.org/10.1007/BF02100009
- S. Chatterjee, Commun. Math. Phys. 385 (2021) 1007–1039, https://doi.org/10.1007/s00220-021-04086-y (arXiv:2006.16229)
- E. T. Tomboulis, arXiv:0707.2179; K. R. Ito, E. Seiler, arXiv:0711.4930
- T. G. Kovács, E. T. Tomboulis, hep-lat/0108017
- T. Kanazawa, arXiv:0808.3442
- H. Shen, R. Zhu, X. Zhu, arXiv:2204.12737
- S. Cao, R. Nissim, S. Sheffield, arXiv:2505.16585 and arXiv:2509.04688
- Y. Tanizaki, M. Ünsal, arXiv:2201.06166; Y. Hayashi, Y. Tanizaki, arXiv:2402.04320, arXiv:2405.12402; E. Poppitz, F. D. Wandler, arXiv:2211.10347
- T. Grover, arXiv:2611.07400
- H. Shen, arXiv:2611.39042; T. Misumi, arXiv:2612.00849; Y. Meurice, arXiv:2612.06189

Unrefereed 2026 record (opened unless marked; most disclose AI assistance):
- OpenAI, *Sharp mass bounds for the two-dimensional O(4) model* (Sep 23, 2026) and *The periodic spin-one Haldane gap* (Sep 24, 2026), github.com/openai/math, folders under preprints/ (existence checked; Prop. 2.2 read second hand)
- K. Rémondière, https://doi.org/10.5281/zenodo.24287758 (v1.3.2, PDF text searched)
- T. Rayn-McLean, https://doi.org/10.5281/zenodo.24450218 (Markdown text read)
- M. Maloney, https://doi.org/10.5281/zenodo.24628311 (record description)
- D. Bhattacharjee et al., https://doi.org/10.5281/zenodo.24147967 (record description); Preprints.org 202611.1282 (second hand)
- A. T. Smith, https://doi.org/10.5281/zenodo.24094979 (record description)
- L. Eriksson, https://doi.org/10.5281/zenodo.24653409 (record description)
- J. G. George, https://doi.org/10.5281/zenodo.23227070 (record description)
- I. J. Sessford, github.com/Agience/entroptics-mass-gap (existence checked; contents second hand)
- E. Sussman, L. Alpöge, github.com/ethanwsussman/Yang--Mills-LLM-experiment (README read; Theorem BH second hand)
- A. Francescato, Hexagon 2612.00919, https://hexagonmath.org/2612.00919v1 (landing-page abstract)
- K. Shiori Rin, https://computoergosum.com/en/principia/papers/ym-fractional-instanton-rate.pdf (abstract and front matter)
- rStation, https://rstation.ai/problems/yang_mills/papers/2 and https://rstation.ai/problems/yang_mills/papers/4 (abstracts and the sections quoted)

## Not done, not checked

- No proof in any source was checked. In particular: Sessford Thm 5.8; Bhattacharjee et al.'s continuum step; Sussman–Alpöge Theorem BH and its date; Misumi's theorems.
- Preprints.org 202611.1282 and Hexagon 2610.00341 were not read (the scripted fetches returned no usable text; a browser may work).
- The Durhuus–Fröhlich body, the Lüscher–Weisz twisted-tube papers, Seiler's 1982 lecture notes, and Coste et al. (1985, on torons) were not opened.
- The identification of Shiori Rin's θ with R107's ρ, and the geometry match, were not verified.
- Whether the continuum statements of Bhattacharjee et al. and Smith use the same construction premises as A07/A08 was not checked.
- Only one model family wrote this note. A citation search on Google Scholar or INSPIRE for each 2026 item was not run.

## Questions for a reviewer

1. Does R112's area-law proof use the center symmetry of pure SU(2) at a specific step? Does it fail, as it must, for the Z₂ gauge–Higgs model of rStation's companion paper?
2. Is Shiori Rin's |θ| ≤ tanh(N²β)^{M²} the same quantity as R107's ρ, and does it make R107's Theorem 7 redundant for square tori?
3. How do the 4D dyadic statements of R112/R118/R119 differ from Sussman–Alpöge Theorem BH and Francescato (iii)–(v), beyond dimension and constants?
4. Should YM-R113 and YM-R122 be amended to point here for S2, S3 and the seed-conditional statements?
5. Is C73 implied, up to constants, by Rémondière's Cor. 8.7 combined with any unconditional estimate in Bhattacharjee et al.?

## Self-review

- Every arXiv identifier and DOI above was resolved in this session. The Tomboulis–Yaffe and Magnen–Rivasseau–Sénéor DOIs were corrected after a first lookup returned unrelated records.
- No theorem number is cited unless it was printed in the opened text or in a quoted record (marked second hand otherwise).
- The note makes no claim about the truth of any program result.
