# YM-R96r. Second independent check of YM-R96 (temporal-gauge comparison for the SU(2) Wilson transfer)

Reviewer: Claude Opus 5.5 (tracker name `claude-r96r`). Author of the note under review: Codex. Reviewed at commit `6446072`; this branch starts there. A first review by `claude-fable52-mq7x` (commit `dafdbf3`, note `notes/YM-R96r-claude-review.md` on its own branch; verdict accept, two findings on the evidence) was read after the paper rederivation below had been done. On the coordinator's instruction this is a second check of the points that review did not cover. Paths are relative to `docs/plans/yang-mills-mass-gap`. "R96 l.N" means line N of `notes/YM-R96-temporal-gauge-cylinder.md` at `6446072`.

## Result

**Verdict: accept with changes.** No mathematical error was found. One finding concerns the text (a cited review of which no record exists), and three concern the evidence.

1. (**reproduced**) The committed evidence replays byte for byte: the concatenated outputs of `cylinder.py`, `axial_check.py` and `spherical_check` have the SHA-256 of `ledger/evidence/YM-R96/checks.txt`.
2. (**reproduced**, exact rational arithmetic, independent program) The Section 4 threshold: the root of 14·E_{βe}sign(Y) = 1 lies in [0.1685785270372, 0.1685785270373]. The six rows of the table are reproduced (θ, ratio bound, threshold), and 19, 27, 33, 65, 167, 433 are the smallest m₀ for which 2304βm⁴θ^(−⌊(m−1)/2⌋) ≤ 1/45 for every m ≥ m₀. The refined root lies in [0.1683128372160, 0.1683128372161], and 3π/56 in [0.168299606442, 0.168299606443].
3. (**reproduced**, outward-rounded rational intervals; the reduction it rests on is a paper step, **conjectured**) The direction of the inequality behind `spherical_check.cpp` is certified over the whole range used by the theorem, by a route different from the author's chain: E_h|Y − E_hY| ≤ μ₀ − 0.006222|h|² for all |h| ≤ 51/50 and all unit e. This implies Section 2's μ₀ and Section 5's μ₀ − (3533/10⁶)(h·e)².
4. (**conjectured**, paper rederivation) Each step of Sections 1–5 holds as written. This includes the steps the first review did not rederive: the constants of Section 2 one by one, the fourteen exteriors of Section 4, the eighteen-neighbor matrix of Section 3, and the refinement and fallback of Section 5.
5. Strongest surviving statement (**conjectured**): for the isotropic SU(2) Wilson action at fixed 0 < β < 3π/56 (and, with Section 5's influence, β < 0.168312837), let θ > 1 satisfy 12k + k(θ + θ⁻¹) ≤ 1 with k = 4β/(3π). Then every nonleading eigenvalue of the auxiliary operator A, and hence of the gauge-invariant transfer on every periodic cube of side L ≥ 4 (L ≥ 3 suffices), is at most λ₀/θ. At L = 2m, 0 ≤ H_m ≤ 2304βm⁴θ^(−⌊(m−1)/2⌋). In particular H_m ≤ 1/45 for all m ≥ 65 at β = 0.16 and for all m ≥ 433 at β = 0.168.
6. What it does not give: everything is at a fixed bare coupling below 0.1686, a strong-coupling cutoff-scale statement. Nothing reaches the tuned trajectory β → ∞. The fourteen-neighbor single-site comparison cannot pass 0.16857852704 (Section 4). An exploratory floating-point maximization over all legal exteriors (item [9] of the check) finds that the canceling configuration attains the worst-case influence, so that root is probably the exact limit of the method.

## Labels

Items 1 and 2: **reproduced**. Item 3: **reproduced** for the interval computation; the disk reduction and series identities are paper steps (**conjectured**), checked by the consistency assertions listed below. Items 4 and 5: **conjectured** (paper proof; no kernel check). Item 6, last sentence: **inconclusive** (floating point, not a certificate).

## Findings

1. **Text: a cited review without a record.** R96 l.90–104 (Section 5, "Independent review and a sharper single-link influence") says "The independent derivation reproduced the gauge projection, the full auxiliary spectral bound, the strip comparison and the thresholds in the table" (l.92), "The review identified unused margin" (l.94) and "the same review improves the earlier fallback" (l.104). The commit message of `6446072` reads "… after independent cylinder review". No note, evidence directory or commit of such a review exists on any branch of the repository before `6446072`. The only files with R96 in their path are the packet's own files and the two reviews of December 8–9. Tracker item 82 mentions it only as "R61 cross-review queued" and "R61 reproduced the result", and item 13 has no RESULT for it. This is the same defect as in YM-R84c, YM-R98b, YM-R98c and YM-R103. Change: delete these attributions, or replace them by a citation of an existing review record. The mathematics of Section 5 is correct and is now checked independently (item 3 and [6] of the check).
2. **Evidence** (agrees with finding 4 of the first review). `ledger/evidence/YM-R96/spherical_check.cpp:36` accepts when |largest − μ₀| < 2·10⁻⁷, a two-sided test. The recorded value (`checks.txt:19`) lies above μ₀ by 1.25·10⁻⁷, the midpoint-rule error at h = 0. As recorded, the test therefore does not test the direction of the inequality. Item 3 of this review certifies that direction.
3. **Evidence** (agrees with finding 3 of the first review). `axial_check.py:51` uses `int.bit_count`, which needs Python ≥ 3.10. Under Python 3.10.12 it replays exactly.
4. **Evidence, minor.** R96 l.84–85 use `$OUT` without defining it.
5. **Text, optional.** At R96 l.26, L, M ≥ 3 already make the fourteen neighbors distinct, and only the row sums enter the comparison. At R96 l.21, A itself is trace class by Mercer's theorem (continuous positive semidefinite kernel on a compact space), not only its powers n ≥ 2.

## Agreement with the first review

I agree with its verdict and with its findings 1, 3 and 4. On its finding 2 (Section 4 exteriors not written out): I wrote them out, and the construction holds for each of the fourteen neighbors (below). Its "not checked" item, the eighteen-neighbor matrix, is correct (below). It did not report finding 1 above. I find no point of disagreement.

## Evidence

### Paper rederivation: coverage

Before reading the first review, I rederived Sections 1 and 3 and the sum over states on December 8 (positivity and Perron invariance; Z_T = Tr(AP)^T by integrating the temporal links; the supersolution B_j; the random-scan contraction 1 − (1 − 12k_s − 2k_t)/N; ρ ≤ 1/θ via f = ψ/ψ₀ and the limit M → ∞; 2⟨S₀⟩_m − ⟨S₀⟩_{2m} = 6mL³[β_s Δτ_p + β_t Δτ_b] ≤ 48mL³(2β_s + β_t)θ^(−D); log S_m ≤ H̄_m; H^P_m ≤ 2 log S_m). My derivation agrees with the first review's items 1–5, so I do not repeat it. One detail: D = ⌊(m−1)/2⌋ is the largest j with both j ≥ D and m − (j+1) ≥ D for a temporal bond. At that position B ≤ θ^(−D) + θ^(−D−1) ≤ 2θ^(−D), which accounts for the factors 16 and 8.

The steps not rederived by the first review follow.

**Section 2, step by step** (R96 l.23–44), with r = 51/50, t = h·e ≥ 0, s² = |h|² − t².
- (a) The tilted density of Y is ∝ f₀(y)e^{ty}V_s(|y|): integrate over the S² fiber; E_ω e^{z·ω} = sinh|z|/|z|. V_s decreases in |y|. Holds.
- (b) Z = Σ(r²/4)^j/(j!(j+1)!) ≤ e^{r²/8}: termwise, 2^j ≤ (j+1)!. Z'/(rZ) is the weighted mean of 1/(2(j+2)), so t e^{−r²/8}/4 ≤ μ ≤ t/4. Holds.
- (c) E_h|Y| ≤ E_0[|Y|cosh tY]/E_0[cosh tY]: Chebyshev's association inequality, with |Y| increasing and V_s decreasing. Expanding, N − μ₀D = Σ_{k≥1} t^{2k}/(2k)!·(E|Y|^{2k+1} − μ₀EY^{2k}) ≤ (3μ₀/40)t² + (8μ₀/35)(cosh t − 1 − t²/2). The last bracket is at most t²(cosh r − 1 − r²/2)/r², and D ≥ 1, which gives a. The Haar moments 1/4, 1/8, 5/64, 2μ₀/5, 8μ₀/35 were checked by Beta integrals. Holds.
- (d) μ/E_h sign Y is the mean of |Y| under sinh(t|Y|)V_s, and removing V_s increases it. Then E_0[sinh(t|Y|)(1 − d|Y|)]/t ≥ (μ₀ − d/4) + (r²/6)(2μ₀/5 − d/8) − (5d/64)(sinh r/r − 1 − r²/6): the k = 1 coefficient is negative and t ≤ r; for k ≥ 2, EY^{2k+2} ≤ EY⁶. Holds.
- (e) The identity E|Y − μ| = E|Y| − μ E sign Y + 2∫₀^μ(μ − y)f_h: checked on the three ranges of Y. The density on [0, μ] is at most (2/π)e^{tμ}e^{s²/6}/Z ≤ (2/π)e^{r²/4}, by tμ ≤ t²/4, sinhc z ≤ e^{z²/6} and Z ≥ 1 (Jensen). Holds.
- (f) The constants are certified exactly in part [2] of the check: a ≤ 0.036184899, margin ≥ 0.004394737, recentering ≥ 0.039718007, c ≥ 0.003533109.
- (g) Part [2] also shows that the YM-R84c sign constant 4μ₀r/sinh r would not close the argument at r = 51/50: its gain, at most 0.029381, is below a. The sharper sign estimate is therefore necessary, as R96 l.44 says.

**Section 3, eighteen-neighbor remark** (R96 l.52). In the unfixed action, a spatial link has 12 spatial neighbors at the same time, 2 spatial links at t ± 1 and 4 temporal links at t ± ½. A temporal link has 6 + 6 spatial neighbors at its two ends and 6 temporal neighbors in its own slot. With tilt η per half-step this gives k[[10 + w², 2w], [6w, 6]], w = η + η⁻¹. At w = 2 the trace is 20 and the determinant 36, so the Perron root is 18. det(kM − I) = 0 gives w² = (1/k − 10)(1/k − 6)/(1/k + 6). Holds. The crossing 18E_{βe}sign(Y) = 1 lies in [0.131030771115, 0.131030771116]. The value at 2/15 is ≥ 1.017536, consistent with the YM-R84c figure > 1.0159. So the R96 range does extend beyond the eighteen-neighbor obstruction.

**Section 4, the fourteen exteriors** (R96 l.77). Fix a spatial link e at time j. Its conditional field is β times the sum of six unit vectors: four staples and the two temporal copies. For L, M ≥ 3 they are functions of pairwise disjoint sets of other links, and each can be set to any unit vector by choosing one of its links.
- For a neighbor u in staple k, choose three of the other five fields at 120° in a plane and the remaining two opposite. Their sum is zero. Change u from I to −I, which is a legal link value. The staple flips from w to −w, so the two conditionals are the tilts ±βw.
- For a temporal-copy neighbor, flip that copy and arrange the other five in the same way.
- The total variation between the tilts ±βw is ∫f₀ sinh(β|y|)/Z = E_{βw}sign(Y). It increases in β because Cov(sign Y, Y) ≥ 0.
- Hence C ≥ c·Adj₁₄ entrywise with c = E_{βe}sign(Y). If Cw ≤ αw with w > 0, then at a minimizing site α ≥ 14c (Collatz–Wielandt). Holds.

The claim concerns worst-case single-site influences, as R96 says.

**Section 5** (R96 l.94–104).
- Refined influence: ∫₀¹(a₀ + s|v|)² ds ≥ |v|²/12, with equality at a₀ = −|v|/2. The resulting bound ½|v|(μ₀ − c|v|²/12) increases for |v| ≤ 2β, which gives k ≤ βμ₀ − cβ³/3. Holds.
- Fallback: (m/r)' ≤ 0 is equivalent to m' ≤ m/r. m/r decreases because the weights x^j/(j!(j+1)!) shift toward larger j as x grows while 1/(2(j+2)) decreases. MAD ≤ √Var ≤ √(m(51/50)/(51/50)), and m(r)/r at 51/50 lies in [0.239821545584, 0.239821545585]. Holds.

### The direct certificate (part [8] of the check)

Let Π be the plane spanned by h and e. Haar measure on S³ projects to the uniform measure on the unit disk in Π, and the tilt becomes e^{r y₁}/(πZ(r)), with y₁ along h. Let (Y, Y⊥) be the coordinates along e and its normal in Π. Then y₁ = cY − sY⊥ with c² = x = cos²∠(h, e) and s² = 1 − x. Then E_0[e^{ry₁}|Y|], E_0[e^{ry₁}sign Y] and μ = cZ'/Z are exact power series in r² whose coefficients are polynomials in x and 1 − x. Their coefficients are the rational disk moments E|w|^p z^q/μ₀ = 3B((p+1)/2, (q+3)/2)/(2(q+1)) for p odd and q even.

The only estimate is 2∫₀^μ(μ − y)f ≤ f_max μ², with f_max = (2/(πZ))e^{rxm₁}sinhc(r√(1 − x)), which is sharp at leading order. This gives MAD − μ₀ ≤ r²Φ(r, x), where the division by r² is carried out on the series. Φ is enclosed with rational intervals rounded outward to 2⁻¹¹⁰, with 16 terms and geometric tails, on 34 × 32 boxes covering [0, 51/50] × [0, 1]. Every box closes without subdivision, and sup Φ ≤ −0.006222365.

Consistency checks, both asserted in the program:
- The disk moments R(2k+1, 0) equal the S³ moments E|Y|^{2k+1}/μ₀ for k < 16.
- Near h = 0 the enclosure gives −0.010610204 for e ⊥ h and −0.034483422 for e ∥ h, against the exact second-order coefficients −1/(30π) = −0.010610330 and −13/(120π) = −0.034483571. The latter is the value the first review found by quadrature.

Using |h|² ≥ (h·e)² in Section 5's segment integral with 0.006222 instead of 0.003533 would move the refined root to about 0.16832. That figure is not certified, and nothing depends on it.

### Commands and outputs

Replay, from `ledger/evidence/YM-R96`, each command behind the shared lock at `nice -n 19`, with Python 3.10.12:

    python3 -B cylinder.py
    python3 -B axial_check.py
    c++ -O2 -std=c++17 spherical_check.cpp -o "$OUT/spherical_check"
    "$OUT/spherical_check"

The concatenated output is identical to `checks.txt`: `diff` is empty and the SHA-256 is `0f8e4bc098c2e11d36e6f04b5cf91a7724e551133ab655977ca65a1c791ef3f5` for both.

Own check, from `ledger/evidence/YM-R96r` (`OUT` is any scratch directory):

    CARGO_TARGET_DIR="$OUT/target" cargo build --offline --release -j 1
    "$OUT/target/release/ym-r96r-check" > check.txt

It runs in 36 s on one thread and ends with `ALL EXACT ASSERTIONS PASSED`. Decisive lines of `check.txt`:

    [1] pi (Euler, atan 1/2 + atan 1/3) in [3.14159265358979323846, 3.14159265358979323847]
    [2] certified c = recenter - a >= 0.003533109
    [4] beta=4/25: published theta 2.289424 admissible; ... all m >= 65 ...; at m0-1 = 0.043632
        beta=21/125: published theta 1.170986 admissible; ... all m >= 433 ...; at m0-1 = 0.024609
    [5] PASS: crossing in (0.1685785270, 0.1685785271); refined to [0.1685785270372, 0.1685785270373]
    [6] PASS: root in (0.168312837, 0.168312838); refined to [0.1683128372160, 0.1683128372161]
    [7] spatial 2x1x1, period 3, weights spatial 9:1, temporal 5:1: ... Tr (A P)^T equal: true; ... (differs: true)
        spatial 3x1x1, period 2, weights spatial 9:1, temporal 5:1: ... Tr (A P)^T equal: true; ... (differs: true)
    [8] PASS: 1088 boxes cover [0, 51/50] x [0, 1]; certified sup Phi <= -0.006222365
    [9] beta=0.168300000: E sign = 0.071310945913; max TV over 30988 exteriors = 0.071310945913 at a/beta=0.0, b/beta=0.0

Part [7] also reproduces the author's Z₂ case exactly (1588071927137/2 and 1300149538081). It adds an odd period, a spatial direction of extent three and anisotropic weights: 2²⁴ fields each, enumerated directly.

## Not done / not checked

- Nothing is kernel-checked.
- The disk reduction and the series identities of part [8] are paper steps, checked only by the consistency assertions above.
- Part [9] is floating point. The worst-case exterior was searched on a grid, not proved.
- YM-R84c was opened only for the constants R96 quotes (π/24, 2/15, the sign constant).
- The downstream use in YM-G03e named by the first review was not checked.
- No GPU, laptop or Mac mini was used, and no hosted model was called.

## Questions for the PI

1. Both reviews put files in `ledger/evidence/YM-R96r/`. The file names do not collide (`mad_check.*` there; `Cargo.*`, `src/`, `check.txt` here), but the gathering agent may prefer to rename one directory.
2. Finding 1 needs an edit by the author or the PI: delete the review attributions in Section 5, or cite `dafdbf3` and this branch instead.
