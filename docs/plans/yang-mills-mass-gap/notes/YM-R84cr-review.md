# YM-R84cr: cross-family review of YM-R84c (positive-period comparison)

Reviewer: Claude Opus 5.5 (session `claude-r84cr`). Packet: YM-R84c by Codex at pin `22e880b`, note `notes/YM-R84c-positive-period-comparison.md` (cited below as "R84c" with line numbers at the pin), evidence `ledger/evidence/YM-R84c/`.

## Result

**Verdict: accept with changes.** Two changes are required (findings 1 and 2, both about the record, not the mathematics). One is recommended (finding 3) and the rest are optional. I rederived every step of the main chain and found no mathematical error. Every step holds as written; two constants can be sharpened.

1. The committed evidence replays byte for byte (**reproduced**). An independent Rust program in exact rational arithmetic (`ledger/evidence/YM-R84cr/`, π enclosed by Machin's formula) confirms every decimal constant of R84c lines 13, 43, 65, 72 and 76 (**verified**: named check, cross-family review).
2. For 0 < β < π/24 and η > 1 satisfying (1), the following hold as written: the single-link bound (3), the coupling inequality, the weighted maximum principle, and the period comparison |e_a(v)−e_{a′}(v)| ≤ 16η^(−a+3), on every spatial side L ≥ 3. Bound (2), 0 ≤ log(1+u_m) ≤ H_m ≤ 1536 β m⁴ η^(3−m), holds on the cubes L = 2m for every m ≥ 4 (**conjectured**: paper proof, rederived by the reviewer).
3. The largest admissible η is η_max(13/100) ∈ [1.154559979483, 1.154559979484] and η_max(1/10) ∈ [2.399207318023, 2.399207318024]. The draft value 1.15455 at β = 0.13 is a correct truncation. Rounding to five decimals would give 1.15456, which violates (1) (**verified**).
4. The weighting is essentially optimal for this method. The exact maximal solution of the disagreement inequalities decays per unit period at the rate x* with (x*+1/x*)² = (1−10k)(1−6k)/(k(1+6k)), k = βμ₀. This rate is 1.154631 at β = 0.13, against η_max = 1.154560, and 2.426296 at β = 0.1, against 2.399207 (**reproduced**: exact solves for a ≤ 40; closed form **conjectured**).
5. The obstruction is sharper than R84c states. Its own antipodal construction makes every worst-case influence row exceed one for all β ≥ 0.131030771116, not only for β ≥ 2/15. The single-link worst-case method is therefore confined to an interval of width 1.311×10⁻⁴ above π/24 = 0.1308996939 (**verified** rational enclosure; monotonicity in β as argued in R84c line 76).
6. This is a statement at fixed coupling β < π/24 ≈ 0.1309, deep in strong coupling. It says nothing about the scaling region or the tuned trajectory. By item 5, the method cannot be pushed past β ≈ 0.13103.

## Labels

Item 1: **reproduced** (replay) and **verified** (constants). Item 2: **conjectured**. A natural-language proof stays conjectured until it is kernel-checked or accepted by a named expert. Item 3: **verified**. Item 4: **reproduced** for the exact solves, **conjectured** for the closed form. Item 5: **verified** for the enclosure, **conjectured** for monotonicity. Item 6 is a scope statement. The corollary in "Strongest surviving statement" is **conjectured**.

## Findings

1. **Required, R84c line 86.** "The independent review reproduced the constants and the pressure comparison." The only earlier review on the packet thread (tracker local:71, comments 413–416) is the December 7 review R-53. That review is text-only, and under the PI rule of December 8 it does not count as a review. Name that review and its status, or refer to this review (YM-R84cr).
2. **Required, R84c line 15.** YM-R67 is cited by title and sections, without a repository pin. The R67 note is neither at the pin `22e880b` nor on `master` (`cf20005`). It is at `mathphysics@97c78e4:docs/plans/yang-mills-mass-gap/notes/YM-R67-periodic-cover.md`, on an unmerged branch. The quoted content agrees: line 7 gives decay for β < 0.00478 with a centered price, and lines 42–51 give ‖C‖ ≥ 4t for non-lifting clusters. Add the pin and lines. Since protocol §5 requires cited commits to be on `master` or on the same branch, either gather R67 together with R84c or mark the citation as off-master.
3. **Recommended, R84c lines 13 and 55.** The "explicit bound on the effect of temporal boundary conditions" is
   |e_a(v) − e_{a′}(v)| ≤ 16 η^(−a+3), for 4 ≤ a ≤ a′, 0 ≤ v ≤ β, every L ≥ 3 and every pair of exterior configurations, under (1) at β.
   This bound is correct, but it is stated only in prose at line 55, and (2) and the shorter-period bound both rest on it. Display and number it in the Result with these quantifiers. Optionally sharpen it: summing W over the four links gives (8+4(η+η⁻¹)) η^(−a+2), which is at most 16η^(−a+3) for η ≥ 1. The sharper form is 0.5625 times the stated bound at η = 2 and 0.879 times it at η = 8/7.
4. **Optional, R84c line 76.** As in Result item 5, replace the lower bound βμ₀e^(−β²/8) by the exact g(β) = E₀ sinh(β|Y|)/Z(β). The two series have rational coefficients, E|Y|^(2j+1) = μ₀ c_j with c_j = c_{j−1}·2j/(2j+3), and Z(β) = Σ(β²/4)^j/(j!(j+1)!). With g in place of the lower bound, the excluded set becomes β ≥ 0.131030771116 instead of β ≥ 2/15. At β = 2/15, 18g = 1.0175366; R84c's "> 1.0159" is correct.
5. **Optional, R84c line 13.** The thresholds are sufficient, not minimal; no change is required. The majorant of (2) is at most 1/45 for all m ≥ 37 at β = 1/10 with η = 2, and m ≥ 29 with η = 2.399207. At β = 13/100 the thresholds are m ≥ 235 with η = 8/7 and m ≥ 216 with η = 1.154559. The exact per-m shorter-period bound 2304βb m³η^(3−3b), b = ⌊m/8⌋, passes from m = 112 and from m = 688 (from m = 680 against log(50/49)). The note states 128 and 768.
6. **Optional, R84c line 13.** "The full seed H_m ≤ 1/45 follows at every sufficiently large m" is correct for each β < π/24. The threshold is not uniform in β: η_max(β) − 1 ∝ (π/24 − β)^(1/2), so the threshold m₀(β) diverges as β ↑ π/24. A short clause would prevent misreading.
7. **Optional, R84c lines 19–23.** Two expository points. (i) State that both fields h, h′ have norm at most 6v, so the segment between them stays in the ball of (3); integrating the directional derivative along it gives (2v/2)μ₀ = vμ₀. (ii) Extents three already give one incidence per neighbor; extent two does not. Both points are confirmed by enumeration.
8. **Informational, R84c lines 21 and 43.** The radius |h| ≤ 4/5 in (3) appears to be a proof artifact. A floating-point scan gives sup over |h| ≤ 6 of E_h|Y−E_hY| = μ₀, attained at h = 0, and Var_h Y ≤ 1/4 throughout. The radius does not restrict the result, since 6β < π/4 < 4/5.
9. **Format, R84c line 80.** Labels and Evidence are merged into one section. Protocol §5 asks for separate sections, in this order: Result, Labels, Evidence, Not done.

## Rederivation, step by step

| step | R84c lines | status |
|---|---|---|
| Conditional density ∝ exp(h·q), \|h\| ≤ 6v; one neighbor moves h by ≤ 2v; 18 neighbors, one incidence each | 19 | holds; enumeration on periodic lattices (4,4,4,6), (3,3,3,4), (3,4,5,5) gives 18 distinct neighbors; (2,4,4,4) fails |
| Law of Y = e·q: f_h = f₀e^{ty}V_s(\|y\|)/Z, V_s decreasing, Z = Σ(\|h\|²/4)^j/(j!(j+1)!) ≤ e^{\|h\|²/8} | 27–31 | holds (2^j ≤ (j+1)! termwise) |
| e^{−r²/8}/4 ≤ μ/t ≤ 1/4 | 31 | holds ((Z′/r)/Z is an average of 1/(2(j+2))) |
| E_h\|Y\| ≤ μ₀ + a t², a = μ₀[3/40 + (8/35)(cosh r−1−r²/2)/r²] | 33–36 | holds; moments E\|Y\|³ = 2μ₀/5, E\|Y\|⁵ = 8μ₀/35, EY² = 1/4 rederived from the Beta function; a = 0.03447371… (certified < 0.035) |
| E_h sign(Y)/μ ≥ d = 4μ₀r/sinh r; f_h ≤ p = (2/π)e^{r²/4} on [0, μ] | 38 | holds; d = 1.52923435, p = 0.74708022 |
| Recentering identity E\|Y−μ\| = E\|Y\| − μE sign Y + 2∫₀^μ(μ−y)f_h | 40 | holds (checked case by case in Y) |
| Net t² coefficient a − (d−p)e^{−r²/4}/16 | 43 | holds: ≤ −0.00718302 |
| Influence k(v) = vμ₀; 18k < 1 ⟺ v < π/24 | 23 | holds |
| Coupling with p_e ≤ k Σ p_f inside, p ≤ 1 outside | 47–51 | holds (stationary maximally coupled heat bath; the residual term of the coupled kernel has total mass TV, so its contribution to a bounded continuous test vanishes where TV → 0 and the kernel is Feller); this is Dobrushin's comparison theorem (from memory, unverified) |
| Neighbor sums 6+6w and 12+η²+η⁻²+2w = (w+1)²+9, difference (w−2)² | 53 | holds (exact histograms) |
| Maximum principle p_e ≤ W(t_e) | 53 | holds; exact maximal solution p* ≤ W for all a ≤ 40 at both worked cases |
| Plaquette difference ≤ 16η^(−a+3) | 55 | holds; sharper (8+4w)η^(−a+2) (finding 3) |
| H_m = 2mP∫₀^β(e_{2m}−e_m); constant 1536 = 2·6·2³·16 | 61 | holds |
| log(1+u_m) ≤ H_m via Σp_j² ≤ p₀ = 1/(1+u_m) | 63 | holds |
| Worked cases: (1) equals 0.9018780 and 0.9990559; H ≤ 375/131072 at m = 40; H ≤ 0.0018253 at m = 256 | 65 | holds |
| Shorter period: log s₁ = 3bP∫(e_{4b}−e_{3b}) ≤ 2304βb[8(b+1)]³η^(3−3b); F(0,49/50) = 1−κs₁; R84 (1) with d = 4, m/n ≥ 2 | 67–72 | holds; the R84 identity rederived for c = 0; ((50/49)⁴−1)² = 0.00708387 |
| Obstruction: TV = E₀ sinh(β\|Y\|)/Z(β), increasing in β; C ≥ cA entrywise excludes all diagonal weights | 76 | holds; loose threshold (finding 4) |

**Attempts to break the result.** Small sizes: at a = 4 we have T = 1 and every plaquette link has |t| ≤ 1/2 < 1, so the argument applies, but (2) is numerically vacuous at m = 4. At a = 3 the plaquette links are not interior, and the restriction a ≥ 4 is needed. L = 2 fails through the double incidence. Ends of the window: as β ↑ π/24, η_max → 1 and m₀(β) → ∞ (finding 6). At β = 13/100, which is 99.31 percent of π/24, (1) equals 0.99906. As β ↓ 0, η_max ≈ (βμ₀)^(−1/2) and the bound scales like β^((m−1)/2). Quantifiers: the period comparison is uniform in both exteriors, in L ≥ 3, in a′ ≥ a and in v ≤ β; (2) is uniform in m ≥ 4 at fixed (β, η). Quoted constants: R84 equation (2) and the choices κ = 49/50, b = ⌊m/8⌋ were rederived. R67's 0.00478 and 4m were opened at `97c78e4`. R84b's comparison case (a single side-10 cube, m = 5, β = 13/100) was opened at the pin.

## Strongest surviving statement

For the four-dimensional isotropic SU(2) Wilson action (probability Haar, shifted action Σ(1−τ_p)), take 0 < β < π/24 and 1 < η ≤ η_max(β), where (4β/(3π))[(η+η⁻¹+1)²+9] = 1 defines η_max. For periods 4 ≤ a ≤ a′ on any spatial side L ≥ 3, the mean plaquette energies satisfy |e_a(v) − e_{a′}(v)| ≤ 16η^(3−a) for all 0 ≤ v ≤ β. Hence, on the periodic (2m)³ cube, 0 ≤ log(1+u_m) ≤ H_m ≤ 1536 β m⁴ η^(3−m) for all m ≥ 4. Constants: η_max(1/10) = 2.3992073180 and η_max(13/100) = 1.1545599795. H_m ≤ 1/45 for m ≥ 37 at (β, η) = (1/10, 2) and for m ≥ 235 at (13/100, 8/7). Also u_m < 0.00287 for m ≥ 40 and u_m < 0.00183 for m ≥ 256 (**conjectured**; constants **verified**).

A corollary that R84c does not state, my derivation (**conjectured**): u_m ≥ (λ₁/λ₀)^m, so on these cubes the physical transfer, including all electric flux sectors, has a simple top eigenvalue, and log(λ₀/λ₁) ≥ (1/m) log((1−G_m)/G_m) with G_m = 1536βm⁴η^(3−m). The right side tends to log η as m → ∞, which is 0.875 at β = 1/10. This is a volume-uniform gap at fixed strong coupling. Results of this kind are classical for cluster expansions (from memory, unverified). The new element is the explicit window β < π/24.

**What the result does not give.** It gives nothing at β ≥ π/24, and by finding 4 the method cannot pass β ≈ 0.13103. It gives nothing in the scaling region of SU(2) or along a tuned trajectory β → ∞. The seed it proves is at fixed lattice coupling on cubes of side 2m in lattice units, not at a fixed physical length. The shorter-period test of R84c lines 67–72 adds no independent information: it follows from the same comparison, with a later threshold.

## Evidence

All commands were run from the plan directory, single-threaded at nice 19 under the shared CPU lock.

1. Replay: `python3 -B ledger/evidence/YM-R84c/time_comparison.py`. The output is identical to `ledger/evidence/YM-R84c/time-comparison.txt`: `cmp` is silent, and both files have sha256 `acbdf1e3e8596e840114305f337b06581b6d54631d5235d9697bd3649ff4955c`.
2. Own check: in `ledger/evidence/YM-R84cr/`, run `cargo build --offline -j 1 --release --target-dir <private build folder>`, then run the binary `ym-r84cr-check` (70 s). The output is `ledger/evidence/YM-R84cr/check-output.txt` and ends in `PASS`. Decisive lines:
   - `pi in [3.141592653589793238462643383279, …]` (Machin, outward to 10⁻⁴⁰)
   - `beta 13/100 eta 8/7: (4 beta/(3 pi)) S(eta) in [0.9990559, 0.9990559]`
   - `largest admissible eta at beta=13/100: [1.154559979483, 1.154559979483]`; `eta = 1.15455 … holds`, `eta = 1.15456 … fails`
   - `beta 1/10 eta 2 m >= 40: H <= 0.002861022 (exact 375/131072), u <= … 0.002869231 < 0.00287`
   - `beta 13/100 eta 8/7 m >= 256: H <= 0.001825289 …, u <= … 0.001828627 < 0.00183`
   - `note's majorant at b = 16 is 2.635538e-4`; `at b = 96 is 3.986367e-4`
   - `a in [0.03447371, …]`; `(d - p) exp(-r^2/4)/16 in [0.04165673, …]`
   - `18 g(2/15) in [1.0175366, …]`; `18 g(beta) = 1 at beta_c in [0.131030771115, 0.131030771116]`
   - `closed form: asymptotic decay of p* per unit period x* = 1.154631; note's eta_max = 1.154560`
   - Section 9 (f64, numerical only): `R = 6.0: max E|Y - EY| = 0.424413181578 at (t, s) = (0.000, 0.000)`
3. Sources opened in this session: `mathphysics@99a6ee4:docs/plans/yang-mills-mass-gap/notes/YM-R84-shorter-period-seed.md:28–39` (equation (2) at line 34); `mathphysics@97c78e4:docs/plans/yang-mills-mass-gap/notes/YM-R67-periodic-cover.md:7` and `:42–51`; `notes/YM-R84b-compact-periodic-seed.md:5` at the pin; tracker local:71, comments 353–416.

## Not done / not checked

- No formalization; the paper proof remains conjectured.
- Inequality (3) is certified only through the constants of its proof, plus a floating-point scan. I did not run an interval-arithmetic enclosure of E_h|Y−E_hY| over the whole ball.
- I did not open the Dobrushin comparison literature; the coupling step was rederived directly.
- No Monte Carlo comparison of the actual e_a − e_{a′} at β = 0.1 against the bound. The bound is expected to be far from sharp (strong-coupling decay is much faster); this is not checked.
- The closed-form rate x* is derived from homogeneous chain solutions and compared with exact solves up to a = 40; its limit is not proved.

## Questions for the PI

1. Should R84c line 86 cite this review in place of the December 7 text-only review (finding 1)?
2. R67 (`97c78e4`) is off `master`: gather it with R84c, or keep the citation as a comparison marked off-master (finding 2)?
3. Should the volume-uniform gap corollary at fixed β < π/24 be recorded in R84c or in a separate short packet?
