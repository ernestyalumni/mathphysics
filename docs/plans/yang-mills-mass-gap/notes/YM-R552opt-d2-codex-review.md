# YM-R552opt D2 independent review

Target: 4ea11f9e3, `notes/YM-R552opt-d2-corner-refinement.md`. Reviewer: Codex, different model family from the original Sonnet producer. Verdict: **REVIEW changes** (numerical result accepted at tested finite regulators, corrections to certification language and interpretation below).

## Result

- All 48 selected four-dimensional pair defects and both selected four-block-per-axis cube gap values match the producer's printed brackets within the preregistered absolute tolerance 5e-8. Every independent pair interval intersects its corresponding producer interval. Both cube points lie inside the producer intervals.
- The independently tested half-overlap cells and wider-overlap mass-four cell already force the registered global outcome UNRESOLVED. An independent decimal arithmetic reduction of the entire archived grid gives the same verdict, and all 58 printed criterion table rows from grid/E1/E2/E3 match to their displayed precision.
- At half overlap and ml=16, the independent upper cap on Lambda is +0.1419483, -0.1210061, -0.3795257 at n=10,12,14. At n=14, ml=32 and 64 the caps are positive. The latter requires g_4 above approximately 0.46885 using the tighter independent pair intervals (producer's sufficient threshold 0.5170); no cube gate is supplied there.
- For the finite nondegenerate Gaussian law the best bounded-test conditional-variance gate equals the linear gate. This follows from the conditional expectation action on all Gaussian polynomial subspaces; proof below. The same argument applies to a finite Gaussian with arbitrary fixed exterior values, since translating the conditional mean does not change the gate.
- The finite observations support a substantial loss of the corner-pair criterion under refinement. The data do not determine the asymptotic limit or exclude a fixed physical mass-length calibration for all meshes. In particular a positive cap without a lower cube bound cannot establish a criterion pass.

## Labels

- **Verified** (cross-family numerical reproduction at the selected fixtures, with round-to-nearest numerical margins): first three statements. The decimal reduction is exact arithmetic on the printed decimal endpoints up to decimal division and displayed precision. Cube results independently reproduce the points, with small Ritz residual, and use the producer lower bounds for a bottom-eigenvalue enclosure.
- **Conjectured** by the repository's paper-proof convention: the general Gaussian conditional-variance argument below. It is supplied as a complete argument for finite nondegenerate Gaussian laws. It is not a new gauge-law theorem or a kernel-checked formal result.
- **Inconclusive**: continuum calibration and any interacting/non-Gaussian application. The finite-regulator result and registered decision rule are unchanged.

## Evidence

Registration c5858242d and checker a6513f651 were committed before independent numerical acquisition or reading the producer source/output. Addendum 8be6a1bfe and fallback source 2d8013054 were committed after our own E3 width failure and before its retry. Both precede opening the producer output and note. The preregistration formula and disclosures are in `ledger/evidence/YM-R552opt-d2-codex/registration.md`. Informed predictions are explicitly distinguished there from implementation independence.

### 1. Derivation

Let X be a centered Gaussian with strictly positive definite precision Q in a finite domain D. If V is a block, R_V restricts to that block. For a linear observable f=c^T X,

    Var(f) = c^T Q^{-1} c,
    E[Var(f | X_{D minus V})] = c_V^T Q_VV^{-1} c_V.

This follows by completing the square in the conditional density in X_V: its conditional mean is -Q_VV^{-1} Q_V,DminusV X_{D minus V} and its covariance is Q_VV^{-1}. With B=sum_V R_V^T Q_VV^{-1} R_V, the linear gap is the smallest eigenvalue of Q^(1/2) B Q^(1/2), which is similar to BQ.

The centered linear Gaussian variables form a finite real Hilbert space H with the covariance inner product. Let p_V be the orthogonal projection in H onto the span of variables outside V. The Gaussian orthogonal decomposition X_lin=p_V X_lin+(I-p_V)X_lin has independent summands. Consequently, conditional expectation sends the Wick exponential exp(t X_lin - t^2 Var(X_lin)/2) to exp(t p_V X_lin - t^2 Var(p_V X_lin)/2). Equating coefficients and polarizing gives P_V = p_V^(tensor k) on the k-th symmetric Gaussian chaos, the subspace of orthogonalized homogeneous degree-k polynomials. These subspaces span L^2 of the finite Gaussian by completeness of Hermite polynomials. For each k>=1, on the full tensor product,

    0 <= p_V^(tensor k) <= p_V tensor I^(tensor(k-1)).

Summing and compressing to the symmetric tensor subspace yields sum_V P_V <= ||sum_V p_V|| Id on every nonconstant chaos. Writing the gate quadratic form as sum_V ||(I-P_V)f||^2 = <f,(N_blocks Id-sum_V P_V)f> proves that its L^2 infimum is attained on the first chaos. If the observable must be bounded, clip a minimizing linear observable and center the result. Clipping converges in L^2 and every conditional expectation is a contraction, so the variance quotient converges to the same infimum. There is no gauge quotient in the scalar fixture. If a later test space is restricted, this equality must be shown in that test space.

For two blocks V0,V1, write A=V0 minus V1 and C=V1 minus V0. On the first chaos, p_V0 and p_V1 project onto the spans of X_C and X_A. For two projections p,q onto subspaces, let T u=(pu,qu) with images in their direct sum. Then T^*T=p+q and TT^* has diagonal identity and off-diagonal operators p|Ran(q) and its adjoint. The largest eigenvalue is 1+rho where rho is the largest singular value of that off-diagonal map. Thus 2 Id-p-q has minimum eigenvalue 1-rho. Here rho is the largest singular value of Cov(X_A)^(-1/2) Cov(X_A,X_C) Cov(X_C)^(-1/2), as follows by choosing covariance-orthonormal coordinates. This is the canonical correlation.

For the pair there is a reflection in the center of the two cubes that swaps A,C. It is an isometry for their covariance metrics. The reflected regression is a single coordinate map whose square is the composition of the two regressions. If the regression matrices are Cov(A,C)Cov(C,C)^(-1) and Cov(C,A)Cov(A,A)^(-1), their product is similar to the product of the whitened covariance matrix and its adjoint; its top eigenvalue is rho^2. Thus the reflected regression has spectral radius rho. Its entries are nonnegative: it is a Dirichlet block inverse applied to nearest-neighbor face values. Only sites immediately outside the first cube influence the conditional right-hand side. Reflect those to F in A. The map factors as restriction to F followed by a full conditional solve; nonzero eigenvalues are preserved by reversing this factorization and acting on F alone.

For offsets with c nonzero coordinates, each feeding face in local coordinates has one coordinate n-1, the other c-1 shifted coordinates in [n,n+h), and unrestricted remaining coordinates. The outgoing boundary is the face with the corresponding coordinate n+h-1. Values are reversed along face coordinates by the reflection. This gives the independent implementation in `check.py:44-86`, while the dense covariance control in `check.py:89-111` constructs all union sites and whitens their exact finite covariance numerically. For the full cube `check.py:114-143` instead applies the symmetric first-chaos matrix by a full-domain square root and batched conditional covariance operations. The independent cube eigensolver supplies a Ritz point and residual rather than a separate bottom-eigenvalue certification.

The producer's Z-matrix argument is correct in exact arithmetic: M=QB has diagonal equal to the block multiplicity because Q_VV Q_VV^{-1}=Id. Off-diagonal contributions from a site exterior to V are nonpositive because all entries of Q_VV^{-1} are nonnegative. For k at least the maximal multiplicity, k Id-M is nonnegative and has spectral radius k-g by Perron-Frobenius and the real positive spectrum of M. Positive-vector row ratios therefore bracket g. The bound ||Q_VV^{-1}||_infinity <= (s+1)^2/8 follows already from the nonnegative barrier w(x)=x_1(s+1-x_1)/2 on the one-based cube and Q_VV w >= 1, using the zero exterior convention. This version applies in all validation dimensions. The registration's sum-over-axes barrier divided by 8 establishes the claim in four dimensions but its displayed proof with that denominator does not directly give Qw>=1 in d=1,2.

### 2. Numerical results

The two exact d=1 pair controls reproduce 1/3 and 1/8 with error below 1e-15; all four d=4 dense covariance controls agree with reflected-regression midpoints within 7e-14. The single-block cube control gives g=0.999999999999998. The independent main results compare as follows (distance is from independent interval midpoint, or cube Ritz point, to the producer's rounded printed bracket).

| Group | Fixtures | Interval intersections or cube point in bracket | Maximum distance | Maximum independent pair interval width |
|---|---:|---:|---:|---:|
| Dense d=4 controls | 4 | 4 | 0 | 8.57e-11 |
| Half overlap | 24 | 24 | 2.21e-11 | 9.92e-11 |
| Wider overlap | 8 | 8 | 2.28e-11 | 9.91e-11 |
| E2 / extension massless | 8 | 8 | 2.15e-11 | 4.12e-10 |
| E3 fallback | 4 | 4 | 1.83e-9 | 4.22e-8 |
| Cubes | 2 | 2 | 0 | — |

The initial group for extensions aborted at n=14,h=7,ml=32,class 3 because the independent interval width 8.78e-6 missed the registered cutoff. The later cases were skipped by that attempt. The preregistered fallback uses Arnoldi on the same face map and a componentwise inverse-residual margin, all four cases passed. The original failure remains a failure. Initial system Python also failed importing SciPy because of the NumPy ABI; no numerical output had been obtained. Retrying the unchanged checker in the existing repository virtual environment succeeded.

| n,h,ml | Independent cube point | Producer bracket | Independent Ritz residual |
|---|---:|---|---:|
| 2,1,4 | 0.928362671592915 | [0.928362671204, 0.928362671595] | 3.07e-11 |
| 4,2,8 | 0.991346690360458 | [0.991346672140, 0.991346690362] | 7.19e-11 |

At n=14,h=7 the independent E3 intervals are:

| ml | Class | Independent interval | Producer printed interval |
|---:|---:|---|---|
| 32 | 3 | [0.0144247443337748, 0.0144247443368114] | [0.014424744333, 0.014425619501] |
| 32 | 4 | [0.0160519757763929, 0.0160519757780975] | [0.016051975775, 0.016052556046] |
| 64 | 3 | [0.00203132139115386, 0.00203132164219531] | [0.002031321515, 0.002329777476] |
| 64 | 4 | [0.00254487940670029, 0.002544921523942] | [0.002544902294, 0.013978581863] |

The corresponding Arnoldi residual norms are 1.11e-12, 2.31e-16, 8.97e-14, 5.96e-16. For ml=64,class 4 the point is 0.00254490229598169, inside the primary bracket even though the center of our wider asymmetric ratio interval is 1.83e-9 below it.

### 3. Decision and criterion

`compare.py` independently parses the four production tables, checks their finite values and sizes, recomputes the registration ratio verdict and all 58 Lambda table rows, and recomputes the printed slope and fit diagnostics. 154 primary case records, 143 finite and 11 MEMORY-LIMIT records. For each available cell both registered ratio intervals are calculated with decimal endpoints. All rows agree within 5.00001e-5, as dictated by four-digit display rounding.

| h/n | ml=4 | ml=8 | ml=16 |
|---|---|---|---|
| 1/2 | mixed | growing | growing |
| 3/4 (both middle overlaps) | mixed | growing | growing |

The independent fixtures cover all three half-overlap cells and the wider-overlap ml=4 cell. For the half-overlap ml=4, independent ratio midpoints are 1.514784,1.268315 (class 3) and 1.502146,1.267989 (class 4), within 1e-6 of the archived ratio midpoints. The two wider-overlap middle choices have both first-step ratios above 1.5 and second-step ratios below 1.3. These independently identified mixed cells rule out both universal conditions of the registered global rule.

From Theorem B's coefficient formula (R552opt patch note Section 4), writing Lambda=(32/21)g_4-2/3-16 delta_3-6 delta_4, the exact positivity condition is g_4>7/16+(21/2)delta_3+(63/16)delta_4. An upper bound of 1 for the best g_4 holds by testing an outer-corner coordinate belonging to only one block: the variance cost is at most its own variance by conditional variance decomposition. The all-chaos equivalence then justifies using the same finite Gaussian linear gates for bounded functions. The primary decision's Lambda_cap uses the lower endpoints of the two delta intervals, and the required g_4 printed there uses their upper endpoints.

| n,h,ml | Independent Lambda_cap (upper) | Sufficient g_4 threshold (upper) |
|---|---:|---:|
| 2,1,4 | 0.2133867512 | 0.8599649455 |
| 4,2,8 | 0.3260057668 | 0.7860587169 |
| 10,5,16 | 0.1419483073 | 0.9068464246 |
| 12,6,16 | -0.1210061123 | 1.0794102629 |
| 14,7,16 | -0.3795257268 | 1.2490637619 |
| 14,7,32 | 0.5300350931 | 0.6521644702 |
| 14,7,64 | 0.8093724384 | 0.4688495057 |

The reproduced cube points and pair brackets at (2,1,4) and (4,2,8) yield numerical Lambda values 0.104225107 and 0.312819770, respectively. The primary finite lower bounds are positive. Negative caps are genuine failures of the sufficient criterion using these Gaussian gate inputs. A positive cap permits but does not establish a pass. This arithmetic review takes the coefficient formula of Theorem B as its input; its interacting-law defect-transfer theorem is outside this packet.

### 4. Changes requested for the original D2 note and registration

1. **Overstated continuum and threshold conclusion.** Result 4's last bold sentence and F4's accepted boundary claim overreach. Replace by the measured cap failures, positive caps and the unresolved continuum question. The last positive cube-backed result in the refined half-overlap series at ml=16 is n=6. A threshold of 0.907 at n=10 is conditional; no positive cube lower bound there establishes an upper endpoint of a pass/fail boundary in mu. At n=14,ml=64, the independent pair threshold is now 0.46885, again conditional on g_4. The exact canonical correlation satisfies 0<=delta<=1. Thus an unbounded logarithmic growth law is impossible, although a finite-range logarithmic trend is observed. Two specific fitted powers (1/n and 1/n^2) have worse prediction errors than the fitted logarithm and do not exclude all power-type saturation. The phrase "to within a few percent, a function of mu" should be revised to empirical dependence with substantial finite-mesh variation. For mu=2 the reported delta_3 at n=2 versus n=8 differ by about 30%.
2. **Certification scope.** The row-ratio theorem and exact Rayleigh-residual identity are valid. The evaluated margins are heuristic round-to-nearest bounds, not rigorous directed intervals. Moreover the implemented Rayleigh quotient at `Rust/exact-transfer/examples/ym_r552opt_d2.rs:381-410` uses a relative 1e-12 numerator/denominator inflation, while registration Section 3.4 specified 4 N u. The implementation also computes q=Qv in floating point without explicitly propagating that error into the exact-z block residual identity. Neither the fixed inflation nor the mass sensitivity experiment is a proof of real-arithmetic enclosure. Printed endpoints are rounded to nearest (12 decimals). Use numerical brackets evaluated with stated margins, and describe the Rayleigh implementation exactly. The independent finite-regulator reproduction supports the numerical verdicts but does not cure the certification gap. Also the stated universal absolute 1e-15 mass-rounding estimate fails in the E3 grid: at n=10,ml=64 the absolute error against rational (64/10)^2 is about 7.96e-15. The exact model is the stored d0, as intended.
3. **Operationalization details.** The code `decide:1260-1295` prints exploratory extrapolations for all half-overlap masses, even though the registered Section 4 specifies extrapolating only convergent cells. Label those as unregistered exploratory diagnostics. The code's wider-overlap growing predicate requires the same defect class to grow for both middle overlaps, whereas the prose allows a class to be selected in each middle choice. This makes no difference here since both classes grow in the relevant cells. The E3 WIDE explanation should not claim the 300-step Lanczos cap was reached in every wide case: e.g. n=14,ml=64,class 4 prints 72 Lanczos steps and 105 polishing sweeps with WIDE. The source's stagnation and width checks permit that outcome. Fix "12 cases" in E3/addendum 3 discussion to 12 per pair class or 12 (n,ml) combinations, i.e. 24 pair records.
4. **Gate equality.** The all-chaos reduction above closes the finite scalar Gaussian distinction between unrestricted bounded and linear-test gates, subject to its stated nondegeneracy and Gaussian test-space assumptions. Replace the original note's claim that the reduction remains unreviewed with a citation to this paper argument and its independent controls; no extension to the induced or native law follows.

### 5. Reproduction commands

From repository root, E is `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552opt-d2-codex`. Use a compatible existing Python/NumPy/SciPy environment, e.g. `.venv/bin/python` in the canonical checkout. Run each group in a separate capped process.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for group in controls half wide extension cube2 cube4; do
  (ulimit -v 524288; timeout 60s nice -n 19 python -u "$E/check.py" "$group") > "$RECEIPTS/$group.txt" 2>&1
done
(ulimit -v 524288; timeout 60s nice -n 19 python -u "$E/e3_fallback.py") > "$RECEIPTS/e3_fallback.txt" 2>&1
python "$E/compare.py" "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552opt-d2" "$RECEIPTS"
```

The extension command is expected to reproduce the original width failure unless the numerical environment changes. The registered fallback completes the remaining checks; preserve both outputs. The independent group wall times in seconds were controls 3.06, half 2.29, wide 0.94, extension 37.60 (failed width guard), cube2 1.42, cube4 39.26 and E3 fallback 3.80. Peak RSS 97,388 KiB (cube4). The desktop CPU was claimed and released with fresh ym-mon snapshots and a 512 MiB address-space cap. No GPU was used. Raw receipts including the failed import, width failure and the comparison output are retained locally; the summary, checker and reducer are versioned here.

## Not done / not checked

- Did not rerun the producer's full computational grid, validate command or reproduce every cube/extended pair independently. Checked the archived outputs, selected representative fixtures, theorem coefficient arithmetic and the producer's certification implementation.
- No directed-rounding interval solver, proof of the fixed inflation, asymptotic corner-gate limit, continuum mass-length threshold, interacting-law gate or Yang–Mills mass-gap statement.
- No master edit, integration or push.

## Resume here

The independent finite-regulator comparison and the registered global verdict are complete. Apply the wording and certification corrections in Section 4 before relying on the note. If rigorous interval certification of the primary grid is required, register a directed residual and row-ratio calculation as a separate bounded packet. Any continuum claim needs a separate analytic argument or stronger estimates; the present finite data and their fits cannot settle it.
