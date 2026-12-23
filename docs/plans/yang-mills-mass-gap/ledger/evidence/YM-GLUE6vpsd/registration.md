# GLUE6v bounded exact finite PSD checker registration

**Prospective freeze.** Analytic design `a5759fa92`, independently accepted by same-model-family paper review `718cf17ea`. This packet registers one generic primary finite-table implementation (`finite_psd.py`), input fixtures (`fixtures.json`), exact decision rule, and predictions before any invocation. Native Wilson tables, continuum approximation errors, or GPU work are outside this registration. Independent computational source must be authored and frozen from this schema, the paper, and fixtures before either reader first consumes primary output.

## Input schema

JSON root has exactly two fields, `schema="glue6v-finite-psd-input-v1"` and `cases` array. Every case has a unique nonempty string `id` and `kind`; every mathematical rational is represented by its reduced canonical fraction string (integers use `"0"`, `"2"`, etc., denominator is always positive). Index all arrays from zero. Order is significant.

A `table` case has rational `q>=0` and either:

- direct normalized conditional masses `p[j][i]`, one shell row per \(y_j\) and entry per \(x_i\), strictly positive and sums one; and `nu[a][j]`, one shell prior per exterior and nonnegative entries summing one;
- or positive raw `density[j][i]`, positive normalized `source_weights[i]`, positive normalized `shell_weights[j]`, nonnegative `exterior_factors[a][j]` with nonzero exterior partition sums. Compute \(Z_j=\sum_i h_i L_{ji}\), \(p_{ji}=h_i L_{ji}/Z_j\), \(\nu_{aj}=k_j Z_j G_{aj}/\sum_l k_l Z_l G_{al}\).

Optional `features[i][k]` declares a restricted feature vector, one row per source symbol. If absent, use full \(n-1\) indicator coordinates \(F_i[k]=1_{i=k}\), \(0\le k<n-1\). Constant/dependent declared directions and one-symbol full quotient are valid. A `polynomial` case has only `id`, `kind`, `coefficients`, in ascending powers of \(u\), including at least one coefficient. These cases directly control the scalar sign-completion routine. The input order determines output order. No hidden randomization.

## Output and independently replayable certificate

Canonical JSON root has `schema="glue6v-finite-psd-certificate-v1"`, `input_sha256` (SHA256 of exact input bytes) and `cases` array in input order. The primary uses ASCII JSON with lexically sorted object keys, two-space indentation and final newline. Arrays preserve their mathematical order. Reduced fraction strings encode all mathematical scalars, including polynomial and matrix entries. Integer metadata (indices, dimensions implicit in array shapes, multiplicities, Sturm variations, signs and root counts) are JSON numbers. `status` is `PASS`, `FAIL`, `INVALID`, or `UNRESOLVED`. `FAIL` means a strictly negative exact witness, not invalid input or incomplete computation. A malformed envelope or an uncaught arithmetic error exits unsuccessfully; a partial or absent output cannot be accepted. Each valid `PASS` table must cover every exterior and every unordered distinct pair in lexicographic order. Failed tables may stop at the first failed endpoint or pair. A `INVALID` or `UNRESOLVED` case has `id,kind,status,reason` and no affirmative proof.

Each completed table record includes:

- `id,kind,status,normalized` with `p,nu,features,q,scope` (`full-source-quotient` or `declared-features`). Every field is reconstructible from input as specified above.
- `moments` in exterior order, each `{m,W,B,A}`. Compute \(m_j,S_j\) from \(p,F\), exterior mean \(m_a\), within covariance \(W_a\), covariance of shell means \(B_a\), and \(A_a=qW_a-B_a\) as in the paper.
- `endpoints` records `{a,pivots,terminal,status}`. `pivots` are sequential `{index,value}` from rational positive-diagonal Schur elimination, `index` refers to the original active coordinate. `terminal` is `zero-block` (including an exhausted matrix) or `negative-diagonal` or `zero-diagonal-offdiagonal`. Replay pivot values and Schur complement. An endpoint failure gives the exact witness in the table record.
- `pairs` records `{a,b,kernel,complement,status,status_reason}`. `kernel` lists rational vectors spanning the common kernel of \(A_a,A_b\), one vector per free coordinate of the reduced row-echelon matrix of their vertical stack. `complement` lists original pivot-coordinate indices, identifying rational unit-vector columns \(R\). A pair either fails with `status_reason="common-kernel"` (mean difference does not annihilate a kernel vector), passes with `status_reason="zero-quotient"` (zero complement and annihilation), or has `status_reason="polynomial"`, `D` and `sign`. `D` is the trimmed ascending coefficient list of \(\det(R^T[(1-u)A_a+uA_b-u(1-u)(m_a-m_b)(m_a-m_b)^T]R)\). On the positive interior complement the determinant has degree at most \(r+1\), where \(r=\text{len(complement)}\). The primary evaluates this rank-one corrected determinant at \(k/(r+1)\), \(0\le k\le r+1\), using positive denominator clearing and integer fraction-free Bareiss elimination, then interpolates exactly. Independent replay may use an alternative determinant or polynomial method. Verify the claimed basis of the common kernel, complement and polynomial independently.
- For a table `FAIL`, `witness={a,b,u,f,value}`. An endpoint uses `a=b`, `u=0`; a pair uses strict interior weight. Check `value=f^T M_ab(u) f<0` directly using the original moment matrices and mean difference. A common-kernel failure uses the midpoint. A polynomial failure reconstructs the test via the rational inverse of the positive affine matrix on the complement and lifts it to the original coordinates. Independent witness choice need not match.

A `polynomial` case has `D` (trimmed input) and `sign`, plus `witness={u,value}` for `FAIL`. Verify \(0\le u\le1\) and `value=D(u)<0`.

Sign certificate used by both polynomial and pair records:

- For the identically zero polynomial, `{method:"identically-zero",status:"PASS"}`.
- Otherwise `{method:"sturm",status,left_power,right_power,P,sign_at_zero,factors,odd_root_count}`. Remove maximal endpoint powers \(u^s(1-u)^t\) (note the sign of the latter factor), yielding `P` with both endpoint evaluations nonzero. `sign_at_zero` equals the sign of \(P(0)\). Each `factors` record `{multiplicity,factor,variations_zero,variations_one}` lists a monic square-free factor with positive multiplicity, ordered by increasing multiplicity; factors are nonconstant and pairwise coprime, the product with those powers reconstructs monic \(P\). The variation counts are computed from the ordinary rational Sturm sequence of each factor, evaluating at zero and one and skipping zero terms. Positive normalization of remainders does not change these counts. `odd_root_count` is the sum of zero-minus-one variations for odd multiplicities only. Independent replay must derive the counts and verify square-free factorization, not trust reported signs. `PASS` exactly when `sign_at_zero=1` and `odd_root_count=0`. This allows even-multiplicity interior zeros, nondyadic tangencies and zero endpoint slack. If failure, the corresponding negative witness is mandatory. Independent rational witness selection may differ.

## Work and limits

One desktop CPU, single standard-library Python process, nice 19, external cap 90 s wall / 256 MiB address space, no accelerator. Fresh ym-mon sample and claim/release in STATUS before acquisition; register independent reader and fixture admission first. No trial runs or import checks before both source freezes. Internal limits: 1 MiB input, 64 cases, 16 source cells, 32 shell cells, 16 exteriors, 12 declared/full quotient dimensions, degree 13 direct scalar polynomial, 128-bit input numerators/denominators, 32768-bit checked intermediates, 256-step rational negative-region search, and 256 KiB serialized certificate per case. A limit hit reported inside a case is `UNRESOLVED`. External timeout, failure or partial certificate invalidates the acquisition as a whole. Preserve first failures. There is no claim of practical high-dimensional exact feasibility or a Wilson approximation from these caps.

## Frozen analytic predictions

34 cases. The preregistered success condition is an exact independent validation of the input hash, coverage, all expected statuses, normalized weights, all exterior covariance forms, each represented pair's determinant and sign certificate, and each strictly negative rational witness. `FAIL`, `INVALID` and `UNRESOLVED` in the designated controls are expected outcomes, not checker failure. A change to any prediction or source after opening results requires a separately recorded amendment and fresh acquisition gate.

| Case | Expected | Predicted exact control |
|---|---|---|
| two-exterior-fail | FAIL | Both endpoint slacks 3/320, midpoint slack -1/160 for unit test |
| two-exterior-tangent | PASS | D=(2u-1)^2/64 |
| two-exterior-common-kernel-fail | FAIL | Both endpoints zero, midpoint -1/64 for unit test |
| rare-strict | PASS | Uniform odds 199/30000 < 1/100 |
| rare-sharp | PASS | Second endpoint zero |
| rare-endpoint-fail | FAIL | Second endpoint slack -1/160000 for unit test |
| singular-common-kernel | PASS | Kernel first coordinate, rank one, D=(2u-1)^2/64 |
| singular-complementary-kernels | PASS | Kernel empty, rank two, D identically zero |
| three-exteriors | PASS | All three pairs; balanced exterior reaches 1/3 |
| endpoint-zero-diagonal-fail | FAIL | Slack diagonal zero, off-diagonal -1/16; f=(1,1) gives -1/8 |
| endpoint-schur-lift-fail | FAIL | Slack diagonal 1/32, off-diagonal -1/16; f=(2,1) gives -3/32 |
| full-rank-three | PASS | Full three-indicator complement. All conditional masses between 1/16 and 9/16 give total/reference variance ratio at most 9/4 and residual/reference ratio at least 1/4; odds ≤8 <9 |
| parity-restricted | PASS | Two sign features, B=0 at q=0 |
| parity-full-fail | FAIL | Full parity mode has B=1/4,W=3/4 |
| parity-full-sharp | PASS | Full odds 1/3 |
| weighted-raw-tangent | PASS | Z=(2,3), exact normalized p and nu match two-exterior-tangent |
| constant-source | PASS | Zero-dimensional quotient |
| constant-channel | PASS | A=0, d=0, zero rank |
| invalid-mass | INVALID | Direct conditional row sums 3/4 |
| invalid-noncanonical | INVALID | q supplied as unreduced 2/4 |
| invalid-zero-source-mass | INVALID | Conditional mass zero |
| invalid-zero-exterior-partition | INVALID | Exterior total weight zero |
| full-quotient-cap | UNRESOLVED | 13 full indicator coordinates exceed cap 12 |
| nondyadic-tangent | PASS | (3u-1)^2, interior root multiplicity 2 |
| endpoint-and-tangent | PASS | u(1-u)(3u-1)^2, endpoint powers 1,1 and one double interior root |
| endpoint-powers | PASS | u^2(1-u)^3, endpoint powers 2,3 |
| two-odd-roots | FAIL | (u-1/3)(u-2/3); both roots simple and interior |
| even-and-odd-root | FAIL | -(3u-1)^2(2u-1); interior multiplicities 2 and 1 |
| negative-near-zero | FAIL | u(1-u)(u-1/3); remaining sign at zero negative |
| narrow-negative | FAIL | (u-1/3)(u-1000003/3000000), narrow interior interval |
| identically-zero | PASS | D=0 |
| positive-constant | PASS | D=2 |
| negative-constant | FAIL | D=-2 |
| polynomial-degree-cap | UNRESOLVED | Degree 14 exceeds cap 13 |

Predicted totals: 17 PASS, 11 FAIL, 4 INVALID, 2 UNRESOLVED. The direct polynomial control with tangent root at 1/3 cannot be resolved by finite dyadic Bernstein leaves alone. The parity fixture explicitly distinguishes restricted-feature coverage from the full quotient.
