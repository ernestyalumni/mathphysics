# YM-N41 D0d. Exact invariant coordinates and a cap-one uniform row certificate design

## Result

For each of the six cap-one raw single-corner moment functions, its ancestor dependence reduces uniquely to 99 explicitly characterized invariant monomials. The raw mean has only 15 possible monomials. A six-variable rational chart with eight scalar-sign choices covers every simultaneous-conjugation orbit, including degenerate and central inputs, and every chart point is an actual triple of unit quaternions. After positive denominator clearing, each proposed signed moment inequality is a polynomial of degree at most four in each group of chart parameters. A deterministic 5-by-5-by-5-by-5-by-5-by-5 grid suffices to select 99 exact interpolation rows, and tensor-product Bernstein bounds on the rational charts can then certify the signed inequalities everywhere. The exact target functions, rounding-error charge, independent extraction controls and decision rules are given below. This is a paper and implementation design only.

## Labels

- **Conjectured** natural-language algebra and proposed interval certificate. No extraction, numerical sign cover, machine acquisition or new measurement in this packet.
- Inputs are the exact cap-one D0b/c finite contractions previously reproduced with different same-family implementations. Neither those fixtures nor the design establish the unknown uniform cap-one or all-spin sign.

## Evidence and setting

Read the D0 registration at `1ef9173a8`, the paper `ab3b2aed` on the multilinear Cartesian Y tensor, and the D0c cap-one diagnostic at sealed primary `a48baa485` (including its displayed target allocation for (16)). The independent source and exact results are in `ledger/evidence/YM-N41/d0_cartesian_full_cap1.py`, `d0_cartesian_physical_cap1.py`, and `d0-cartesian-physical-cap1-result.md` on the present branch. All 60 rounded physical raw values and 80 directed intervals matched the independently written spin-tensor reader. Coefficient rounding introduces a uniform raw absolute error epsilon<10^-12 for the true cap-one coupling, and the magnetic mean is bounded below by `(1-4 upper(c_1)^3)^3>1/8`. The full-spin tail allowance is outside the present design.

### 1. Exact invariant basis by multidegree

Write the three input quaternions (rims 12,13,23) as x_i=(a_i,v_i) with v_i in R^3 and a_i^2+|v_i|^2=1. Simultaneous conjugation acts by one proper spatial rotation on the three vectors. Use

    p=v_1·v_2,  q=v_1·v_3,  r=v_2·v_3,
    omega=v_1·(v_2 cross v_3),  d_i=1-a_i^2.

A cap-one rim factor has degree at most one in its own input x_i. The entire open kernel H_g is multilinear in its three inputs, and each raw replica moment is polynomial of degree at most two in each input separately. M has degree at most one in each input. All integrations use central frame laws, and the second replica rotation is one common Haar variable. Hence each raw function is invariant under simultaneous conjugation. This is true both for exact positive Wilson coefficients and for the fixed rounded rational coefficient functional.

The dimension and a basis can be obtained directly from the low-degree SO(3) representations, without an invariant generation theorem. After restriction to |v_i|^2=1-a_i^2, the one-quaternion polynomial functions of degree at most two have three scalar copies (1,a_i,a_i^2), two vector copies (v_i,a_i v_i), and one traceless symmetric rank-two copy (v_i v_i^T-|v_i|^2 I/3). These are respectively spins 0,1,2 under proper rotations. The singlet in three such spins has multiplicity one exactly when their triangle inequalities hold. Counting the multiplicities in the three-input tensor product gives 27 for all zero spins; 3*3*(2^2+1^2)=45 for one zero spin and two equal nonzero spins; 2^3+3*2^2+3*2+1=27 for all nonzero spins. Thus the invariant subspace has dimension 99. For degree at most one the corresponding scalar and vector multiplicities are two and one, yielding 2^3+3*2+1=15.

Each of the following 99 monomials is invariant and respects the degree ceilings:

    a_1^i a_2^j a_3^k p^l q^m r^n omega^s,

where all exponents are nonnegative integers, s is zero or one, and

    i+l+m+s <= 2,
    j+l+n+s <= 2,
    k+m+n+s <= 2.                                          (1)

For polynomial multiplication one reduces omega^2 to the Gram determinant

    Delta=d_1 d_2 d_3+2 p q r-d_1 r^2-d_2 q^2-d_3 p^2.

and replaces |v_i|^2 by d_i. These relations preserve the separate degree ceilings. The later independence argument and the dimension count show that (1) spans the full invariant space.

With s=0, the pairing exponents allowed by (1) have no edges (27 scalar choices), one single edge (36), one doubled edge (9), two distinct single edges (12), or three single edges (1). These yield 85 monomials. With s=1 there are 8 scalar-only choices and 6 choices consisting of one pairing and a possible scalar on the unused chord, yielding 14. Total dimension 99. With right sides one in (1), there are 8 scalar monomials, 6 one-pair terms, and omega, total 15 for M. In particular the remaining 84 M coefficients in the larger basis are zero exactly.

Uniqueness is crucial for independent coefficient comparisons. For a_1,a_2,a_3 strictly inside (-1,1), the symmetric Gram matrix

    G = [[d_1,p,q],[p,d_2,r],[q,r,d_3]]

is positive definite for an open nonempty set of (p,q,r). Every such G is realized by three vectors in R^3, and their two orientation choices have omega=±sqrt(Delta). If an invariant polynomial P(a,p,q,r)+omega Q(a,p,q,r) in our 99 terms vanishes on all actual ancestors, adding and subtracting its two orientation values gives P=Q=0 on the open six-dimensional set. A real polynomial vanishing on an open set is identically zero. This proves linear independence, and the coefficient vector is unique. Omitting odd-in-omega terms is invalid: for example the cap-one oriented rim mean control M(i,j,k)-M(i,j,-k)=2(4 alpha_1^2)^3 beta_1^3 eta^2(1+2 alpha_2), eta=(1-alpha_2)/4, is strictly positive at the nonzero rounded physical coefficients.

### 2. Six-dimensional rational charts that satisfy Gram constraints automatically

For each nonzero v_1 use one proper rotation putting v_1 along the positive first coordinate axis. The remaining rotations about that axis put v_2 in the first-second coordinate plane with nonnegative second component. If v_1=0 this arrangement is still possible by choosing axes using v_2 (or arbitrary axes if both vanish). If v_2 is collinear with v_1, its second component is zero and the azimuthal direction may be any fixed frame. The third vector is retained in the common frame. This covers all actual orbits, and only one rotation has been used.

For each quaternion use stereographic coordinates with an extra scalar-sign choice sigma=±1:

    D(t)=1+|t|^2,
    x_sigma(t)=(sigma (1-|t|^2)/D(t), 2 t/D(t)).              (2)

For every quaternion choose sigma agreeing with its scalar component (either at zero); then t=v/(1+|a|), so |t|<=1. With the common gauge just fixed, the three t groups have dimensions one, two and three. Let

    t_1=(s,0,0),
    t_2=(u,v,0),
    t_3=(w,z,h),
    (s,u,v,w,z,h) in [0,1] x [-1,1] x [0,1] x [-1,1]^3.     (3)

The unit-ball restrictions on t_2,t_3 are optional. Every parameter in the entire stated box yields a unit quaternion by identity (2), even if the scalar component then has the opposite sign from the chart label. Thus the extended box includes duplicates of valid physical configurations and no spurious Gram triples. The eight choices (sigma_1,sigma_2,sigma_3) give full coverage with the common orientation. Degenerate configurations lie on the boundary or in overlapping charts; no division by a possibly vanishing vector norm is used in evaluating the chart.

By separate degree at most two, any raw or signed-test moment F composed with (2), after multiplication by

    D_1^2 D_2^2 D_3^2 > 0,                                 (4)

is a polynomial of total degree at most four in each parameter group (s), (u,v), (w,z,h), respectively. Thus the coefficient space after chart substitution has at most (5)(15)(35)=2625 ordinary power terms, and each one-dimensional degree is at most four. For Bernstein bounds the full tensor box contains at most 5^6=15625 coefficients. One should retain the sparse group-degree structure for expansion, then materialize the rectangular Bernstein array only for a chosen box and signed test. Formula (4) fixes the sign without requiring further denominator estimates.

For an alternative six-invariant chart one may work directly on a_i∈[-1,1], |p|,|q|,|r|≤1 with all three two-by-two principal minors and Delta nonnegative. This is exactly the feasible Gram domain because every PSD 3-by-3 Gram matrix is realizable in R^3, and both orientations occur for Delta>0. If a signed polynomial is P+omega Q, a cell is certified when a rational lower P_L>=0 satisfies P_L^2>=D_U max(|Q_L|,|Q_U|)^2, using Delta upper D_U>=0, and the cell can be discarded when any principal-minor upper or Delta upper is negative. This is a valid alternative, especially for exploiting the small 99-term form, but (2)-(3) is the preferred first implementation because it enforces all Gram constraints identically and avoids square-root intervals and invalid geometry boxes.

### 3. Deterministic coefficient extraction with exact, realizable interpolation rows

Use the chart with sigma=(+,+,+). For s and v take the five rational nodes 0,1/4,1/2,3/4,1. For u,w,z,h take -1,-1/2,0,1/2,1. The full Cartesian product of 15625 nodes consists entirely of genuine rational quaternions. The interpolation matrix has columns ordered by the exponents in (1), evaluating the 99 invariants at each chart point. It necessarily has rank 99 over Q. Indeed, if a linear combination of its columns vanishes at the grid, multiply by (4); the resulting polynomial is separately degree at most four in every parameter. Fixing the other five coordinates and applying the univariate five-root criterion, repeatedly over all six parameters, proves that the polynomial vanishes on the whole parameter domain. The interior where s>0, v>0 and h nonzero has independently adjustable scalars and pairings and realizes both orientation signs on an open set. The uniqueness argument in section 1 implies that every coefficient is zero.

The following finite extraction procedure avoids 15625 expensive moment contractions:

1. Enumerate the grid in lexicographic order and greedily select linearly independent rows using exact modular row reduction. A rank-99 minor over a prime is also nonzero over Q provided its denominators are invertible. Freeze the prime(s) and denominator checks before running the selector. If a tested prime yields rank less than 99, retry the next predeclared prime or fall back to exact rational elimination on the same grid. Exhausting the fixed compute bound is recorded as unresolved. No arbitrary random points or rank guesses are needed. Freeze the selected 99 rational fixture coordinates, their ordered invariant matrix, and an exact rank certificate before evaluating moments.
2. Read the already sealed nine rounded coefficients, rather than redoing Bessel arithmetic at each point. Both independent contraction engines evaluate M,Z,U,V,U0,V0 at the 99 selected rows, using the same frozen physical cap-one coefficient table; preserve values as exact fractions. The verified D0c performance (30.10 seconds for 10 rows in the Cartesian reader, ~20 MiB resident) makes a small fixed 99-row extraction a feasible CPU target, estimated on the order of several minutes before linear algebra. This is an estimate, not a new timing. A prospective one-resource allowance of 900 seconds/512 MiB per reader plus a separately bounded selector and linear solve is reasonable; if unresolved, a separate registration can use modular moment contraction or direct sparse symbolic extraction. A primary and independent source freeze precedes any run.
3. Solve a single 99-by-99 exact rational system with six right-hand sides. Clear row denominators and use fraction-free elimination (Bareiss or a separately checked rational solve). Archive the ordered 594 coefficient records, including exact zeros, plus the raw rows and residual check. Require entrywise equality between independent coefficient readers or exact agreement of their full invariant polynomials. The M-specific 84 zero coefficients are an additional exact guard. No coefficient rounding is allowed during extraction.
4. Check all 42 full-rim physical D0c fixture moments against the extracted polynomials, and frozen held-out chart rows not from the selection grid, e.g. t=(1/3,-1/3,1/5,2/5,-1/7,1/4) with sigma=(+,+,+), and its h-reflection or scalar-sign reflected representatives. Check the oriented M difference at i,j,±k using the formula of section 1 with the rounded coefficients. The two-rim controls are for the separate extraction engine and must not be compared to a full-three-rim polynomial at a central third input (an active central chord still has its rim factor). Validate all interpolation residuals exactly.

The adopted rounded physical moments are exact rational polynomial values of the same cap-one kernel with the signed central-law adjustment. Their uniform difference from the true physical moments is handled afterwards by the D0c perturbation bound, not by interpolation of interval endpoints.

### 4. Signed test targets and uniform numerical coefficient allowance

Let hats denote the exact rounded-polynomial results, and let epsilon be the uniform absolute raw moment error in D0c. Its exact rational value is 6*8δ*5^5+5^6*((1+285δ)^11-1), δ=2/10^20. The physical cap-one M floor m_*>1/8 holds for all ancestors. Hence even Mhat-epsilon>0 uniformly (Mhat-epsilon >= M_true-2epsilon > 1/8-2epsilon).

Use the revised candidate allocation from the D0c paper: e_closed<=.03, e_open<=.04, u<=.06, w_invariant<=.025, w_total<=.10. These are exact terminating rationals, to be frozen before a cover. Their role is the sufficient criterion of N41 (16); the bound at these five constants is .100939/.8836<.1162. The cap-one fixture values pass those thresholds, but uniform validity is untested. For each target use one conservative lower signed polynomial:

    S_closed = (1+.03)(Mhat-epsilon)^2 - (U0hat+epsilon),
    S_open   = (1+.04)(Mhat-epsilon)^2 - (Uhat+epsilon),
    S_u      = (1+.06)(Mhat-epsilon)^2 - (Zhat+epsilon),
    S_w0     = (U0hat-epsilon)+(Zhat-epsilon)-(V0hat+epsilon)
                                      -(1-.025)(Mhat+epsilon)^2,
    S_w      = (Uhat-epsilon)+(Zhat-epsilon)-(Vhat+epsilon)
                                      -(1-.10)(Mhat+epsilon)^2.       (5)

If each polynomial in (5) is nonnegative on the complete domain, the corresponding cap-one inequality follows exactly by rearranging the ratio and using positive M and the raw error. This charges the coefficient rounding simultaneously with clipping the significant signed combinations, keeping the common cancellation in the polynomial itself; it avoids independently maximizing each moment over a box and then subtracting numbers of nearly equal magnitude. The higher-spin rim tail is not charged by (5).

Mhat has degree at most one per input, so its square and all polynomials in (5) have degree at most two per input. Extract Mhat once, multiply its exact invariant polynomial with itself, and reduce omega^2 by Delta. This allows conversion of each signed polynomial through (2)-(4) in the same finite basis. A reverse raw error allocation yields companion upper signed polynomials: replace Mhat-epsilon by Mhat+epsilon and reverse add/subtract raw epsilon signs in the first three inequalities; for the last two, use Mhat-epsilon and reverse the other signs. These upper tests are for certifying a negative target at a concrete input, if such an input exists.

### 5. Rigorous Bernstein cover and decision rule

For each of the eight sign charts form the exact denominator-cleared polynomial of each signed test from (5). Store exact rational power coefficients. On a parameter box B, transform each variable affinely to [0,1] and write the transformed polynomial as sum c_mu t^mu, with tensor degrees d_i<=4. Its tensor Bernstein coefficients are

    b_nu = sum_(mu<=nu) c_mu product_i [binom(nu_i,mu_i)/binom(d_i,mu_i)].

All transformations, comparisons and subdivisions may use rational arithmetic or directed intervals that enclose these rational coefficients. The Bernstein basis is nonnegative and sums to one on the unit box. Therefore the minimum coefficient is a valid lower range bound, and the maximum a valid upper bound. If every lower coefficient is >=0 for all five signed polynomials on B, the cell is certified. The polynomial denominator (4) is positive, so this certifies the actual cap-one targets on that chart cell. Use tensor de Casteljau subdivision at rational midpoints to reuse Bernstein coefficients; an exact interval/Horner precheck of the sparse polynomial is also safe before materializing a large coefficient array.

A deterministic prospective queue can start with the eight boxes (3), choose the longest normalized side (ties in fixed coordinate order), and bisect. Store a cell only with its exact rational bounds, chart sign, parent/split record and certified lower margins. The eventual implementation must register box, time and memory caps and a deterministic order before execution. A low cap that stops with any uncovered cells gives UNRESOLVED, even if every sampled ancestor was favorable. A negative lower bound of a conservative S polynomial is grounds to subdivide or test a candidate input; it is not a violation of the physical cap-one target. For a rigorous FAIL, evaluate the companion upper signed polynomial at a concrete rational chart point and require its upper value strictly below zero. Such a point is a valid quaternion fixture by construction. An exhaustive finite cover with all eight chart roots completely partitioned into accepted cells gives PASS for the five cap-one target inequalities. Archive the partition and margins for independent replay. A PASS remains valid only at K=1 and the fixed coupling; a FAIL of an allocated sufficient target would not refute an actual double-corner Wilson comparison or a different allocation.

For performance one may first use the six-invariant PSD-domain pruning of section 2 on the low-degree sparse form and use chart certification after near-boundary boxes resist; either approach must retain complete domain coverage. The simple eight-chart solution avoids any subtle accounting for discarded infeasible cells. Independent extraction and directed replay, including the orientation controls, are required before relying on the cap-one cover. No sign or runtime claim for this stage is made here.

## Not done / not checked

The selector, interpolation matrix solve, signed polynomial expansion and uniform Bernstein cover have not been executed or implemented. No uniform input-row result has been established for any cap. The revision of target allocation, if necessary, will require a separate registration. This design depends on the finite cap-one exact contractions and directed coefficient allowance already checked, and leaves the full-spin omitted-rim budget, the actual full shared-edge sign and the continuum question open.

## Resume here

The immediate finite next packet is two independently frozen coefficient-extraction readers and a fixed selector/rank scheme yielding the same 99 rational input triples. Compare all 594 exact coefficient fields and the held-out controls before building a separately frozen, bounded signed chart cover. Use one niced CPU per registered stage with resource checks and independent reduction; no device is claimed by this paper.
