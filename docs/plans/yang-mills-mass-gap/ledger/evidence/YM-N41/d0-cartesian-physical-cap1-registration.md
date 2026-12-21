# D0c independent directed physical cap-one fixture freeze

D0c extends the previously frozen independent Cartesian full-rim prototype (D0b) to the isotropic central coefficient table at beta_t=beta_s=11949/5000. Use exactly the ten D0b fixtures, K=1, the single `physical` regime, and six unnormalized moments, giving exactly 60 common CSV keys. All source and rounding/enclosure rules are frozen before any D0c execution; no primary D0c source or result has been opened. The new Python reader reuses the same independent Cartesian contraction and adds only immutable rational coefficient-table support to the existing helper. The helper's original formal/Haar branches and all prior contraction code are preserved.

## Positive factored coefficient enclosure

For x=beta/2 and w=x², independently sum H_n=sum_{k>=0} w^k (n+1)!/[k!(n+k+1)!] for k=0 through 48 inclusive, using the recurrence term(k)=term(k-1) w/[k(n+k+1)]. The first omitted term is t49, and the ratio from t49 to t50 is w/[50(n+51)], bounding all later ratios. Multiplying the positive partial sum and its geometric tail upper by x^n/(n+1)! gives L_n,U_n for I_(n+1)(beta)/x. The central coefficient interval is [L_n/U_0,U_n/L_0] for n=1,...,8. Normalize c0 exactly to one. Use the shared rounding convention \(\hat c_n=\lfloor10^{20} L_n/U_0\rfloor/10^{20}\). Assert every coefficient interval has width strictly below 10^-20 and every exact rounded error is bounded by δ=2/10^20. Central indices above eight are not accessed by the cap-one moment contraction.

Output coefficient CSV `n,lower_num,lower_den,upper_num,upper_den,rounded_num,rounded_den` for nine entries. Common raw CSV uses the existing D0b header and ordering, single regime `physical`, 60 exact rational numerators/denominators. A separate enclosure CSV has header `K,regime,subset,fixture,quantity,lower_num,lower_den,upper_num,upper_den` and ordered quantities M,M2,e_open,e_closed,u,w_total,w_invariant,t (80 interval rows).

## Directed perturbation enclosure for the physical cap-one moments

For each temporal or magnetic frame law, the signed density adjustment

    Δk(q) = sum_(n=1)^8 (n+1)(ĉ_n-c_n) χ_n(q)

changes precisely its listed central coefficients, preserves total mass one, and has normalized Haar L1 norm at most 285δ because |χ_n|<=n+1 and sum_(n=0)^8 (n+1)^2=285. Each Cartesian frame polynomial of degree at most eight has matrix coefficients only in irreducible spins through twice-spin eight, by fundamental tensor products. Thus the rounded table's exact moment in the implementation is represented by these signed perturbations of the true positive frame laws. The common Haar rotation is unchanged. There are at most eleven perturbed factors (Z has one shared, four nonshared temporal frames and six independent magnetic coordinates). Every active cap-one rim density has magnitude ≤5 both before and after rounding, as c_1,ĉ_1∈[0,1]. Its pointwise change is ≤8δ, from 4|c_1²-ĉ_1²|≤8δ. At most six such rim terms occur across the replicas.

First change the rim polynomial while all laws remain true probabilities. Its sup error is at most 6*8δ*5^5 by telescoping the factors. Next change up to eleven frame densities while using the rounded rim polynomial, which has sup at most 5^6. Telescoping the signed product measures and using the individual L1 bound yields total error

    ε = 6*8δ*5^5 + 5^6[(1+285δ)^11-1].

This is the uniform raw physical cap-one moment allowance for each M,Z,U,V,U0,V0, including rotated moments and the independent-output Z. The registered rational decision is ε<10^-12. This bounds the physical cap-one regulator; omitted higher rim labels are absent from this certificate.

For isotropic α_1=β_1, integrating each magnetic chord independently at fixed temporal frames gives a rim mean ≥1-4α_1^3. It is positive since α_1<1/2, established by the directed coefficient interval. With at most three active rims, the full true M is bounded below by (1-4 upper(c_1)^3)^3>1/8. Intersect this lower with the raw M±ε interval and square positive endpoints to get M2. All remaining physical cap-one quantities use ordinary outward exact interval arithmetic with this positive denominator:

    e_open=U/M²-1, e_closed=U0/M²-1, u=Z/M²-1,
    w_total=1+(V-U-Z)/M², w_invariant=1+(V0-U0-Z)/M²,
    t=(V-U)/M².

Assert every width in all 80 intervals is <10^-6. All signed numerator interval endpoints are carried through four quotient endpoints, without a positivity shortcut. Also assert all six exact rounded moments agree under the two full rational gauge/permutation transformations; the three two-rim fixtures are independently checked against the older Cartesian factorized two-rim path at the same rounded physical coefficients.

## Freeze and execution

After both D0c source freezes have been confirmed by the PI, take `ym-mon -1`, claim one niced CPU in the coordination log, and run once under 300s / 512MiB:

    (ulimit -v 524288; timeout 300s nice -n 15 python3 -B d0_cartesian_physical_cap1.py --coefficients "$COEFF" --moments "$RAW" --ratios "$RATIOS")

Choose fresh distinct local CSV outputs on the mounted Expansion drive, retain stdout, stderr, exit status and exact checksums. After independent and primary result seals, compare all 60 raw rational keys exactly and all nine rounded central coefficients. Coefficient enclosure bounds may be compared as exact rationals where both methods agree; the required rounded coefficients are identical. Any discrepancy or failed control is preserved and requires a documented correction freeze before rerun. No GPU, hosted call, omitted-rim-spin bound application or uniform row sign follows.
