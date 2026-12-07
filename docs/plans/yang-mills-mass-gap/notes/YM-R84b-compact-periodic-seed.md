# Compact SU(2) certificates at finite coupling on periodic spatial tori

## Result

For the complete four-dimensional isotropic SU(2) Wilson transfer on a periodic spatial cube of side 10, take the short period m=5. The original seed aspect is L=2m. At β=13/100 the shorter Wilson periods 1,2,3,4 meet the sufficient test of YM-R84. At β=3/20 the complete vacuum-normalized excited trace at period 5 is below 0.00966 directly. Both give H₅<1/45 in every short-axis orientation. The cubic proof below keeps the magnetic weight arbitrary and uses the electric support of gauge-invariant states. It does not pay an exponential comparison cost for the whole magnetic action.

For an additional intermediate-coupling check take the periodic one-site spatial cube. Its three spatial plaquettes are genuine SU(2) commutators. The YM-R84 certificate holds at β=1, m=48 and at β=2, m=768. These elongated boxes test the compact interaction and do not have the original seed aspect. All results concern complete traces on physical states.

## A uniform magnetic comparison on the cube

Give each spatial link probability Haar measure. On the gauge-invariant Hilbert space the normalized electric transfer K is a product of one-link convolutions. Its eigenvalue on a spin-network state is the product of ρ_d=I_d(β)/I₁(β) over its links labeled by representation dimension d. Vacuum links have d=1 and ρ₁=1. This follows by SU(2) character orthogonality applied to exp(β tr(U)/2). The Bessel series gives ρ_d≤(β/2)^(d−1)/d!≤(β/4)^(d−1) by comparison term by term.

Write the full transfer, up to an irrelevant scalar, as T=hKh, where h² equals the positive magnetic slice weight divided by its Haar expectation. With φ ranging over an orthonormal spin-network basis and k_φ the electric eigenvalues, T=|h⟩⟨h|+Σ_{φ≠1} k_φ|hφ⟩⟨hφ|. Its top eigenvalue is at least one. With r_j=λ_j/λ₀ and u_t=Σ_{j≥1}r_j^t,

    u₁ ≤ Tr T−1 ≤ sup_X Σ_{φ≠1} k_φ |φ(X)|².                        (1)

The series consists of nonnegative diagonal terms and is summable on a fixed graph. This comparison is sensitive to local cycles. Individual link oscillations alone miss the gauge constraint.

Fix a connected support with v vertices and e occupied edges. A degree-one vertex has no local invariant at a nontrivial label, so the support contains a cycle. On a spanning tree gauge-fix its v−1 links to identity. The remaining e−v+1 chord variables have product Haar law and residual simultaneous conjugation. At fixed labels, restriction of the orthonormal gauge-invariant functions remains isometric and lies in the tensor product of the chord matrix-coefficient spaces. The sum of their squared evaluations is at most the full diagonal of that chord space, namely ∏_{chords} d² by matrix unitarity. The internal tree labels still carry their electric factors. For a disconnected support, gauge-fix a tree in each component and use the same bound. Thus for t=β/4<1 we can charge each tree edge A and each chord B, where

    A=t/(1−t) ≥ Σ_{d≥2}ρ_d,     B=(1+t)/(1−t)³−1 ≥ Σ_{d≥2} d²ρ_d.

Choose a simple cycle of length l in the connected support. Extend the cycle to a spanning connected graph with exactly one cycle by a forest rooted on its l vertices. Dropping a fixed cycle edge gives the spanning tree of (1). The cycle costs A^(l−1)B, and each attached vertex costs A. On v selected vertices the degree-six lattice has at most 3v internal edges, of which exactly v are already in the cycle and forest. Summing all optional chords costs at most (1+B)^(2v). Overcounting the choices of cycle, forest and chords gives an upper bound since every contribution is positive.

There are at most four available child directions at a cycle vertex and five at any new vertex after excluding its parent. Set p=A(1+B)². If 0<z<1/5 and p≤z(1−z)^4, the rooted subtree sum for one available direction is at most Q=1/(1−z). Indeed 1+pQ⁵≤Q, and iteration from one bounds every finite rooted subtree. Allowing repeated lattice positions increases this bound. A fixed cycle therefore costs at most (B/A)[pQ⁴]^l≤(B/A)z^l.

Write C_k for the number per site of nonbacktracking closed walks of length k including the closure turn. A simple unoriented k-cycle gives 2k oriented starting positions. All connected supports together have weight at most

    D = L³ (B/A) Σ_{k≥1} C_k z^k/(2k).

The sum of products for unordered disjoint components is bounded by exp(D)−1 after dropping exclusion. Together with (1),

    u₁ ≤ exp(D)−1,        u_j ≤ u₁^j for integer j≥1.               (2)

## Evaluation at the original aspect

The checker uses exact integers for C_k through k=12, with both the vertex and the last oriented edge in its recursion. An independent enumeration counts ordinary lattice returns by their three coordinate walks, removes immediate reversals, then subtracts nonempty cyclic tails. On the 10³ torus the nonzero counts through that length are 24,264,4584,88566,1752096 at k=4,6,8,10,12. In particular C₁₀ and C₁₂ already include windings. Comparing with the 29³ cube, where a length ≤12 cannot wind, gives 6 and 1296 returns per site with nonzero winding at those two lengths. The tail of the sum before the factor L³ B/A is at most 3·5¹²z¹³/[13(1−5z)] since C_k≤6·5^(k−1). That tail includes all longer wrapping supports.

- For β=13/100 use z=11/200. The rooted-tree inequality holds and u₁<0.12428<1/8. Use b=1,n=4,m=5 in the YM-R84 test. Its unshifted witness has F=1−κs₁, s₁=Z₃/Z₄^(3/4)≤1+u₃. For κ=997/1000, (2) gives F>0.00108 and (κ^(−4)−1)^(5/4)<1/90.
- For β=3/20 use z=71/1000. The same comparison gives u₁<0.39532 and u₅<0.00966<1/90 by (2). Every 0≤β≤3/20 obeys this same bound: keep the electric majorants A,B evaluated at 3/20 throughout the calculation. At β≤13/100 one may instead keep the smaller majorants of the first test. In these finite controls the direct bound (2) already suffices; at 13/100 it gives u₅<0.000030. The shorter-period test demonstrates its applicability to the same Wilson traces.

The R84 affine witness and its normalization are in mathphysics@99a6ee4:docs/plans/yang-mills-mass-gap/notes/YM-R84-shorter-period-seed.md:11–28. The original program threshold is in mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R21-wider-short-side-seed.md:3–13. The crude total-action strong-coupling comparison in mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-G02-strong-coupling-instance.md:19–28 addresses a different seed.

## One-site compact checks at intermediate coupling

Let x=(U₁,U₂,U₃). Use probability Haar measure in each SU(2) coordinate. The common gauge group acts by simultaneous conjugation. Write M(x)=exp(−βΣ_{i<j}(1−τ([U_i,U_j]))) with τ=tr/2. Each U_i→−U_i commutes with M and K. Use the unnormalized electric kernel exp(βΣ_i τ(U_iV_i⁻¹)) in the following comparison. Neutral parity projection replaces the three factors by cosh, giving a kernel g(x,y) between 1 and C=cosh³β before multiplication by √M at each endpoint. Gauge averaging preserves these bounds. The kernel in a charged parity sector replaces at least one cosh by sinh, so its absolute value is at most tanh(β) times the neutral kernel. The vacuum is neutral by positivity. Taking absolute values of test functions bounds every charged eigenvalue ratio by tanh β.

For the second neutral eigenvalue, set c=2C/(1+C). Pointwise |g−c|≤[(C−1)/(C+1)]g. On the subspace orthogonal to √M one can subtract the rank-one kernel c√M(x)√M(y) in the Rayleigh quotient. Taking absolute values gives a neutral ratio bound (C−1)/(C+1). The neutral trial √M has Rayleigh quotient at least ∫M; the full gauge-projected diagonal is at most exp(3β)M. Consequently

    r_j ≤ q=max(tanh β,(C−1)/(C+1)) for j≥1,
    u_t ≤ (exp(3β)−1) q^(t−1).                                       (3)

At β=2 the rational checks give q<193/200 and u₂₈₈≤(exp(6)−1)(193/200)^287<0.01460, using the unrounded trace prefactor. Take b=96,n=384,m=768 in YM-R84. Then s₁=Z₂₈₈/Z₃₈₄^(3/4)≤1+u₂₈₈<50/49. Its unshifted witness with κ=49/50 certifies u₇₆₈<0.0071. For growing m on this fixed one-site geometry, 1−q≥exp(−3β) since C≤exp(3β) and 1−tanh β≥exp(−2β). Equations (3) and the same choice b=⌊m/8⌋ certify the seed eventually for β≤a log m with 0≤a<1/3.

At β=1 a separate deflation of the lowest three electric states improves the period. Return to the normalized K and set m₀=∫M. Jensen gives m₀≥exp(−9/4)>1/10: in unit-quaternion coordinates τ([U,V])=1−2|Im U×Im V|², whose Haar mean is 1/4. A vacuum trial in K^(1/2) M K^(1/2) gives λ₀≥m₀. The neutral electric restriction outside its constant has norm ≤1/24. Sectors with at least two odd links have norm ≤1/16. In a sector with exactly one odd link i the leading electric state is the single normalized class character χ₂(U_i), with eigenvalue ρ₂≤1/4. All other states there have electric ratio at most max(1/192,1/96)=1/96, since their labels include d≥4 on i or d≥3 on another link. These upper bounds use the Bessel series above and M≤1.

In the one-odd sector the leading rank-one term after magnetic multiplication, divided by m₀, has norm ρ₂ E_M χ₂(U_i)², where E_M uses M/m₀. Conditionally on the other links and the direction of Im U_i, X=(Re U_i)² has its Haar beta(1/2,3/2) distribution tilted by exp(sX) for 0≤s≤4. Its mean increases with s because the derivative is its variance. At s=4 the mean is <7/12 by the positive Taylor sums in the checker, using E_Haar X^k=Catalan(k)/4^k. Since χ₂²=4X, the normalized sector norm is at most 7/12+10/96=11/16. The neutral nonleading eigenvalues are bounded by 10/24 by removing the neutral constant electric rank-one term. Repeating min-max after removing that term and all three one-odd characters from the full transfer gives r_j≤5/8 for j≥4. Thus u₁₈≤3(11/16)^18+20(5/8)^17<0.01031, using u₁≤e³−1<20 from (3). With b=6,n=24,m=48 the unshifted κ=49/50 witness certifies u₄₈<0.0071. Here and at β=2 the direct one-site estimates already suffice at the target: u_t≤u_s^(t/s) for t≥s applied at s=18 and s=288 gives both claims without the shorter-period witness.

## Scaling and remaining physical input

The rooted-cycle bound in (2) has D proportional to L³ at fixed β. This particular one-period supremum necessarily loses uniformity: at a flat configuration the 3L³ distinct fundamental elementary plaquette characters alone contribute 12L³ρ₂⁴ to (1) for L≥5. If one insists on an upper bound below one for this one-period supremum as L grows, then ρ₂≤12^(−1/4)L^(−3/4). Since ρ₂ is the expectation of the scalar quaternion under the electric tilt, it strictly increases with β (its derivative is a positive variance), and ρ₂=β/4+O(β³) at zero. Thus this method requires β≤[4·12^(−1/4)+o(1)]L^(−3/4), with coefficient about 2.15. This ceiling concerns the one-period supremum only. In particular a trajectory β tending to infinity of order at most log L does not keep that supremum small. The fixed one-site logarithmic window also does not control a growing transverse cube. A possible refinement is to retain the conventional low plaquette spin networks as a matrix and bound its operator norm and the higher-support tail separately at a positive temporal period. This requires cutoff-uniform connected correlations at the actual isotropic magnetic coupling. None of the finite certificates supplies such a bound.

## Labels and evidence

**Conjectured** for these paper derivations under the program convention. **Reproduced** for the stated integer and rational evaluations of the displayed bounds. Run `python3 -B ledger/evidence/YM-R84b/compact_certificate.py` from the plan directory. The output is recorded in `ledger/evidence/YM-R84b/compact-certificate.txt`. The cubic calculation uses a positive support bound and includes every representation through its summable remainder. The one-site center-sector comparison includes all neutral and charged states.

## Not done / not checked

Independent cross-family review is pending. There is no estimate here at intermediate coupling on the original 2m:m aspect, and no continuum trajectory or continuum mass gap has been obtained.
