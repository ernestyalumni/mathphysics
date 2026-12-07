# Four-time Wilson tests, charged flux and a neutral pair missed by elementary plaquettes

## Result

On the periodic one-site spatial cube with the full isotropic four-dimensional SU(2) Wilson action at β=1/2, the four-time polynomial p_q(X)=(q−X)(1−X)² with q=1/25 is positive semidefinite on the entire center-neutral space and has a negative direction in each of three nontrivial center sectors. Here X=T/λ₀ is the physical one-step transfer divided by its vacuum eigenvalue. There are also center-neutral two-adjoint states invisible to all elementary spatial plaquette words and their time translates. A difference of two explicit contractible Wilson loops detects one of those neutral sectors.

The exactly soluble electric limit on the same compact configuration space gives a different failure. At electric β=1 and q=1/50 one elementary plaquette passes the scalar four-time test. A matrix on the same plaquette and its single time translate has a negative direction. The test on the whole cyclic span and its single diagonal entry have different thresholds. An active isotropic four-dimensional Z₂ example gives an exact second comparison, including every neutral state.

## Isotropic compact SU(2)

There are three spatial SU(2) holonomies U_i modulo simultaneous conjugation. The three spatial plaquettes are commutators, with shifted magnetic weight M=exp(−βS), S=Σ_{i<j}(1−τ([U_i,U_j])), τ=tr/2. In unit-quaternion coordinates U_i=(a_i,v_i), one has τ([U_i,U_j])=1−2|v_i×v_j|². Let K be the normalized electric convolution, whose representation eigenvalues on link labels d are ρ_d=I_d(β)/I₁(β) with d the representation dimension. The full transfer T=√M K√M has the same nonzero spectrum as K^(1/2) M K^(1/2), also within each of the symmetries used below. It is positive, has norm at most one, and its unique positive vacuum is center and inversion invariant. The electric normalization and one-site parity decomposition are developed in mathphysics@33a7804:docs/plans/yang-mills-mass-gap/notes/YM-R84b-compact-periodic-seed.md:47–60.

The three center generators negate a single U_i. In the neutral sector all three labels d are odd. For β≤1 the electric norm outside its constant is at most ρ₃≤β²/24 by the Bessel series. Consecutive orders obey I_{d+1}/I_d≤β/[2(d+1)] term by term. Removing the magnetic image of the constant rank-one term shows λ_{neutral,1}≤ρ₃. A constant trial in K^(1/2) M K^(1/2) gives λ₀≥∫M≥exp(−9β/4) by Jensen and Haar quaternion integration.

In the sector odd on link i alone, χ₂(U_i)=2a_i is a normalized electric state of eigenvalue ρ₂. Its trial gives

    λ_{odd i,0} ≥ ρ₂∫χ₂(U_i)² M ≥ ρ₂ exp(−7β/4).

Indeed the χ₂² weight changes E|v_i|² from 3/4 to 1/2, leaving the independent uniform directions and the other radial laws unchanged. The three means in S therefore sum to (4/3)[2(1/2)(3/4)+(3/4)²]=7/4. Also ρ₂≥(β/4)exp(−β²/8) by the positive Haar series for the Wilson normalization. At β=1/2 these estimates give

    λ_{neutral,1}/λ₀ ≤ exp(9/8)/96 < 0.033,
    λ_{odd i,0}/λ₀ ≥ exp(−29/32)/8 > 0.0505.

This proves the q=1/25 assertion, including all neutral states, without resolving individual magnetic eigenvectors. At β=1 the charged eigenvalue still exceeds the highest neutral excitation by a factor at least 6exp(−7/4)>1.042, since ρ₃/ρ₂≤1/6. The positivity and negativity statements concern the eigenvalues of p_q on the specified spaces. A claim about a particular source requires its overlaps as well.

### A missing center-neutral pair and an operator detecting it

For distinct i,j define F_{ij}=a_i a_j(v_i·v_j). This is invariant under all centers and simultaneous conjugation. It changes sign under either inversion U_i→U_i⁻¹ or U_j→U_j⁻¹. It is an electric eigenfunction at ρ₃² because a_i v_i is a degree-two traceless harmonic on S³, a matrix coefficient of d=3. Equivalently 2a_i v_i is the antisymmetric part of the adjoint rotation matrix. The third link is trivial. The full transfer commutes with the three separate inversions: K depends on Euclidean quaternion inner products and S depends on squared cross products. Every elementary spatial plaquette and its vacuum are even in every inversion. Hence words in those plaquettes and their time translates remain even and miss this entire odd-odd-even neutral space.

There are three such pair sectors. In each, K^(1/2) M K^(1/2)≥e^(−6β)K gives an eigenvalue ≥e^(−6β)ρ₃². Since λ₀≤1, the full normalized thermal trace at period m is at least

    1 + 3[ρ₂ exp(−7β/4)]^m + 3[e^(−6β)ρ₃²]^m.

The last term survives center projection. The middle term disappears.

For distinct i,j,k take the Wilson observable

    W_{ij|k}=τ([U_i U_j,U_k])−τ([U_i U_j⁻¹,U_k]).

Both loops have zero winding vector and are contractible in the cubic torus cell complex. Haar averaging over U_k gives τ(U_iU_j)²−τ(U_iU_j⁻¹)²=−4F_{ij}, by conjugation averaging and the scalar quaternion product. Also ∫F_{ij}²=(E[a²(1−a²)])²/3=1/192. Thus ∫F_{ij}W_{ij|k}=−1/48 exactly in the electric vacuum. At any finite positive isotropic coupling, the odd-odd-even projection of W applied to the vacuum is nonzero: the corresponding projection of W itself is nonzero by this Haar identity, and multiplication by the positive invariant vacuum commutes with the projection. This gives a genuine Wilson source for the omitted neutral symmetry type. The magnitude of its overlap with the leading magnetic state in that type remains uncomputed.

## Exact compact electric test

Set the spatial coupling to zero, retaining the temporal Wilson coupling β. The vacuum is constant. On the same one-cell torus let P=τ([U_i,U_j]), X_i=a_i²−1/4, and D_i=v_i v_iᵀ−|v_i|²I/3. The exact decomposition is

    P=1/4 + X_i+X_j −(4/3)X_i X_j + 2 D_i:D_j.

Here X_i=χ₃(U_i)/4. After removing the constant, the spectral mass of P at r=ρ₃ is 1/8. Its mass at r² is 7/48. To check the latter, τ²=(1+χ₃)/4 and ∫χ₃([U,V])=1/3 by two character integrations, so ∫P²=1/3. Subtract 1/16 and 1/8. The scalar pair X_iX_j contributes 1/144 and the tensor pair D_i:D_j contributes 5/36. The vector pair F_{ij} has zero overlap. All three pair channels exist: End(V₃)=V_{spin 0}⊕V_{spin 1}⊕V_{spin 2}, and two labeled links can couple to a singlet in three ways.

On the plaquette alone the four-time form is

    (1/8)(q−r)(1−r)² + (7/48)(q−r²)(1−r²)².

At electric β=1, q=1/50, this exceeds 0.0004656, although r>0.03922>q. The test on the two vectors P and XP catches the failure: the combination (X−r²)P has an excited component only at r, and p_q annihilates its vacuum component. Its form is strictly negative. The single-plaquette cyclic excited radius is exactly r. The full radius is ρ₂>0.24019, attained by a winding fundamental character.

For all electric states, the multiplicity at labels (d₁,d₂,d₃) equals the number of triples of integer spins 0≤k_i<d_i satisfying the triangle inequalities. This follows by decomposing each End(V_{d_i}) into spins 0,…,d_i−1 and taking the single root gauge invariant. Each triple contributes (ρ_{d₁}ρ_{d₂}ρ_{d₃})^m to the vacuum-normalized trace. Keep only odd d_i for the full neutral trace. At β=1 the period-two full trace is in [1.19989807,1.19989809], while its neutral trace is in [1.00463788,1.00463790]. At period four the respective intervals are [1.01005931,1.01005932] and [1.00000710,1.00000711]. The sum includes neutral tensor and vector channels. The checker encloses all d>8 using the multiplicity bound d₁d₂d₃ and ρ_d≤(1/4)^(d−1).

## Isotropic Z₂ with two spatial sites

Use the active periodic 2-by-1-by-1 Wilson cube of mathphysics@dc04406:docs/plans/yang-mills-mass-gap/notes/YM-R84-shorter-period-seed.md:48–54 with w=exp(−2β)=1/3. The full transfer factors into an x-link block and two equal pair blocks. In each pair the even-center block, up to scale, is [[90,18],[18,10]]/81, with eigenvalues (50±2√481)/81. The two odd-center eigenvalues in this normalization are 8/9 and (8/9)/9. Set

    b=(50−2√481)/(50+2√481),     c=72/(50+2√481).

The complete neutral trace is (1+b^m)², and the complete trace is (1+(1/4)^m)(1+b^m+c^m+(c/9)^m)², both divided by the vacuum power. One active plaquette measures equality of the two transverse links at adjacent x sites. On the neutral block it is diag(1,−1) and connects the two distinct eigenvectors because the off-diagonal transfer entry is nonzero. Its cyclic excited radius is exactly b<0.066, whereas the full radius is c>0.767. In particular q=1/8 works for the entire four-dimensional neutral state space and fails on the full 32-state transfer. This finite group has no nontrivial adjoint representation. The compact SU(2) calculation above accounts for that separate physical effect.

## A candidate test on native Wilson boxes

Use bounded gauge-invariant spatial sources O_i and a time increment h in lattice units. For center-neutral sources project the periodic trace with Π₀=2⁻³Σ_g U_g, averaging the eight center insertions. At N>3h the measurable ratios

    C^N_ij(k)=Tr[Π₀ T^(N−kh) O_i* T^(kh) O_j]/Tr[Π₀ T^N],     k=0,1,2,3,

have a vacuum target C_ij(k)=⟨Ω,O_i*(T/λ₀)^(kh)O_jΩ⟩. Form M(q)=qC(0)−(2q+1)C(1)+(q+2)C(2)−C(3), and use the same combination for M^N. If u^0_t is the sum of all neutral nonleading ratios to power t, then

    |v*(M^N−M)v| ≤ 8(1+q) u^0_{N−3h} (Σ_i |v_i| ‖O_i‖∞)².

To see this, expand X=T/λ₀ in the neutral-sector trace for O=Σ_i v_i O_i. Each correlation differs from its vacuum value by at most ‖O‖²(u^0_{N−kh}+u^0_N)/(1+u^0_N). Summing the four absolute coefficients gives 4(1+q). The projected trace excludes charged flux exactly. Any neutral thermal contamination that has not been bounded remains in the error. On the small cube above, W_{ij|k} is a concrete addition to the elementary-plaquette and time-translated source matrix. On growing lattices one can build analogous contractible combinations from based closed holonomies within a specified physical region. The one-cell overlaps do not give their values on that family.

A local-gap input would bound the vacuum matrix below on an increasing collection of local words and translations with one q<1 at a fixed positive physical increment, through the cutoff limit and on a dense domain of the intended vacuum Hilbert space. A negative direction on any finite matrix falsifies that choice of q. Positivity on a single matrix supplies only those tested directions. The gap on charged finite-volume sectors and the density of the chosen local continuum words are separate questions.

## Labels and evidence

**Conjectured** for the paper derivations and their use in the physical program. **Reproduced** for the finite spectral and Bessel series evaluations. Run `python3 -B ledger/evidence/YM-R92/four_time_spectrum.py` from the plan directory. The output is in `ledger/evidence/YM-R92/four-time-spectrum.txt`.

## Not done / not checked

Independent cross-family review is pending. No cutoff-uniform lower matrix bound or density theorem has been obtained for continuum Wilson observables. The four-time computations here use finite spatial geometries, and the exactly resolved compact spectrum uses zero spatial coupling.
