# Center and within-sector cover entropy as two local energy comparisons

## Result

On every finite periodic four-dimensional fundamental SU(2) Wilson lattice the full temporal cover cost splits into two nonnegative costs. Their derivatives along the isotropic coupling path are differences of the average one-face energy in three positive ensembles. The middle ensemble consists of two short replicas with a shared center twist. The positive angle measure of YM-G03e expresses each of these differences exactly in terms of its original face-source responses. To prove a small cover cost on a growing box one must control the *volume-scaled, coupling-integrated difference* of these means.

For every fixed periodic four-dimensional seed box and every tolerance between zero and log 8, a positive-coupling interval passes the center-only test and fails the full test. Such intervals occur also on a joint growing sequence if the temporal aspect may vary.

A genuine two-dimensional compact SU(2) Wilson control separates the two costs at the numerical tolerance 1/45. On the finite 1024×512 torus at β=175195, the center cost lies below the tolerance and the full cost above it. This separation persists on a growing sequence with fixed aspect and A/β→2log(192/43), where A is the short area. The four-dimensional comparison is exact at finite size. The two-dimensional example addresses the logical inference from center purity to full purity.

**Conjectured** for the new paper deductions pending independent review. **Reproduced** for exact-arithmetic enclosures at the finite and limiting control points.

## The middle ensemble on a four-dimensional periodic box

Fix a short periodic time length m and a periodic spatial three-torus. Let W be the number of sites on the short spacetime box, P=6W its number of faces, and let Z_q(m) be the shifted, electric-normalized Wilson partition with a temporal center sheet specified by q∈{0,1}³. Write Z=Z_0(m) and Z_D=Z_0(2m), where D here denotes the double time period. The physical transfer T is positive and commutes with the three spatial center flips. Its Fourier sector probabilities in the short trace are

    w_e = Tr(Π_e T^m)/Z = (1/8) Σ_q (−1)^{q·e} Z_q(m)/Z.

The twist equals an insertion of the product of spatial center flips in the time trace. This is the finite transfer identification used in YM-R83c. Every Z_q has the positive Wilson integral with a prescribed sign on its sheet. Introduce

    M = (1/8) Σ_q Z_q(m)²,                  κ_q = Z_q(m)² / Σ_j Z_j(m)².

Sample q with probability κ_q, then sample two independent short q-twisted lattices conditional on q. This gives a positive joint ensemble with partition M when the reference law of q is uniform. Parseval gives M/Z²=Σ_e w_e². Define the center and within-sector contributions by

    H_c=log(Z²/M),                 H_w=log(M/Z_D),                 H=H_c+H_w.

The complete state ρ=T^m/Z is block diagonal in the center charges. Its squared Hilbert–Schmidt norm obeys Tr ρ²≤Σ_e w_e²≤1. Consequently both H_c and H_w are nonnegative. More precisely exp(−H_w) is the mean within-sector purity with weights w_e²/Σ_j w_j². Mere concentration in one center sector can coexist with appreciable conditional entropy in that sector.

## Coupling integration and all-angle energy responses

At running bare parameter b define x_p=(-1)^{B_p}τ(U_p) in the sheet background of the ensemble under consideration, with τ the fundamental trace divided by two. Write x̄_S, x̄_C, x̄_D for expectations averaged uniformly over faces of (respectively) the neutral short box, the two common-twist replicas, and the neutral double. In the middle case one may first select either replica with probability 1/2. A uniform face average avoids selecting any sheet representative or privileging one orientation. Differentiation of the finite compact integrals gives exactly

    H_c′(b)=2P(x̄_S−x̄_C),             H_w′(b)=2P(x̄_C−x̄_D).

The Wilson shift and electric normalization cancel, because every product in a difference has the same total number of short-box copies. The derivative of the logarithm of the sum defining M is the κ-weighted mean of the two replica energies. At b=0 all Z_q and Z_D are one. Integrating from zero yields the finite costs, even though neither derivative is asserted nonnegative at each coupling.

For b>0 let J_b=u_2−u_1 and ω_b be the positive angle normalization of YM-G03e, with S_{b,h} its normalized orbit-averaged one-face insertion. The pointwise identity x−u_1=−J_b∫S_{b,h}(x)dω_b applies to signed x as well, by replacing the plaquette matrix with its signed matrix. Write s̄_X(b,h) for its uniformly averaged expectation in X=S,C,D. Then

    H_c(β)=2P ∫₀^β J_b ∫ [s̄_C(b,h)−s̄_S(b,h)] dω_b(h) db,
    H_w(β)=2P ∫₀^β J_b ∫ [s̄_D(b,h)−s̄_C(b,h)] dω_b(h) db.

At the lower endpoint one can start with b>0 and take the limit using the bounded energy identities. These formulas target finite-size differences of *one*-face responses across three ensembles. A decay estimate for a two-face connected energy response inside a single ensemble does not establish either comparison. Even if a local difference tends to zero, its integral carries the factor 2P. The unnormalized scalar Wilson traces themselves provide a way to measure the identical differences without sampling angle insertions.

For example, at fixed β and short box the sector test H_c≤c reads Σ_{q≠0}r_q²≥8exp(−c)−1, with r_q=Z_q/Z. The full requirement is H_c+H_w≤c. Along a growing-box trajectory, upper bounds on the two signed integrals with total at most c/(2P) suffice. The same bound on their integrated positive parts would be stronger. Neither positivity of the endpoint costs nor the angular mixture alone gives that estimate.

On a fixed box the marked action laws give a separate derivative check. YM-R83d has β E_S Σ(1−τ_p)→(9W−3)/2, and on the double the limit is (18W−3)/2. Thus βH′→3/2. Every nontrivial purely temporal q has a compact projective Morse–Bott minimum and a finite nonzero normalized limit in YM-R83c. Its raw shifted integral is therefore proportional to β^{−9W/2}; the coupling ratio I_q((1−t)β)/I_q(β) gives β E_q Σ(1−x_p)→9W/2. As Z_q/Z→0 for q≠0, κ_0→1 and βH_c′→0. The fixed-box 3/2 slope is supplied by H_w. This does not commute with the growing-box calculation.

### A strict four-dimensional center-pass / full-fail interval

Fix any finite periodic spatial cubic Wilson box with side L≥2 and integer m≥2. At each β>0 the within-sector cost is strictly positive. To see this, let K be the product normalized electric convolution on spatial links restricted to the physical subspace, and M_s the shifted magnetic multiplier. The symmetric Wilson transfer is √M_s K √M_s and its nonzero spectrum in each center sector agrees with that of √K M_s √K. Each SU(2) electric eigenvalue I_d(β)/I_1(β) is positive at β>0. Moreover 1≥M_s≥a I with a=exp(−6βL³), since there are 3L³ spatial plaquettes of cost at most two. Thus √K M_s √K≥aK on the neutral subspace.

The constant and the trace of one elementary spatial plaquette are linearly independent neutral electric eigenvectors with eigenvalues 1 and ρ₂⁴, where ρ_d=I_d(β)/I_1(β). The four positively or inversely oriented links of this plaquette are distinct even at L=2. Haar integration over one link gives zero mean for its trace. A spatial center flip changes its four-link product by an even sign. By the variational principle the largest two neutral transfer eigenvalues are at least a and aρ₂⁴. In particular

    M−Z_D = 2 Σ_e Σ_{i<j} λ_{e,i}^m λ_{e,j}^m ≥ 2 a^{2m} ρ₂^{4m} > 0.

Here M is the two-replica partition above, and λ are eigenvalues of the original transfer. A quantitative finite lower bound follows from M≤Z² and the upper comparison √K M_s √K≤K. On all ungauged links the trace of K^m is [Σ_{d≥1}d²ρ_d^m]^{3L³}. The sum converges by the Bessel series. Therefore

    H_w ≥ (M−Z_D)/M ≥ 2 a^{2m} ρ₂^{4m} / [Σ_d d²ρ_d^m]^{6L³}.

This bound proves strict separation at every positive coupling. Its constants can become extremely small with size.

The finite compact integrals make H and H_c continuous in β≥0. Both equal zero at β=0. The fixed-box projective and untwisted limits of YM-R83c,d imply H_c→log 8 as β→∞. For any tolerance 0<c<log 8, let β_* be the first crossing H_c(β_*)=c. It is finite and positive. There H=c+H_w>c, so by continuity there is an open interval immediately below β_* on which **H_c<c<H**. No monotonicity of either function is required. This gives a genuine four-dimensional separation on each individual seed-aspect geometry L=2m. The locations and widths as L grows are uncontrolled.

There is also a joint growing sequence at unconstrained temporal aspect. Choose any L_j→∞ and any b_j→∞. At fixed (L_j,b_j), the finite Wilson transfer has a strictly positive normalized ground eigenfunction and a simple top eigenvalue: its integral kernel on gauge-invariant spatial variables is positivity improving and compact. Center invariance puts this unique positive eigenfunction in the neutral sector. The trace is finite at positive period, so as m→∞ its normalized power tends in trace norm to that vacuum projector by the eigenvalue expansion. Choose m_j≥L_j large enough that H_c(b_j)<c on this space-time box. At fixed (L_j,m_j) the β→∞ limit is still log 8, hence a first level-c crossing after b_j exists. The strict interval preceding it contains a coupling β_j>b_j with H_c<c<H. This proves joint divergence of L_j,m_j,β_j *with no prescribed aspect*. It gives no running-coupling or uniform entropy margin on the physical seed trajectory.

## A compact Wilson control on growing two-dimensional tori

In two dimensions take a spatial circle of length L and time period m, with A=Lm. Gauge fixing a spatial tree gives one spatial holonomy modulo conjugation. The SU(2) characters χ_d, d=1,2,…, form an orthonormal basis. The normalized temporal plaquette convolution on each spatial link acts by a_d=I_d(β)/I_1(β) in the representation of dimension d. The transfer through m slices therefore has eigenvalues v_d=a_d^A once each on class functions. A temporal center sheet multiplies χ_d by (−1)^{d−1}. The absence of purely spatial plaquettes in two dimensions makes these statements exact for the full isotropic Wilson action. Put O=Σ_{d odd}v_d, E=Σ_{d even}v_d and V₂=Σ_d v_d². The analogous center group has order two. Its costs are

    H_c = log[(O+E)²/(O²+E²)],           H = log[(O+E)²/V₂].

As A,β→∞ with A/β→s>0, v_d→exp[−s(d²−1)/2] for fixed d, by the first large-β term a_d=1−(d²−1)/(2β)+O_d(β⁻²). One proof uses the one-link expectation a₂ below and the elementary Bessel recurrence. For domination, e^{−β}I_{|k|}(β) is the probability at k of the difference of independent Poisson(β/2) variables, as follows by multiplying their generating functions. A Poisson mass sequence and its reflection are log-concave with contiguous support. Their convolution is log-concave: both associated Toeplitz matrices have nonnegative order-two minors by the successive ratio test, and Cauchy–Binet on truncated intermediate indices, followed by a limit, preserves this property. Hence a_d≤a₂^{d−1}. Since a₂^A→exp(−3s/2)<1, a summable geometric bound applies to every term. It also gives positive Z_q in the limit since the alternating sum is at least 1−exp(−3s/2).

At s=2log(192/43) the limiting weights are exact rational powers of 43/192. Summing five terms with a geometric remainder gives

    0.022214745241 ≤ H_c ≤ 0.022214745242 < 1/45,
    1/45 < 0.022227401647 ≤ H ≤ 0.022227401648.

In particular for lengths L=2m→∞ and any sequence A/β→s, both strict inequalities eventually hold. A finite physical realization uses L=1024, m=512, β=175195. With Y∼Gamma(3/2,1), the one-link Haar integral gives

    a₂ = 1 − E[Y √(1−Y/(2β))₊]/[β E√(1−Y/(2β))₊],

where the square root is zero beyond 2β. The square-root weight is between 1−Y/(2β) and 1. Thus its mean is at least 1−3/(4β), and its first Y-moment lies between 3/2−15/(8β) and 3/2. Propagate the resulting bounds on a₂ by a_{d+1}=a_{d−1}−(2d/β)a_d through d=5. Outward fixed-point binary exponentiation computes a_d^A. If g is the resulting upper bound on a₂^A, all omitted weights together are ≤g⁵/(1−g). This gives

    0.022213679981 ≤ H_c ≤ 0.022214832102 < 1/45,
    1/45 < 0.022226336001 ≤ H ≤ 0.022227487757.

All logarithms in the evidence use the positive series for 2 atanh[(x−1)/(x+1)] with a geometric remainder. The replay also tests both middle-ensemble derivative identities in a finite nonabelian group, the dihedral group of order eight. Its planar defining trace divided by two is ±1 on the center and zero elsewhere. Given q=exp(b), write u=q+1/q and v=q−1/q. The three nontrivial one-dimensional characters have normalized one-step eigenvalue (u−2)/(u+6), and the two-dimensional character has eigenvalue v/(u+6). That character alone is odd on the center. Independently convolving the full eight-element face probability A times and evaluating on all 64 based commutators gives the partition and its marked one-face mean in each center background. At (q,A)=(2,2) and (7,3) these two routes agree as exact rational numbers on the short, common-twist, and double derivatives. Run `python3 center_entropy.py` in `ledger/evidence/YM-R83d/` and compare to `center-entropy-checks.txt`.

On this trajectory any fixed number of signed plaquettes on either neutral time box or in either short twisted sector converges in probability to the identity. Indeed I_q(b)=J_e(b)^A Z_q(A,b) with J_e the shifted Haar normalizer of one link. At b=β and β/2, the normalized partitions tend to finite positive constants at aspects s and 2s. Jensen with exp[(β/2)Σ(1−x_p)] bounds the mean cost per face by (2/β)[log(J_e(β/2)/J_e(β))+O(1/A)]=O(1/β). In two dimensions each signed face has this mean by translation and movement of the center sheet by link signs. The shifted cost controls the squared group distance, and a union bound proves the fixed-patch conclusion. This statement keeps the number of lattice faces fixed. It makes no assertion about fields smeared on a continuum ball of fixed physical size.

## Relation to the bounded-region spectral test

YM-R101b gives a criterion for the spectrum in a selected vacuum representation once every word in one physical ball has a common exponential rate. It does not bound the finite-torus trace of the Boltzmann factors of excited states or its center-sector multiplicities. A separate trace bound of a directly useful form is Tr_Q exp(−m H_rel)≤exp(c/2)−1, where H_rel has vacuum energy zero and Q removes the vacuum. Then H≤2log[1+Tr_Q exp(−m H_rel)]≤c by positivity. A lower spectral endpoint controls the decay rate for any one state but gives no coefficient for this trace summed over all states. For a simple algebraic check, a transfer with weights 1,y,…,y has H=log[(1+Ny)²/(1+Ny²)] when y occurs N times, even though every excited component has the same positive energy. This distinguishes the needed trace information from the individual-word criterion. The inverse moment for one stress word in YM-R102 supplies still less information about this sum.

The new angle identities give a matched three-ensemble observable for that missing entropy. Controlling its signed integral at the required growing-box scale, or obtaining comparable total spectral weight by another method, remains the open four-dimensional input.
