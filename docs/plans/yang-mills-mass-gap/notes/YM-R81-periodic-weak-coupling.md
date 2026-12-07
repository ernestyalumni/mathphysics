# Complete Wilson purity at weak coupling on a fixed periodic four-torus

## Result and labels

**Conjectured** under the program convention for a paper proof pending independent cross-family review. Consider isotropic SU(2) Wilson theory with normalized Haar link integrals on a periodic spatial cube of L³ sites, L≥3, and take m≥2. Use distinct positive oriented links at each site, including for a periodic extent of two. With the same β and spatial cube for the two time periods set H_m=log(Z_m²/Z_{2m}) and P_m=exp(−H_m). At fixed L and m,

    H_m = (3/2) log β + log log β + O_{L,m}(1)           (β→∞).

Equivalently, P_m is bounded above and below by positive geometry-dependent constants times β^(−3/2)/log β. This strengthens the fixed-box conclusion P≤1/4 in the limiting bound of YM-R50 at `0dcd4a7`. It gives the order up to bounded multiplicative factors rather than an exact prefactor. A separate lower bound below is quantitative in the four-volume. Neither estimate settles the seed along the program's growing periodic boxes at fixed physical size.

**Reproduced** for the exact quaternion identities and lattice word fillings in the evidence. The integral estimates and their application to the Wilson trace are paper derivations.

## Transfer normalization and the torus coordinates

Use τ=Tr/2, shifted action S=Σ_p (1−τ(U_p)) and product probability Haar measure. Write I_n=∫exp(−βS) for the unnormalized shifted integral with time period n. The shifted magnetic multiplier has norm at most one. Let

    J_β=∫ exp[−β(1−τ(U))] dU,      δ=β^(−1/2).

The normalized one-link electric Wilson kernel is a positive self-adjoint contraction with integral one. For example its representation eigenvalues are I_d(β)/I_1(β), where the I_d here are modified Bessel functions. With gauge projection and half a shifted magnetic multiplier on either side the resulting positive transfer T also has norm at most one. Expanding its cyclic trace gives

    Tr T^n = J_β^(−n E_s) I_n,      E_s=3L³,     J_β ≍ δ³.

The integral over temporal links implements the slice gauge projection, with unit Haar volume. The normalization affects only a positive scale per slice and cancels identically in H_m. The last comparison follows by writing the SU(2) class Haar law as (2/π)sin²θ dθ and using 1−cos θ comparable to θ² on [0,π]. Constants in this comparison are absolute. We use ≍ for upper and lower positive multiplicative bounds.

For fixed n, put V₄=nL³ and take a spanning tree of the spacetime lattice that uses only edges inside a fundamental nonperiodic box. Tree gauge fixing by successive vertex Haar translations leaves M=4V₄−(V₄−1)=3V₄+1=nE_s+1 independent Haar chord variables. Keep the basepoint conjugation unquotiented. Choose one seam-crossing chord in each of the four positive directions and denote it by W_i. Its fundamental tree loop winds once in direction i. For any other chord Y_e let F_e(W)=I if it does not cross a periodic seam and F_e(W)=W_i if it crosses in direction i. Configurations with every Y_e=F_e(W) have all plaquettes trivial except at the intersections of two seams, where the words are commutators up to inverses or conjugation.

Use bi-invariant geodesic angle d on SU(2), so the plaquette Wilson cost is comparable to d(U_p,I)². At each fixed geometry there are positive finite constants comparing S in both directions to

    D = Σ_{other e} d(Y_e,F_e(W))² + Σ_{i<j} d([W_i,W_j],I)².

For D≤C S, the based tree loop of a nonseam chord has zero winding. For a seam chord, append the inverse selected winding loop in that direction to get zero winding. Each commutator of winding loops also has zero winding. Each such loop lifts to a closed edge path in the integer lattice; interchange adjacent steps of different axes by elementary plaquettes and cancel inverse steps to reduce it to the constant loop. The original word evaluates as a finite product of conjugated plaquette words and inverses. The triangle inequality followed by Cauchy–Schwarz bounds the square of its distance by a geometry-dependent multiple of the sum of plaquette costs. There are finitely many tested loops. For S≤C'D, replace the four links in each plaquette one by one by their assigned I or W_i (with orientation as appropriate). The distance changes by at most the sum of the individual deviations. The resulting word is identity or a commutator up to conjugation and inversion. Squaring and summing over the faces gives the second inequality. These are global group inequalities, including at the central flat configurations.

Condition on the four W_i. Integration in each of the other M−4 independent Haar variables of exp[−c d(Y,F_e)²/δ²] is bounded above and below by positive constants times δ³, independent of its center. It remains to estimate the four-holonomy integral

    A(δ)=∫ exp[−δ^(−2) Σ_{i<j} |Im W_i × Im W_j|²] ∏_i dW_i.

The quaternion identity 1−τ([W_i,W_j])=2|Im W_i × Im W_j|² follows from W_iW_j−W_jW_i=(0,2 Im W_i × Im W_j) and the unit-quaternion norm. Angle and chord distances are comparable globally. Thus I_n is bounded below and above by geometry-dependent positive multiples of δ^{3(M−4)} A(cδ), with possibly different positive constants c on the two sides.

## Four nearly commuting SU(2) holonomies

We prove A(δ)≍δ⁶ log(1/δ) for small δ. Write Im W_i=r_i u_i for unit u_i. Each direction is uniform on S², independent of a radius with density proportional to r_i²/(1−r_i²)^(1/2) on [0,1], since r_i=sin θ_i counts both signs of the real part.

For the upper bound choose the largest radius r and sum over its four possible indices; keep only interactions with this vector. If r≤√δ then all four vectors have radius at most √δ, of joint probability O(δ⁶). Otherwise for each remaining vector of radius u≤r, its angular average conditional on the largest direction is at most

    ∫₀¹ exp[−(ru/δ)²(1−t²)] dt ≤ min(1,δ²/(ru)²).

Here 1−t²≥1−t. Integrating its radius against its Haar law therefore gives at most Cδ² arcsin(r)/r²≤C'δ²/r. Taking the product of the three such bounds and integrating the largest radius gives

    C δ⁶ ∫_{√δ}^1 dr/[r(1−r²)^(1/2)] = O(δ⁶ log(1/δ)).

For the matching lower bound work on the positive-real chart near the identity where Haar density in the three imaginary components is bounded below by a positive constant. Select disjoint dyadic shells s≤|Im W_1|<2s with √δ≤s≤1/8. For each of the other three imaginary vectors allow its component along Im W_1 to range in [0,s/4] and its two-dimensional perpendicular component to range in a disk of radius δ/(8s). Every cross product is O(δ). This follows also between two of the shorter vectors since δ²/s²≤δ. The integrand is bounded below by an absolute positive constant. Per shell the available volume is at least c s³ [s(δ/s)²]³=cδ⁶. There are at least c' log(1/δ) such shells when δ is sufficiently small. The logarithm comes from configurations near the central holonomies at several scales; a single regular flat patch gives only the power δ⁶.

## The physical ratio

Replacing δ by any fixed positive multiple leaves the comparison order of A unchanged. The preceding estimates give I_n≍_{L,n}δ^{3(M−4)+6}log(1/δ). Since M=nE_s+1, division by J_β^{nE_s} yields

    Tr T^n ≍_{L,n} δ^(−3) log(1/δ) ≍_{L,n} β^(3/2) log β.

Use the lower and upper comparisons independently at n=m and n=2m to bound (Tr T^m)²/Tr T^{2m} on both sides. Taking its logarithm gives the stated result. No assumption about the leading constants canceling is required.

## An explicit loss in the volume for a weaker lower bound

There are absolute c>0 and β_* such that for β≥β_* and every geometry considered above,

    H_m ≥ (3/2)log β − 61 mL³ + log c.

For a direct estimate take four commuting seam holonomies exp(iθ_j u·σ) using a common axis u in a fixed spherical patch and four angles in fixed interior intervals of (0,π). In the max distance on the four representative seam chords this gives at least c δ^(−6) centers separated by more than 2δ. Indeed the first angle stays away from 0 and π so its holonomy recovers its angle and axis by a Lipschitz inverse there; the other three angles also have bounded inverse coordinate derivatives. A fixed compact parameter cube in these six coordinates thus admits a grid at spacing Cδ with the required separation. Extend each center flatly to all chords using the seam assignment. Restrict all M chords to angle δ of their center. The product sets are disjoint. Every plaquette then has angle at most 4δ, giving shifted action at most 48V₄ δ² since there are 6V₄ plaquettes.

For 0<δ≤1 the Haar ball has mass at least δ³/16, by sin θ≥2θ/π for θ≤π/2. The above integral for J_β gives J_β≤4δ³ via the Gaussian upper bound 1−cos θ≥2θ²/π². Thus Tr T^m≥c δ^(−3) exp[−(48+3log 64)V₄] after absorbing the one extra chord constant into c. Since 48+3log 64<61 and Tr T^{2m}≤Tr T^m for the positive contraction, H_m≥log Tr T^m proves the bound. It excludes, for example, trajectories with log β/(mL³)→∞. Its volume loss makes it ineffective on the intended line with β of order log L.

## Evidence and remaining problem

Run `python3 -B ledger/evidence/YM-R81/torus_control.py` from the plan directory. It reduces the null words on three actual periodic geometries, including a time extent of two, using elementary axis interchanges and free cancellations. It also checks the exact quaternion identity at 25 rational pairs. Output is in `ledger/evidence/YM-R81/torus-control.txt`. These finite checks do not replace the Haar integral estimates. The calculation assumes the untwisted periodic sector with all links integrated in the Wilson law for the complete transfer trace.

YM-R50 at `0dcd4a7` used center orbits to bound the atomic masses of a limiting diagonal law. The present argument estimates the actual partition integrals and also accounts for the central singularities. Neither argument establishes a physical mass scale or a seed estimate at large physical length. The remaining task is to control how the normalized physical ratio changes as the box grows along the renormalization trajectory.
