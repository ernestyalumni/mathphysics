# The six orientation energies at weak coupling on a fixed periodic Wilson lattice

## Result

Fix a four-dimensional rectangular periodic lattice with extents N_i≥2, W=∏N_i and normalized Haar links. Write S_a=Σ_{p parallel to a}(1−τ_p) for a coordinate plane a={i,j}, where τ_p is the fundamental SU(2) plaquette trace divided by two. There are W terms in each of the six sums. Under the isotropic Wilson weight exp(−βΣ_a S_a), the vector X_a=β S_a has a joint limiting law as β→∞ at fixed extents. The moment generating function below determines all its mixed moments. The total Σ_a X_a tends to Gamma((9W−3)/2,1), with unit rate. Individual orientation means can differ on a rectangular box.

**Conjectured** for the fixed-box paper argument pending its independent review. **Reproduced** for exact rational marked-derivative comparisons on three geometries using two expressions for a finite polynomial. The result builds on the central chart, localization, and spherical normal integral of YM-R83d.

## A joint moment generating function

For a real unit four-vector s put b_ij(s)=s_i e_j−s_j e_i and define the three-dimensional determinant

    D(s,λ)=det_{s⊥} [Σ_{i<j} λ_ij b_ij(s)b_ij(s)ᵀ].

At unit weights the matrix on s⊥ is the identity, since Σ (s_i v_j−s_j v_i)²=|v|² for v perpendicular to s. For lattice momentum k let u_i(k)=2 sin(πk_i/N_i), 0≤k_i<N_i, and let s_k=u(k)/|u(k)| for k≠0. For real t with max_a t_a<1 the limiting moment generating function is

    M(t) = [∫_{S³} D(s,1−t)⁻¹ dσ(s)] × ∏_{k≠0} D(s_k,1−t)^(−3/2),

where σ is uniform probability. The integral appears outside the momentum product. Only finitely many factors occur within each fixed box.

To derive this, use the raw Haar integral I_λ(β)=∫exp(−βΣ_a λ_a S_a)dU, so E exp(Σ_a t_a X_a)=I_{1−t}(β)/I_1(β). The electric normalization is common and is held fixed while marking the action. For positive λ, the marked action is bounded above and below by fixed multiples of the unmarked action. Its central minima and the localization of YM-R83d therefore persist. Constant link arrays are stationary in the zero-mean transverse directions by translation invariance, also when λ depends on orientation.

At nonzero momentum use a phase change on each edge component to remove the phases of its forward differences. On the divergence-free part of that momentum the Hessian per Lie algebra color is |u(k)|² Σ_a λ_a b_a(s_k)b_a(s_k)ᵀ. The phases of the face differences drop out of their squared norms. Fourier mode determinants are those of the complexification of the real matrix, including the original real dimension count. Dividing the three-color Gaussian integral by its unit-weight value gives each displayed determinant to the power −3/2.

On the constant section the action is exactly 2WΣ_a λ_a |Y_i×Y_j|² using the four imaginary quaternion columns Y_i. At the unit rank-one matrix n sᵀ on S¹¹, the six normal directions consist of two independent color rows v∈s⊥. For each such row, a minor in plane a has linearization b_a(s)·v. Both normal rows contribute the same determinant, yielding the factor D(s,λ)⁻¹. The rank-one manifold measure is uniform in n and s after its twofold identification. The central chart density at its origin and all other unmarked factors cancel in the coefficient ratio. The sphere calculation and the transverse estimate of YM-R83d apply uniformly for λ in any fixed compact subset of the positive orthant: all normal quadratic forms are bounded below by min_a λ_a times their unit-weight forms, and all derivatives used in those estimates remain bounded there. Thus the fixed-box marked integral divided by the unmarked integral tends to the displayed expression.

The unmarked Haar integral is proportional to β^{−α}log β at leading order, with α=(9W−3)/2, since the normalized trace is proportional to β^{3/2}log β and the removed factor is J_β^{3W}. Equivalently common t gives D(s,1−t)=(1−t)³ and M(t,…,t)=(1−t)^{−α}. To justify differentiation for individual orientations, choose 0<c<1. The scalar moment generating function bounds E exp(cΣ X_a) uniformly for all sufficiently large β. Positivity gives tightness and uniform integrability of all polynomial moments, even after multiplying by exp(t·X) in a sufficiently small neighborhood of zero. Every subsequential law has the displayed moment generating function there by this bound. Uniqueness of the Laplace transform gives convergence in distribution and of the mixed moments. This justification uses the distribution under the original probability law and avoids differentiating a pointwise asymptotic remainder.

## Orientation means, source curvature, and complementary covariance

Since ∂_{λ_a}log D(s,1)=|b_a(s)|²=s_i²+s_j², differentiating gives

    lim E X_ij = 1/2 + (3/2) Σ_{k≠0} [u_i(k)²+u_j(k)²]/|u(k)|².

The common 1/2 is the sphere average of s_i²+s_j². The six means sum to α. Translation symmetry makes each face in a fixed orientation equivalent. For the independently framed source whose diagonal Hessian is h_ij=−β Eτ_p+(β²/3) E|Im U_p|², use |Im U_p|²=2(1−τ_p)−(1−τ_p)². The second moment of the total scaled action stays bounded, so β E(1−τ_p)²≤E(Σ_a X_a)²/β→0. Consequently

    lim h_ij/β = −1 + [2/(3W)] lim E X_ij.

On a four-dimensional hypercube every value is −1/2−1/(6W). The same number is the orientation average on any of the rectangles considered here.

Put c_a(s)=|b_a(s)|². Two derivatives of log M give

    lim Cov(X_a,X_b)
      = (3/2) Σ_{k≠0} [b_a(s_k)·b_b(s_k)]²
        + E_σ [(b_a(s)·b_b(s))²] + Cov_σ(c_a(s),c_b(s)).

For two complementary planes the scalar products vanish identically. Their c variables add to one, and c_a=s_i²+s_j² is uniform on [0,1] under S³ probability. It follows that **the limiting complementary-plane covariance is −1/12 on every fixed box**. Summing the full covariance matrix gives α, the variance of the limiting total energy.

## Exact finite checks

For x_i=s_i² a graph identity gives a different calculation of the determinant. Multiply the four-dimensional matrix defining D on the left and right by diag(s). It becomes a scalar graph Laplacian on four vertices with edge conductances λ_ij x_i x_j. The cofactor of the original matrix obtained by deleting row and column h is s_h² D at unit |s| by its one-dimensional kernel. Comparing cofactors gives the degree-three polynomial

    D(s,λ) = Σ_{labeled trees T on four vertices} (∏_{a∈T} λ_a) ∏_i x_i^{deg_T(i)−1}.

Continuity gives this identity when any s_i vanishes. The replay enumerates all 16 trees, differentiates this polynomial through second order, and integrates the critical terms with exact Dirichlet(1/2,1/2,1/2,1/2) moments. It compares every mode derivative with the vector formula, every critical covariance with its exact value, and both total-moment sum rules.

| Box | lim E X_spatial | lim E X_space,time | lim h_spatial/β | lim h_space,time/β |
|---|---:|---:|---:|---:|
| 4³×2 | 2801/28 | 2561/28 | −2575/5376 | −2815/5376 |
| 6³×3 | 4906101/10010 | 2409307/5005 | −1607873/3243240 | −2455553/4864860 |
| 4⁴ | 767/4 | 767/4 | −769/1536 | −769/1536 |

Each spatial entry refers to one specified spatial orientation. Run `python3 marked_energies.py` from `ledger/evidence/YM-R83d/` and compare to `marked-energy-checks.txt`. The boxes in each row stay fixed as β grows. Control of a simultaneously growing physical box, a finite-β continuum seed, and a mass gap remain open.
