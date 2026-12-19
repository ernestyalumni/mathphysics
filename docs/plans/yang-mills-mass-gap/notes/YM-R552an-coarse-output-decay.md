# YM-R552an — A coarse-output decay criterion and an influence bound for nonlocal actions

## Proposed result

Assume the bounded native replacements of R552ak and their issued-family and determining-grid conclusions in R552al. It suffices to prove a common physical rate of covariance decay for the particular bounded approximants in the ordinary native output law at each of a sequence of fixed levels (k	oinfty). One can work in that law, including its original effective interactions. A weak block Poincare inequality there, combined with a uniform exponential moment of conditional cube sensitivities, is a sufficient input. A finite-range action is one special case of the sensitivity estimate.

This is a conditional reduction. The actual native coarse marginals have yet to be shown to satisfy the required weak block inequality or the common physical rate. The resulting spectral implication also depends on the source replacement and ordered-return hypotheses. Paper candidate pending independent review.

## 1. Transfer the bounded approximant pairings to the output law

Fix a strictly future word or a finite linear combination of separated native words as in R552ak, with placements on the common nested grid. Let (f) be the resulting fine observable. At each fixed sufficiently large (k), write the R552ak replacements as (h_{k,v}(Y_k)). The product over distinct sites in a word is (h_k(Y_k)). Form linear combinations of these products when the original word is a linear combination. The fine replacement is

    b_k(F)=E[h_k(Y_k)|F].

This is the same replacement as the product of the separate conditional means, since all seed dependence cones of that product are contained in disjoint cells conditional on F. It has fine reflection seminorm error at most e_k->0 by R552ak (13), with bounded magnitude (B_k<infty) uniformly in the later cutoff and fitting periods. The bound can grow with k. The native output measure is denoted by (
u_{k,N,p}=operatorname{law}(Y_k)) under the actual fine ordinary Wilson law.

Choose a physical time step t on the common grid. At any fixed integer delay j>=0 the two boxes containing h_k and its reflected, delayed partner have disjoint seed cones for fitting layouts. The full dependence cones, including their fine inputs and the random seeds, lie in the respective strictly separated cells, after choosing the fixed cell level as in R552ak. Reflection and translations commute with the kernels on the aligned grids. Therefore the centered readings agree exactly,

    C_{b_k}(j) = E_fine[(Theta b_{k,c}) tau_{jt} b_{k,c}]
               = E_{nu_k}[(Theta h_{k,c}) tau_{jt} h_{k,c}].      (1)

Here each observable is centered at its actual finite ordinary mean, which is the same on both sides by conditional expectation. This centered form also follows by applying the uncentered identity and subtracting the squared modulus of that mean. No convergence of the k-level function as the later cutoff changes is required. The right side uses the actual output law, rather than a surrogate bare Wilson law.

The left side has the finite positive reflection moment representation of R552ac (2), for all fixed moment indices once the period fits. Thus the right side can be used as its moment sequence even without a separate positivity proof for a coarse transfer.

## 2. A coarse-only sufficient rate

Suppose that for arbitrarily large fixed k, for each approximant above and every fixed j>=0, the ordered upper return (L) satisfies

    L C_{b_k}(j) <= A_{k,f} (1+j)^s q^j,       q<1,               (2)

where q is independent of k and the word, A_{k,f}<infty may depend on k and the word, and the finite exponent s may also depend on them. The return order is the fixed-issued-period cutoff limit followed by the common outer return. Equation (1) makes (2) a statement about bounded local functions in the native output law at fixed level k.

For any polynomial P in the fixed positive time translation, the same positive-moment tail argument as R552ac (2) gives

    L ||P(tau_t) b_{k,c}||_ref^2
        <= B_k^2 max_{0<=x<=q}|P(x)|^2,                          (3)

taking B_k as a bound on the uncentered magnitude (the centered variance is at most B_k^2). Specifically, the finite moment representation is on x>0, and for z>q, the integral of |P|^2 on x>z is at most C(P,z) z^(2 deg P-r) C_{b_k}(r) for any fixed r>2 deg P. Take the ordered return, then r->infty and finally z down to q. The estimate (2) is needed at each finite r and pays even the backward thermal differences.

Let v be the centered returned vector of f. Centering decreases the reflected approximation error since the constant is the unit vector of the reflection Gram; explicitly the reflected squared error decreases by the modulus squared of its ordinary mean. Moving the fixed translates to the reflected side and using Cauchy-Schwarz in that Gram, followed by the ordered returns, yields

    |<v,P(X)v>|
        <= B_k ||v|| max_[0,q] |P|
                      + e_k ||P(X)v||,      X=exp(-t H_OS).       (4)

The first term bounds the pairing of the centered k-level replacement with the word via (3), with conjugated polynomial coefficients on the reflected side. The second pairs the approximation error with the polynomial-applied word. All moments of the native word in this expression are the specified separated returns.

If h is continuous on [0,1] and vanishes on [0,q], first approximate h by polynomials uniformly on [0,1] at fixed k. The first term of (4) goes to zero and the second becomes e_k||h(X)v||. Next send k along the admissible sequence to infinity. This proves <v,h(X)v>=0, in particular with nonnegative h strictly positive on (q,1]. Consequently the centered vector has spectral support in [0,q]. The determining family of R552al then gives absence of centered energies below m=-log(q)/t including centered fixed vectors. Subject to the stated nontriviality and OS existence assumptions, this gives the same mass-gap conclusion as the fine W5 route. The proof requires only (2), on the actual bounded replacements, with a common q.

## 3. A uniform cube-influence criterion for nonlocal coarse actions

Here is one way to establish (2) via dynamics of the output law. At each finite fitting torus, index the cells by sites of a four-dimensional periodic lattice, with a finite compact product state space per cell. Assume the law has positive conditional densities and gauge equivariance. Let V_x be the site cube of side n based at x (each cell includes its coordinates), P_x the conditional expectation given all cells outside V_x, and define

    A=n^(-4) sum_x (I-P_x),  T_s=exp(-sA),
    E(f)=<f,Af>,  J_n(f)=n^(-4)sum_x osc_x(f)^2.

Here osc_x is the supremum of changes when only V_x is varied; write O_f for total oscillation. Suppose for any pair of configurations differing only in V_x, the two conditional V_y laws can be coupled with probability of any disagreement at most c_(y,x). Their exteriors agree when V_x is contained in V_y, so c_(y,x)=0 is then possible. For other pairs take any uniform bound in [0,1]. Total variation gives the optimal such probability, and on the finite-dimensional compact continuous densities here it gives measurable conditional couplings.

Let D(x,y)=dist_infinity(x,y)/n. Assume there are constants eta>0 and Q<infty, independent of the returned fine and coarse levels and torus, with

    n^(-4) sup_y sum_x c_(y,x) exp(eta D(x,y)) <= Q.              (5)

For any bounded real f the following cube response is immediate from coupling the V_y updates starting at configurations differing only on V_x:

    osc_x(P_y f) <= osc_x(f) + c_(y,x) osc_y(f).                  (6)

If the resampled values agree, the final configurations differ only on V_x outside V_y. Otherwise compare by first changing the common exterior difference, then changing the V_y assignment. This proves (6) also when the cubes overlap.

Let (Z_f) be the set of base points whose cubes meet the link or cell support of f, and (s_f=|Z_f|/n^4). Equip the nonnegative oscillation vector with weights exp(eta D(x,Z_f)). They obey weight ratio <=exp(eta D(x,y)) by the triangle inequality. Applying (6) to the average update K=(number of cells)^(-1) sum_y P_y, and expanding the Poisson uniformization of T_s with total rate (number of cells)/n^4, gives

    n^(-4) sum_x exp(eta D(x,Z_f)) osc_x(T_s f)
       <= s_f O_f exp(Qs).                                     (7)

Indeed the positive linear majorant matrix for one average update is I plus the transpose of c divided by the number of cells. The weighted column sum in (5) bounds its operator norm on the weighted l1 space. The Poisson exponential cancels the identity contribution. Conditional expectation preserves boundedness so O_(T_s f)<=O_f, and consequently

    J_n(T_s f)<=s_f O_f^2 exp(Qs).                               (8)

For real bounded g, put d_*=D(Z_f,Z_g), assuming the supports are nonempty. Projection self-adjointness gives

    |<T_v f,Ag>|
      <= n^(-4) sum_{y in Z_g} osc_y(T_v f) osc_y(g)
      <= s_f O_f O_g exp(-eta d_*) exp(Qv).                      (9)

All operators here act in the same finite actual coarse law. In the first bound, <T_v f,(I-P_y)g>=<(I-P_y)T_v f,(I-P_y)g> and each projection residual is bounded by its local oscillation pointwise. The second uses (7). Equations (7)--(9) are a finite-speed covariance substitute for the exact finite-range ancestry used in W5.

Suppose now the weak inequality

    omega Var(h) <= E(h)+epsilon J_n(h),    omega>0,              (10)

holds for all bounded continuous real invariant h, with common omega. The semigroup preserves invariance and continuity because the actual conditional kernels are gauge-equivariant and continuous on the compact finite product. For a bounded continuous f, its variance along T_s then obeys

    Var(T_s f) <= e^(-2 omega s) Var(f)
       + [2 epsilon s_f O_f^2/(Q+2 omega)]
                     [e^(Qs)-e^(-2 omega s)].                   (11)

This follows from the energy derivative and (8). For any continuous f,g, differentiate the covariance pairing and integrate from 0 to s to obtain

    |Cov(f,g)| <= sqrt(Var(T_s f) Var(g))
                 + s s_f O_f O_g exp(-eta d_*+Qs).              (12)

The estimates extend to complex functions by real/imaginary parts, and to bounded measurable invariant local functions by the compact-marginal approximation and gauge averaging of R552ac, taking the approximation at each regulator before any reading.

Suppose the physical cube size (n a_k) lies between common positive constants ell_- and ell_+ and (10) has returned epsilon zero at each of the fixed levels being used. For physical support boxes fixed in size, s_f,s_g are uniformly bounded along the returned tori. If r is the physical distance between those actual supports then d_*>=r/ell_+-2 (for fitting layouts in max-distance, with an additional bounded margin for link endpoints if needed). Let Q_*=max(1,Q,omega). In (12) choose s=eta max(0,r/ell_+-3)/(2 Q_*), a fixed physical-separation-dependent time of the auxiliary dynamics. For each fixed r first take the returns so the defect in (11) vanishes. The resulting covariance bound is C_(f,g)(1+r) exp(-m r) with

    m=eta omega /(2 Q_* ell_+)>0.

This is a common physical rate. Apply it to the bounded centered h_k in (1), permitting their magnitude B_k and their coefficients to depend on the fixed k. The reflection box and its delayed partner separate by jt-O(1), yielding (2) with q=exp(-m t). This proves the reduction from (5), (10) in the native output laws. If a returned weak defect at a fixed k is nonzero, (11) has an additional term involving B_k and the chosen time; a new quantitative comparison would be required before sending k to infinity.

## 4. A sufficient interaction norm for (5)

The influence criterion allows exponentially decaying interactions. Suppose the exact negative log density in the coarse coordinate product is a sum of bounded real interactions Phi_X, with finite absolute sums locally on the finite torus. Group multiple terms supported on the same X if convenient, and define

    L_alpha=sup_i sum_{X containing i} ||Phi_X||_infty exp(alpha diam(X))

with max-distance diameter in lattice cells. The conditional energy difference for V_y between two exteriors differing only on V_x includes only terms with support meeting both V_y and V_x outside V_y. Its oscillation on the resampled coordinates is at most four times the sum of their sup norms. Interpolating the two conditional energies linearly, the derivative of any event probability is a covariance with the energy difference; its absolute value is at most one fourth of that oscillation (use Cauchy-Schwarz and the variance bounds for a bounded variable and an indicator). Integrating this derivative proves the total variation estimate

    c_(y,x) <= min(1,sum_{X meets V_y and V_x\V_y} ||Phi_X||_infty).     (13)

This holds for arbitrary exterior values. For dist(x,y)>=3n each involved support has diameter at least dist(x,y)-n. Accounting for the cells in V_y then bounds (13) by

    min(1,n^4 L_alpha exp(-alpha (dist(x,y)-n))).

For closer x use c<=1. The number of cube bases with m n<=dist(x,y)<(m+1)n is at most (2(m+1)n+1)^4. After the n^-4 normalization in (5) the close part is bounded uniformly. The far part is at most a universal constant times

    n^4 L_alpha sum_{m>=3}(m+1)^4 exp[-alpha n(m-1)+eta(m+1)].

If alpha n>=2eta+1 this is at most C_eta n^4 L_alpha exp(-2alpha n), by the geometric tail bound. Thus (5) follows whenever this last quantity is uniformly bounded. In particular an interaction norm polynomial in n, with exponential locality on a lattice scale fixed or growing sufficiently slowly relative to n, suffices. A finite-range interaction of diameter less than n has zero far contribution, regardless of its strength.

The bound is specifically on the exact real interaction in the coarse law. A polymer expansion for a different effective density, or a bound restricted to good field values, would need a comparison or a defective influence estimate. Checking the actual November representation against (13) and establishing the weak inequality (10) are next proof tasks. The latter is a statement about actual conditional resampling. A local action representation alone does not prove it.

## Audit targets

Check the conditional seed factorization of (1) for the entire word and both reflected sides, the order of returns and moments in (3), and the density and centering hypothesis of (4). For Sections 3--4 check the transpose of the influence matrix in (7), the normalization by n^4, the overlapping-cube coupling, and the conditional-energy oscillation and shell count. The coarse-output law must be identified with the native history of R552ak/al, and no result of this note alone establishes (2), (5), or (10) for that family.
