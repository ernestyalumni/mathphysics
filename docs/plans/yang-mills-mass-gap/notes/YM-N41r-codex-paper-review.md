# YM-N41r. Independent Codex-family paper review of N41

## Result

Accept the all-spin two-face paper proof at `e6aa2a54b0660bad553d1c349d8fd64d3abeee53`, and the shared-frame identities at `9c9715d388cc6aaccd55b9d98add99c739fbcdcb` and `623c9d87bc55501d6b6ff09e908b4a8e467c4771`, with the precision clarification below. I also read the later electric-only control at `69742423856c6be0c6020e49f88cc51ed9f93291`. At the specified isotropic coupling 11949/5000, the ordinary two-face graph has row coefficient e<581/5000 and the N35 conditional comparison at q=21/50, uniformly over all early pins and terminal times 2<=t<=P-1 at elementary stride one. The common-frame double-corner integral passes an analytic restriction to the complete theta basis, including the shared-link-spin-zero rectangle. Its first and second moment formulas and the sufficient interface comparison (14) are correct. A new paper obstruction below establishes that the separate uniform t_C<=1/25 premise of (14) fails at isotropy itself. The joined-moment test (11) and the full two-corner Wilson sign remain open.

## Labels

- Same-family independent paper review, accepted with the precision clarification. N41 remains a **conjectured** natural-language finite-graph theorem under the program's truth standard.
- The theta restriction control and the new isotropic t_C obstruction are **conjectured**, with explicit derivations and awaiting independent review. The obstruction concerns an auxiliary sufficient target.
- No new measurement, numerical checker execution, GPU acquisition, or cross-family certification in this review.

## Evidence

Pinned sources opened with `git show 087cfdb1a:docs/plans/yang-mills-mass-gap/notes/<file>`:

- `YM-R72-correlated-slab-reference.md:105-117`, physical theta basis, projector and Haar norm.
- `YM-R80a-physical-two-square-strip.md:11-17`, actual seven-link physical transfer and common edge eigenvalue.
- `YM-N40-pinned-wilson-gluing.md:19-21,62-64,78`, rectangle and true conditional intervals.
- `YM-N38g-true-return-row-variance.md:13-25,32,38-43`, return row argument, magnetic weight and norm tail.
- `YM-N35C-positive-polynomial-su2-angle.md:177-217,231-238`, conditional Gram and constant direction.
- `YM-N38b-all-spin-corner.md:21-23`, normalized Bessel series and tree bound. `YM-N38gr-independent-paper-review.md` confirms the earlier paper argument's conditional scope.

All reviewed N41 sections and the registration were opened on the stated pins. The proof below uses only paper derivations and exact rational comparisons. The author's registered scalar and rim-tail programs were deliberately left unexecuted, per the assigned scope.

### 1. Physical theta graph and the Haar projector

Write A,B for the two equally oriented three-edge detours in the common-link tree gauge. Product Haar on the two chords and a single residual conjugation follow from the Haar translations of tree gauge fixing. The Peter--Weyl matrix-coefficient orthogonality of probability Haar implies, for two endomorphisms P,Q of V_a tensor V_b,

    integral Tr[P(D^a(A) tensor D^b(B))]
             conjugate(Tr[Q(D^a(A) tensor D^b(B))]) dA dB
        = Tr(P Q*)/(d_a d_b).

For distinct a or b the integral is zero. For a fixed a,b, simultaneous conjugation invariance restricts P to the commutant. The tensor decomposition is multiplicity-free, so this commutant is spanned by the orthogonal projectors P_J with admissible J=|a-b|,...,a+b in steps of two. For P_J, the squared norm is d_J/(d_a d_b), giving precisely the normalization in N41. This proves completeness on the physical invariant space. The electric eigenvalue is alpha_a^3 alpha_J alpha_b^3 because the bivalent projectors propagate a single path spin and the shared link appears once. This agrees with R72 and R80a. The pointwise trace estimate and central mean give, respectively, |phi|<=sqrt(d_a d_b d_J) and E_lambda phi=sqrt(d_a d_b d_J) alpha_a alpha_b at isotropy. Positive factorial decay permits absolute uniform summation by dropping admissibility and summing three separate factorial series.

For a=b=1 the fundamental singlet projector is (I-Swap)/2. The determinant-one trace identity gives

    Tr[P_0(A tensor B)] = (Tr A Tr B - Tr AB)/2
                       = Tr(AB^(-1))/2.

The normalized singlet feature is R=chi_1(AB^(-1)); the spin-one channel is phi_(1,2,1)=(2 chi_1(A)chi_1(B)-R)/sqrt(3). Both have Haar norm one and are orthogonal. In particular the independent-B-conjugation projection of R is chi_1(A)chi_1(B)/2 of Haar squared norm 1/4. Its orthogonal residual has squared norm 3/4. N40 identifies this six-link rectangle with electric eigenvalue alpha_1^6. The other channel's eigenvalue is alpha_1^6 alpha_2.

### 2. Directed paper bounds

The normalized Bessel formula is the one in N38b. For H_n, successive ratios are w/[(k+1)(n+k+2)], so the tail after k=4 is bounded by

    (w^5 (n+1)!/[120 (n+6)!]) / (1-w/[6(n+7)]).

Using w<1.428 and w>1.427, the listed rational lower partial sums and upper term sums in N41 give H_0 in (1.9,1.907), H_1 in (1.567,1.575), H_2<1.42 and H_3<1.33. The factorial ceiling H_n<=H_0 follows termwise. Dividing using the stated x/2, x^2/6, x^3/24 brackets recovers .49<alpha_1<.50, alpha_2<.18, alpha_3<.05 and alpha_n<(6/5)^n/(n+1)! for n>=4. Precision clarification at N41 lines 204-205: the constant term equals its bound and, for example, the H_0 first power equals .714 when w is replaced by 1.428. These displayed termwise upper bounds are non-strict at the artificial upper endpoint, and the actual w<1.428 gives strict bounds for every positive power. This leaves the strict final inequalities intact.

The three series budgets follow directly from the ratios of their factorial majorants. At n>=4 the successive ratios for d_n^2 alpha_n^4, d_n alpha_n^3 and d_n alpha_n are bounded by .002304, .0096 and .24, respectively. The initial upper for the first two tails is 25*.018^4 and 5*.018^3, respectively, so their geometric tails are below .000003 and .00003. The third tail starts at .0864 and is bounded by .0864/.76<.114. Adding n=2,3 and, for G, n=0,1, gives A2<.01, B2<.019, G<2.86. This is an all-spin argument.

The two pure-coordinate centered sums are orthogonal under lambda. The fundamental variance is less than 1+.54-4*.49^2=.5796<.77^2. The bound for the pair is sqrt(2)*(.09625+.01)<.151, verified by squaring: 2*(.10625)^2<.151^2. By character convolution the rectangle variance is 1+3 alpha_2^2-4 alpha_1^4, at most one since 3*.18^2<4*.49^4. Its row contribution is at most .03125; the other channel has squared supremum bound 12 and contributes at most .03375. For all other mixed labels the triangle sum may be enlarged to all J; the remainder is bounded by 2.86*(.5*.019+.019^2)<.029. After the triangle inequality this gives sigma(x)<.245 uniformly.

For the mean, the two axes cost at most 2*(4*.5^5+.18*.01)=.2536. The mixed fundamental pair costs at most (2*.5^4)^2*(1+3*.18)=.0240625<.0241. The other mixed terms use C2<=A2/3<1/300 and cost less than 2.86*(2*(1/8)/300+1/90000)<.0025. Thus mu(x)>.7198>.719. Squaring and dividing gives e<60025/516961<581/5000. At E=581/5000, v_*=27/50, the positive v_*(1-E)-E is 90263/250000. The squared comparison is 8147409169>8106402500 over common denominator 62500000000. Thus v(e)<27/50 and v(e)^2/(1-v(e)^2)<729/1771<21/50 (729*50=36450<21*1771=37191). The uniform row result is valid at the stated exact coupling and uses no cutoff.

### 3. Actual pinned return and conditional Gram

For a fixed pin b and a terminal time 2<=t<=P-1, the queried edge T(x,y)=h(x)D(x,y)h(y) and the first edge of the return arc supply the two h(y) factors. The remaining profile is a positive integration of D(y,z) against a finite measure independent of y and of the varied queried ancestor x. When P-t=1 the second crossing ends at the pin and the measure is a multiple of its point mass. The opposite pinned arc contributes only x-dependent factors, which cancel in the conditional row. Hence the terminal row is proportional to D(x,y)F(y)lambda(dy), with precisely the actual magnetic reference h^2 normalized. The reverse conditional also admits this description with its own profile, as there is at least one edge between the ancestor and the early pin. This is the N38g argument with the correct common-edge gauge projection of this graph.

Normalizing F makes it the mixture of normalized electric rows with weights proportional to mu(z)pi(dz) by symmetry of D. Both F and p_x have lambda mean one and centered L2 norms at most sqrt(e). Therefore a_x=E_lambda Fp_x>=1-e. Subtract F lambda from Fp_x lambda/a_x, use |a_x-1|<=e and Cauchy--Schwarz on E_lambda F|p_x-1|, obtaining TV distance at most [sqrt(e(1+e))+e]/[2(1-e)]. The diameter doubles this bound. The kernels act between their actual forward and reverse marginal spaces, and the two oscillation contractions yield v^2 for K1=L1*L1. For this compact finite group the continuous positive densities have positive minima, so the conditional kernels relative to the true marginals are bounded continuous and K1 is compact. Every nonzero centered eigenvalue has a continuous representative, to which the oscillation inequality applies. This proves K1<=v^2 I on centered functions. K2 is positive semidefinite and constant-preserving; at t=2 the earlier-than-ancestor pin is deterministic and K2 is the projection onto constants. Both operators split constants from centered functions. Thus (1+q)K1-K2<=q I when q>=v^2/(1-v^2), with zero defect. N35C's operator identities show this is the relevant comparison. The proof has no period penalty and pertains to the ordinary pinned two-face graph.

### 4. Common-frame identities and an exact two-face restriction control

Integrating each of six bivalent site frames produces a two-step central link density p. In the radial tree gauge, the density (9) includes exactly five radial factors, one of which is the shared link 01. Make g_1=r, g_0=g r and g_i=n_i g r for i=2,3,4,5. Haar translation and k(U)=k(U^(-1)) give independent r Haar and g,n_i with density k. Given g,r the four n_i separate by corner. This proves (10) with one shared g and simultaneous conjugation by the same r. All positive kernels normalize in their Haar output coordinates. Since lambda is the product magnetic law invariant under conjugation, averaging r leaves the mean invariant and contracts the L2 norm. Squaring the open kernel uses independent g,g' and factors the output integration by corner. For the exact projected second moment the two Haar root variables reduce by a Haar change of variables to one relative Haar rotation shared by both corners. This proves (11), including its equality refinement. The inequalities in (14) are valid by centering in the product Hilbert space and Cauchy--Schwarz in g, with the stated denominator 1-T for T<1. The independent-frame subtraction identity for t_C and the exact residual squared norm identity also hold.

Here is a direct analytic restriction of (9)-(10) to the two-face fixture, independent of a tensor-rank or Gram implementation. Retain rims 12 and 14, and integrate the other four output chords against Haar. Their p factors integrate to one for all frames. Integrate n_2 and n_4 in their remaining factors to obtain convolution k^{*3} in each retained chord. For a given r,g the retained kernel is a product of k^{*3}(h_A Y_A^(-1)) and k^{*3}(h_B Y_B^(-1)), where h_C=r^(-1)g^(-1)x_C r, by cyclic invariance of the link density. Apply the row operator to Tr[P_J(D^a(Y_A) tensor D^b(Y_B))]. Central convolution supplies alpha_a^3 alpha_b^3 and replaces Y_C by h_C. The common conjugation r drops out of the trace because P_J commutes with D^a(r) tensor D^b(r). The remaining g-average multiplies its spin-J summand by alpha_J. This recovers the entire theta electric eigenvalue alpha_a^3 alpha_J alpha_b^3, for arbitrary a,J,b. For J=0 the shared frame cancels and the rectangle has coefficient alpha_1^6. For J=2 the extra factor is alpha_2. This covers the physical subgraph test of the registration analytically and detects the error of independently averaging the shared frames, which would instead insert alpha_a alpha_b in the open product channel. The control uses Haar output in the electric kernel, precisely the projection used in selecting the subgraph.

The high-valence fusion choices in N41 section 4 have the stated multiplicities, including the K=1 labeling with two independent choices at each endpoint. The spanning-tree feature estimate (6) follows from Schur's lemma at each unit invariant tensor leg and Cauchy--Schwarz on the chord unitary matrices; orthogonality and magnetic density domination give (7). The uniform sign criterion (8) is sufficient since the connected chart has Haar average u_K=1 and the centered L2 error is at most d_K. For the rim cutoff of section 7 the single-chord translated norm has its exact maximum at the identity because the square of each of p,p_K,p-p_K has nonnegative character coefficients, as does the magnetic law at s>=0. The SU(2) product rule thus gives (13), and the six-factor telescoping L2 bound (12) follows by product independence and Minkowski. The conditional mean and two-replica matrix integrals in section 7 are correct after cycling the link trace to hY^{-1} before using centrality. The two different cutoff schemes retain different physical labels and must not be identified. No computed tail size, enumeration or sign is inferred here.

### 5. New analytic control: the separate t_C<=1/25 target fails at isotropy

The author's section 6b projects the fluctuation onto functions of one Haar output rim, obtaining its lower bound for s=0. Use a different projection, on the **Haar input** coordinates, while retaining the magnetic law on the output. Work with one three-face corner, with its notation H(g;x,y), Hbar(x,y), mbar(x), t(x) from section 6a. Write m for normalized product Haar on its three inputs x and lambda for the actual three-chord magnetic output law. By definition

    N = integral mbar(x)^2 t(x) m(dx)
      = E_(g,Y~lambda) ||H(g;.,Y)-Hbar(.,Y)||^2_(L2(m)).

For a fixed Y and g, orthogonally project in x onto the fundamental matrix-coefficient space of x_12 alone (integrate x_13,x_23 under Haar first, then project onto spin 1/2 in x_12). The other rim p factors integrate to one, leaving exactly the single-rim kernel whose fundamental part is

    U_12(g;x,Y) = 2 alpha_1^3 chi_1(x_12 Y_12^(-1) g^(-1)).

Indeed the nonshared n_2 average adds one factor alpha_1 to the length-two coefficient. The projection of Hbar is E_g U_12=2 alpha_1^4 chi_1(x_12 Y_12^(-1)). Translations preserve Haar on x_12, so each translated fundamental character has L2 norm one for every fixed Y and g. Consequently

    E_g ||U_12-E_g U_12||_m^2 = 4 alpha_1^6(1-alpha_1^2).

The projection on x_13 gives the same contribution. These two subspaces of L2(m) are orthogonal because their functions have Haar mean zero and depend on different coordinates. This argument holds for every fixed Y, so it survives averaging under the magnetic law without any density comparison. We obtain

    N >= 8 alpha_1^6(1-alpha_1^2) > 6*(.49)^6 > 2/25.

To bound the input average of the denominator, use invariance of lambda under the residual rotation. The open-frame average of H against lambda equals the physical, projected single-corner electric operator D_corner applied to its magnetic density w=d lambda/dm. Thus mbar=D_corner w and its Haar mean is one. From the temporal coefficient bounds in section 2, alpha_n<=2^(-n) for every n: check n=0,1,2,3 directly, and for n=4 the factorial bound is .01728<1/16 and subsequent ratios are at most .2<1/2. Any nontrivial admissible single-corner network has a support of nonzero elementary edge spins with no degree-one vertex (one nonzero irreducible leg cannot contain a singlet). Its support contains a cycle, and the ordinary single-corner graph has girth four. Therefore every nonconstant electric eigenvalue is bounded above by 2^(-4)=1/16. Completeness of the corner spin basis gives

    integral mbar(x)^2 m(dx) <= 1 + (||w||_m^2-1)/256.

For the isotropic coupling s=11949/5000, the exact product magnetic law has ||w||_m^2=[z(2s)/z(s)^2]^3. The positive series gives z(s)>1.9 and z(2s)<=exp(s^2/2)<exp(3)<21. The exponential inequality follows by (k+1)!>=2^k in the series for z; exp(3)<21 follows from its powers k=0,...,6 and the geometric tail of first term 3^7/7!, ratio at most 3/8 thereafter. As 21/(1.9)^2<6, we have ||w||^2<216. Hence

    integral mbar^2 dm < 1+215/256 = 471/256 < 2.

If the registered separate uniform target t(x)<=1/25 held at every input x, N would be smaller than 471/(25*256)<2/25, contradicting the lower bound. More quantitatively,

    sup_x t(x) >= N / integral mbar(x)^2 m(dx)
              > 512/11775 > 1/25.

All quantities are finite and continuous with mbar>0 on the compact graph. This obstruction holds on the actual isotropic magnetic reference with the same temporal coupling. It rules out the separate sufficient target in C1 at this coupling. It leaves the exact joined moment (11), the product-covariance residual, and a different allocation of the sufficient bounds in (14) available. It gives no sign for the actual double-corner comparison.

## Not done / not checked

The registered Bessel scalar program, rim-cutoff arithmetic, fusion enumeration, and Gram contraction were not executed. No interval cover or all-spin bound on the actual isotropic full six-face row variance was established. The new obstruction and the analytic theta restriction need a reader from another model family. No conclusion for arbitrary spatial boundary pins, volume-uniform gluing, physical continuum strides, or the Yang--Mills mass gap follows from this audit.

## Resume here

Record the failure of the separate uniform C1 variance target at the isotropic coupling after independent paper review of section 5. The next double-corner criterion to investigate is the joined two-replica moment, retaining the common relative rotation or the exact residual covariance. Complete the separately registered arithmetic checks for N41 and seek cross-family review of the two-face proof before advancing its program status.
