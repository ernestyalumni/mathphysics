# YM-L1r — Independent review of straight-path tower descent

Reviewed commit: `a1882b96`. Verdict: **changes**. Proposition 2 and Corollary 3 are valid with the stated fitting conditions; the descent table and the decimal in Proposition 5 require correction. There is also a stronger conditional consequence of the reviewed W2 proof: the split constants are uniformly composable along an adjusted tower at each fixed coupling below 2/9.

## 1. Composition and the split inequality

I checked the composite map in E1, the proof of Proposition 2, and Hexagon v7 Theorem 94(i) (main.tex:7840–7861 and its proof), the upward step Theorems 100–101 (8160–8240), and Theorem 120 (9397–9420).

Concatenating straight paths gives exactly the composite straight path, and tower conditioning gives the stated identity for the conditional means and fiber variance. The law of the lifted function is preserved. Theorem 94(i) gives the inequality for its fine Dirichlet form and thus both terms of the split inequality with the product factor (Bn'/N)^4, provided n'>=2r_j+2, 2<=N<=B(n'-2r_j-1)+1, and the tori fit. Applying Theorem 120 to the composite block size 2B is legitimate. This proves Corollary 3 in its stated small-coupling range, with geometric growth of its displayed product.

A marginal law may generate long-range interactions. No claim that every range is actually present follows from merely integrating links in E1.

The table's descent of (F) uses nested conditioning: adjoin the same composite block variables to the two exterior algebras, and use the same geometric counting as in Theorem 94(i), with the indicated scale factor.

The (S), (X), and averaged (X) row needs additional work. The compared fine and coarse centered spaces have to agree for the norm comparison to apply. For example, if a fine cube touches only some of the paths touched by the pulled-back larger coarse cube, the latter residual may depend on marks fully exterior to the former. In a product law with independent nonconstant marks X,Y, let the large touched set be {X,Y}, the small one {X}, and take the centered function Y. It is centered given the exterior of the former and fully measurable given the exterior of the latter. Projection nesting alone therefore does not derive the claimed bounds with their specific centering hypotheses. The same issue occurs when invoking a screened interior or using the coherent family of residuals for the average. One must prove a correspondence of the residuals and geometry or use the split descent directly. Proposition 2 itself uses the full lifted function and is unaffected.

## 2. Uniform product at fixed strong coupling: additional derivation

This part is a new consequence, conditional on the source lemmas, the averaged split review, and W2 as reviewed in YM-W2r (the pin is on the tracker). The independent Claude review YM-L1t has accepted this extension with the scope corrections recorded below.

The W2 proof extends to any integer straight-path factor b>=2 with unchanged constants. Lemma 116(ii) is stated for such b: reading main.tex:9131–9180, the gauge along disjoint paths uses partial products with a freely chosen marked link; the conditional joint law of any subset of marks and all off-path links is the Wilson specification with the remaining path links frozen. It depends on b only through the geometry of these paths. In the proof of W2 Proposition 1, mark each path lost on removing the first (respectively last) layer within that layer. The two sets are disjoint and their base points differ by s-1 in that coordinate. Even if one set is empty the inequality holds. The distance estimate of Lemma 117 is thus unchanged for fitting fine boxes. The four-projection recursion and fine translations sum over the same fine positions. For the collar, mark each path of the inner touched set inside the inner cube. Any original exterior path link is either unmarked, hence a function of the independent Haar gauge variable, or is marked and outside the inner touched set. All other exterior links are functions of that variable and exterior off-path links. The separation is j+1 fine steps, independently of path length. These are exactly the ingredients of W2 Propositions 1 and 3 and Theorem 2. Source Theorem 118 and the proof of (D) in Theorem 120 already hold for arbitrary b, with alpha_N and R_N depending on N and xi alone (main.tex:9254–9282, 9424–9479).

Consequently, for fixed 0<=beta_W<2/9 and large fitting fine cube side N, the averaged split constants for block size b are
```
A_N = 1/((1-eta_N)(1-alpha_N)),
B_N = (N/(bn))^4/(1-rho_N^2-eta_N),
rho_N = O_xi(sqrt(log N/N)), eta_N = O_xi(sqrt(log N/N)),
alpha_N = O_xi(1/N).
```
Here rho_N is an upper bound supplied by W2 with logarithmic collar. Fix an upper coupling strictly below 2/9 to make these constants uniform in the allowed couplings. For example Gamma_s >= s-2 xi/(1-xi)^3 gives the layer loss O_xi(j/N) and eps_c <= xi^(j+1)/(1-xi); choose j growing logarithmically. All quantities are positive at sufficiently large N.

Consider any K-stage tower of factor-two straight paths with n_j=2n_{j-1}+3, j>=1, and L_j=2^j L_0 with L_0 even and L_0>=2(n_0+3)+4. The composite map from K to j has B=2^(K-j), range one. Take N_j=2B n_{j-1}. Then N_j<=B(n_j-3)+1, N_j is large enough for Theorem 114 for the composite map of factor 2B, and the fine and coarse tori fit. Also
```
2^K n_0 <= N_j <= 2^K(n_0+3),
kappa_j = (n_j/(2n_{j-1}))^4.
```
Substitute the averaged constants in Proposition 2, taking N=N_j and b=2B. This gives C_{A,j}=kappa_j A_{N_j} and C_{B,j}=kappa_j/(1-rho_{N_j}^2-eta_{N_j}). Choose n_0 sufficiently large depending only on the allowed coupling range. The geometric factors telescope in the full product to (n_K/(2^K n_0))^4 <= ((n_0+3)/n_0)^4. The other factors are bounded by exp(C_xi K sqrt(log(2^K(n_0+3))/(2^K n_0))), using -log(1-z)<=2z at z<=1/2. The exponent is bounded uniformly in K. All factors C_B are at least one, so all suffix products obey the same bound. C_A is bounded uniformly as well.

This verifies the split-product premise of Theorem 101 with the adjusted cube schedule for the stated strong-coupling range. At fixed strong coupling the other premise (H1) also follows from the source: Theorem 72(i) gives BP(n,1-alpha_n) for the fine Wilson law, and Proposition 130(i) (or Theorem 94(ii)) with b=2^K and fine n'=2^K(n_0-1)+1 gives BP of the top law with constant at least (1-alpha_{n_0-1})(1-1/n_0)^4. This is uniform in height and fitting tori for large n_0. The resulting Wilson-law BP also follows directly with a better constant from Theorem 72(i); the new consistency result is the full induced-law split-product premise (H2). The individual split constants may depend on the tower height through N_j, with all the required bounds uniform. The exact Corollary 102 schedule n_j=2^j n_0 is not used here. The physical tuning requires beta_W increasing out of this range. No continuum limit, nontriviality or physical mass-gap claim follows.

## 3. Row-sum comparison and independent directed arithmetic

Proposition 5's path decomposition is correct for the convergent comparison series when t<1. Each excursion from a marked link with intermediate links off the paths either returns to the starting mark (weight r) or ends at a different mark (weight t-r). The sum of all allowed chains to a different mark is (t-r)/(1-r)<=t. For t=1 the formula also requires r<1 and a convergent full restricted comparison series. In the claimed small-coupling range 18c<1 provides convergence. The chain weights are symmetric before repeated returns, and the return weight is the same in each marked class by translations and rotations, so the column bound follows. The induced coefficients themselves need not be symmetric.

I derived the period-two incidence graph directly from the 96 plaquettes and used separate directed integer iteration to bracket the fixed-point solution (registration and output in ledger/evidence/YM-L1r). All four marked classes agree; the graph has 18 partner incidences per row, and the marked-to-marked degree is 3. At beta=0.221090 the row majorant is in [0.499995949972, 0.499995949982]. At beta=0.2211 it is in [0.500159568725, 0.500159568736]. The output reported in L1 itself rounds its root to 0.221090. Thus replace "beta<=0.2211" by the rigorously validated beta<=0.221090, using monotonicity of the positive path series. The higher endpoint is a failure of the numerical majorant to establish 1/2, and gives no lower bound on actual influence.

## 4. Two-dimensional identity and weak-coupling scope

The character expansion in E4 is correct. At fixed coarse data the fine off-path Haar integrations enforce no boundary there; on a path every edge has the same boundary indicator. In two dimensions this forces the plaquette set to be constant within every coarse cell. The surviving boundary is the coarse boundary. On a torus the empty and full plaquette sets are both accounted for, with the correct complementary weights. Hence the coupling transforms exactly as tau -> tau^(b^2). I checked the proof and control output, without repeating the original 2^32 enumeration. Its product-law convergence is for fixed coarse geometry and fixed |tau|<1.

The weak-coupling discussion uses heuristic single-loop asymptotics. Even exact convergence of each bounded-subset marginal would not uniformly control conditional influences when volume grows. As an independent control, a uniform law on N signs conditioned on their product being +1 has independent uniform law on every proper subset, yet its total variation from the product law is 1/2 and a single sign is determined given the others. This illustrates the missing implication. The proposed straight-path degeneration for the Wilson law remains heuristic in the scope of this packet.

## 5. Decision

Accept the split descent and the two-dimensional identity. Require a correction to the projection descent row and the endpoint of Proposition 5. The independent Claude review YM-L1t accepted the fixed strong-coupling extension of Section 2 with scope and citation changes. Those changes are applied above. The optional sharper geometry n_j=2n_{j-1}+1 from Proposition 130(i) and its refined projection charge are recorded in that review; the present proof retains its checked +3 schedule.
