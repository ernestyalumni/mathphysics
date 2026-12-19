# YM-AM5c. Periodic comparison for the local projected RG and the resulting small-interaction tower

## Proposed result

Let $\Phi$ be a sufficiently small translation-invariant continuous gauge-invariant vertex-box interaction in the norm of YM-AM5b. Let $\mu_{2L}^{\Phi}$ be its periodic Gibbs law with normalized product Haar reference on the fine side-$2L$ torus, and let $c$ be the projected factor-two map. Denote the infinite induced interaction of AM5b by $\Theta=\mathcal R(\Phi)$. Then there are $C,\kappa>0$ and a fitting-size threshold, uniform for $\Phi$ in the prescribed small neighborhood, such that
$$
 \exp(-E_L)\le
 \frac{d(c_*\mu_{2L}^{\Phi})}{d\mu_L^\Theta}
 \le\exp(E_L),\qquad E_L=C L^4e^{-\kappa L}.
 \tag{1}
$$
Here $\mu_L^\Theta$ is the Gibbs law of the periodized induced interaction with product Haar reference. The correction is global in density, but exponentially small in the torus side. It arises from matching local chart specifications to their infinite-volume limits.

Consequently $\mathcal R(\Phi)$ represents the exact infinite projected Gibbs marginal in the small neighborhood. Equation (1) also makes the infinite-action contraction usable along arbitrarily many *finite periodic* blocking steps: only a summable sequence of global density errors remains. The uniform split tower follows from this, the generalized near-Haar split of the separate YM-AM6 packet, and the density-transfer lemma of YM-AM4. This extends the projected-blocking tower from Haar to an explicit nonempty neighborhood of fixed small interactions, subject to independent review of the connected packets. The radius is within strong coupling and physical running-coupling tuning is still open. For a fixed small ordinary Wilson action, the finest lattice block Poincare inequality itself is already available in Hexagon v7 Corollary 74 (main.tex:6440–6452; for example its SU(2) bound at $|\beta_W|\le1/8$ and $n\ge2$). The additional content here is control of the actual projected non-Wilson induced laws and their split constants throughout an arbitrary-depth tower, a missing step identified by the source at main.tex:9662–9665. This construction begins with a fixed small bare law, chosen independently of the lattice cutoff, and its induced actions tend toward the infinite-temperature fixed point. The physical tuning and entry from its weak-coupling levels into this neighborhood remain separate proof targets. AM5l tracks an explicit conservative positive radius for this fixed-law tower with the improved AM5g comparison.

## Labels

- **conjectured**: (1), the consistency with the infinite Gibbs map, and the tower composition. This is a new paper derivation depending on AM5a and AM5b, and the tower conclusion additionally uses the separate AM6 split.
- **source-claims**: the projected global chart of Hexagon v7 (Theorem 441 and Prop. 444), the upward step (Theorem 101) and its cube geometry, as checked in the preceding notes.
- No numerical runs, Lean checks or model calls were used.

## Evidence

### 1. Periodization and lifting chart supports

For a translation-invariant vertex-box interaction, periodize it by taking one representative lower corner modulo the lattice side for each box shape and evaluating its potential on the periodic lift of the field. Include all finite shapes, even large ones whose vertices wrap; summability implies absolute convergence of the finite-volume action modulo arbitrary potential constants. We use the original unwrapped diameters for estimates. Constants can be chosen so each term vanishes at the identity, hence its sup norm is bounded by its oscillation. The same definition applies to the induced interaction on the coarse torus.

Use the block tree gauge, which is local and periodic under side $2L$, and its projected coarse chart. A fine box $Q$ becomes a chart potential with support in $Q'=\lfloor Q/2\rfloor$ as in AM5b. This statement refers to the lift even when its image wraps. Since periodized fine translations are by even length $2L$, the chart translates are by length $L$. The induced chart exponential norm estimate (AM5b (3)) holds uniformly for periodized interactions. To see this, each periodized support containing a specified coarse base $y$ has a lift containing one chosen lift of $y$, and that lifted projected box meets the sixteen fine vertices of the corresponding block. Summing over all such lifts overcounts, which gives exactly the same upper bound. The periodic diameter is bounded by the unwrapped diameter. Absolute tails in the unwrapped sizes are consequently uniform.

Let $p=\|\Phi\|_\gamma$ and use the constants $\lambda_a>\lambda>\gamma>0$ of AM5b. The finite periodic chart law conditioned on all coarse $c$ is the projected map's actual conditional law (Prop. 444) and satisfies the weighted hereditary comparison of AM5b. Infinite chart specifications with any fixed coarse field, including periodic ones on the infinite lattice, obey the same comparison. Both use the exact bounded nearest-neighbor Jacobian factors plus the same local perturbation at lifted coordinates.

### 2. Uniform comparison of local fiber expectations

Fix a single coarse edge $i$ and any coarse field $c$ on the periodic torus. Lift it periodically to $\tilde c$ on the infinite coarse lattice. Put the base of a chosen lift of $i$ at the origin. Let $B$ be the chart block-coordinate ball of max-radius $R_B=\lfloor L/4\rfloor$ about this origin; all its chart cells have an injective projection into the torus. Let $S$ be the smaller ball of radius $R_S=\lfloor L/10\rfloor$.

We compare the conditional chart laws on $S$ in the torus and on the infinite lattice, uniformly over $c$. For a given exterior configuration of chart variables on the periodic torus, extend it periodically in the lift outside $B$. Values at other translates of $B$ may be taken from the original configuration under consideration. The choice is irrelevant for the short terms below. Condition both the finite torus specification and the infinite specification on this frozen exterior. Every chart interaction whose unwrapped diameter is less than $L/8$ and meets $B$ has exactly one lift that meets $B$. Indeed the sum of the corresponding widths of $B$ and the interaction is strictly less than $L$, so two translates by a nonzero period cannot both meet $B$. Such an interaction cannot also meet another periodic copy of $B$. Its conditional dependence on the free variables of $B$ is identical in the two specifications at the matched exterior. This applies in particular to the unperturbed nearest-neighbor Jacobian factors for large $L$. Interactions that meet only frozen variables are irrelevant to the conditional law.

In each specification delete the perturbation terms whose unwrapped diameter is at least $L/8$ and which meet $B$. Their total oscillation is bounded by
$$ K |B| p_a e^{-\lambda_a L/8}\le K' L^4 p\, e^{-\lambda_a L/8}, \tag{2} $$
where $p_a=O(p)$ is the chart norm of AM5b. For fixed exterior the normalized conditional density before and after deletion has ratio between the positive exponentials of plus or minus this bound. The two shortened specifications are identical, so the total variation distance between the original conditional laws on $B$ is at most a constant times (2) for large $L$.

Next compare the infinite specification in $B$ with any other exterior values, keeping $\tilde c$ fixed. The multiboundary version of AM5b (7) bounds their expected marginal Hamming discrepancy on $S$ by
$$
 K_1\sum_{j\notin B}e^{-\lambda d(j,S)}
 \le K_2(1+L)^4 e^{-\lambda(R_B-R_S)} .
 \tag{3}
$$
For the last bound count base-position shells around $S$, with four direction cells per base, and absorb their polynomial growth. A coupling with this bound also bounds marginal total variation since a discrepancy in any of the target cells costs at least one. Averaging the boundary comparisons over the two exterior laws proves that the torus and infinite charter marginal on $S$ differ in total variation by at most $K_3e^{-\kappa_1 L}$ for some $\kappa_1>0$. All constants are uniform in arbitrary coarse values, in the selected edge, and in sufficiently small $p$.

This argument requires neither small coarse plaquettes nor identification of the periodic holonomy with a trivial one. The finite-period seam is one of the possible exterior modifications outside the local chart ball.

### 3. Single-edge relative action differences

Prescribe a new value of the coarse edge $i$. Let $H_L(c)$ be the finite projected logarithmic density relative to coarse product Haar, modulo constants. As in AM5b (12),
$$
 H_L(c^i)-H_L(c)=-\log\mathbb E^{\rm torus}_c A_i^L,\qquad
 A_i^L=\exp[-(V_L(c^i,z)-V_L(c,z))],
 \tag{4}
$$
where $V_L$ is the full finite chart action. The infinite effective action difference, defined via the infinite chart pressure-ratio cocycle in AM5b, is
$$
 h_i(\tilde c,\tilde c_i')=-\log\mathbb E^{\infty}_{\tilde c} A_i^\infty .
 \tag{5}
$$
The change in (5) is at the one chosen lifted edge, rather than at all its periodic copies.

Truncate the perturbation terms in the exponent difference defining $A_i^L,A_i^\infty$ to unwrapped chart support diameter at most $R_S$, leaving the base Jacobian difference. These short terms affected by changing $c_i$ have a unique lift containing the chosen base of $i$, and use only chart coordinates in $S$. Their differences agree exactly between the finite and infinite formulas. The omitted exponent differences have sup norm at most $Kp_a e^{-\lambda_a R_S}$ by the weighted chart norm at that base point. Thus both insertion truncations have a common function of $S$, and their pointwise errors are bounded by $Kp_a e^{-\lambda_a R_S}$, since insertion exponents are uniformly bounded. Equations (2)–(3) yield
$$
 |\mathbb E^{\rm torus}_c A_i^L-\mathbb E^\infty_{\tilde c} A_i^\infty|
 \le K_4 e^{-\kappa_2 L}.
$$
Both expectations are bounded below by a uniform positive constant. Taking logs proves
$$
 |H_L(c^i)-H_L(c)-h_i(\tilde c,\tilde c_i')|
 \le K_5 e^{-\kappa_2 L}.
 \tag{6}
$$
Uniformity includes changes of arbitrary size in the compact group.

The interaction $\Theta=\mathcal R(\Phi)$ constructed in AM5b represents the infinite relative pressure cocycle $h_i$ via its local energy differences. Let $\widetilde H_L(c)$ be the periodic Gibbs action of $\Theta$. Short induced box potentials of unwrapped diameter less than $L/8$ that respond to the periodic change at $i$ correspond bijectively to their lifts responding to the chosen single-edge change in the infinite field. All other short ones have zero difference. Long terms in the two local energy differences are bounded by $K\|\Theta\|_\gamma e^{-\gamma L/8}$, using (1) of AM5b at an endpoint of $i$ and overcounting lifts if necessary. Hence
$$
 |(\widetilde H_L(c^i)-\widetilde H_L(c))-h_i(\tilde c,\tilde c_i')|
 \le K_6\|\Theta\|_\gamma e^{-\gamma L/8}.
 \tag{7}
$$
Combining (6)–(7) bounds every single-coordinate change of $H_L-\widetilde H_L$ by $C e^{-\kappa L}$. Any two coarse fields differ by at most $4L^4$ sequential single-edge changes, so the oscillation of the total action difference is at most $E_L$ as in (1), with enlarged $C$. The ratio of the two normalized positive densities is the exponential of this action difference divided by its normalization. Its logarithm lies between minus and plus the oscillation. This proves (1).

### 4. Actual infinite projected marginal

The original small-interaction model has a unique infinite Gibbs law, as does the induced interaction when its norm is small enough. This follows directly from product-reference single-link Dobrushin comparison: changing one boundary link in a one-link conditional specification changes only box factors containing that boundary link and the updated link. Summing their oscillation bounds over exterior links costs at most a constant times $\sup_x\sum_{Q\ni x}(1+D(Q))^4\operatorname{osc}\Phi_Q$, which is $O(p)$ by the exponential norm. The normalized conditional density ratio estimate then makes the maximal row and column transport sums smaller than one for sufficiently small $p$, with an exponential distance weight of smaller exponent also available. The weighted finite-volume comparison and compactness argument of AM5b apply to this direct product reference. Hence periodic finite measures converge locally to the unique infinite Gibbs measures of the two interactions, with the same property for any fixed boundary conditions exhausting the lattice. This step is also part of the separate AM6 top-law argument.

The projected map is local and continuous, so the pushforward of the original periodic measure converges locally to the pushforward of its original infinite Gibbs limit. Equation (1) gives vanishing total variation distance, even for the full finite coarse field, from the periodized induced interaction measure. This identifies the infinite pushforward with the Gibbs law of $\Theta$. Thus $\mathcal R$ is a genuine induced-action map, rather than only a formal linear or cumulant expansion. Its repeated application in the small neighborhood is justified by the contraction result AM5b (25); choose the initial radius small enough that every intermediate norm is within all uniqueness and comparison radii.

### 5. Composition on finite tori

This paragraph records how (1) supplies the density comparison needed by the separate generalized split. Let a finest translation-invariant interaction $\Phi_K$ be any sufficiently small member of the neighborhood where all successive infinite induced actions remain uniformly small, and define
$$ \Phi_{j-1}=\mathcal R(\Phi_j),\qquad L_j=2^jL_0,\qquad
 \nu_j=\mu_{L_j}^{\Phi_j},\qquad \mu_K=\nu_K,\quad\mu_{j-1}=(c_j)_*\mu_j. $$
Here $\nu_j$ is a periodic reference Gibbs law on level $j$, and $\mu_j$ is the actual induced law on that finite tower. The norms of the $\Phi_j$ decrease geometrically in groups of the fixed number of steps from AM5b, and their intermediate norms are uniformly small.

If $d\mu_j/d\nu_j$ lies within $e^{\pm\sigma_j}$, its pushed density relative to $(c_j)_*\nu_j$ is the corresponding conditional expectation, with the same bounds. Apply (1) at coarse side $L_{j-1}$ to get recursively
$$
 e^{-\sigma_j}\le\frac{d\mu_j}{d\nu_j}\le e^{\sigma_j},\qquad
 \sigma_j=\sum_{i=j}^{K-1} E_{L_i}.
 \tag{8}
$$
Since $E_L=C L^4e^{-\kappa L}$, the estimates used for AM4 carry over with exponent four in place of the earlier holonomy prefactor. In particular
$$
 \sum_{j=0}^K\sigma_j\le \sum_{i\ge0}(i+1)C(2^iL_0)^4e^{-\kappa 2^i L_0}<\infty
 \tag{9}
$$
uniformly over depth and over all sufficiently large $L_0$. The bound goes to zero as the lower bound on $L_0$ increases. Also for those sizes $\sigma_j\le 2E_{L_j}$, by the dyadic tail estimate.

Use the separate one-step split for small local interactions as in YM-AM6: on each $\nu_j$ with its **actual** one-step pushforward $(c_j)_*\nu_j$, there are uniform constants $A_j^\nu$ bounded above and
$$ B_j^\nu=(n_j/(2n_{j-1}))^4(1+O(\log n_j/n_j)),\qquad n_j=2n_{j-1}+1, $$
over fitting cubes. We may choose $B_j^\nu\ge1$. This gives a bounded product along the geometrically increasing cube widths, as in AM4. The density transfer lemma of AM4 applies with fine tilt $w=d\mu_j/d\nu_j$, coarse density ratio relative to $(c_j)_*\nu_j$, and constants
$$
 m_j=e^{-\sigma_j},\quad M_j=e^{\sigma_j},\quad
 \varepsilon_j=e^{\sigma_j}-1 .
$$
It explicitly pays for the change of conditional coarse mean. Its required charge condition is
$$
 \frac{(L_{j-1}/n_{j-1})^4\,\varepsilon_j}{m_jM_j B_j^\nu}
 \le\frac{1}{2A_j^\nu}.
$$
For sufficiently large $L_0$ this is uniform over $j$ and depth. Indeed $m_jM_j=1$, $B_j^\nu\ge1$, $\varepsilon_j\le2\sigma_j$ and $L_{j-1}/n_{j-1}\le L_0/n_0$ for $n_j=2^j(n_0+1)-1$. Thus the left side is bounded by $K n_0^{-4}L_j^8e^{-\kappa L_j}$, which tends to zero uniformly for $L_j\ge L_0$ large. The actual split constants are
$$
 A_j=2A_j^\nu e^{2\sigma_j},\qquad
 B_j=B_j^\nu(1+\varepsilon_j)e^{2\sigma_j}.
$$
Equation (9) bounds all their suffix products and $A_j$ uniformly. The AM6 top-law result provides a uniform coarsest block Poincare constant on $\nu_0$ for the same small interaction neighborhood. Density comparison (8) transfers it to $\mu_0$ with factor $e^{-2\sigma_0}$. Hence both premises of Hexagon Theorem 101 hold for this small-coupling projected-blocking tower.

All these tower conclusions depend on the independent generalized split proof, as well as review of AM5a–AM5c and AM4. The generalized split and density-transfer arguments reside in their separate AM6 and AM4 packets; the integrated tower result is conditional until those dependencies and their reviews have been gathered together. They apply for example to sufficiently small **fixed positive** conventional Wilson coupling at the finest scale, which is a small translation-invariant plaquette interaction in the box norm. No extrapolation from this fixed strong-coupling regime to rising physical coupling is justified.

## Not done / not checked

- Need cross-family review of the three AM5 notes. The periodized specification comparison and pressure-difference normalization (6)–(8) are central checks.
- The small interacting tower conclusion uses the separately derived AM6 split and its coarsest-law estimate; it should be checked against that packet's exact geometry and norms before relying on it.
- This analysis does not control projected induced actions in the weak-coupling or physical crossover regime. It establishes a candidate local RG contraction only in a small strong-coupling neighborhood.
- No numerical or formal verification was performed.

## Resume here

Audit the finite torus lift and interaction norm at wrapped supports, then check the joint AM4 density transfer and AM6 split for the periodized local reference family. If these survive, the induced-law tower obstruction at fixed sufficiently small coupling is removed; the next key proof target is a corresponding controlled interaction neighborhood or transition through the physical crossover.
