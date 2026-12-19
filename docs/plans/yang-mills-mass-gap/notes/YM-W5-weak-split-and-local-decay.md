# YM-W5 — A defective split and a local weak Poincare route

## Result

An estimate on every individual coarse fiber is sufficient for the averaged block route, but some alternatives allow defects charged to bounded observables. This note gives two precise variants. First, additive oscillation defects in the split propagate to the finest scale. If the resulting defect vanishes in the large-torus limit at each fixed regulator, the lattice transfer gap and the continuum step of Hexagon v7 still follow. Second, a **local** oscillation defect in the fine Wilson block Poincare inequality permits a direct continuum decay estimate even when global bad-event probabilities grow with the volume, under stated bounded-observable approximation and returned-limit hypotheses. Neither required defect has been established along the physical tuning. The distinction matters for possible extensions of the small-curvature controls (YM-R473/R475) and the averaged exterior route (YM-AX1/AXP/W2).

Paper argument, pending independent review. Relevant source locations: Hexagon v7, main.tex:5918–5958 (finite speed), 5970–6060 (averaged decay), :6109–6125 (continuum step), :8202–8232 (upward tower), :8955–9020 (split). The program's earlier R475 gives a conditional bounded-observable gradient inequality with an additive rare-event defect. A passage from that gradient inequality to the required block conditional variances remains separate.

## 1. Split with additive oscillation defects

Use the notation of source Theorem 114 and its averaged (X) variant. Write O=ess osc(f), a=mu Var(f|c), E for the fine Dirichlet form, Phi for its conditional fiber form, e for the coarse Dirichlet form of F=E[f|c], and

```
S = n'^(-4) sum_y ||g_y||²,
U = n'^(-4) sum_y ||Pi_Fy g_y||²,
W = sum_y (I-Q) Pi_Fy g_y .
```

Here g_y=F-P_Ty F and all coarse functions are implicitly pulled back to the fine law. The exact projection identity and nested conditioning give E >= S-U+Phi-2 Re<W,k>/n'^4, where k=f-Qf and ||k||²=a. The touched-set counting gives S >= (bn/n')^4 e. These facts do not assume any spectral estimate.

Suppose for bounded invariant f that

```
a <= C_F Phi + d_F O²,
U <= rho² S + d_X O²,
||W||²/n'^8 <= d S + d_D O² .
```

All constants are nonnegative, C_F>0. For example an exact summed (D) with constant R gives d=R rho²/n'^4 and d_D=R d_X/n'^4, by the bound on U. An approximate (D) can be inserted directly in the last premise. Apply Young to the cross term:

```
2 |<W,k>|/n'^4 <= a/(2 C_F) + 2 C_F (d S+d_D O²).
```

Using the first premise on Phi, the following joint split holds if q=1-rho²-2 C_F d>0:

```
a/A + e/B <= E + delta O²,
A=2 C_F, B=(n'/(bn))^4/q,
delta=d_F/C_F+d_X+2 C_F d_D.                     (1)
```

This allows C_B approaching (n'/(bn))^4 with a bounded fiber charge. It is essential to retain the cross term and to pay both the fiber and coarse errors.

Two sufficient conditions for defective premises are worth recording.

* If the fiber Poincare estimate holds with constant C_F on a set of coarse fields of probability 1-p_F, conditional variance on its complement is at most O²/4. Thus d_F=p_F/4. The good-fiber inequality compares the conditional variance with exactly the sum of cube conditional variances defining Phi, within that same fiber. A gradient inequality with an arbitrary gradient term is insufficient for this step.
* For each y suppose a common exterior event A_y in sigma(c_{T_y^c}) has probability 1-p_y, and the conditional maximal correlation of the touched coarse variables with the fine exterior is at most rho on A_y. Since g_y is centered conditional on that coarse exterior, the good conditional law gives the rho² bound. On the complement use ||E[g_y|F_y]||² <= E[|g_y|²|F_y] and |g_y|<=O. Then d_X<=n'^(-4) sum_y p_y. In a more general averaged (X) proof the defective bound on U is the actual requirement.

The factor n'^(-4) sum_y p_y is important: for a common positive p_y on larger tori it grows with their volume. Rarity of each separate event alone cannot be substituted for a small global defect.

## 2. Tower with actual conditional means

Let mu_j be the actual law at level j of a K-step tower. Let (1) hold at each j, with A_j,B_j,delta_j, on all bounded real invariant functions of that level. At level zero assume

```
omega_0 Var_mu0(h) <= E_0(h)+epsilon_0 osc(h)².
```

For bounded f at level K, take f_j to be its successive conditional means down the tower (at level K, f_K=f). Each is bounded with osc(f_j)<=osc(f), by conditional expectation and gauge covariance. Let a_j=E Var(f_j|c_j). Iteration of total variance gives Var(f)=Var(f_0)+sum_{j=1}^K a_j.

Write Gamma_j=product_{i=j}^K B_i, Gamma_{K+1}=1. Expanding the energy lower inequalities (1), with weights 1/Gamma_{j+1}, then substituting the base estimate, yields

```
omega_* Var(f) <= E_K(f)+epsilon_* osc(f)²,
omega_* = min(omega_0/Gamma_1, min_j 1/(A_j Gamma_{j+1})),
epsilon_* = epsilon_0/Gamma_1 + sum_j delta_j/Gamma_{j+1}.     (2)
```

This is the exact defective version of the source's Theorem 101. If A_j are bounded, Gamma_j bounded above, omega_0 bounded below, and B_j>=1 as in the large-cube schedule, omega_* has a positive uniform lower bound and epsilon_* <= epsilon_0+sum_j delta_j. There is no amplification by K beyond the displayed sum. We use the actual tower means; density comparisons would have to pay the difference of those means as in AM4.

## 3. Continuous-time cube resampling and physical support count

Return to the ordinary finite Wilson law. Let P_x be its fine-cube conditional projection, T_tau=exp(-tau A), A=n^(-4) sum_x(I-P_x), its continuous-time cube chain. Each independent cube clock has rate n^(-4). The semigroup is positive, self-adjoint, preserves constants and invariant bounded functions, and does not increase oscillation.

For link support S let Z(S) be the cube origins touching S, s(S)=|Z(S)|/n^4. If the bases of S lie in a lattice box of side h, s(S)<=((h+n-1)/n)^4. This follows by counting translated cubes; it improves the |S| bound used in the displayed source inequality. For fixed physical support and n a bounded below, s(S) is uniformly bounded along refinement.

Use the source's directed adjacency y→z if V_y meets the exterior plaquette neighborhood of V_z. Each z has at most q_n n^4 predecessors, q_n=(2+1/n)^4<=625/16. Coupling full and truncated dynamics by common clocks and equal conditional draws whenever the read exteriors agree gives the same disagreement ancestry as source Lemma 63. For the truncation to cubes in Y_{k-1}(S), any discrepancy reaching S requires a chronological chain of at least k clock events. There are at most |Z(S)|(q_n n^4)^{m-1} sequences of m cube labels when traced backward from S. The expected count of strictly ordered clock events for such a fixed sequence is (tau/n^4)^m/m!, including repeated labels by the factorial moment formula for a Poisson process. Union bounding all m>=k proves

```
||T_tau f-T_tau^Y f||_infty
 <= [s(S)/q_n] osc(f) sum_{m>=k} (q_n tau)^m/m!.       (3)
```

This proof needs actual local Wilson specifications. A nonlocal fine action needs a separate finite-speed estimate.

The distance count from source Theorem 64 remains valid: for d=d(S_f,S_g)>=3n-2, set k=floor((d+2)/n)-2. The truncated T_tau^Y f is independent of variables of every cube meeting S_g. Thus its pairing with A g vanishes, and ||A g||_infty<=s(S_g) osc(g). The covariance decomposition

```
Cov(f,g)=<T_tau(f-mu f),g-mu g>+
          integral_0^tau <T_v f,A g> dv
```

follows by differentiating T_v; constants drop. Equations (3) and the preceding locality charge bound the second term in absolute value by

```
[s_f s_g tau/q_n] osc(f) osc(g) sum_{m>=k}(q_n tau)^m/m!.
```

Choose tau=k/(exp(2) q_n). The factorial tail is at most exp[-k(1-exp(-2))] by k!>=(k/exp(1))^k and the exponential series, as in the source. All dependence on the cutoff in the prefactor is through s_f,s_g, n and k, rather than the individual number of elementary links in the support.

## 4. Two weak Poincare estimates and decay

### 4.1 A global defect

Assume omega Var(h)<=E(h)+epsilon osc(h)^2 for all bounded real invariant h, with 0<omega<=4 (one may lower a larger constant to 4). Let V(tau)=Var(T_tau f). Since its derivative is -2 E(T_tau f), the global oscillation contraction gives

```
V(tau) <= exp(-2 omega tau) Var(f)+(epsilon/omega) osc(f)^2.
```

Bounding the first term of the covariance decomposition by sqrt(V(tau) Var(g)), and using Section 3, yields the source's exponential decay with an additional error at most sqrt(epsilon/omega) osc(f) sqrt(Var(g)). In particular epsilon_{k,L}→0 along the infinite tori for each fixed regulator k suffices. For a fixed word of finitely many links one can first take its torus limit, then the large-time limit, deducing the lattice transfer gap exactly as in Corollary 65. One has recovered Theorem 66's conclusion under this weaker input, including its required hypothesis of nontriviality of the continuum theory.

### 4.2 A local defect

Define the local oscillation at cube x, osc_x(h), as the supremum of |h(U)-h(U')| over configurations identical outside V_x. For continuous functions these are ordinary suprema; bounded functions can be given bounded versions, or the following proof can use continuous functions and the positive continuous Wilson conditional kernels. Put

```
J_n(h)=n^(-4) sum_x osc_x(h)^2.
```

Assume the different weak estimate

```
omega Var(h) <= E(h)+epsilon J_n(h)                 (4)
```

for all bounded continuous real invariant h. This is a volume-local error measure, which can be comparable to osc(h)^2 for a function of a fixed physical box.

Here is a useful bound on J_n(T_tau f). Start two full coupled cube chains from any two configurations differing only inside V_x. A disagreement at S either was initially there, or is carried by a sequence of chronologically ordered dependencies x→y_1→...→y_m with y_m touching S. The union bound on its probability is at most a_x(tau), where

```
a_x(tau) = 1_{x in Z(S)}+
 sum_{m>=1} (tau/n^4)^m/m! *
  #{(y_1,...,y_m): x→y_1→...→y_m, y_m in Z(S)}.
```

All terms independent of the initial configurations. Each prescribed sequence contains strictly increasing clock times, so the factorial moment bound again applies for repeated cube labels. Summing this bound over x gives at most |Z(S)| exp(q_n tau): trace a path backward m times from its last label, with at most q_n n^4 choices at each step, including x. Therefore osc_x(T_tau f)<=osc(f) min(1,a_x(tau)). Using min(1,a)^2<=a yields

```
J_n(T_tau f)<=s(S) exp(q_n tau) osc(f)^2.             (5)
```

This growth estimate uses only the Wilson finite range, independently of beta and the torus size.

Insert (5) into the variance derivative and integrate:

```
V(tau) <= exp(-2 omega tau) Var(f)
  + [2 epsilon s_f/(q_n+2 omega)] *
      [exp(q_n tau)-exp(-2 omega tau)] osc(f)^2.       (6)
```

The first term gives the original exponential decay in separation. The additional absolute covariance error is at most

```
sqrt(2 epsilon s_f exp(q_n tau)/(q_n+2 omega))
    osc(f) sqrt(Var(g)).
```

For fixed physical separation and support, tau chosen as in Section 3 is bounded if n a is also bounded below. Therefore no uniform-in-time smallness of this last error is needed when the ordered regulator limit is taken before the large-delay limit.

## 5. A conditional continuum implication with the local defect

Suppose a_k→0, ell_-<=n_k a_k<=ell_+ for positive fixed lengths, the fine Wilson law satisfies (4) on the returned tori with one omega>0 and the returned upper limit of epsilon is zero. It suffices, for this statement, to assume continuous invariant cutoff observations and limits with physical support in fixed boxes, uniform supremum norms at the cutoffs, and the exact separated limits defining the OS correlation of their continuum representatives. Take the regulator and outer limits in their declared order, at each fixed physical delay t. The physical cube-origin counts in Section 3 are bounded. For t large compared to the fixed support boxes, the integer k in that section is at least (t-O(1))/ell_+ -3. The covariance error from (6) vanishes at every fixed delay. The remaining estimate is bounded by C(1+t) exp[-m t], m=16 omega/(625 exp(2) ell_+), with C depending on the observable and its physical supports. The tail decay exponent in Section 3 is larger than omega/(exp(2) q_n) for omega<=4.

If those bounded limit observables span a dense centered OS subspace, spectral positivity then excludes spectrum in (0,m): for a vector v from the subspace its spectral measure on a compact energy interval below m would give a slower exponential decay of <v,exp(-tH)v> than this bound. The same bound excludes any centered zero-energy measure. Density extends the spectral support conclusion to the whole centered space. A nontrivial theory would have a mass gap.

The two additional requirements in this inference are the local weak inequality (4) with vanishing epsilon, and density/approximation by uniformly bounded cutoff observations. The original continuum construction uses renormalized fields, and an arbitrary renormalized word may have diverging supremum norm or lack the necessary same-cutoff approximation; the density requirement needs proof. One can instead use Section 4.1 if defects vanish first in the large-torus limit at each fixed regulator, without that new continuum approximation hypothesis.

## 6. Proof targets and controls

The R475 gradient estimate with a rare-event term is compatible in spirit with this route. It supplies neither the weak fiber inequality of Section 1 with its resampling forms nor (4). An unconditional probability that a local chart fails cannot establish either full L² maximal correlation or a volume-uniform global weak defect. The local variant gives a precise alternative: seek a per-cube oscillation charge for the defective inequalities that survives the coarse conditional means and becomes (4), or derive (4) directly for the ordinary Wilson law. The tower argument for a global defect uses boundedness alone. Replacing that defect by J_n additionally requires estimates on how the local oscillation form propagates through the induced conditional means. No such estimate is assumed here.

As a control, a two-state reversible chain with a rare state of mass p and escape rate r has a gap of order r, no matter how small p is. For its indicator h, Var(h)=p(1-p) and E(h)=p r. One can make r arbitrarily small while a weak inequality with epsilon at least p(1-p) is valid for every bounded function. Thus a fixed nonvanishing oscillation defect cannot certify a positive spectral gap. The limit or local approximation conditions above are essential.

The finite-speed and spectral arguments are mathematical reductions, pending independent review. They neither prove the required weak condition on the tuned Wilson family nor establish the existence, uniqueness or nontriviality of a continuum limit.
