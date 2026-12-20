# YM-DS4c — Explicit full comparison constants and fixed-coupling split consequences

Proposed deduction from DS4/DS4b exact-row candidates and the independently reviewed geometric/split arguments of DS2b–d. Result pins efc83c87b and 86b17a2e5. Paper only, with supplementary registered constants arithmetic if desired. The new response proofs and arithmetic still need independent-family review.

This note makes the connection to the fixed-coupling full Wilson comparison and size requirements explicit. The universal .32 certificate and weighted W4F .37 certificate, if accepted, yield the complete hereditary conditional decay used in the prior split proofs; they do not concern couplings growing with cutoff.

## 1. Full comparison constant

Use the survivor weights of DS4 normalized only by their minimum; let zeta=max_h w_h/min_h w_h. Write alpha<1 for the weighted survivor certificate, choose the upper coefficients at the endpoint beta, set T=max_h t_h for the direct one-survivor field response, and t=beta/4 for the recovery of eliminated coordinates.

For a frozen boundary source j0 of class H, the marginal conditional response column is at most alpha w_j0 by the very same maximization as (1) in DS4. All its contributions go to other survivors. For a frozen j0 of class J, no active eliminated j shares a plaquette with it (independence), so only direct field changes enter the conditional laws of its at most eighteen partners, with coefficient at most T. Thus the weighted marginal boundary injection divided by the minimum survivor weight is at most

```
I = zeta max(alpha,18 T).
```

This includes every arbitrary further frozen pattern P. For the universal case the original fixed links are just further frozen variables of the universal no-fixed pattern; for W4F the initial forest edges remain prescribed at identity, and all actual source changes are in its former free set.

Use the weighted survivor comparison with midpoint max distance and range two, as in DS4 Section 4. At ell>=0 with alpha exp(2ell)<1, the connected weighted survivor error converted to unweighted cost is bounded, with target-set weight exp(-ell dist(h,Tset)), by

```
I exp(2ell)/(1-alpha exp(2ell))
      exp(-ell dist(j0,Tset)) delta_j0 .
```

Here Tset is the arbitrary full target set, possibly including eliminated links. Recovery of an active eliminated coordinate uses the conditionally independent vMF law with the sharp-quarter coefficient t for each of its surviving partners or the prescribed source. Each survivor or source can partner with at most six chosen eliminated links, because it has six plaquettes and J is independent. Partner midpoint distance is at most one, so summing their weighted recovery errors gives the full *unweighted* conditional target comparison

```
W_1 on Tset <= K_ell exp(-ell dist(j0,Tset)) delta_j0,
K_ell = (1+6t exp(ell)) I exp(2ell)/(1-alpha exp(2ell))
                                      +6t exp(ell).         (1)
```

The same argument at ell=0 gives K_0, a finite total single-source response uniform in torus and every frozen value. This injection estimate is substantially smaller than the crude general plaquette-block injection of DS2b; it uses the explicit recovered survivor graph instead.

## 2. All hypotheses and sizes at a fixed endpoint

The hereditary full comparison (1) has exactly the form substituted into the reviewed DS2b proofs, with unweighted metric and D_0 replaced by K_0. In particular it controls arbitrary additional mark freeze and boundary values in the W4F rooted/augmented forest chart, by DS2c/d. Conditional all-L² correlation between separated variable sets is bounded by min(1,K_ell exp(-ell d)), via the Lipschitz-oscillation spectral argument of DS2b Section 2. The comparison is about the entire actual conditional Wilson field, not only its survivor marginal.

For fitting fine cubes of side N, the fiber update comparison now uses ordinary unweighted link discrepancy, and the source's geometric count gives

```
C_F <= [1-K_0(18/N-3/N²)]^(-1)
```

when the denominator is positive. The exterior residual bound (D) has row constant

```
R <= (2N+3)^4 + 80 K_ell exp(ell/2)(N+2)^3 S_3,
S_3=sum_(t>=1) (1+t)^3 exp(-ell t).
```

The conservative layer and collar bounds are

```
S_ell=2 K_ell exp(3ell/2)/(1-exp(-ell))²,
delta(j)<=8j/(N-2j+1-S_ell),   N-2j+1>S_ell,
epsilon_c(j)<=K_ell exp(-ell(j-1/2)),
rho_bar<=epsilon_c(j)+sqrt(delta(j)).
```

They use the same shift at most one fine step when choosing a retained mark within its two-link segment (even W4F factor), and are no worse for the freely adaptable universal marks. These formulas are uniform in even blocking factor for W4F, and any path factor for the universal condition provided the fitting fine torus is even. There is no requirement that the coarse side itself be even beyond the source's fitting conventions.

One explicit sufficient large-cube condition follows directly. Choose an integer j>=1 with K_ell exp(-ell(j-1/2))<=.01, and take N satisfying

```
N>=30,  N>=36 K_0,
N>=640 K_ell exp(ell/2) S_3,
N>=S_ell+2j-1+80000 j .                                   (2)
```

At N>=30 the near row ratio (2+3/N)^4<=20, while (N+2)^3/N^3<=8 gives tail ratio at most one by the third condition. Thus R/N^4<=21, C_F<=2 by the second and delta(j)<=.0001 by the last. Consequently rho_bar<=.02 and eta=rho_bar sqrt(C_F R)/N²<=.02 sqrt(42)<.13. The exact split requirement rho_bar²+eta<1 is satisfied with margin. These are deliberately generous fixed constants and not practical numerical scale claims.

A sharper asymptotic use takes j proportional to log N instead, giving C_F=1+O(1/N), R=O(N^4), rho_bar and eta=O(sqrt(log N/N)), as in DS2b. Those are the bounds needed for the adjusted fixed-coupling tower's summable suffix products. For W4F the augmented rooted forest admits every even composite straight-path factor, and the coefficient remains hereditary after adding its extra fixed links. Thus the reviewed DS2d descent and invariant top-law BP argument applies with the new conditional comparison in place of the previous .3163 endpoint. In the universal case the original arbitrary-fixed-pattern and any-path-length argument of DS2b similarly applies. This is a consistency statement about fixed-coupling induced laws and their splits; it does not replace a nonperturbative continuum-scale H1 estimate.

## 3. Illustrative endpoint choices and exact arithmetic plan

Use the DS4b .32 universal certificate (alpha=.982890364738808, all survivor weights unit) with conservative alpha<.983, T<.082, zeta=1 and beta=.32. Use the W4F .37 certificate (alpha=.964402900196516) with alpha<.965, zeta=100000/74156<1.35, and T bounded by the exact coefficient at at most six eliminated neighbors. These constants are to be verified by the frozen exact parameter routine. One may take ell=.005 for the universal and ell=.012 for W4F: both satisfy the strict comparison denominator with these conservative alphas. The explicit formula (1) can be evaluated by outward rational exponent bounds and then the finite geometric sum in (2), obtaining certified but large cube thresholds if wanted.

The supplementary registered exact rational size calculation (registration 9dced95a4, code 2464adfda, output ledger/evidence/YM-DS4/output-sizes.txt) verified both endpoints:

| Endpoint | K_0 upper | K_ell upper | S_ell upper | j | Certified sufficient even N by (2) |
|---|---:|---:|---:|---:|---:|
| universal .32 | 128.834 | 312.663 | 2.546e7 | 2077 | 1954855585091146 |
| W4F .37 | 104.811 | 333.313 | 4.829e6 | 875 | 64361055658930 |

These are conservative sufficient algebraic thresholds, not simulation targets. All checks and predictions in the size registration passed. The actual F threshold from its denominator is much smaller, on order 18 K_0. At the displayed huge N the exact inequalities bound epsilon_c<=.01, eta<.13, C_F<=2 and R/N^4<=21; the direct exact evaluations give R/N^4 near 16.125 and much smaller delta than required. All conclusions depend on the new coefficient proofs and their independent review rather than merely on the observed small-row values.
