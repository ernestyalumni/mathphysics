# YM-LEM8p — Local oscillation propagation for the compact convex comparison mean

Proposed analytic result, December 19, 2026. Uses the auxiliary projected-fiber chart of YM-LEM8j and its uniform conditional massive covariance bound of YM-LEM8k (see tracker pins for these independent branches), and the local oscillation framework of YM-W5. Paper only. Independent review required.

The comparison coarse mean of a bounded invariant fine function has a controlled local l1 oscillation charge at enlarged cube sizes. Its geometric factor approaches one for cubes much larger than a logarithmic coupling/size collar. A nested agreement coupling handles the whole far exterior simultaneously and avoids charging a failure probability to the global oscillation. The actual coarse conditional mean is close to the comparison mean in L² by LEM8k, but control of the actual coarse block Dirichlet form of that replacement error remains open.

## 1. Comparison laws under a local change of coarse data

At one factor-two projected step, let c be the coarse link field and ν_c the auxiliary comparison law of LEM8j: free chart log coordinates in fixed product balls, with the above-threshold type-two plaquette terms of the fine action deleted as specified there. Every ν_c has a uniformly positive Hessian floor lambda beta, upper bound Lambda beta, finite-range interactions and uniform local derivative bounds. Let Θ(c,z) be the exact local projected-map inverse in block tree gauge. Define

```
F_good(c)=∫ f(Θ(c,z)) dν_c(z)
```

for bounded real gauge-invariant fine f. The definition evaluates a fixed chart representative; its values on different coarse data may vary discontinuously at the type-two deletion threshold. No differentiation of that threshold is used. The coarse mean remains gauge invariant: a block-root gauge change rotates the chart variables by orthogonal conjugations, preserves their logarithm balls and the plaquette angle cutoff, and transports the comparison law covariantly; f itself is invariant.

Let c,c' differ only on coarse links based in a coarse cube S of side u. The two potentials U_c(z), U_c'(z) on the *same* product domain differ by local terms supported in S enlarged by a fixed constant number R of coarse cells. This follows from the local exact reconstruction, the local Haar and Jacobian factors and the fact that each deleted term depends on its coarse plaquette, hence on a fixed local set of coarse links. Denote their full potential difference by D(z)=U_c'(z)-U_c(z). Additive constants are irrelevant. Each altered term and its derivatives in the chart variables have magnitude bounded by C beta (beta>=beta_0). The total support contains O((u+R)^4) cells with bounded incidence, so

```
||grad_z D||² <= C beta² (u+R)^4.
```

The convex interpolation U_t=(1-t)U_c+t U_c' is uniformly convex on the same product domain, with the same range and bounds. For every such interpolation, the usual convex Neumann Poincare bound, or LEM8g's Hessian-floor variance estimate, gives

```
Var_t(D) <= C beta (u+R)^4 .                                (1)
```

This is valid across a deletion cutoff because it concerns the difference of the two endpoint potentials, not a derivative of the cutoff as c changes.

Take E_r to be the set of *all* chart cells at periodic max distance more than r from S. The normalized derivative of the expectation of a bounded E_r-measurable mark h under U_t is the negative covariance with D. By LEM8k's massive conditional all-function bound, the two groups have correlation at most min(1,2 exp(-a(r-R))) for some fixed a>0. The estimate uses the fixed local support of D, not the cardinality of E_r. For a test of oscillation at most one, its standard deviation is at most 1/2. Integrating the covariance and using (1) gives the full far-marginal row comparison

```
TV((ν_c)|_(E_r),(ν_c')|_(E_r))
 <= delta(r) := min(1,C sqrt(beta)(u+R)^2 exp(-a(r-R)_+)).
                                                               (2)
```

If r is too small use the trivial one. The constants do not depend on total volume, c,c' or how many coarse links differ within S. In particular this is not a bound comparing only a fixed-size distal mark; it holds for the entire outside marginal jointly.

## 2. A nested agreement coupling

We need one coupling with the simultaneously controlled failure events on nested exterior sets. Here is a general elementary construction for two laws μ,ν on a finite product of Polish spaces and a finite decreasing sequence of coordinate sets E_0 superset E_1 superset ... superset E_M (the last one empty).

Let μ_rem,ν_rem be the equal-mass residual subprobabilities after allocating previously matched parts of a coupling. At stage r, take the greatest common submeasure of their E_r marginals, i.e. the measure with entrywise density the minimum relative to their sum. Lift this submeasure to each full residual law by its conditional distributions given E_r. Couple those lifted parts on identical E_r values and arbitrary conditional remaining variables, and subtract the lifted submeasures from μ_rem and ν_rem. Each preceding allocated part agrees on its earlier larger exterior and hence also on E_r. Therefore the total previously subtracted marginal measure on E_r is the same on both sides. Subtracting that common measure before taking the minimum removes precisely its mass from the original common E_r marginal. Consequently the total mass allocated to agree on E_r after this stage is exactly

```
1 - TV(μ|_(E_r),ν|_(E_r)).
```

The residual E_r projections after this stage are mutually singular, so later allocations cannot increase that agreement mass. At the empty exterior allocate any remaining mass. The resulting coupling therefore realizes all the maximal agreement probabilities simultaneously. Regular conditional distributions exist on the finite product in question. No assumption of independence of nested exterior variables is made.

Apply this construction to the E_r of Section 1. For the coupled chart coordinates z,z' define R_* to be the least nonnegative integer r such that z,z' agree on E_r; if they already agree on E_0 use zero. All indices are finite since the lattice is a finite torus. Then

```
P(R_*>r) <= delta(r)                                       (3)
```

for each r, uniformly in both endpoint coarse configurations. This is stronger than constructing unrelated couplings for each r separately.

## 3. Physical support of the coupled fine discrepancy

Because c,c' agree outside S and z,z' agree outside S enlarged by R_* cells, the two tree-gauge representatives Θ(c,z),Θ(c',z') agree as fine link fields outside a further fixed cell enlargement. This is the exact local inverse support in LEM8j: a reconstructed crossing only uses its own pair and the neighboring inside coordinates. Let R_0 absorb that enlargement and the chosen convention for fine base positions. The disagreement is contained in the aligned fine cube of side

```
n(R_*) = 2(u+2(R_*+R_0)) ,
```

centered on the corresponding aligned coarse cube. The expression for f is gauge invariant, so evaluating both representatives in tree gauge is legitimate; the oscillation is the physical fine-link oscillation on this containing cube. Hence, with b_r(y)=osc_(aligned fine cube of side n(r) about S_y)(f),

```
osc_(S_y)(F_good) <= sup_(c,c' differ on S_y) E b_(R_*)(y)
                   <= b_r0(y) + sum_(r>r0) delta(r-1) b_r(y). (4)
```

The last line is the monotone-radius tail bound: telescoping b_r-b_(r-1) on the finite random radius gives the result with those increments, and replacing the nonnegative increments by b_r only increases it. On a torus whose radius exhausts the coordinates the containing cube can be taken to wrap or to equal the full torus, and the sum may stop. Equation (4) never charges osc(f) on a rare event except through the geometric local oscillation b_r for that radius.

## 4. Sum the local oscillations with a near-one geometric factor

For fine side n define I_n^fine(f)=n^(-4) sum_x osc_(V_x^n)(f), over all fine lattice origins. For coarse side u use I_u^coarse with all coarse origins. Let r0>=0 be chosen below and take the even n0=2(u+2(r0+R_0)), then n'=n0+1. Assume the fine torus fits the n' update cubes. For each coarse origin y, the aligned fine cube of side n0 is contained in all sixteen fine cubes of side n' whose bases are the aligned base minus one of the sixteen offsets in {0,1}^4. Thus b_r0(y) is at most the average of their oscillations. When summing over y these origins, including their offsets, exhaust all fine origins once (a common aligned shift does not matter). The normalized contribution becomes

```
u^(-4) sum_y b_r0(y) <= (n'/(2u))^4 I_n'^fine(f).            (5)
```

For r>r0, cover its enlarged aligned fine cube by at most

```
N_r = ceil(n(r)/n0)^4 <= C (1+(r-r0)/u)^4
```

aligned fine cubes of side n0, with deterministic offsets relative to y. A periodic wrap may be covered by the same translated images, even if some coincide. Oscillations are subadditive over a cover, since changing the links of those cubes successively transforms any two configurations agreeing outside the union. Apply the same sixteen-offset averaging to each tile: its translation over coarse y is an aligned translation family. Therefore

```
u^(-4) sum_y b_r(y) <= (n'/(2u))^4 N_r I_n'^fine(f).
```

Using this and (5) in (4) gives

```
I_u^coarse(F_good)
 <= (n'/(2u))^4 [1+sum_(r>r0) delta(r-1) N_r] I_n'^fine(f). (6)
```

Choose r0 large enough that delta(r0) <= (u+1)^(-2), for example a ceiling of R+a^(-1) log(C sqrt(beta)(u+R)^2(u+1)^2) plus a fixed margin. Then r0=O(1+log beta+log(u+1)), uniformly in the volume. For r>r0 the exponential bound (rather than its truncation at one) decays geometrically after this point. Hence the sum in brackets is at most C'/(u+1)^2 by exponential summation, including the polynomial cover bound. In particular if u is large relative to 1+log beta,

```
n' = 2u+O(1+log beta+log u),
I_u^coarse(F_good)
 <= [1+O((1+log beta+log u)/u)] I_n'^fine(f).                (7)
```

The factor near one depends crucially on charging the full near discrepancy cube once, together with the simultaneous nested exterior coupling and the sixteen-origin counting. A cell-by-cell Hamming estimate on the near discrepancy would generally lose a factor proportional to the coarse cube volume.

At fixed beta a size schedule allowing a logarithmic additive margin at successive doublings can have a bounded product of these factors. This alone does not justify the analogous physical schedule with beta growing, particularly at small top-level u. Nor can the increase of n' in (7) be removed by assuming a universal near-one growth bound for the oscillation sum at slightly different cube sizes. For a simple finite binary field example let f take values 0 at all-zero, 1 for Hamming weights 1 through M-1, and 2 for Hamming weight at least M. Changing any nonempty set with fewer than M coordinates has worst oscillation exactly 1, while a set of size M has oscillation 2. With M=(n+1)^4 for one coordinate per site, the normalized oscillation sum can jump by nearly a factor two between cubes of sides n and n+1 in a fitting torus, despite subadditivity and monotonicity. Smooth analogues can be formed using local continuous coordinate marks and threshold functions with margins. Consequently (7) should be used with its actual enlarged size, not silently at 2u+1.

## 5. Optional smooth deletion to preserve continuity

If the eventual weak inequality is stated for continuous functions, the sharp deletion comparison may not itself yield a continuous F_good. There is an equivalent smooth variant of the comparison construction. Fix a smooth gauge-invariant scalar cutoff χ of a coarse plaquette trace, equal to one for angles at most δ_0/2, zero for angles at least δ_0 and between zero and one elsewhere. Replace the type-two terms of the auxiliary action by χ times those terms. Every term with nonzero weight still has its coarse reference curvature at most δ_0, so the lower-Hessian proof of LEM8j is unchanged: the positive type-zero/one part is intact, and the lower bound on each potentially negative type-two contribution is multiplied by a factor between zero and one fixed in the chart variables. The smooth weighted action keeps the finite range and uniform derivative bounds. Its normalized density and local inverse are continuous in c on a fixed compact product chart, so F_good for continuous f is continuous.

For the LEM8k frozen-set comparison, simply include the entire support of every type-two term with χ≠1. The actual and comparison conditional laws on the remaining free chart cells then coincide by the same argument as there, since every modified term lies entirely in the frozen set. The event that a support is included implies coarse angle exceeding δ_0/2, hence a fine plaquette witness at a possibly smaller but still fixed angle threshold by the deterministic localization of LEM8j. The local bad probability in (8) may use that threshold. This smooth variant therefore retains the comparison bounds of this note and the local-defect argument while avoiding continuity issues for the comparison mean. It still does not establish continuity or local oscillation propagation of the exact conditional means independently of the actual kernel.

## 6. Actual conditional mean and the error still needed for a tower

LEM8k supplies a volume-local square estimate for
E_{μ_c}[f|H]-E_{ν_c} f on the actual compact law, with H its random frozen information. In the notation of its Section 4 this bound is

```
E_{μ} |E[f|c,H]-F_good(c)|²
 <= C K(beta)(u+ell(beta))^4 p_beta I_u^chart(f)^2 .
```

The comparison uses the very same ν_c as in this note, and the chart oscillation has the physical fine-cube enlargement stated in LEM8k. Jensen's inequality in H at fixed c gives the replacement bound

```
||F_actual-F_good||_{L²(μ^c)}
 <= [C K(beta)(u+ell(beta))^4 p_beta]^(1/2) I_u^chart(f),      (8)
```

where F_actual=E[f|c] is the exact compact Wilson conditional mean and μ^c its actual marginal. Consequently their standard deviations differ by at most that norm. The bound (7) applies to F_good, not to the unknown F_actual. In particular passing a weak resampling inequality (or the split) through the exact tower would also require control of the coarse block Dirichlet form of the difference, or a direct local defect estimate for F_actual. The crude operator bound from an L² error alone costs the number of coarse cubes divided by their volume and can destroy the volume-local conclusion. Nothing here assumes it can be dropped. It also remains necessary to make the physical-scale defect coefficient in (8) small.

## Review request

Check the interpolation with endpoint potentials across the deleted-term threshold and the support-independent covariance/TV step (2). Verify the nested maximal agreement construction with residual submeasures and decreasing exterior projections. Check exact inverse-map support and the fine/coarse origin counts of (5)–(7), particularly the enlarged size and the distinction between local oscillation and variance. Finally verify that (8) is the actual-law Jensen consequence of LEM8k and does not itself transfer a Dirichlet-form bound. This candidate advances a local comparison-mean charge, but not a full compact weak split or a physical continuum gap.
