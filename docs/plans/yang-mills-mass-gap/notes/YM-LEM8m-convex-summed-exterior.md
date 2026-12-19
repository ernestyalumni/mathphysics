# YM-LEM8m — Summed exterior information in the nonlinear convex curvature tower

## Proposed result

For the noncompact real gauge-quotient curvature law of YM-LEM8c/d/f/h, suppose its Hessian is d* K(a) d with uniform curvature ellipticity and uniform exponential row and column moments of K, at every induced scale. Suppose also that the exact affine exterior conditioning convention and linear factor-two average of LEM8 apply. Then a summed exterior-information inequality with a small extra coarse charge follows, even though the effective action can be nonlocal and unbounded. This completes the candidate (F), averaged (X), and (D)-type split ingredients at every scale in that globally convex model, conditional on the other LEM8 proofs.

The resulting model still cannot satisfy uniform top-law block Poincare at a fixed cube size on growing tori: a transverse long-wave observable gives an explicit obstruction. The split hypotheses alone are consistent with a massless theory. This isolates the top-law input from the technical split and offers a control for attempts to cross the physical compact-Wilson regime.

All new claims are paper arguments pending independent review. Dependencies: LEM8b 27d73e9c2, LEM8c 2557665eb, LEM8d 0197b225e, LEM8f 37657a7c4, LEM8g 621f180ac, LEM8h 520477e31. The Hessian locality at every induced scale is the proposed total-scale result in LEM8h. No statement here assumes that the ordinary compact Wilson law has that locality and global convexity.

## 1. Conditional two-region comparison

First consider an affine real configuration space of variations split into two independent linear subspaces A and B. On each, quotient the null directions of Q(a)=||da||². Use the curvature norm as its Euclidean metric. Assume that the two curvature supports are separated by distance r, and that the local coarse constraints and fixed exterior allow this direct product splitting. The latter is checked in the next section.

Uniform ellipticity gives Hess U >= lambda I in the product metric (the two curvature supports are disjoint, so Q is an orthogonal sum). By the exponential row and column moments of K and the Schur test, the cross Hessian block has operator norm <=epsilon_r=C exp(-eta r), also in the product metric: the mixed form is <dA,K dB>, with K restricted to the two separated support sets.

The following elementary Helffer-Sjostrand estimate applies uniformly in their dimensions. On vector fields let the positive form a consist of the coordinate diffusion part plus Hess U in this metric. The coordinate diffusion part has no cross term between vector components of A and B. Denote its principal forms by a_A,a_B. The cross term is bounded by (epsilon_r/lambda)||v_A||_{a_A}||v_B||_{a_B}. Let v be the gradient of the Neumann-free Poisson solution for a smooth centered function f depending on A only. By differentiation and integration by parts it satisfies the vector weak equation with source df, and a(v,v)=Var f. The B equation gives

```
a_B(v_B,v_B) = - <v_B,H_BA v_A>,
||v_B||_{a_B} <= (epsilon_r/lambda) ||v_A||_{a_A}.
```

Because the vector source is only in A, substitution into the full form also gives a(v,v)=a_A(v_A,v_A)-a_B(v_B,v_B). For a smooth function g of B only, Cov(f,g)=<dg,v_B>. The dual norm of dg in the full form equals sqrt(Var g), by the same Poisson identity, and the full form on an extended vector (0,v_B) is a_B(v_B,v_B). Hence for epsilon_r<lambda,

```
|Cov(f,g)| <= [(epsilon_r/lambda)/sqrt(1-(epsilon_r/lambda)^2)]
              sqrt(Var f Var g).                            (1)
```

Use Cauchy-Schwarz otherwise. The argument extends by density to all square-integrable functions of the two regions. Existence of the finite-dimensional Poisson solution and the vector identities follow from strict convexity on the product quotient, as in LEM8c/d/g. The metric may depend on the frozen exterior geometry but the comparison constants do not. For large r the conditional maximal correlation is bounded by C' exp(-eta r).

## 2. Localizing an exterior prediction

Use aligned fine cubes V_y made of m factor-two blocks per axis and the declared two-block domains of the projected linear average. Let T_y be the touched coarse marks as in the split. Denote by G_y the algebra of their coarse exterior, F_y the full fine exterior, and Q_c the conditional expectation onto all coarse values. The locality of the block map gives G_y⊂F_y.

For any real square-integrable invariant coarse g_y centered given G_y, define

```
u_y=E[g_y(c)|F_y],    w_y=(I-Q_c)u_y.
```

Let F_{y,r} be G_y joined with the fine links in the exterior within r coarse-block layers of V_y; the enlarged cube here is made of whole blocks. Put u_{y,r}=E[g_y(c)|F_{y,r}], and w_{y,r}=(I-Q_c)u_{y,r}. All these algebras refer to the same affine exterior convention as LEM8, including the physical quotient of its constrained fluctuations.

Fix the near exterior and coarse exterior. The remaining fine-link variations are supported either inside V_y or outside the enlarged cube. A single local coarse mark depends on at most its declared neighboring blocks. Once r exceeds a fixed margin, each remaining coarse exterior constraint involves only one of these regions, since its support cannot meet both. In fact the definition of the touched set means that all the coarse exterior constraints miss the inner cube. The near fine exterior is fixed, so the affine space of permitted variations splits into the direct sum of inside variations and permissible far variations. The curl supports of these are separated by r-O(1); consequently their curvature nullspaces also split and quotient independently. Every touched coarse mark belongs to the inside part plus fixed data; the far exterior belongs to the far part. In this argument one fixes the raw affine constraints before choosing curvature-norm coordinates, rather than assuming a nonlocal global gauge fixing preserves locality.

Apply (1) to these conditional laws. In each fixed near and coarse exterior, the joint conditional maximal correlation of the touched coarse observables with the still-unobserved far exterior is at most C exp(-eta r) for r large. Since u_{y,r} is the conditional mean before adding the far data and u_y after, this gives

```
||u_y-u_{y,r}|| <= C exp(-eta r) ||g_y||,
||w_y-w_{y,r}|| <= C exp(-eta r) ||g_y||.             (2)
```

The first inequality is the conditional correlation operator applied to the conditionally centered g_y, then integrated. The second follows by contraction of I-Q_c. No truncation of the unbounded potential or uniform density ratio was made.

In the fully coarse-conditioned fiber, the near prediction u_{y,r} is a function of its near fine exterior and of fixed c. It is gauge invariant under the compatible affine residual gauge action, because the original g_y and the conditioning algebras have that covariance. Evaluating on the block-tree representative therefore gives its dependence on chart cells within the enlarged cube plus a fixed one-block margin (root reconstruction and chart locality). The same holds for w_{y,r} after centering in that fiber. This is the same geometric support argument as AM3/AM6; the affine quotient convention is essential.

## 3. Summing the residuals

By the uniform fiber gap and locality of the Hessian in the independent fiber coordinates z, the conditional covariance of functions of separated chart-cell sets is exponentially small relative to their L² norms. A direct proof is the weighted vector equation used in LEM8d: multiply each vector coordinate by exp(a min(dist(i,A),d(A,B))) where A is one support and B the other. The scalar diffusion part is unchanged, while the Hessian conjugation is O(a) by its uniform first exponential moment, and the fiber ellipticity bounds the form below. The covariance bound is <=2 exp(-a d(A,B)). All constants are uniform under c. Here there are no Neumann boundaries, and the fiber Hessian is L_f* d* K d L_f, with uniformly local L_f,d and coercivity from LEM8. This supplies the precise input needed for the localized residuals of Section 2.

For origins y,z at periodic distance s>m+B log(m+1), set r=floor((s-m-C_0)/4) with fixed margin C_0. The enlarged support regions of w_{y,r},w_{z,r} are separated by at least (s-m)/2-O(1). They remain within fitting regions; one may lower r by a fixed constant to preserve the declared support margin. The conditional covariance bound in the fiber, followed by integration over c, and the approximation (2) prove

```
|<w_y,w_z>| <= C exp[-a'(s-m)] ||g_y|| ||g_z|| .
```

Indeed w_{y,r} has norm <=||w_y||+C exp(-eta r)||g_y|| <= C'||g_y||, and the two errors are bounded by Cauchy-Schwarz. For nearer origins use |<w_y,w_z>|<=||w_y||||w_z||. The near row count is O(m^4). Exponential summation over the far shells (at most O(s^3) vertices per shell) gives O(m²) after increasing the fixed B. Symmetry and 2ab<=a²+b² show

```
||sum_y w_y||² <= C m^4 sum_y ||w_y||² + C' m² sum_y ||g_y||².      (3)
```

This is precisely the approximate summed (D) form needed in AM6 Section 5, derived here without bounded local interaction oscillations. It holds for arbitrary square-integrable g_y in the conditional spaces.

## 4. The split tower in this control

The conditional fiber estimate of LEM8g gives C_F uniformly. LEM8d supplies exponential collar screening; LEM8c gives uniform layer correlation bounded by C m^-alpha with some alpha>0 at every induced scale, conditional on LEM8h. For completeness the AXP four-projection layer recursion lower bounds the available layer coefficient by Gamma_m=m-O(m^(1-alpha)) when alpha<1, by summing the increments controlled by the layer correlation (if alpha is larger it can be decreased). Thus removing logarithmically many boundary layers costs at most O(log(m+1)/m^alpha) by the same loss-of-layer estimate in AXP. Use a collar of logarithmic thickness in the exponential screening bound. The averaged squared exterior norm is bounded by O(log(m+1)/m^alpha); any positive exponent is enough for the doubling summability. One can also use the already derived estimate in LEM8b/c when their exact layer recursion supplies the stronger exponent.

Apply the exact aligned split identity and (3): sum ||w_y||² is bounded by the averaged squared exterior norm times Sigma=sum ||g_y||²; the extra m² Sigma becomes a relative O(m^-2) cross charge after normalization. Unequal Young charges yield a uniformly bounded fiber constant and

```
C_B = (N/(2n))^4 [1+O(log N/N^alpha)]
```

for m=floor((N-1)/2) and n<=m, by the same sixteen-origin containment comparison as AM3. The finitely many small cube sizes can be avoided by starting with a fixed large n_0. Under the dyadic size schedule n_j=2n_{j-1}+1, the coarse factors have uniformly bounded suffix products. This establishes the candidate H2 (joint split and its products) for this globally convex real control, conditional on the listed independent LEM8 premises.

## 5. Uniform top-law BP fails in the same class

There is a complementary obstruction. Let the coarse action on a torus of side L satisfy on its real gauge quotient lambda Q<=Hess U<=Lambda Q, with fixed positive constants (they may contain a fixed overall beta). At every L choose a unit real transverse Fourier mode v of nonzero momentum 2 pi/L in one spatial direction and polarization in another direction. Thus Q v=q_L v with q_L=4 sin²(pi/L), and v is orthogonal to the gradient and harmonic nullspace. The real linear observable f(a)=<v,a> is gauge invariant on the quotient. Its variance satisfies

```
Var(f) >= 1/(Lambda q_L).
```

Indeed integration by parts in the direction v gives E[(f-E f) partial_v U]=1 and E[(partial_v U)^2]=E[partial_v² U]<=Lambda q_L, with the score mean zero. Cauchy-Schwarz proves the bound.

For a fine cube of fixed side n, conditioning on its exterior permits only inside fluctuations modulo curvature nulls. By strict convexity in that restricted quotient, Brascamp-Lieb bounds the conditional variance of this same linear observable by

```
Var(f|exterior) <= (1/(lambda d_n)) sum_{e in cube} |v_e|² ,
```

where d_n>0 is the minimum nonzero eigenvalue of the finite local restricted curl energy. It is a fixed finite-matrix constant for fixed n and fitting L: the local curl geometry including exterior-zero faces is the same for every translate and every sufficiently large torus. The restriction of f annihilates all the null directions (they are extendible flat fluctuations, hence orthogonal to v). This bound holds at every exterior. Each link belongs to n^4 cubes, so the normalized cube Dirichlet form of f is <=1/(lambda d_n). Combining the two estimates gives

```
sup{omega: BP(n,omega) holds} <= (Lambda/lambda) q_L/d_n -> 0.
```

Therefore H1 in the source's tower with a fixed top cube size and unbounded tori cannot hold in this globally uniformly curvature-convex noncompact class. This is compatible with the split (H2): the split only transports top-scale control. It does not manufacture an infrared mass. The argument is a full gauge-quotient BP obstruction; it does not by itself settle every version of the source's local BP condition.

## Independent review targets

1. Check the direct-product affine constraint decomposition under fixed near exterior and G_y, including the alignment margins, splitting of curvature nulls and chart dependence of the localized prediction.
2. Check the weighted and two-region vector form derivations of normalized L² correlations, and all conditional versions.
3. Verify the layer-loss exponent in Section 4 against the exact AXP recursion and LEM8c's stated assumptions. If its given polynomial rate implies a different summable exponent, adjust C_B accordingly.
4. Check the top-law variance lower and fixed cube conditional upper estimate. The convex-class obstruction concerns this model only and gives no negative statement about ordinary compact Yang-Mills.
