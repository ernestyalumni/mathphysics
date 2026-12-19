# YM-LEM8h — A compact projected-fiber good chart with size-independent curvature bounds

## Proposed result

For the factor-two projected average of Hexagon v7 and ordinary SU(2) Wilson action, there are fixed positive radii r_0,delta_0, constants lambda_0,Lambda_0, and beta_0, all independent of the periodic fitting volume and the coarse field, with the following property. In block tree gauge, write the inside active links as exp(Y) and each of the seven non-root crossings in a pair as exp(X)c, where c is the fixed projected coarse link. On the product of balls |X|,|Y|<=r_0, the exact conditional fiber density in these logarithmic coordinates is uniformly log-concave, with Hessian bounds lambda_0 beta I and Lambda_0 beta I, if every coarse plaquette angle is at most delta_0 and beta>=beta_0.

The same curvature bounds hold for an auxiliary good-chart measure at arbitrary coarse fields if one deletes only the fine plaquette terms crossing two block boundaries whose corresponding coarse plaquette angle exceeds delta_0. The auxiliary measure has finite-range interactions in the chart and the same property under arbitrary freezing of good coordinates. The good chart contains the local image of sufficiently small fine plaquette angles, by a deterministic local estimate.

Consequently LEM8g gives an all-function cube resampling inequality on this good-chart conditional law with constant 1+O(1/m) on large aligned cubes. For the unmodified compact fiber one obtains the defective estimate of LEM8g Section 5, when the coarse field is good, with the actual probability of leaving the product chart. The probability of a globally good chart at physical volume and its use in the full fiber inequality remain open. This is a candidate paper argument awaiting independent review, not a uniform compact-Wilson fiber theorem along the continuum tuning.

## 1. Exact projected chart and reference field

The source block tree gauge of Definition 438 (main.tex:25091–25124) fixes 15 inside links per block. For a pair (y,mu) in direction mu, let c be its prescribed projected link, u_a,w_a the inside links in direction mu at transverse offset a in its left and right blocks, g its root crossing and ell_a the seven other crossings. The source formula (main.tex:32939–32956) is

```
c=g exp A,
A=(1/16) sum_{a != 0}[ Pi(g^-1 u_a ell_a)+Pi(g^-1 ell_a w_a) ].
```

Inside tree links are identity. By the source global inverse and density formula (Theorem 441 and Proposition 444, main.tex:33059–33090 and :33354–33372), the free coordinates are all inside active links and non-root crossings; the root is a smooth function of c and those local coordinates. The Jacobian is strictly positive everywhere. In particular the local inverse and its derivatives to any fixed finite order are bounded uniformly on the compact parameter space, by smooth local inversion and uniqueness of the global inverse. Haar coordinates of the tree gauge are independent of the chart for a gauge-invariant law.

Use the reference field R(c) with every inside link identity and all eight crossings of a pair equal to c. Its projected link is c, since A=0. Parameterize the interior active variables by u=exp(Y) and non-root crossings by ell_a=exp(X_a)c. We use the quaternion logarithm (angle norm, <pi), in a fixed ball of radius r_0<pi/4. A new copy is used for each independent link. The reference corresponds to all variables zero. The coarse field remains fixed during variations.

For an infinitesimal variation at zero, use the same left tangent representation for the root, g'=X_0 c. Differentiating the source formula at A=0 with Pi'(I) the identity on su(2), and transporting by c to the left frame, gives

```
0 = (1/8) sum_{a=0}^7 X_a
    + (1/16) sum_{a != 0} (Y_a+Ad_c Y'_a),       (1)
```

where Y_a,Y'_a vanish if those inside links are tree-fixed. Hence the differential of the reconstructed root is

```
X_0 = -sum_{a != 0} X_a -(1/2) sum_{a !=0}(Y_a+Ad_c Y'_a).
```

This is the covariant version of the linear fiber lift of LEM8. All transports Ad_c are orthogonal. At a variable point of the product of balls the true reconstruction is still the exact nonlinear chart, not formula (1).

## 2. A uniform lower bound using only flat reference plaquettes

Classify each fine plaquette by the number of block boundaries it crosses (zero, one, or two). Every plaquette of types zero and one has identity holonomy at R(c), for every c. A type-two plaquette at R(c) is the coarse plaquette in the corresponding two directions, repeated at fixed transverse residues.

For a tangent variation in the zero-coarse fiber, let P_p be the left logarithmic plaquette derivative at R(c). At the type-zero and type-one plaquettes it is a transported sum of the four oriented link variations, and the Hessian of S_p=1-(1/2)Tr U_p equals |P_p|². The following estimate uses only those two types:

```
sum_{p:type 0 or 1} |P_p|² >= d_* (sum_inside |Y|² + sum_nonroot |X|²),   (2)
```

for a fixed d_*>0.

To check (2), first examine one block. The flat reference makes the curl within the block the ordinary additive curl. A non-tree inside link, the tree path to one endpoint, and its return tree path form a loop in the 2x2x2x2 vertex hypercube. By interchanging adjacent perpendicular steps and canceling inverse steps, the loop is a sum of finitely many elementary plaquette boundaries inside this hypercube. The route lies within the coordinate intervals of the block: an adjacent interchange keeps the same subrectangle of its endpoints, and cancellations are on the same edge. The tree variations vanish. Thus that inside variation Y_e equals a finite signed sum of P_p on type-zero faces. There are only 17 active inside links and finitely many faces in a block, giving a fixed estimate sum_inside |Y|² <= C_0 sum_type0 |P|² over the full torus.

Next examine the eight crossings of a fixed pair. For adjacent transverse offsets a,b, the type-one plaquette using these two crossings and a transverse inside link at each end gives

```
|X_a-X_b| <= |P_p|+|Y_e|+|Y_{e'}|.
```

Indeed at the reference both crossings are c and the inside links are I, so the two crossing derivatives in the left frame enter with opposite signs, and the two transverse derivatives enter up to orientation and orthogonal conjugation by c. For every a a path from offset zero to a in the three-dimensional transverse hypercube has length at most three. Telescoping and Cauchy-Schwarz bound the sum of squared crossing differences from X_0 by a fixed multiple of the pair's type-one curl terms and adjacent inside squares. Equation (1) bounds the mean of the eight X_a by the inside variations. The elementary identity
sum_a |X_a|² = sum_a |X_a - mean X|² + 8|mean X|², with the corresponding difference and mean bounds, controls all crossing squares. A fixed inside link can occur in only a bounded number of neighboring pairs, and each type-one plaquette belongs to just its pair in the direction crossing a boundary. Summing and using the inside estimate proves (2).

This argument avoids a comparison with a reference field whose global coarse holonomies are trivial. Large torus windings cannot change the local curl estimate. No bound on c was used for (2).

## 3. Uniform Hessian of the good-chart law

On the reference field, the Hessian sum of the retained type-zero and type-one actions is bounded below by d_* I by (2). Consider also a type-two plaquette whose coarse angle is at most delta_0. At the reference its holonomy is within delta_0 of I. In a small fixed logarithm ball the plaquette action as a function of the logarithm is 1-cos |Z|, so it has nonnegative Hessian and gradient norm at most C delta_0 at the reference. By the chain rule, the Hessian of this term in the chart variables is at least -C delta_0 times the squared norm of the variable directions in its finite support. The second derivatives of the local logarithm of the plaquette are uniformly bounded by the inverse smoothness and the group multiplication on the compact parameter space. There is no singular logarithm outside this neighborhood in this argument, since the reference plaquette is small. Summing over the retained type-two terms counts each chart coordinate a uniformly bounded number of times and gives a total lower bound -C_1 delta_0 I.

Now vary the chart variables over the product of r_0 balls. The plaquette functions themselves are globally smooth and real; the chart parameterization has uniformly bounded derivatives on this product and for all coarse values. Each chart perturbation relevant to a single plaquette contains at most a fixed finite number of coordinates (Prop 444 support bound). The norm of the local plaquette Hessian change from zero to the variable point is at most C_2 r_0 on that finite support by the mean value theorem and a uniform third derivative bound. The total change, by bounded incidence, is at most C_3 r_0 I as a quadratic form. Choose delta_0,r_0 positive with C_1 delta_0+C_3 r_0<=d_*/2. It follows that the auxiliary action retaining all type-zero and type-one and the small type-two terms has Hessian at least (d_*/2) I over the product. The estimate also supplies a volume-independent upper bound, by bounded local incidence and derivatives. Every term has fixed finite spatial range in the chart, so the Hessian has a volume-independent first distance moment as well.

Relative to Euclidean coordinates the conditional density is proportional to the exponential of minus beta times the action, times the product chart Haar densities and the inverse Jacobians J of the reconstructed roots. The Haar radial density for one log coordinate is proportional to (sin |X|/|X|)^2, smooth positive on the closed ball. The inverse Jacobians are smooth positive, bounded by the compactness in Section 1; their negative log densities have uniformly bounded second derivatives on their local supports. Thus the total negative log of the chart factors has Hessian bounded in absolute form by a universal C_J I, with finite-range row and first-moment bounds. For beta>=beta_0 sufficiently large the full negative log density therefore has

```
lambda_0 beta I <= U'' <= Lambda_0 beta I,
M_1(U'') <= C_4 beta.
```

All constants are independent of volume and c. Any freezing of coordinates within the product of balls preserves the same bounds on the principal submatrix. The product domain is convex, so LEM8g Section 3 applies including the boundary terms. The argument deliberately uses only the good product ball, where chart coordinates are uniquely specified.

For coarse fields with all plaquette angles <=delta_0, the auxiliary action retains every fine plaquette and is just the ordinary conditional Wilson fiber restricted to this product. For arbitrary c, the deletion is a defined comparison measure, with no claim that the removed Wilson factors are small.

## 4. Deterministic localization of failure of the chart

There is a fixed K such that the following local estimates hold in block tree gauge. If all fine plaquettes in a given block have angles <=alpha, each inside link in that block has angle <=K alpha: the actual group tree loop of Section 2 is a product of a bounded number of conjugated plaquettes, and angle satisfies the triangle inequality and conjugation invariance. The expression is local to the block.

If all fine plaquettes in the two-block domain of a pair have angles <=alpha, all its crossings are within K alpha of the root crossing g. To see this, compare adjacent transverse offsets by the actual type-one plaquette relation, multiplying the two transverse inside links, whose angles are already bounded. Telescoping at most three such relations gives the claim in the bi-invariant distance. In the source formula for A all terms are then within O(alpha) of I, so |A|<=K alpha using smoothness of Pi near I. Consequently c=g exp A satisfies dist(c,g)<=K alpha. Each non-root chart coordinate X=log(ell c^-1) is therefore within K' alpha of zero for sufficiently small alpha. This argument uses no coarse boundary assumptions.

For a coarse plaquette, the four corresponding root crossings g form the straight length-two path plaquette (the offset-zero inside links are fixed to I by the tree gauge). The angle of this root-path holonomy is at most four times the maximum angle of the four fine plaquettes in its 2x2 tiling. Comparing each projected c to its root crossing changes the holonomy by a sum of four local O(alpha) terms. Thus small fine plaquettes on the union of a fixed number of nearby blocks imply small corresponding coarse plaquette angle.

Taking alpha sufficiently small in terms of r_0 and delta_0 proves: a chart coordinate outside its good ball, or a coarse plaquette with angle above delta_0, implies at least one fine plaquette with angle above alpha in a fixed finite neighborhood. Therefore ordinary Wilson one-face estimates such as R473 may control the individual probabilities of these failures. Summing them over an entire physical torus incurs its lattice volume. This elementary local implication is not a uniform small probability estimate for the whole field.

## 5. Conditional resampling consequence and boundary of the argument

LEM8g gives resampling Poincare on the auxiliary or good conditional law, with

```
C_u <= min(Lambda_0/lambda_0,1+C_4/(lambda_0 u))
```

for chart cubes of side u. In the actual compact projected chart, root reconstruction still has the local two-block support. For a fine aligned cube of m blocks, changing chart cells based in its last m-1 layers at fixed c changes no fine-exterior link, for exactly the same support reason as AM3 Section 5. Thus the constrained fine resampling comparison multiplies C_{m-1} by (m/(m-1))^4.

When the fixed coarse field has no above-threshold plaquette, the conditional law restricted to the product chart is the exact good Wilson fiber. Apply LEM8g Section 5 to it. If a coarse field has an above-threshold plaquette, one may use the trivial oscillation bound instead. This proves a global defective (F) conditional on the probability that the whole fiber or coarse field is outside the stated good set. At high beta and fixed volume the deterministic result of Section 4 and ordinary fine small-curvature bounds may suppress that defect. Along the physical tuning on growing boxes, the volume charge is a separate obstacle.

A more local variant can freeze the chart cells near failures and near every removed coarse plaquette. The remaining conditional density agrees with the good comparison specification with its neighboring good boundary variables fixed. Establishing a volume-local oscillation or resampling error through the random frozen set is the next task. The current proof does not treat the distribution of the random frozen information, which may itself carry slowly varying modes, and gives no gap for the unmodified all-field compact model.

## Audit targets

1. Verify the tangent formula (1) from the source and the count of boundary-crossing plaquette types, including coarse periodic seams.
2. Independently derive the inside loop and adjacent-crossing inequality (2) with explicit finite constants if helpful. Check why the nontrivial coarse field enters only through orthogonal transports and the retained small type-two terms.
3. Check support incidence, smoothness of the exact local inverse and Haar/Jacobian density in the nonlinear coordinates, and the product-domain comparison in LEM8g.
4. Verify the deterministic plaquette-angle implications in Section 4 and the charge in Section 5. No claim should widen the small-curvature conditional result to a physical uniform fiber gap.
