# YM-LEM8t — Negative physical Wilson Hessian at arbitrarily small stationary magnetic curvature

Analytic obstruction, December 19, 2026. Complements the exactly flat holonomy result of LEM8m (`13f171b24)) and the conditional global convexity hypotheses of LEM8c/h. Paper only. Independent review required.

There are periodic stationary SU(2) Wilson backgrounds with all plaquette angles arbitrarily small and with a strictly negative Hessian direction on the physical gauge quotient. A version of the variation is supported in a large fitting box with exterior held fixed. Thus small plaquette angles alone do not imply ordinary global physical curvature convexity, even at a stationary background. This does not concern a fiber with all coarse constraints held fixed (the variation need not lie in it), and does not refute any mass-gap claim. It is an explicit obstruction to importing the globally convex noncompact argument by small-curvature linearization alone.

## 1. A stationary constant Abelian curvature background

Use unit quaternions for SU(2) and orthonormal imaginary basis e1,e2,e3 with e1 e2=e3. The Wilson action without its positive overall beta factor is

```
S(U)=sum_p (1-Re U_p).
```

Let the periodic four-dimensional torus have even side L and set theta=2pi/L. Write y=x_2. Take links

```
U^0_1(x)=u_y=exp(theta y e3),
U^0_2(x)=U^0_3(x)=U^0_4(x)=I .
```

They are periodic because exp(2pi e3)=I. Every oriented 12 plaquette with the positive orientation has holonomy w=exp(-theta e3), including the periodic seam in y; all other planes have identity plaquettes. Thus the maximum plaquette angle is theta for L sufficiently large.

This background is stationary for the Wilson action. For any left link variation the derivative of a plaquette trace is the trace pairing of its imaginary tangent with the plaquette holonomy transported to the link's base frame, with the appropriate orientation sign. All background transports are in the same Abelian subgroup and commute with w. For a link in directions 1 or 2, the two 12 plaquettes containing it have opposite link incidence signs, so their nonzero derivative contributions cancel. The identity plaquettes have zero first trace derivative because the link tangent is purely imaginary. Links in the remaining directions only see identity plaquettes. This checks stationarity also at the seam.

At a stationary gauge-invariant action its Hessian annihilates all infinitesimal gauge directions, including cross terms with arbitrary directions. Indeed differentiate the gauge-invariance identity for the first derivative along a gauge generator and then in a configuration direction: the derivative of the generator is multiplied by the vanishing first derivative of the action. Equivalently, the mixed second derivative of the action along a gauge transform of an arbitrary nearby curve vanishes, and stationarity removes the acceleration term at the background. Consequently a negative Hessian direction descends to the physical tangent quotient and cannot be just a gauge variation.

## 2. Exact charged second variation of a plate

Let f_y be a real profile depending only on y, periodic and eventually supported away from the seam. Vary the links in directions 1 and 2 by

```
A_y=f_y e1,  B_y=f_y e2,
U_1(x;t)=exp(t A_y) u_y,  U_2(x;t)=exp(t B_y),
U_3(x;t)=U_4(x;t)=I .
```

Every other plane remains flat under the full variation, because the perturbed links are independent of x_3,x_4 and the other links are identity. The 12 plaquette at y is

```
exp(t A_y) u_y exp(t B_y) u_(y+1)^(-1)
                  exp(-t A_(y+1)) exp(-t B_y).
```

Since u_y u_(y+1)^(-1)=w, move it to the right to obtain exactly

```
P_y(t)=exp(t v1) exp(t v2) exp(t v3) exp(t v4) w,
v1=A_y,
v2=Ad(u_y) B_y,
v3=-Ad(w) A_(y+1),
v4=-Ad(w) B_y .
```

All four imaginary vectors lie in the e1,e2 plane. Put S_y=sum_i v_i and J_y=sum_(i<j) (v_i cross v_j)_3. The quaternion identity vv'=-v·v'+v cross v' and the Taylor series of each exponential give

```
exp(t v1)...exp(t v4)
  = I + t S_y + t²[-|S_y|²/2 + J_y e3] + O(t³).
```

Multiplying by w=cos(theta)-e3 sin(theta), its real part has no linear charged term, and its quadratic coefficient is -cos(theta)|S_y|²/2+sin(theta) J_y. Therefore the exact individual second derivative of Wilson action is

```
S_y''(0)=cos(theta)|S_y|² - 2 sin(theta) J_y .               (1)
```

The second term comes from the noncommuting quaternion cross products. Keeping only the norm square of the linear plaquette derivative would miss it.

## 3. A smooth charged profile giving a negative total Hessian

Set h=sqrt(theta), which tends to zero along the sequence of even tori. Choose a compactly supported smooth real profile phi on the real line and put f_y=phi(h y), using representatives y in [-L/2,L/2). The support of f_y and its nearest neighbors lies away from the periodic seam for large L, since the profile width is O(1/h) while L=2pi/h².

Write s=h y in a fixed compact interval containing the profile support plus its shifted support. Ad(exp(u e3)) rotates the imaginary e1,e2 plane through angle 2u. In particular it sends e2 to cos(2u)e2-sin(2u)e1. Here Ad(u_y) has angle 2theta y=2h s and Ad(w) has angle -2h². Taylor expansion, with uniform errors in s on the compact interval, gives

```
v1=phi(s)e1,
v2=phi(s)e2 - 2h s phi(s)e1 + O(h²),
v3=-phi(s)e1 - h phi'(s)e1 + O(h²),
v4=-phi(s)e2 + O(h²).
```

Consequently

```
S_y=-h(phi'(s)+2s phi(s))e1 + O(h²),
J_y=2 phi(s)² + O(h).
```

For the second line the leading four vectors are (phi e1,phi e2,-phi e1,-phi e2); their six ordered cross products sum to 2 phi² e3. This fixes the sign of the charged polarization in (1). Substituting sin(theta)=h²+O(h^6) and cos(theta)=1+O(h^4) gives uniformly

```
S_y''(0)=h²[(phi'(s)+2s phi(s))² - 4 phi(s)²] + O(h³).       (2)
```

Only O(1/h) y positions can contribute. The plaquette Hessian is independent of x_1,x_3,x_4, so its full sum is

```
S''(0) = L³ h [ integral_R [(phi'+2s phi)²-4 phi²] ds + o(1)] .
```

This follows from the Riemann sum with step h and the total O(h²) error in the sum over y. Choose phi(s)=chi(s/R) exp(-s²), with chi smooth compactly supported, equal to one near [-1,1]. Then phi'+2s phi=R^(-1)chi'(s/R)exp(-s²). As the fixed cutoff radius R increases, its squared integral tends to zero while the integral of phi² tends to the positive Gaussian squared norm. Take R large enough once and for all that the displayed integral is strictly negative. Then for all sufficiently large even L the Wilson Hessian is strictly negative along this tangent field. Multiplying by any positive beta does not change this sign.

## 4. A version supported inside a fitting region

The negative variation can also be localized in the other three directions without destroying its sign. Fix a nonzero smooth compactly supported function chi_0 on the real line. Let R_h=h^(-3/2) and extend the previous profile by

```
c_h(x_1,x_3,x_4)=prod_(j=1,3,4) chi_0(x_j/R_h),
A(x)=c_h(x_1,x_3,x_4) phi(h x_2) e1,
B(x)=c_h(x_1,x_3,x_4) phi(h x_2) e2.
```

Use representatives centered in the torus and replace U1,U2 as before. Since R_h/L tends to zero and 1/(hL) tends to zero, the support and a one-plaquette margin fit strictly inside a cube whose side is smaller than half the torus for large L. The exterior links are unchanged.

For the 12 plaquette the varied U2 at x+e1 now has c_h shifted by one in the first direction, differing from its value at x by O(R_h^(-1)). The other instance shifts only y, which is already accounted for in (2). Thus in its four-vector decomposition, relative to multiplying each leading vector of Section 3 by c_h(x), the error from transverse cutoffs is O(R_h^(-1)). The leading curvature sum S_y in that decomposition has size O(h), so the extra error in its squared norm is O(h/R_h+R_h^(-2)). The extra error in J_y has size O(R_h^(-1)), multiplied by O(h²) in (1). The same compact supports and uniform Taylor bounds give

```
S_(x,12)''(0) = h² c_h(x)² [(phi'+2s phi)²-4 phi²]
                    + O(h³+h/R_h+R_h^(-2)).
```

There are O(R_h³/h) potentially affected 12 plaquettes. In the other plane orientations the reference holonomy is identity. Their first variations are differences of A or B between adjacent x_j for j=3,4, thus O(R_h^(-1)); for the 34 plane they vanish. The Hessian of each such term is the square of its linear plaquette variation, so their total is O(R_h³/h * R_h^(-2)). The leading negative 12 sum, by four product Riemann sums, is

```
h R_h³ [ (integral chi_0²)^3
               integral [(phi'+2s phi)²-4 phi²] + o(1)] .
```

Divide all the preceding error sums by h R_h³. Their bounds are O(h+(h R_h)^(-1)+(h R_h)^(-2)), tending to zero because h R_h=h^(-1/2) grows. Hence the localized total Hessian is strictly negative as well. Restricting the variations to the fitting cube with frozen exterior only removes tangent directions. The background remains stationary for the inside variations, and its restricted gauge tangent directions are still null for the Hessian. The negative localized variation survives that physical quotient.

## 5. Consequence and scope

For any fixed positive small-curvature threshold there are even tori whose reference field lies within it, is stationary, and has an indefinite physical Wilson Hessian. This remains true in an appropriate fitting conditional region. At a stationary point such Hessian indefiniteness is invariant under smooth regular changes of coordinates on the physical tangent quotient, because coordinate-acceleration contributions are multiplied by the vanishing action gradient. Thus a globally positive lower physical Hessian bound on the entire small-curvature region cannot follow just from smallness of the plaquette angles. The explicit negative contribution is a charged non-Abelian magnetic effect.

This is compatible with the strictly positive fixed-coarse-fiber Hessian of LEM8j: the negative variations here need not preserve the projected coarse data and no such constrained claim is made. It is also compatible with the flat-background quadratic result LEM8m (theta=0 is different). The entropy of coarse integration, the compact conditional measure, and actual long-distance gauge-invariant correlations are not computed here. In particular the instability of a chosen stationary magnetic background is not a conclusion about the Wilson Gibbs state's transfer gap or the physical mass gap. The computation describes the standard charged magnetic instability mechanism in this elementary lattice example; no originality relative to its established literature is claimed.

## Review request

Check the stationary orientation-pair cancellation, the exact quaternion Hessian (1) including the sign of the cross-product term, and the expansion and Riemann estimates of (2). Check the extra localized support errors if using Section 4, and the stationary gauge quotient argument in Section 1. The result concerns a negative quadratic direction at a small-curvature stationary field, not a negative transfer eigenvalue or a constrained-fiber Hessian.
