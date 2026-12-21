# N41 D1 independent Cartesian one-rim reference registration

Scope: D1 Section 5.2 and D0 common-frame-moment-registration.md Sections 1--3, the one active rim 12. Primary one-rim character control freeze 9576499fc. The PI supplied the fixture schema prospectively. The direct Cartesian implementation was drafted before opening the primary one-rim registration. The registration was then read for the schema and controls, and the read also included its formula description. The independent implementation had already been written and remains the direct polynomial method described here. Neither the primary character source nor any general higher-cap implementation or new output has been inspected. No execution before both primary and independent freezes.

## Independent contraction

For rim 12 only, the original scalar character argument is tau(x Y^{-1} g^{-1} n2^{-1}). Use Hamilton quaternion multiplication in Cartesian coordinates, fixed rational x, variables (g,Y,n2), and a sparse exact real polynomial with Python Fraction coefficients. Build the character powers by chi_0=1, chi_1=2a and chi_n=2a chi_(n-1)-chi_(n-2). The polynomial approximant p_K is the registered sum of (n+1) alpha_n^2 chi_n. Directly integrate the n2 group by independent scalar-character inversion and S^2 direction moments, with no fusion maps or primary character-moment contraction. This is the unnormalized H(g,Y). Check equality of this polynomial to the known nonshared-frame reduced character expression with alpha_n^3 instead of alpha_n^2, as an auxiliary identity only. The direct integral, not that reduced expression, enters the six moments.

For K=2, form M by averaging H, Z by squaring the Y-averaged H before the g average, U by squaring the g-averaged H before the Y average, and V by squaring H before both averages. For U0,V0 replace the second replica's Y by a common Haar-conjugated Y. With one active rim this is exactly uniform averaging of its vector direction at fixed scalar, independently carried out on every Cartesian monomial. Because the central functional factorizes into this direction average and a scalar moment, the resulting U0 is the integral of the squared direction-projected g-averaged H, and V0 the integral of the squared direction-projected H. This proof uses a linear functional and ordinary polynomial products, with no positivity assumption on formal coefficients. It preserves shared g for V and V0 and averages it independently in U and U0.

Use the same triangular scalar Chebyshev moments and Cartesian S^2 double-factorial direction moments as the independently verified E0 reference, generalized to rational scalar coefficients and arbitrary quaternion variable groups. Retain terms through degree four in each relevant K2 integration. No physical radial or intermediate channel cap is introduced.

For K=5 the independent reader supplies only the registered analytic one-rim Haar-magnetic controls (D0 Section 3). This is supplemental, not a direct cap-five Cartesian contraction or independent general higher-cap check. The sums include the full shared range r=0,2,...,2n.

## Fixed schema, outputs and checks

CSV fields K,regime,subset,fixture,moment,numerator,denominator. Subset 12. K in order 2,5; K2 regimes haar,formal-haar,formal-formal; K5 regimes haar,formal-haar. Haar coefficients vanish except c0=1. Formal temporal alpha_n=1/(n+1)^2; formal magnetic beta_n=1/(2n+1). All three fixed input quaternions have norm one: flat=(1,0,0,0), collinear=(0,1,0,0), rational=(1,2,2,4)/5. Moments ordered M,Z,U,V,U0,V0. Exactly 90 reduced real fractions (54 direct Cartesian K2 rows and 36 analytic K5 rows), no rounding. Require exact equality on every field with the primary CSV. The K2 Cartesian output is calculated for all regimes and all fixtures; the K5 output is limited to separately declared analytic checks.

Before any run, these independent controls are fixed:
- Haar scalar moments through degree four, vector and mixed moments, and the explicit direction projection of y1^2 to (1-y0^2)/3.
- Exact equality of the directly integrated nonshared frame polynomial and its separately known alpha_n^3 reduced character expression. Two orders of integrating the first moment must give the same M.
- Haar temporal gives every moment one. Haar magnetic K2 rows agree exactly with the D0 closed sums, which are used only as a separate check there.
- Every rational K2 fixture must give identical six moments after conjugating its input by i (the scalar and i-coordinate remain unchanged, the other two coordinates change sign).
- K=2 and K=5, flat formal-haar V0 must change if the highest shared channel r=2K is omitted in the n=m=K summand. The exact positive difference must equal alpha_K^6 alpha_(2K)(2K+1).

Failures and partial output are retained. No primary formula is used to substitute for a failed direct K2 result.

## Resources

One desktop CPU nice-19, 300-second wall cap and 512 MiB virtual address cap (independent larger cap authorized by PI). Fresh ym-mon sample and local claim/release. No GPU, external model, or dependency installation. Store raw outputs on mounted data drive. This fixture tests one active rim and provides no cap-two full triangle, connected corner or physical uniform sign.
