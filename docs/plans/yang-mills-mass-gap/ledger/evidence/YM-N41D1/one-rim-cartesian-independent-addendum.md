# One-rim independent auxiliary identity correction

Initial source 70a015eb9 ran its first exact fixture group at fixed primary freeze 9576499fc and passed the 18 K2 Haar records. It then aborted at the first formal-haar fixture before emitting that row: literal coefficient equality of the directly integrated nonshared-frame polynomial H with its character-reduced polynomial failed. The original partial CSV and traceback are sealed and retained. The primary output has not been opened.

The failure concerns an auxiliary identity on the wrong domain. A character chi_2 of a unit quaternion A is 4 a0^2 - 1. For a central unit quaternion n with central coefficient alpha_2, E n0^2=(1+3 alpha_2)/4 and E ni^2=(1-alpha_2)/4 for i=1,2,3. Therefore the polynomial obtained by integrating chi_2(A n^{-1}) on unrestricted Cartesian A is

    4 alpha_2 a0^2 + (1-alpha_2)||A||^2 - 1,

which differs from alpha_2 chi_2(A) by (1-alpha_2)(||A||^2-1). In the fixture A=xY^{-1}g^{-1}, fixed x is unit and the integration variables Y,g are unit, so the difference vanishes exactly on their actual domain, but a test of unconstrained polynomial coefficients can fail. This diagnosis was made before seeing a primary result.

Register replacing only the auxiliary comparison by coefficient equality after substituting q0^2=1-q1^2-q2^2-q3^2 for each of g and Y. Reduce each monomial iteratively to scalar exponent zero or one; the equality of the two resulting exact polynomial forms is sufficient for equality on both unit spheres. Other direct polynomial operations, moment integrations, arithmetic, fixtures, output schema, and decisions are unchanged. This correction does not replace the directly integrated H with its reduced character expression. Preserve the first failed run, and execute a separately named retry using the previously registered CPU-only resource cap. If the corrected auxiliary comparison or any other check fails, report the new failure independently.
