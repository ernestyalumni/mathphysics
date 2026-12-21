# Cap-one alternative budget using independently certified components

After the two cap-one invariant coefficient readers agreed,
the original D0d budget produced certified and independently
replayed PASS roots for all eight charts of each of closed, open,
u and w0. A concrete minus-plus-plus chart witness was independently
verified to violate the D0d w_total<=.10 requirement. Its companion
upper signed polynomial is strictly negative (approximately
-1.67871e-5), so the original allocation fails as registered.

The separate N38k allocation is already frozen; its w_total<=.22
test is a useful independent target regardless of whether its
tighter u<=.05 passes. This note derives a new deterministic
sufficient combination without modifying the original failed
allocation or the previously frozen signed polynomials.

For each corner use the following conjunction:

    e_closed <= .03, e_open <= .04, u <= .06,
    w_invariant <= .025, w_total <= .22.

The first four are exactly the previously verified D0d
components. The fifth is the N38k total-frame target. In N41
(16), the two axis terms are individually at most (.174+.039)^2.
For B^2, Cauchy--Schwarz and the convex quadratic
x^2+(.04-x)^2/3 on 0<=x<=.03 give

    B^2 <= max(.04^2/3, .03^2+.01^2/3) < .031^2.

The analogous bound for J^2 is

    J^2 <= max(.22^2/3, .025^2+.195^2/3) < .128^2.

All decimals are exact rationals. The resulting total relative
variance bound is

    e_joint < [2*.213^2+(.031+.128)^2]/.94^2
            = .116019/.8836 < .132.

The sharpened common-return comparison from N38k therefore
gives a sufficient q=.22, since
.132/(1-3*.132+.132^2)<.22. It would also suffice for q=.5.

If the ongoing original N38k budget stops on another target
before reaching w, run just its previously frozen w target on
all eight charts, with the same generator/verifier, exact
coefficient digest, limits and error charges of 82295e985.
No other threshold is changed and no previous failed witness
is discarded. This hybrid combination is valid only after all
eight total-frame roots are actually verified. The entire
result is about the cap-one approximation at the fixed
isotropic coupling. Higher rim-spin tails are not paid here.
