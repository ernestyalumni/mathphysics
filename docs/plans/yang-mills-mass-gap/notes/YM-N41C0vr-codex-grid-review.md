# Independent paper audit of the N41C0v grid criterion

**Verdict: accept as a conditional finite-corner reduction.** Reviewed
4a6d1b0ededf3e334e76cfb10b290c62349a98fa against the N41 connected
corner formula (16), C0s orthogonal norm comparison (1), C0u combined
weights, and N38k's actual-return diameter at 63c0805e5. No physical
coefficient, numerical sign or output was accessed in this review.

## Pointwise weights and the fixed return target

The mixed-color estimates are valid because
((3/5)^2=9/25>1/3). Each of the two quadratic mixed terms is bounded
by the product of its respective nonnegative weighted corner energies,
including the invariant part. Cauchy–Schwarz over those two components
then gives ((B+J)^2\le\ell_A\ell_B). The pointwise options may be
independent between the two actual corners: apply Young's inequality
with each corner's own lambda, replacing the other corner's (u) by
the common (U_*). Next use (2\ell_A\ell_B\le\ell_A^2+\ell_B^2)
and each option's individual (\ell_C^2\le L_C\ell_C).
This recovers (3) and (5) with the two respective S bounds. There
is no step selecting a common lambda or common L for unequal ancestors.

The pointwise strict inequality for S gives a strict bound for each
pair. A uniform strict margin is available from (8) and its finite
option set, since the propagated thresholds have a fixed positive
least margin. This distinction matters if one uses (4) alone without
the explicitly paid propagation margins.

At (U_*=3/40), (1-U_*=37/40), so the proposed threshold
(T_*=1369/7680) is exactly ((5/24)(37/40)^2).
The resulting joined variance satisfies (e<5/24).
N38k bounds the squared row diameter by
(e/(1-e)^2<120/361<1/3). The monotone one-stride relation
(q\ge v^2/(1-v^2)) then allows (q=1/2) with strict margin.
The return law is the N38k normalized ordinary Wilson profile and
its reversed counterpart.

## Orthogonal tails and independent rational endpoint check

The four orthogonal components are
(P E_g(1-E_Y)), ((1-P)E_g(1-E_Y)),
(P(1-E_g)(1-E_Y)), and its (1-P) counterpart.
In particular their squared unnormalized energies sum to no more
than the squared norm of the underlying row. The weighted map
has norm bounded by the square root of the maximum of its four
nonnegative weights. Applying triangle inequality to the exact
finite row and the full row gives (7) after division by the true
mean, using (M_K/M\le1+m/c). The (u) term is instead the
centered (Y)-expectation, so its norm error costs (m), as in
the separate C0s proof. This establishes the asserted constants
without an assumption of orthogonality of the errors between
different options.

I independently checked the special case in Section 5 by integer
squares. The finite square-root ceilings have squared numerators
(74,000,320,900\), (245,000,250,625\),
(171,000,444,484\), all over (10^{12}\), exceeding the
three thresholds (0.074,0.245,0.171). The weight ceiling
(1.659^2=2.752281>2.75). Here (d<1.000758),
(m/c<.000758), (h/c<.003711). These imply the propagated
root upper bounds respectively below (.273,.5,.42). The three
squares are at most (.074529,.25,.1764), and the first and
third are strictly below the required (.075,1369/7680).
The second root comparison is strict before squaring. In this
verification, for instance, the third root is bounded by
(.413522(1.000758)+1.659(.003711)<.42).

No claim is made that arbitrary grid options pass (8). Their exact
rational thresholds and ceilings must be frozen and checked
prospectively. The existing C0u option suffices as a normalization
control.

## Directed signs and finite cover

Substituting (e^0_K=U0/M^2-1),
(w^0_K=(V0-U0-Z)/M^2+1) and
(e^\perp_K+w^\perp_K=(V-V0)/M^2)
gives precisely the combined identities (9). Clearing the positive
denominator yields (10). The total absolute coefficient error in
the third raw linear combination is
((B_\lambda+L)+|A_\lambda-B_\lambda|
 +(B_\lambda+(1-\gamma)L)+\gamma L\),
equal to (11)'s factor. The first two charges are likewise exact,
one and two epsilon. Because (M_->0) from C0s and the separately
verified rounding bound, square endpoints must reverse when the
coefficient (C=s_f+A_\lambda-B_\lambda) is negative. The
proposed lower and upper formulas implement this reversal.

At every accepted leaf, the same grid option must pay both its
ell and S lower tests. Separate successful options for the two
tests do not suffice. Including closed leaf boundaries and complete
root trees preserves the quantifier for all ancestors. To exclude
the grid at a witness, each option must have a failed inequality
at that same ancestor, except that failure of the common u test
alone excludes it. A single failed option or bounded unresolved
leaf is insufficient.

The compactness argument for termination is conditional on a
strict common margin of both lower tests for at least one valid
option at each point, and a mesh whose diameters tend to zero.
For fixed total degree, write the affine substitution at a leaf
vertex plus a displacement of size bounded by the leaf diameter.
Nonconstant terms of the substituted polynomial converge uniformly
to zero on the finite coefficient space as that diameter shrinks.
The fixed Bernstein transform is bounded, so all controls tend
to the value at the vertex, uniformly on compact charts. This
justifies the stated sufficient termination premise, without
establishing that it holds for the physical table.

The abstract two-corner example also checks: a common `L>=.22`
would require `lambda<1/6` at the first corner because
(.07(7/3+.22)>1369/7680), and that range violates the second
corner's strict bound by a larger margin. The separate options
produce (.1596,.1496), both strictly below the target. It is
an algebraic demonstration of gain from the option union.

All the conclusions remain conditional on C0r/C0s's physical tail
bounds, the verified finite central laws and the pointwise
rounding allowance, plus actual directed full ancestor tests.
The present paper check supplies no new finite physical sign,
spatial gluing or continuum estimate.
