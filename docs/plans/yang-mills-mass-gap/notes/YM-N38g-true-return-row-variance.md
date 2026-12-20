# YM-N38g. A one-stride test using the true Wilson return on the corner

## Result

At temporal beta 11949/5000 on the three-face SU(2) corner, the ordinary Wilson ring satisfies the N35 comparison with q=1/2 at stride **one** for |beta_s|<=3/10, uniformly over the early pin and the permitted time indices. The isotropic point remains unresolved at stride one. The criterion below reduces its sufficient test to the first two moments of each row against an explicit one-slice measure. It uses the actual ordinary return, whereas the central four-point obstruction of N38f applies to unrestricted endpoint tilts.

## Labels

Derived paper estimate, conditional on the earlier directed N38b bound on the purely electric two-step kernel. No new measurement. N38f's tighter Bessel arithmetic endpoint is part of this branch. Independent paper review pending.

## Evidence

Let D be the symmetric ordinary normalized **electric** kernel in N38b, acting on the three-chord product Haar probability m. It is Markov. With magnetic coupling s define the probability lambda with density w=h²/integral h² relative to m, where h=exp(s sum tau/2). Explicitly w(q)=product_i exp(s tau(q_i))/Z(s) on the three independent chords. Write mu(x)=integral D(x,y) lambda(dy)>0 and p_x=D(x,.)/mu(x). Define

    e = sup_x Var_lambda(D(x,.))/mu(x)^2.                             (1)

**The missing restriction on tilts.** In the original pinned ring, take two neighboring queried slices U and Y, between the early pin and its return. Stripping off the endpoint half-weight from the complementary temporal arc leaves a positive profile proportional to F(y)=integral D(y,z) pi(dz) for some positive finite measure pi. To see this, write one transfer as h D h, attach its first h to the slice weight and combine the remaining h with the positive next transfer and the rest of that arc. For an arc of length one ending at a pin, pi is a point mass times its fixed half-weight. No restriction on the size or oscillation of pi is needed. The degree of the endpoint magnetic factor is **two** half-weights, one from the queried edge and one from the complementary arc. Thus the row in the forward conditional is proportional to D(x,y) F(y) lambda(dy). Reverse time gives the same expression with its own generally different positive pi. Time indices with an ancestor already equal to the pin have zero centered prediction for that ancestor.

Normalize F to integral one under lambda. By symmetry it is a convex mixture of p_z with mixture law mu(z) pi(dz)/integral mu dpi. Both F and p_x have L²(lambda) distance from 1 at most sqrt(e). In particular integral F²<=1+e and |integral F(p_x-1)|<=e. With a_x=integral F p_x and e<1, the distance of the conditional row from the common probability F lambda is bounded by

    TV(F p_x lambda / a_x, F lambda)
       <= (integral F |p_x-1| + |a_x-1|)/(2a_x)
       <= [sqrt(e(1+e))+e]/[2(1-e)].

Taking two rows doubles this bound, giving the one-direction diameter v. The same argument bounds the reverse diameter under its corresponding profile. The compact bounded-eigenfunction argument of N38 then gives centered K1<=v²I. If e<=1/8, v<=4/7 and 3v²<=48/49<1. Positivity of K2 and its action on constants give the full q=1/2 comparison. This proof pays no cutoff or ring-length penalty.

**A true-Wilson bound from existing data.** At s=0, integral D(x,y)² m(dy)=D²(x,x), while integral D=1. The N38b all-spin result at beta_t=11949/5000 and d=2 has electric envelope e_2<=.044866443 (ledger/evidence/YM-N38/all-spin-control.txt). Hence integral (D(x,.)-1)² dm <= e_2<.045 uniformly in x. For any s, Cauchy–Schwarz and centering at the trial constant 1 yield

    mu(x)>=1-sqrt(e_2 (integral w² dm-1)),
    Var_lambda D(x,.) <= ||w||_infty e_2.                             (2)

For |s|<=.3, ||w||_infty<=exp(.9)<2.46 since Z(s)>=1. Also integral w²=[Z(2s)/Z(s)²]^3. The series sum (s²/4)^k/[k!(k+1)!] and (k+1)!>=2^k give 1+s²/8<=Z(s)<=exp(s²/8). Using log(1+t)>=t-t²/2 then gives log integral w² <= 3s²/4+3s^4/64 < .068. Thus integral w²-1 <.071. In (2) mu(x)>.943, and e<(.045)(2.46)/.943²<1/8. All numerical bounds here are elementary outward rational inequalities besides the earlier all-spin ceiling. The proof covers either sign of the spatial coupling.

As another route for small |s|, first take lambda=m in the convex-mixture proof while leaving the single magnetic tilt outside. The common reweighting of two rows by h² costs at most max h²/min h²=exp(6|s|) in TV: center a unit-interval test at its tilted mean, then multiplying the centered test by h² gives oscillation at most max h². Dividing by its normalizing integral costs at most 1/min h². This direct version explains why modest magnetic weights can be admitted even though arbitrary endpoint tilts fail. Estimate (2) gives the stated larger interval.

**A finite regulator calculation for stronger couplings.** Let D_c use all N38e twice-spin labels through two with their **full Wilson** Bessel coefficients C_i. In the primitive quaternion basis F_i and with Haar norm N_i it is sum_i C_i F_i(x) F_i(y)/N_i. The signed raw mean feature under lambda equals F_i(+) times the product of the three normalized Bessel ratios at s for its outer path labels: each independent central chord matrix averages to its scalar representation mean. For negative s the ratio carries the factor (-1)^n. The raw weighted Gram uses degree at most four per chord and has a separate positive series representation in the registration. This uses the N38e basis but different coefficients and a different magnetic weight from the N38e polynomial Gram.

For omitted labels, Haar orthonormality in y yields

    sup_x ||D(x,.)-D_c(x,.)||²_lambda
       <= ||w||_infty sum_omitted C_i² U_i,                            (3)

where U_i bounds the normalized feature square as in N38b. Thus both the mean error and the standard-deviation error are at most the square root of (3), the latter by orthogonal projection off constants in L²(lambda). A uniform upper of the truncated standard deviation plus that allowance, divided by a strictly positive lower of the truncated mean minus the same allowance, suffices for (1). This test has only one slice argument and no pin-dependent reciprocal integration. It is a sufficient criterion: an unfavorable exact row does not refute the original Wilson comparison.

At very large |s| for fixed finite beta_t, lambda concentrates on the corresponding central triple. Uniform continuity of D on its compact product domain, its bounded maximum and its strictly positive minimum imply e tends uniformly to zero. This gives eventual qualitative recovery without a numerical onset. It does not decide the intermediate isotropic benchmark.

## Scope and review

Verify the removal of each endpoint half-weight and positivity of the remaining arc, equality of row variance with D² diagonal at Haar, normalization of the convex mixture under lambda, and that the squared tail uses the full Wilson electric coefficients. The finite corner estimate has no automatic spatial gluing implication. See N40's separate weak magnetic window.
