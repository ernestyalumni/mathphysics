# YM-GLUE6q — Directed harmonic-overlap evaluation on positive finite tables

## Result

For a positive rational weighted table F=e^H K, normalized column masses give an exact finite harmonic-overlap function. It is monotone separately in the two mass arguments and convex in the mixing parameter. These facts give rational interval bounds, complete pair/interval certificates and an error transfer from a relative approximation of F up to positive column factors. A source-only factor must remain in the normalized law. The CPU implementation produces a bounded directed enclosure with an exact independent replay of every leaf and upper witness. A positive-weight, pre-normalized CUDA FP64 interval kernel is specified for batched pair/interval refinement, with no GPU execution or Wilson table.

## Labels

**Conjectured** finite-law derivation and approximation proof pending independent mathematical review. GLUE6j (3) is the source cost definition. Control execution and receipts are recorded separately. The GLUE6m thermal ratio and its tensor-integral calculation are outside this packet.

## Evidence and derivation

Opened `mathphysics@49c0cffc9:docs/plans/yang-mills-mass-gap/notes/YM-GLUE6j-martingale-shells.md:§1–2` and `mathphysics@b6f4e77d3:docs/plans/yang-mills-mass-gap/notes/YM-GLUE6m-shell-pressure.md:§1,§4`. Both are on the present ancestry. Registration and source reside in `ledger/evidence/YM-GLUE6q/`.

### 1. The finite normalized table

Let x_i, i=1,...,m be source representatives or atoms and y_j, j=1,...,n separator representatives. The reference masses w_i>0 sum to one. Use the actual positive table

\[
 F_{ij}=e^{H_z(x_i)}K_z(x_i,y_j),\qquad Z_j=\sum_iw_iF_{ij}>0,\qquad a_{ij}=w_iF_{ij}/Z_j.
\]

The a_ij are probability masses in each column, and the conditional density relative to w is F_ij/Z_j. In GLUE6j (3), canceling the factor w_i in numerator and denominator gives the exact finite formula for pair j,k

\[
 h_{jk}(u)=\sum_i \phi(a_{ij},a_{ik};u),\qquad
 \phi(a,b;u)=\frac{ab}{(1-u)a+ub},\quad 0\le u\le1.                     \tag{1}
\]

Thus h_global=min over j,k,u of h_jk, and q_finite=1/h_global-1. Diagonal pairs give h=1 exactly; h_jk(0)=h_jk(1)=1 and h_jk(u)=h_kj(1-u). Only unordered distinct column pairs need evaluating. Strict positivity of the input gives strict positivity of h. Column multipliers c_j>0 leave each mass unchanged. A source-only factor depends on i and changes these masses; in particular it does not generally cancel even though it cancels from a four-point cross ratio. The input schema requires its explicit inclusion for K. It is possible to absorb it into reference masses if one applies the change consistently in every conditional normalization; simply dropping it is invalid.

For interval input product m_ij=w_i F_ij in [m^-_ij,m^+_ij], positive mass endpoint bounds can retain the fact that the same numerator occurs in the denominator:

\[
 a^-_{ij}=\frac{m^-_{ij}}{m^-_{ij}+\sum_{k\ne i}m^+_{kj}},\qquad
 a^+_{ij}=\frac{m^+_{ij}}{m^+_{ij}+\sum_{k\ne i}m^-_{kj}}.                \tag{2}
\]

These are valid by monotonicity in the own mass and its complement. They cover all actual normalized masses consistent with the table intervals. Correlations among weight/source errors need not be ignored mathematically; (2) is a conservative enclosure using only the supplied intervals. For exact input, (2) produces exact fractions. A weight interval must contain the true normalized Haar cell mass for any later continuous application; arbitrary quadrature weights do not establish that fact.

### 2. Directed one-dimensional optimization and complete certificate

The elementary monotonicity and convexity are

\[
 \partial_a \phi=\frac{u b^2}{d^2}\ge0,\quad
 \partial_b \phi=\frac{(1-u)a^2}{d^2}\ge0,\quad
 \partial_u\phi=-\frac{ab(b-a)}{d^2},\quad
 \partial_u^2\phi=\frac{2ab(b-a)^2}{d^3}\ge0,
 \qquad d=(1-u)a+ub.                                                   \tag{3}
\]

Consequently h is convex, and its endpoint values imply h<=1. On a closed interval I=[ell,r], the following lower bound is valid even when the mass table is only enclosed:

\[
 L_{jk}(I)=\sum_i\min\{\phi(a^-_{ij},a^-_{ik};\ell),
                           \phi(a^-_{ij},a^-_{ik};r)\}.                 \tag{4}
\]

It follows from (3) and the affine denominator. At any witness u*, use the point upper bound

\[
 U_{jk}(u_*)=\min\left(1,\sum_i\phi(a^+_{ij},a^+_{ik};u_*)\right).
                                                                         \tag{5}
\]

Both endpoints in u have h=1 exactly even for an interval table. Every sampled witness gives an upper bound on the global minimum. The pair lower is the minimum of the lower bounds of a partition of [0,1]; the global lower is the minimum over all pairs. If a pair cap leaves some pairs unprocessed, they may still be charged the universal strictly positive floor

\[
                       L_* = \sum_i\min_j a^-_{ij},                    \tag{6}
\]

because each harmonic summand is between the lesser and greater of its arguments, including the endpoints u=0,1. Taking the maximum of this floor and the partition lower is safe. No pair is dropped without a lower charge.

For efficiency the CPU reader bisects the interval with smallest current lower bound. It evaluates an exact rational interval for h' at the midpoint using (3) and interval products and division by the strictly positive denominator. If h' is nonnegative at a midpoint, convexity makes the minimum on the right half occur at that midpoint. The lower point evaluation certifies that half without further splitting. The left half remains subject to (4). A nonpositive derivative similarly certifies the left half. An identically zero derivative interval certifies the original interval by the midpoint lower. In all other cases retain both halves. Each such conclusion holds for every actual table in the supplied intervals. No root-finding tolerance or floating-point derivative sign is used. The saved certificate lists complete partitions with endpoint, monotonicity or stationary proofs, and the witness. Replaying the proof checks coverage, derivative signs, bounds and both extrema without rerunning the optimization. The exact output h enclosure [H_L,H_U] gives

\[
                         q\in[1/H_U-1,1/H_L-1].                       \tag{7}
\]

A width cap can terminate with a valid but loose interval; this is an unresolved numerical enclosure rather than a physical success. The CPU algorithm stores at most the examined-pair count plus split count leaves. Its actual computational cost scales with that number and the number of source rows, using arbitrary-precision rational arithmetic. Large-table performance is unknown.

### 3. Relative table error, explicit source and separator nets

Suppose the actual positive F and a positive approximate Fhat satisfy for each column j, with some c_j>0 independent of i,

\[
 r^{-1}\le F_{ij}/(c_j\widehat F_{ij})\le r,\qquad r\ge1.               \tag{8}
\]

One may obtain rational r from a directed e^eta upper. Summing against the same positive w and taking the normalized ratio gives

\[
 r^{-2}\le a_{ij}/\widehat a_{ij}\le r^2.
\]

The function phi is positively homogeneous of degree one and monotone in a,b by (3), so

\[
 r^{-2}\widehat h_{jk}(u)\le h_{jk}(u)\le r^2\widehat h_{jk}(u).
\]

Taking minima and inverting, a certified finite odds enclosure [q_L,q_U] transfers to

\[
 \boxed{\quad
 q_{\rm actual}\in[\max(0,r^{-2}(1+q_L)-1),\ r^{2}(1+q_U)-1].\quad}   \tag{9}
\]

This is the requested error charge e^(2eta) when r=e^eta; the coefficient acts on 1+q, not q alone. Independent pointwise multiplicative error factors multiply before (9). Table interval uncertainty is already paid by (2)–(5); no further duplicate charge is needed for those same entries.

Here is the exact requirement for using a finite x/y net in the physical local test. Partition the source Haar domain into cells E_i with exact or directed masses w_i>0 and the separator domain into covering cells V_j with actual representatives y_j. Construct a positive piecewise constant approximate Fhat(x,y)=Fhat_ij on E_i x V_j, with the source weight included. If for every actual x,y in each such cell, uniformly in the fixed z/mask under consideration,

\[
 |\log F_z(x,y)-\log\widehat F_{ij}-\log c_z(y)|\le\eta              \tag{10}
\]

for some positive column factor c_z(y) independent of x, the piecewise normalized mass formula is exactly (1) integrated against Haar cell masses. The true normalized densities are within e^(±2eta) pointwise. Any actual pair y,y' chooses two cells, including possibly the same cell, and the upper in (9) bounds its full continuous h odds. For a lower witness, use the actual representative(s) of the selected columns and the same envelope. A Lipschitz bound on log F modulo a column-only term together with source and separator net radii can imply (10), and directed quadrature/hidden integration error can be compounded as another positive relative factor. For example if the source and separator deviations cost eta_x and eta_y after choosing the column factor, and table evaluation costs eta_eval, the total exponent is at most eta_x+eta_y+eta_eval. The actual geometry, row integration, and such directed bounds must be supplied separately. A table of positive evaluations without a uniform envelope does not certify continuous all-pairs q. Absolute integration errors must first be converted to relative errors using certified positive floors or separately enclosed cellwise densities. GLUE6j's source-only e^H must be included in (10). The evaluator does not obtain that physical envelope.

For any mask, a uniform upper q(z) on a pin cell can be raised to the required L-th power in the GLUE6m nonnegative template. A certified lower or upper harmonic odds at one fixed z is simply a local diagnostic. Integration over the actual Wilson pins, the reflected product, and the pure partition-function ratios in GLUE6m remain separate computations.

### 4. Independent finite controls

For binary source-output probabilities a,b, the conditional variance expression gives

\[
 q(u)=\frac{u(1-u)(a-b)^2}{(1-u)a(1-a)+u b(1-b)}.
\]

Write A=sqrt(a(1-a)), B=sqrt(b(1-b)). The denominator is

\[
 u(1-u)(A+B)^2+((1-u)A-uB)^2.
\]

It follows that q_max=(a-b)^2/(A+B)^2, attained at u=A/(A+B). This gives the frozen exact values 1/3 for a,b=3/4,1/4; 1/9 for 1/5,1/2; and 3/25 when the original symmetric K has source factor (1,9), producing 1/4,1/28. The latter is a direct check that a source-only factor matters. A column rescaling by 10^-12 and 10^12 has no effect. In the rare-event fixture a=1/1000,b=1/10^6, (6) gives q<=1/999. The interval and cap controls test strict positivity and coverage, and certificate mutations test the replay rather than only the optimizer. Detailed predictions are in the registration.

### 5. Batched directed FP64 implementation design

The exact CPU reference is `harmonic_overlap.py`. `harmonic_overlap_gpu_export.py` exports the exact normalized interval endpoints as column-major hexadecimal binary64 numbers. Each endpoint is compared back as an exact fraction and adjusted outward by `nextafter` if necessary, and the enclosure is checked. No floating-point normalization assumption is made. The prospective CUDA kernel `harmonic_overlap_cuda.cu` reads these pre-normalized directed arrays; for every pair/interval query it computes (4) and (5) in one CUDA block, threads covering source rows, with upward denominator/downward numerator and quotient for (4), and the opposite for (5). Both interval endpoints' denominators are compared through an exact max operation on the upward values. The reduction adds lower and upper terms with corresponding directed additions. It applies the universal upper cap h<=1 only after summation, because the actual columns are normalized. Endpoints and the chosen witness are exact dyadic binary64 u values (depth <=52 suffices). Use explicit directed double intrinsics, compile without fast math, with `--fmad=false --ftz=false`, and test the actual compiled path before relying on it.

No positive lower can be synthesized from underflow. A zero lower term remains a safe zero contribution and is flagged; a zero downward denominator for an upper bound yields the safe upper cap. Invalid input and inconsistent bounds fail closed to [0,1] and are flagged. The host needs to reject invalid queries and use the exact CPU or a separate proven floor if the GPU lower is zero. The GPU kernel neither performs hidden normalization nor applies (9); the host retains the exact normalization, all-pair floor, interval cover and relative F envelope. The signed-subinterval derivative optimization may use the CPU reference; the GPU's termwise endpoint lower itself is enough for a complete interval cover. This separation keeps the GPU arithmetic a small pure directed task even when the table construction is complicated.

GPU acceleration becomes useful for many column pairs, many source states or frequent interval refinement, since the direct kernel work scales as the number of queries times source rows. A prospective independent validation should freeze exact rational mass exports and pair/interval queries, compare the directed GPU outputs to the exact rational lower/upper formulas for every query, include zero-underflow/invalid and extreme column ratio controls, and verify the host's global pair partition. The source alone is not evidence of compiled numerical behavior. No GPU run is claimed or authorized here.

## Not done / not checked

No actual Wilson F table, source/separator net error, local q value, tensor-integral estimate, reflected template moment, or pure-pressure ratio was computed. No CUDA build or launch. The exact synthetic controls and independent reader review are separately tracked. Uniform physical certification would require actual directed F construction and a fully justified continuous net envelope as in (10).
