# N38ja Stage B preregistration: exact invariant signed row cover

Dependencies: verified N38j exact invariant conversion (Stage A);
N38i partial Cartesian result; N38g/h and N39d. Use the same
fixed true Wilson isotropic point beta_t=beta_s=11949/5000
and same outward spin tail d=7116/10^6. No continuum claim.

Inputs

- N38e features.csv and states.csv, N39d gram.csv, digests frozen
  by the N38h reader.
- N38j invariant-features.csv, SHA256
  777ab980542e324ef884b38153ac63fd4d8943e75642f0e74d461281f5ae936b.
  Its 47 states and 349 rational terms have exact independent
  Cartesian reconstruction. Columns: state,a1,a2,a3,g11,g12,g13,
  g22,g23,g33,T,coefficient. These exponents refer to polynomial
  generators, not field coordinates. Keep all terms and signs.

At scale 2^80 construct temporal Bessel ratios by the exact N38h
k=0..48 positive series and its geometric remainder. Use the
true exponential isotropic Gram intervals. For the weight c_i =
C_i/N_i and mean m_i=G_0i let h_i=c_i m_i, except h_0=1-4d.
The signed generator polynomial P=(u-4d)^2-8 V has the pair
coefficient

    (2-delta_ij) [h_i h_j - 8 c_i c_j Sigma_ij]  for i<=j.

Center the constant covariance row exactly. Expand the pair
products of invariant features in rational arithmetic, and build
directed intervals for all combined coefficients. Rational
multiplication with the dyadic rectangular coefficient interval
rounds outward. The full-kernel floor and N38h tail ensure
u-4d>0; a complete positivity cover of P suffices for the
N38g all-pin q=1/2 stride-one criterion for this fixed corner.

Freeze and evaluate both equivalent representations of P:

A. Preserve the raw generator expression with g_ii and T²
factors. Map a monomial to its a-exponents p_i, normalized-dot
exponents h_ij, exponent k of T, and r_i exponents

    q_i = 2 exponent(g_ii) + sum_{j≠i} h_ij + k.

The resulting monomial is
s^k prod_i [a_i^p_i (1-a_i²)^(q_i/2)] prod_{i<j} b_ij^h_ij D^(k/2)
on the invariant domain.

B. First replace T² by the exact polynomial

    g11*g22*g33 + 2*g12*g13*g23
      - g11*g23² - g22*g13² - g33*g12²

and replace all g_ii powers by binomial expansions of
(1-a_i²). Combine all signed coefficient intervals. Then
map to the same factor representation (now no diagonal
exponents and k<=1). All substitutions are exact polynomial
identities before interval bounding. Enclose both and take the
greater lower endpoint.

Domain and sharp factor range

Use six variables a1,a2,a3,b12,b13,b23 in [-1,1]^6 and two
orientation signs s (mask0 is +1, mask1 is -1). Define
D=1+2*b12*b13*b23-b12²-b13²-b23². Legal domain D>=0.
Discard a box only if its directed upper D is strictly negative.
Hadamard bounds D<=1; in retained boxes intersect the directed
D interval with [0,1]. Polynomial norm factors
a^p (1-a²)^(q/2) use the exact endpoints and stationary magnitude
square (p/(p+q))^p (q/(p+q))^q where p,q>0 and the stationary
point lies in the interval. Split a signed interval at zero
as needed and use parity for negative arguments. Cases p=0 or
q=0 are monotone on the positive half-axis; p=q=0 is one.
Evaluate rational magnitude squares exactly and take outward
dyadic square roots. Evaluate every normalized-dot power with
its exact monotone or even-power interval. Evaluate D^(k/2)
with monotone powers and outward square roots. For each
monomial multiply directed factor and coefficient endpoints,
sum in a common scale, and take an outward lower. No sign
rounding may be changed after acquisition. Taking the larger
of the two representation lowers is permitted because both
enclose the same P. No interval containing negative values
proves an unfavorable exact physical row.

Deterministic traversal, schema, caps

Initial two roots are the closed [-1,1]^6 dyadic box with
masks 0,1. Process by largest width first, FIFO tie; split
widest coordinate, tie by ascending coordinate, at exact
dyadic midpoint. Both children closed. A box whose greater
lower is >=0 is a pass, a box with upper D<0 is exterior,
otherwise split if available; if depth cap 36, mark depth-stop.
Node budget 12000, one niced CPU with wall cap 240s and address
space cap 512 MiB. Snapshot atomically every 250 processed
nodes plus initial and normal final. On timeout preserve the
last complete snapshot and original log; no same-registration
resumption, extension or additional pin search.

The JSON output contains status, processed, raw_terms
(representation A), reduced_terms (B), passed rows
[mask,binary_path,best,lower_A,lower_B], exterior rows
[mask,binary_path,det_upper], depth_stop rows
[mask,binary_path,best], and pending rows [mask,binary_path],
cap, depth_cap and min_pass_lower. All interval endpoints
are integers at scale 2^80. An independently generated
model-family source must reconstruct both charts and verify
the complete prefix partition including pending/depth leaves.
Every pass requires independent rigorous nonnegative lower
(the checker may use an alternative stronger valid bound);
each discard must have its D upper verified. A complete
partition with only independently verified pass/exterior leaves
is required for global PASS. Otherwise UNRESOLVED.

Prediction: the smaller invariant dictionary and exact scalar
factor ranges plausibly improve the cover; no completion or
global sign prediction at the fixed budget. Source freezes
and independent checker before any run; fresh resource sample
and STATUS claims. No GPU, no data acquired yet.
