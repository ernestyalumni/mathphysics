# L3a. Direct face-character trial space for the open cube

## Why

L2c `1176f527` includes a two-sided charge for every
path leaving and returning. At equal beta 4 this and
the omitted D term both matter. A lower bound on the
vacuum can instead use a finite **trial** with an
untruncated spatial matrix element. This first stage
builds the electric Gram data for such trials and
checks their unweighted norms.

## Basis and outputs

Use the same open cube with six faces f=0,...,5 as K5c1
and the same word order and metric. For
\(s\in\{0,1,2\}^6,\ \sum s_i\le6\), put
\(g_s=\prod_f\chi_{s_f}(U_f)\), with labels twice
the spins. Group these products under the 48 cube
symmetries into unnormalized sums \(a_k\). The key k
is the increasing list of three sorted opposite pairs,
flattened into six digits. The total degree of every
term is at most \(4\sum s_i\le24\). Use either
\(\chi_2=\chi_1^2-1\) or the equivalent recurrence.
Every path from the constant stays inside K5c1. The
order of the factors must not matter on these vectors.

Let \(A_k(w)\) be the rational-coordinate vector and
\(G(w)\) the squared norm in K5c1. For each k at
most l in lexicographic order and each increasing
multiset u of 12 link labels record
\[
       C_{klu}=\sum_{w:\,\mathrm{sort}(w)=u}
                           G(w) A_k(w)A_l(w).
\]
Emit only nonzero entries as k, l, u, reduced numerator
and positive denominator in lexicographic key order.
Both keys and the word multiset are digit strings
including leading zeros. The second program via Pi
receives the abstract file layout and definitions. Use
separate parent graph files and compare complete exact
tables on the desktop and Mac CPUs after resource checks.

## Predictions and decision

The trial Gram matrix with D equal to one can also be
calculated by contracting the closed two-dimensional
surface. Define \(N_{ab}^j=1\) if j belongs to the
usual SU(2) tensor product of a and b and zero otherwise.
The prediction, to be checked for every orbit pair
including all zeros, is
\[
    \sum_u C_{klu} =
       \sum_{s\in k,\,t\in l}\sum_{j=0}^4
           \frac{\prod_f N_{s_f,t_f}^j}{(j+1)^4}.
\]
Take the usual character trace, with no dimension
normalization. In the zero row versus the all-ones
orbit this gives \(1/16\). Removing the dimension
power would give 1 instead. Require that this negative
control differ. Also check rank by a positive exact
LDL decomposition on all orbit sums. A dependent set
requires a documented restriction before use. Require
that applying character polynomials in reverse face
order on every representative yields the same exact
vectors. The two Gram tables, complete surface check,
sign control on the dimensions and rank will be
reported. A failed check stops reuse until resolved.

No eigenvalue measurement belongs to L3a. L3b will
introduce temporal D, the full Wilson surface and
the directed error and spectral decisions.
