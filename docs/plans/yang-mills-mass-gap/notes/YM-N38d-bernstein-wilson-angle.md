# YM-N38d. A true Wilson two-step angle on the three-face corner

## Result

For the actual N35B open SU(2) spatial corner with ordinary periodic time, the proposed N35C centered conditional comparison with q=1/2 holds at stride one for temporal beta=2 and at stride two for temporal beta=11949/5000. This is an all-pin bound for the full spectrum, all spins and arbitrary positive spatial slice multipliers. Period and terminal time must fit both ancestors as in N35. The larger coupling at stride one remains unresolved. The paper result uses the N38 tilted-row lemma and the N38b Bessel and tree estimates. Its numerical endpoints await independent reduction.

## Labels

Derived finite-geometry sufficient estimate, directed single-family arithmetic. Independent family verification of N38's 47-state count and the two-sided Dobrushin argument covers those steps only.

## Evidence

Put x=beta/2, Z(u)=integral exp(u tau) dHaar. The two-site radial integration in N38b gives the normalized exact kernel as the expectation of the product of three positive factors Z(2 beta sqrt(t))/Z(beta)^2, where t=(1+r)/2 and r is the half trace of the relative chord holonomy. The product has a common denominator Z(beta)^6. The function g(t)=log Z(2 beta sqrt(t)) is concave by the positive-series argument in N38b. For Y binomial with parameters 12,t, Jensen gives g(t)>=E g(Y/12). This gives an exact polynomial minorant once one lower-bounds the thirteen node coefficients.

At node i first sum k=0,...,16 of (beta² i/12)^k/[k!(k+1)!] to obtain V<=Z with V>=1. With y=(V-1)/(V+1), the first 24 positive odd terms 2 sum y^(2k+1)/(2k+1) lower-bound log V. Round this down to 10^-12. The Bernstein weights are nonnegative during this replacement. Expand the resulting scalar polynomial exactly as sum c_n chi_n(r), n=0,...,12. Multiplication by t=(2+chi_1)/4, and by 1-t=(2-chi_1)/4, is tridiagonal by fundamental fusion. Signs of the final coefficients need no positivity assumption.

For each chord condition on the root gauge. Its two endpoint frames contain independent normalized central Wilson noises W_i and W_j. In spin n/2 both W and its inverse have mean matrix a_n I, including the orientation or fixed conjugations in the path. Hence E chi_n(r) is a_n² times the character of a fixed group element. It has absolute value at most (n+1) a_n². The trivial character equals one. In particular a common lower bound for E g on each chord is c0 minus sum over n>=1 of |c_n|(n+1)a_n². If this is negative, zero is also valid since g>=0. Multiplication of the three chord factors is handled by Jensen on the sum of their logarithms, paying no independence assumption between chords. Thus three times the nonnegative lower bound, called ell, yields the lower kernel floor exp(ell)/Z(beta)^6. The positive Taylor sum through order 20 is a lower bound for exp(ell).

The Bessel and electric tail upper bounds, the radial normalization and the cap's conventions are precisely those of YM-N38b, now with cap 7 and independent treatment of its omitted labels. The union tail uses each marked first omitted term at label 8, the geometric cap ratio at 8, and full included-plus-tail dimension sums on the other five paths. The 7093 nonconstant retained labels exclude only spins above 7/2. All omitted labels are still present in the enclosure. Every local Bessel ratio bound rounds upwards individually. Floor denominators use an upper Z(beta), upper kernel denominators a lower Z(beta). The reported signs use exact rational arithmetic before printing the nine-decimal enclosures.

| Temporal beta | Single-step kernel floor, lower | Kernel ceiling, upper | One-step row TV, upper | First certified tested stride |
|---|---:|---:|---:|---:|
| 2 | .504455907 | 1.607491232 | .522283586 | 1 |
| 2.3898 | .307147677 | 2.203220927 | .755296751 | 2 |

In the last row 3(.755296751)^4<1, controlling centered K1 via two conditional transitions in each direction. At the smaller coupling 3(.522283586)^2<1. At temporal 0,.1,.5,1,1.5 the first passing tested stride is also one. The magnetic slice factors and true return are retained as positive endpoint tilts at each elementary step. These estimates require no comparison of normalized long-ring laws to polynomial laws. Bounds apply on this single fixed corner only.

The preregistration and primary source were committed together at 307355143. Run python3 -B bernstein_floor.py in ledger/evidence/YM-N38/. Captured output is bernstein-control.txt. Earlier unsuccessful short-stride bounds are recorded in all-spin-control.txt and radial-control.txt. No claim is made for the three-dimensional periodic spatial lattice, a fixed physical scale under refinement, or the continuum gap.

## Independent review boundary

The independent Grok 4.7 reviewer derived the 47=15+20+12 count on K4 directly, the sharp row-TV bound after arbitrary endpoint tilts, and its square for the compact, positive self-adjoint product. Review receipt SHA-256: 6b33cf4895a7c628eb01458a289b5109c8dddc8cfde626502bf6117e87c9e24b. This receipt does not cover the cap-seven reduction or the three-chord floor. Those checks are pending.
