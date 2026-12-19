# YM-N34 — Strong-coupling response of SU(2) plaquette trial modes for the block generator

## Result

For the ordinary SU(2) Wilson law on one open d-dimensional unit hypercube (d>=2), updating all positive outgoing links at each vertex at rate one, the generalized Rayleigh matrix on the individual plaquette-trace span has an exact leading quadratic response to small real beta. Its coefficient is a finite combinatorial signless Laplacian. In dimensions three and four the sum of all faces misses the largest quadratic softening in this span. The calculation concerns the auxiliary block heat-bath operator at finite geometry. It provides a rigorous asymptotic benchmark for N33B's future positive tensor variance calculation.

Write tau_p=Re Tr(U_p)/2 and F=binom(d,2) 2^(d-2) for the face count. For a real coefficient vector a write f=sum_p a_p tau_p and A_beta for the exact block generator sum_v(I-P_v). Let C_beta be its centered covariance matrix on the plaquette span and D_beta its Dirichlet matrix. Let G be the graph whose vertices are plaquettes, connecting two distinct plaquettes when they read precisely the same one outgoing free edge in some vertex update. Then as beta->0, on this finite span,

    C_beta = (1/4 - beta^2/32) I + O(beta^4),
    D_beta = 3 C_beta - beta^2/64 * (Deg(G)+Adj(G)) + O(beta^4).
                                                                    (1)

All constants depend on the fixed d; the remainder is in matrix norm. Thus the minimum Rayleigh quotient in this span is

    3 - (d-2) beta^2/4 + O(beta^4).                                (2)

This is an upper bound on the full invariant gap, and is not a statement about the full non-Haar spectrum.

## 1. Haar controls and global covariance

The Haar measure is a product over links. The trace tau_p of a simple face has the law of one coordinate of uniform S^3, with mean zero, second moment 1/4, third moment zero and fourth moment 1/8. For distinct faces p,q, each has a link reading only that face. Conditioning on the other coordinates, or first integrating those distinct links, gives E_0 tau_p tau_q=0 and E_0 tau_p^2 tau_q^2=1/16. The latter also follows from the Haar product distribution of each loop conditional on the shared link, if any.

By flipping the center signs of links, a moment of a product of plaquette traces vanishes unless the set of faces of odd multiplicity has zero mod-two boundary. A nonempty such 2-cycle uses at least six faces. Indeed a chosen face's four edges require four other distinct faces, since distinct faces share at most one edge. Furthermore every mod-two cycle has even face count, because the cochain identically one on faces is the coboundary of the edge cochain A(v,i)=sum_(j<i) v_j modulo two. Consequently all moments of total degree at most four have just the repeated-face patterns described above.

Under the density proportional to exp(beta sum_p tau_p), the covariance is analytic near beta=0. The second derivative at zero is the associated fourth cumulant. For p=q the single-face fourth cumulant is 1/8-3/16=-1/16; it enters with factor 1/2. For p≠q all mixed fourth cumulants vanish by the preceding product moments. This proves the displayed constant and quadratic coefficient of C_beta. The same center cochain A gives a transformation that reverses every plaquette trace and maps beta to -beta. The covariance and the exact block conditional-variance quadratic forms are even in beta. Hence their odd Taylor coefficients vanish, and the remainder in (1) has order beta^4. Analyticity of the conditional means is uniform in the fixed exterior because the conditional finite-product partition is uniformly positive near zero, including a sufficiently small complex neighborhood.

## 2. Conditional projection coefficient

At a vertex v let F_v be the faces reading a nonempty subset of the outgoing free links, and f_v=sum_(p in F_v) a_p tau_p. The other faces are fixed, so replacing f by f_v leaves its conditional variance unchanged. For g_v=E_beta[f_v|outside], the conditional Haar mean is zero. Its first derivative at zero is

    g_v'(0) = E_0[f_v * sum_(p in F_v) tau_p | outside]
            = (1/4) sum_(p in F_v) a_p
              + (1/4) sum_{{p,q} in G_v} (a_p+a_q) tau_(p union q), (3)

where G_v connects those pairs that read the same single outgoing edge. To see this, each incident face has Haar-square conditional mean 1/4. A product of two distinct traces integrates to zero if one free link occurs in only one face. If both read precisely the same single free edge, Haar quaternion orthogonality integrates the pair of traces to one fourth the normalized trace around the six-link boundary of the union, with consistent orientation; orientation reversal preserves its real trace. Distinct such pair boundaries are distinct edge sets: otherwise their four or fewer odd-multiplicity faces would form a nonempty closed 2-cycle, ruled out in Section 1. Their exterior traces have Haar mean zero, variance 1/4 and cross covariance zero by center-sign flips on a distinguishing exterior link.

Total variance under the full Wilson law gives

    E_beta Var(f|outside_v)=Var_beta(f_v)-Var_beta(g_v).

The order-beta^2 coefficient of the second term is the Haar variance of (3), namely sum_{pairs in G_v}(a_p+a_q)^2/64. The covariance formula in Section 1 applies to each f_v. Every face reads outgoing links at exactly three distinct base vertices. Summing gives (1), because sum_G (a_p+a_q)^2=a^T(Deg+Adj)a. All assertions concern the product Haar representation of the full original links, so no spin cutoff or gauge-fixing truncation enters.

## 3. Exact face graph

A face has two axis directions i,j and a base set S of bits outside them. Its maximal corner is T=S union {i,j}. At the lower corner its two outgoing links are both free, so no other face contributes a pair in (3). At each of the remaining two base vertices it reads one free edge. The faces paired there have the same maximal corner T and share one of i,j, replacing the other by one bit in S. Conversely each such pair occurs exactly once. Thus G is disjoint union, over T of size t>=2, of the line graphs of the complete graph K_t. The component corresponding to t has binom(t,2) vertices and degree 2(t-2). The signless Laplacian's maximal eigenvalue is 4(t-2), attained by the constant vector on that component (and bounded above by the row sum). The largest of these is at t=d. Using (1), C_beta is a positive scalar matrix through order beta^2 and the correction in its generalized spectrum is -(Deg+Adj) beta^2/16. This proves (2).

Additional exact predictions that follow from the same graph:

- A single face whose base has s=|S| spectator bits set has quotient 3-s beta^2/8+O(beta^4).
- The uniform all-face sum has quotient 3-(d-2) beta^2/8+O(beta^4), since the total number of graph edges is d binom(d-1,2) 2^(d-3).
- In d=3 the maximal-corner component consists of three faces and the optimal small-beta trial quotient is 3-beta^2/4+O(beta^4), compared with 3-beta^2/8 for all faces.
- In d=4 the maximal-corner component consists of six faces, a line graph of K4, and the optimal small-beta trial quotient is 3-beta^2/2+O(beta^4), compared with 3-beta^2/4 for all faces.

At d=2 there are no pairs. In fact the sole plaquette holonomy is conditionally reset by every nonempty update at every beta, yielding the exact quotient three as in N32r.

## 4. Next test

An independently written rational or character-based reader can verify the coefficient matrices in (1) by exact Haar contractions of total degree at most four and the single free-link identity in (3). CUDA can verify oriented incidence, signed/positive tensor reductions and the upper-face feature optimization on the 3D/4D cubes. For finite positive beta use N33B's explicit tails and conditional reciprocal control. An asymptotic expansion without a directed remainder does not certify a specific positive-coupling interval. The goal is a controlled finite-geometry heat-bath benchmark and ultimately a lower certificate in a much larger physical patch; this note gives neither the latter nor a continuum mass gap.
