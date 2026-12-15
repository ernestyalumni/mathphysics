# YM-R456. First magnetic vacuum coefficient on the periodic rotor and Wilson regulators

## Result

Consider the fundamental magnetic term \(M=\sum_P M_P\), with \(M_P=\tfrac12\chi_{1/2}(U_P)\), on the periodic spatial cube of side \(L\ge2\), with distinct indexed bonds at \(L=2\). Let \(m\in\mathbb F_2^3\) be a spatial magnetic twist, \(A=L^2\), and \(h(m)\) its Hamming weight. For the rotor \(K-uM_m\), with \(\kappa_H=3/2\), denote its vacuum energy by \(E_m(u)\). For the Wilson transfer \(D e^{sM_m}\) let \(\lambda_m(s,t)\) be its largest eigenvalue, where a fundamental single-link weight is \(r=a_1(t)\in(0,1)\).

At each fixed \(L,t\), the first magnetic-dependent scalar coefficient is at order \(A\), and
\[
 \begin{aligned}
 E_m(u)-E_0(u)&=2Lh(m)C_H(L)u^A+O_L(|u|^{A+1}),\\
 \log\frac{\lambda_0(s,t)}{\lambda_m(s,t)}
       &=2Lh(m)C_W(L,r)s^A+O_{L,t}(|s|^{A+1}).                   \tag{1}
 \end{aligned}
\]
Both coefficients are strictly positive. Let \(\Pi\) be one flat winding square plane. For a tuple of disjoint nonempty subsets of \(\Pi\) covering it, write \(S_j=J_1\cup\cdots\cup J_j\), with \(b_j=|\partial S_j|\) in the indexed plane graph. Then
\[
 C_H=4^{-A}\sum_{\pi\ {\rm permutations\ of}\ \Pi}
                \prod_{1\le j<A}\frac1{\kappa_H b_j},\qquad
 C_W=4^{-A}\sum_{(J_1,\ldots,J_k)\ {\rm ordered\ partitions}}
                \prod_{1\le j<k}\frac{r^{b_j}}{1-r^{b_j}}.      \tag{2}
\]
A one-part ordered partition contributes one. Neither (1) nor the sign of its first coefficient bounds the higher-order error uniformly relative to that term.

## Why the first surviving plane is flat

Treat the face couplings as separate real or complex variables near zero. A change \(U_\ell\mapsto -U_\ell\) multiplies each incident fundamental face term by its mod-two sign. The analytic scalar ground coefficient associated to an indexed face multiset therefore vanishes unless its odd-multiplicity plaquettes form a mod-two two-cycle. The scalar invariance holds at each finite regulator by unitary conjugation, including for the Wilson multiplier. A coefficient affected by a magnetic sign must pair nontrivially with at least one of the three magnetic cohomology bits. Projection onto that torus forces at least \(A\) distinct plaquettes of the corresponding orientation. At exact total degree \(A\), all are of that orientation, appear once, and each projected base face occurs once. Adjacent projected faces must have the same transverse height for their common boundary edges to cancel. It follows that the only degree-\(A\) differing monomials are complete flat planes. There are \(L\) for each orientation affected by \(m\). Each changes sign once.

## Resolvent recursion for one plane

Use the analytic eigenvector normalized by its vacuum component near the free point. At the rotor free point its eigenvalue is zero, and at the Wilson free point it is one. The free vacuum is the Haar constant. The eigenvalue is isolated and simple at every fixed regulator here; for Wilson one may use the symmetric transfer similar to \(D e^{sM_m}\).

No nonempty proper subset of \(\Pi\) is a two-cycle. All scalar eigenvalue coefficients of the nonempty proper-subset monomials therefore vanish. For the rotor normalize the zero-mean corrections to the vacuum vector. The coefficient for a proper subset \(S\) is \(K^{-1}\) applied to \(\sum_{P\in S}M_P \psi_{S\setminus\{P\}}\). For the full plane the scalar coefficient is obtained by taking the negative Haar mean of that source. The recursion enumerates individual face orders. At any intermediate subset, an edge used once is fundamental. An edge already used twice must already be trivial on any contribution ending at the vacuum because no remaining face acts on that edge. Consequently every surviving contribution has intermediate electric energy exactly \(\kappa_H|\partial S|\). Virtual higher spins at a twice-used edge cannot contribute to the final vacuum. The inverse factors can be pulled out, leaving the Haar integral of all \(M_P\)'s.

In Wilson time the magnetic factors commute as multiplication operators. The coefficient of the monomial indexed by a distinct-face set J in the magnetic exponential is the product of its \(M_P\)'s. The proper-subset recursion uses \((1-D)^{-1}D\) after that group, because the free vacuum multiplier is one and all proper-subset scalar coefficients vanish. For the final subset only the Haar evaluation remains. A partial boundary has shift kernel eigenvalue \(r^{|\partial S|}\); this gives the second expression in (2). The logarithm of the vacuum multiplier has the same full-plane monomial coefficient as the multiplier, since products of its proper-subset scalar coefficients vanish.

Orient the plane consistently. In its full Haar integral each edge occurs in two opposite orientations. Fundamental matrix-element orthogonality gives \(2^{-1}\) per edge and one independent two-dimensional index sum per vertex. The numbers of vertices and edges are \(A\) and \(2A\), respectively. The half-trace factors supply another \(2^{-A}\), so the integral is \(4^{-A}\). This verifies the sign and the normalization. Summing the changed \(Lh(m)\) monomials proves (1).

## Checks and implication

At even \(A=2a\), every order gives \(b_j\le4\min(j,A-j)\), so
\[
 C_H \ge 4^{-A}(4\kappa_H)^{-(A-1)}
                    \frac{A!}{a!(a-1)!}.
\]
At \(r\to0\), \(C_W\to4^{-A}\). At fixed spatial L and \(t\to\infty\), \(-\log a_1(t)\sim \kappa_H/t\); after dividing \(C_W\) by \(t^{A-1}\), only ordered partitions into singleton groups survive and the limit is \(C_H\). This agrees with the continuous-time scaling \(s=u/t\). The area of the first possible winding term is related to the topology argument in R455b, but the explicit sign and coefficient here are finite-volume Taylor data. A spatial continuum mass gap still needs an independent cutoff-uniform argument.

Status: author derivation. Keep the selection, resolvent recursion and orthogonality proof separate in independent review. The proposed formula is a strong-electric vacuum coefficient, not a novelty claim until the strong-coupling literature has been checked.


## Earlier expansions

Münster, *Vortex Free Energy and String Tension at Strong and Intermediate Coupling*, Phys. Lett. B 95 (1980), pp. 59–62, equations (6)–(11), gives the Euclidean strong-coupling expansion and the selection of clusters carrying odd transverse winding-surface parity. Its leading spatial area term is consistent with \(C_W(L,0)=4^{-A}\): the fundamental spatial coefficient is \(s/4+O(s^3)\) for the half-trace Wilson factor. The expanded treatment is Nucl. Phys. B 180 (1981), 23–60, DOI 10.1016/0550-3213(81)90153-X. The abstract of Borgs, *Confinement, Deconfinement and Freezing in Lattice Yang–Mills Theories with Continuous Time*, Commun. Math. Phys. 116 (1988), 309–342, DOI 10.1007/BF01225259, establishes the general earlier strong-coupling setting. Whether either full treatment already contains the time-anisotropic ordered-partition coefficient in (2) remains to be checked. This note makes no priority claim.
