# YM-N30c — A local second-order correction for the fundamental-only rotor tensor space

## Proposed result

The wrong first-band gap shift of the fundamental-only rectangular truncation in YM-N30 can be repaired at second order by a local, gauge-invariant Schrieffer–Wolff correction. On an arbitrary finite open spatial cubic graph, the one-plaquette transitions between retained and removed local spins have nonzero electric-energy denominators of magnitude at least one. The correction is a sum of bounded terms on at most two edge-sharing plaquettes. A local connected-commutator estimate gives a volume-independent exponentially local interaction norm for the conjugation remainder at sufficiently small coupling. For every fixed finite volume the corrected truncated rotor reproduces the full second-order vacuum and first-band coefficients, including the negative two-cube gap shift.

This result identifies one concrete improvement available to a spin-based tensor variational calculation, independent of raising its rectangular cutoff. It does not give an error bound for a physical continuum transfer, or a uniform-in-volume spectral comparison from the local interaction bound alone. Paper candidate pending independent review. The unitary perturbation construction is the standard Schrieffer–Wolff method; no novelty claim is made for that method.

## 1. Exact denominator and a face-local generator

Use the full physical Haar Hilbert space, K=(1/2)sum_e n_e(n_e+2), H=K-u M with M=sum_f M_f and M_f=(1/2)Tr U_f, as in YM-N30. Let P_e^{(n)} be the orthogonal projector onto edge twice-spin n (defined in the full link space, commuting with site gauge actions). Let P be the rectangular physical projector all n_e<=1, Q=I-P.

Multiplication by M_f only changes spins on its four edges, and each changed n_e is raised or lowered by one. For a fixed face let a=(a_1,...,a_4) in {0,1}^4 denote its input spins, and b denote allowed output spins differing by one on each edge, with at least one b_i=2. Denote the local projections on these label tuples by P_a^f, P_b^f. Write

```
K_f(a)=(1/2) sum_i a_i(a_i+2),   Delta_ab=K_f(b)-K_f(a).
```

If r of the edges undergo 1→0 and h undergo 1→2, then h>=1 and r+h<=4. The remaining edges undergo 0→1. The energy change is exactly

```
Delta_ab=6-3r+h.
```

This integer cannot vanish. Indeed r<=1 gives positive change, r=2 gives h>0, and if r=3 then h=1 and the change is -2. The case r=4 is excluded. Therefore |Delta_ab|>=1, including transitions whose output electric energy is lower. No global spectral separation between all the retained and removed states is assumed.

Define the face-local anti-Hermitian bounded operator

```
S_f=sum_{a,b} (P_a^f M_f P_b^f - P_b^f M_f P_a^f)/Delta_ab,
S=sum_f S_f.
```

The support is the four edges of f, since the projections and the multiplication are all supported there. Each term commutes with the site gauge group. The denominators are real and the two numerators adjoint, so S_f*=-S_f. There are at most 16×16 allowed ordered pairs (a,b), hence ||S_f||<=512 is a uniform, very conservative bound. Since K outside f commutes with S_f, the bounded commutator V_f=[S_f,K] is the corresponding sum of P_a^f M_f P_b^f+P_b^f M_f P_a^f, and ||V_f||<=512 also. These commutators are well-defined on the electric domain by the local spectral projectors; S_f preserves that domain.

For the full rectangular projector, P S P=0 and

```
P[S,K]Q=P M Q,   Q[S,K]P=Q M P,   P[S,K]P=0.           (1)
```

Indeed an action of M_f from P to Q must change at least one label on f from 1 to 2; labels off f stay fixed. Such a transition appears exactly in the definition of S_f with denominator canceled in its commutator. On Q to Q the commutator may have additional terms. They are irrelevant to (1) and cause no ambiguity.

## 2. Second-order local corrected Hamiltonian

On each fixed finite graph exp(uS) is unitary. Use the operator identity on the K domain

```
H'(u)=exp(uS) H exp(-uS)
 = K+u([S,K]-M)
       +u²( (1/2)[S,[S,K]]-[S,M])+R(u).              (2)
```

The bounded commutator with K justifies this via Duhamel integration; equivalently expand the bounded conjugation of [S,K] inside the integral. By (1), the first-order block P H' Q vanishes, and P H' P has first-order term -u P M P. For the second order, use P S P=0 and the off-diagonal identities (1), or multiply the blocks directly. They give

```
P[S,[S,K]]P=P[S,M]P,
H_corrected = P K P-u P M P-(u²/2) P[S,M]P.            (3)
```

If faces f and g have disjoint link supports then [S_f,M_g]=0 as local operators, even if the faces meet at a vertex. Thus the correction in (3) consists only of identical or edge-sharing face pairs. Each term has bounded norm independent of volume; it is an operator on at most eight links and preserves all gauge constraints. A finite-spin tensor implementation may compute it by applying the two local insertions with their exact energy denominators and truncating only the external states. Intermediate n=2 labels must be allowed.

Let |p> and |p'> be any retained physical electric basis vectors of energies E_p,E_p'. Matrix elements of the correction operator without u² are equivalently

```
-(1/2) sum_{q in Q} M_pq M_qp'
        [1/(E_q-E_p)+1/(E_q-E_p')].
```

Only reachable q appear, so every denominator in a nonzero term is among the nonzero single-face differences from Section 1. This expression is Hermitian. It is the usual symmetric second-order elimination expression with its denominators proved here for the actual fundamental cutoff, rather than inferred from a global ordering of all energies. Summing by overlapping face pairs in the commutator representation avoids adding disconnected corrections.

For the vacuum M has no Q component, so the added second-order vacuum energy is zero. On the first band E_p=E_p'=6, the correction is precisely its missing full-spin intermediate contribution, relative to the straightforward Galerkin P H P. Hence diagonalizing the corrected first-band perturbation gives the full graph matrix 7 I/120-(D+A)/168 derived in N30, instead of I/12+(D+A)/48. For two adjacent cubes this changes its sign as required.

## 3. Quantitative locality of the conjugation remainder

Give each face the graph adjacency of sharing an edge. On a spatial cubic lattice at most 12 other faces are adjacent to one face; for an open finite grid the count is smaller. Each S_f, V_f=[S_f,K] and M_f is supported on its face. For a bounded operator B_g supported on face g, expand the n-fold nested commutator ad_S^n B_g by ordered face sequences. A nonzero sequence must at each step choose a new operator whose support meets the union of the initial face and previously chosen faces. After j steps there are at most j+1 such faces in the union; the next choice has at most 13(j+1) possibilities, including repeats. Each nested commutator has norm at most (2s_0)^n ||B_g||, where s_0=512 is the uniform norm bound for S_f.

Thus after division by n!, for that fixed initial face the sum of operator norms at degree n in its conjugation series is bounded by

```
(26 s_0 |u|)^n ||B_g|| .
```

Each resulting support is connected in this face graph with diameter at most n+1 in face steps, and so at most C(n+1) in spatial max-distance. For an exponential interaction norm sup_e sum_{X containing e} exp(gamma diam X) ||Phi_X||, roots g whose degree-n support contains a specified edge e lie within spatial distance C(n+1); there are at most C'(n+1)^3 such roots by the fixed three-dimensional lattice. This overcount suffices. Pick a fixed gamma>0 and |u| small enough that 26 s_0 |u| exp(C gamma)<1/2. Then the conjugations of the sums of bounded face terms have absolutely summable interaction expansions, with a volume-independent bound at each fixed order and a geometric tail times this polynomial.

Apply this to V=sum_f [S_f,K] and M. For K, use K+integral_0^u exp(tS) V exp(-tS) dt. Keeping its terms through u² and the magnetic conjugation through u² in H' leaves a remainder R(u) with interaction norm <=C_gamma |u|³, uniformly over finite volumes and open boundary geometry. Projection of each local term onto the rectangular P preserves its local operator support and does not increase the norm, since P is a product of commuting edge projections and we restrict to their range. This argument does not require S_f terms to commute.

It follows that the correction (3) and all omitted transformed terms have explicit local size estimates, even though the norm of the full interaction may be extensive. The Q block has no first-order coupling to P. At a fixed finite volume its lowest electric energy is at least 10 (same vertex estimate as N30), while the unperturbed vacuum and first plaquette band are at 0 and 6. For sufficiently small u at that fixed volume, Schur comparison shows that the transformed off-diagonal block of order u² affects these low eigenvalues only at order u^4. Truncating their P block at (3) instead of retaining the local O(u³) remainder consequently reproduces the full eigenvalues to second order. A volume-independent local remainder does not, on its own, imply a volume-independent bound on the vacuum-subtracted spectrum at finite u. That requires a further stability or connected excitation argument.

## Audit targets

1. Verify the single-face edge label difference and integer denominator enumeration for n<=1, in particular the negative denominator case and absence of resonances.
2. Check exact operator signs and unitary conjugation on the K domain, and the local projection identities including Q-Q transitions.
3. Recheck locality of (3), symmetric denominator formula, and its agreement with the independent first-band graph calculation. Confirm that disjoint-edge terms commute before imposing gauge constraints.
4. Check the connected commutator counting and the interaction norm treatment of the K conjugation via its bounded commutator. A local remainder bound and a spectral gap conclusion are distinct.
