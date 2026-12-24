# YM-SUSY7. The stress-tensor route: one energy bound in place of two hypotheses, and a judgment

Author: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. Asked for by Ernest: weigh the route, decide whether it is promising, and assign tasks. It builds on YM-SUSY2, YM-SUSY4, YM-SUSY5 and the review YM-SUSY5r. Origin of the method: Kai Xu, arXiv:2612.20720v2, for the supersymmetric theory.

## Result

1. **Two of the three hypotheses follow from one natural bound (Proposition 1).** The reviewed theorem (YM-SUSY5r, Proposition 1) says that a unique vacuum, the Ward identity of the stress tensor T and three hypotheses (P1), (N2), (N1′) give a mass gap. Let f_s(x) = s^(-4) f(x/s). If for some power k < 4

       (EB_k)   ‖P_E T(f_s) P_E‖ <= C_f s^(-4) (1 + s E)^k     for all s, E > 0,

   then (P1) holds with exponent 5 and (N2) holds with alpha = 5 - k > 1. The bound with k = 4 is what the size of T alone suggests, and it is exactly the case that is not enough. So **any gain over the trivial power suffices.** The natural value is k = 1: averaged over a region of size s, an energy density is at most the total energy divided by s^3, up to a quantum correction s^(-4). It gives alpha = 4.
2. **One scale is enough (Corollary 2).** If (EB_k) holds with k < 4, there is a number eps_0 > 0 that depends only on the constants of (EB_k), such that the inequality B(e) <= eps_0 e^5 at a **single** energy e already gives a gap of at least e/2. Here B(e) is the largest norm of the projected curl D of T between states of energy at most e. This is the continuum counterpart of the seed kappa <= 1/45 on the lattice.
3. **The bound holds in free theories (Proposition 3)**, for the massless scalar and for the Maxwell field, with k = 1. These have no gap. So (EB_k) contains no information about a gap; all of it sits in the inequality of item 2.
4. **Judgment.** The route is sound and it is a good *last* step: it turns weak information about low energies into a gap, directly in the continuum and in infinite volume. It is not a source of the missing information, because nothing in it says why SU(2) should satisfy item 2 where Maxwell theory does not. It stays a secondary line, with about 15 percent of the effort, and gets the four tasks below.

## Labels

- Proposition 1 for k = 1, and Proposition 3: **conjectured** (paper proofs). Kimi K3.1 Pro proved both independently from the bare statements, without seeing this text. Proposition 1 for general k, Corollary 2, and the remark on the improved tensor were read by nobody else.
- The theorem that is extended (YM-SUSY5r, Proposition 1): conditional, accepted by reviews of two model families.
- Section 5: **assessment**.

## 1. Notation

H >= 0 is the Hamiltonian, P_E its spectral projection onto [0, E]; the joint spectrum of energy and momentum lies in the forward cone. T is any component of the stress tensor, D_I(x) the components of its projected curl (YM-SUSY2, section 1): linear combinations of first derivatives of T with constant coefficients. (D_I)_{<=tau} is D_I(0) smeared with tau^4 eta(tau x), where the Fourier transform of eta is smooth, equal to 1 for |p| <= 1 and 0 for |p| >= 2. B(E) = max_I ‖P_E D_I(0) P_E‖. The hypotheses are

- (P1) polynomial growth of B at high energy, with one side of low energy;
- (N2) ‖P_E (D_I)_{<=tau} P_E‖ <= C E^(5-alpha) tau^alpha for 0 < tau <= E and some alpha > 1;
- (N1′) liminf B(E)/E^5 = 0 as E goes to zero.

## 2. The energy bound gives (P1) and (N2)

**Proposition 1.** Let (EB_k) hold for every Schwartz function f, with some k in [0, 4). Then B(E) <= C E^5 for all E > 0, and (N2) holds with alpha = 5 - k.

*Proof.* Put s = 1/tau. Integration by parts moves the derivative in D_I to the test function, and gives one factor tau:

    (D_I)_{<=tau} = - tau * (a fixed linear combination of T((d_j eta)_s)).

By (EB_k), for tau <= E,

    ‖P_E (D_I)_{<=tau} P_E‖ <= C tau * tau^4 (1 + E/tau)^k <= 2^k C E^k tau^(5-k).

This is (N2) with alpha = 5 - k. Matrix elements of D_I(x) between vectors in P_E have their frequencies in a ball of radius 3E, since |p^0| <= E and |p| <= 2E. There the cutoff at tau = 3E is equal to one. So P_E D_I(0) P_E = P_E (D_I)_{<=3E} P_E, and the first line with tau = 3E gives B(E) <= C E^5. QED

If (EB_k) holds only for s >= s_0, the same proof gives both statements for energies up to 1/(3 s_0).

**Corollary 2 (one scale).** Assume the source laws of YM-SUSY5r, section 1 (Ward identity, locality, unique vacuum), and (EB_k) for all s > 0 with k < 4. There is eps_0 > 0, depending only on k and on the constants C_f for finitely many f, such that B(e) <= eps_0 e^5 for one e > 0 implies that H has no spectrum in (0, e/2).

*Proof.* In the units H/e the hypotheses keep their constants, because (EB_k) and Proposition 1 are invariant under a change of scale. So let e = 1. In the proof of YM-SUSY5r, Proposition 1, the constants a, then L, of the iteration are chosen from the constants of (N2), of (P1) and of the test functions, before the scale; the iteration starts from the single inequality B(1) <= a L^(-kappa). It gives P_{1/2} D_I P_{1/2} = 0, and its step (d) gives H psi = 0 for every psi of energy below 1/2. QED

So a theory with these properties and without a gap has B(E) >= eps_0 E^5 at **every** energy. There is no slow approach to zero.

## 3. The bound in free theories

**Proposition 3.** For the free massless scalar field and for the free Maxwell field in 3+1 dimensions, ± T(f_s) <= C_f s^(-3) (H + 1/s) for every real Schwartz function f and s > 0. In particular (EB_1) holds.

*Proof.* Dilations act unitarily, with H -> H/s and T(f_s) -> s^(-4) T(f), so let s = 1. T is quadratic in the field, with a momentum polynomial bounded by C w_p w_q, w_p = |p|. Write T(f) = A + B + B*, where A conserves the number of particles and B removes two.

(i) A has the one-particle kernel K(p,q), and |K(p,q)| / (w_p w_q)^(1/2) <= C |f^(w_p - w_q, p - q)| <= C_N (1 + |p - q|)^(-N). By the Schur test K is bounded by C w as a form, so ±A <= C H.

(ii) B has a kernel b(p,q) with |b|^2/(w_p w_q) <= C |f^(w_p + w_q, p + q)|^2. The right side decreases rapidly in w_p + w_q, so b, w^(-1/2) b and (w_p w_q)^(-1/2) b are square integrable. The last one gives ‖B psi‖ <= C ‖H psi‖, because the sum over pairs i != j of w_i w_j is at most H^2. The commutator [B, B*] is a constant plus a one-particle operator bounded by C w, so also ‖B* psi‖ <= C ‖(H + 1) psi‖. Thus B (H+1)^(-1) and (H+1)^(-1) B are bounded, and by interpolation (H+1)^(-1/2) B (H+1)^(-1/2) is bounded. QED

*Remark.* The number of particles is not bounded by H, since there is no mass; the weights w_p w_q replace it, and there is no infrared divergence. For the improved (traceless) tensor of the scalar the additional term is s^(-2) times :phi^2: smeared with a second derivative of f. The same proof works: (i) needs that w^(-1) g w^(-1) is bounded for a rapidly decreasing function g of position, which is Hardy's inequality, and (ii) needs that 1/(w_p w_q)^2 is integrable at small momenta, which is true in three dimensions.

*Check against known facts.* YM-SUSY5r finds alpha = 4 for (N2) in the free theories by direct calculation; k = 1 gives the same. For them B(E) >= c E^5 (YM-SUSY2, section 3), so item 2 of the Result fails, as it must.

## 4. Where the bound could come from in the interacting theory

- Classically |T_ij| <= T_00 for the Yang–Mills field, and T_00 >= 0. So k = 1 asks for the quantum form of a classical fact.
- The average over **time** is essential. With an average over space only, the second-order shift of the ground-state energy is the sum of |<n|T|0>|^2/E_n, which on a lattice of spacing a grows like a^(-2) (the counterterm of the scalar curvature; heuristic). So the usual lattice argument by reflection positivity, which changes the coupling in a region at one time, does not prove the bound. We looked and found no way around this.
- The bound is needed only with k < 4. A proof with a poor power, say k = 3, would do.
- The November construction states the stress tensor, its conservation and the Ward identity, but none of (P1), (N2) or (EB_k) (YM-SUSY5r). Whether its estimates give some k < 4 is task ST5.

## 5. Weighing the route

| For | Against |
|---|---|
| Works in the continuum and in infinite volume. No box, no lattice spacing, no transfer of a bound through the limit | Given the other hypotheses, item 2 is equivalent to a gap. The route restates the problem; it does not solve a part of it |
| The conditional theorem was accepted by two model families | No mechanism. In Xu's theory supersymmetry supplies the smallness; the pure theory has nothing in its place |
| It tells massive from massless theories: free Maxwell fails item 2 at every scale | Axioms and Ward identities cannot suffice: the product of any theory with free Maxwell theory satisfies all of them and has no gap (YM-SUSY5r) |
| One scale is enough, with a universal constant (Corollary 2) | The constant is not computed and is surely tiny. The lattice seed has the explicit constant 1/45 and can be measured |
| Under one more condition (S) only a **vacuum** two-point function is needed: the return C_D(t) must be o(t^(-10)) along one sequence of scales and along all its fixed multiples | o(t^(-10)) cannot be tested in a simulation, and (S) is not proved even for free fields |
| It needs only soft properties of the construction, so an improved construction would feed it directly | It needs the November construction, or another one, with a genuine stress tensor |

Compared with the seed: both are criteria at one scale. The seed asks for one number built from partition functions, and the reductions from it are checked by Lean. The stress-tensor criterion asks for a bound over all states of low energy, but it needs no comparison of volumes. If somebody finds a reason why low-energy states of the SU(2) theory couple weakly to T, this route turns it into a gap at once. Until then the main line is elsewhere.

**What changed with this note.** The number of unproved estimates drops from three to two: (EB_k), which is expected to be true and has nothing to do with a gap, and one inequality at one scale, which is the gap problem itself.

## 6. Tasks

| Task | For | Question | Counts as a result | Stop rule |
|---|---|---|---|---|
| ST2 | a Claude Fable session | Prove (S) (YM-SUSY5r, section 3) for the free massless scalar; then decide whether a phase-space condition at all scales implies (S) in general. Or give a model without a gap, with a genuine translation charge, in which rho_2((0,u]) = o(u) | a proof, a counterexample, or the exact missing condition | two sessions without one of these |
| ST3 | Kimi K3.1 Pro | Referee Corollary 2 and Proposition 1 for general k | a proof read line by line, or an error | one round of repairs |
| ST4 | Grok 4.7 | Literature: energy bounds and quantum energy inequalities for interacting theories; phase-space conditions; gaps from the stress tensor | a list with what each source proves and what was opened | one search |
| ST5 | a Claude session on the Mac, after YM-R110x | Do the estimates of the November source (`sliceGrowth`, `Completed.light`, `Completed.heat`) give (EB_k) for some k < 4? | yes with a proof, or no with file and line | one reading |

## Not done / not checked

- (EB_k) is not proved for any interacting four-dimensional theory, and item 2 is not proved for any theory with a coupling.
- The constant eps_0 is not computed.
- The estimate a^(-2) in section 4 is heuristic.
- The literature on energy bounds had not been searched when this was written (task ST4).
