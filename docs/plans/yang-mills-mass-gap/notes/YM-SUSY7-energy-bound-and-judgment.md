# YM-SUSY7. The stress-tensor route: one energy bound in place of two hypotheses, and a judgment

Author: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. Asked for by Ernest: weigh the route, decide whether it is promising, and assign tasks. It builds on YM-SUSY2, YM-SUSY4, YM-SUSY5 and the review YM-SUSY5r. Origin of the method: Kai Xu, arXiv:2612.20720v2, for the supersymmetric theory.

## Result

1. **Two of the three hypotheses follow from one natural bound (Proposition 1).** The reviewed theorem (YM-SUSY5r, Proposition 1) says that a unique vacuum, the Ward identity of the stress tensor T and three hypotheses (P1), (N2), (N1′) give a mass gap. Let f_s(x) = s^(-4) f(x/s). If for some power 0 <= k < 4

       (EB_k)   ‖P_E T(f_s) P_E‖ <= C_f s^(-4) (1 + s E)^k     for all s, E > 0,

   then (P1) holds with exponent 5 and (N2) holds with alpha = 5 - k > 1. The bound with k = 4 is what the size of T alone suggests, and it is exactly the case that is not enough. So **any gain over the trivial power suffices for these two hypotheses.** The natural value is k = 1: averaged over a region of size s, an energy density is at most the total energy divided by s^3, up to a quantum correction s^(-4). It gives alpha = 4.
2. **One scale is enough (Corollary 2).** Assume the source laws of Corollary 2 and (EB_k) for all s > 0, with 0 <= k < 4. There is a number eps_0 > 0, determined by k, the constants C_f for the finitely many test functions, and the fixed constants of the source iteration, such that the inequality B(e) <= eps_0 e^5 at a **single** energy e already gives a gap of at least e/2. Here B(e) is the largest norm of the projected curl D of T between states of energy at most e. The converse is elementary: with a gap, B(e) = 0 at every energy below it. So, given the other hypotheses, item 2 is equivalent to a gap. This is the continuum counterpart of the seed kappa <= 1/45 on the lattice.
3. **The bound holds in free theories (Proposition 3)**, for the massless scalar and for the Maxwell field, with k = 1. These theories have no gap. So (EB_k) alone does not distinguish these massless examples from a massive theory; within this criterion, the remaining gap-sensitive input is the inequality of item 2.
4. **Judgment.** The route is sound and it is a good *last* step: it turns weak information about low energies into a gap, directly in the continuum and in infinite volume. It is not a source of the missing information, because nothing in it says why SU(2) should satisfy item 2, which every gapless theory with the same hypotheses, such as the free massless scalar, violates at every energy. It stays a secondary line, with about 15 percent of the effort, and gets the four tasks below.

## Labels

- Propositions 1 and 3 and Corollary 2: **conjectured** (paper proofs). Kimi K3.1 Pro proved Proposition 1 for k = 1 and Proposition 3, for both fields, from the bare statements and without seeing this text; it also refereed Proposition 1 for general k and the induction of Corollary 2, with the recursion of YM-SUSY2 as an input, and found both correct. The written Maxwell argument and the converse were checked by Kimi K3.1 Pro in the reconciliation; the remark on the improved tensor has no second reader.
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

This is (N2) with alpha = 5 - k. Matrix elements of D_I(x) between vectors in P_E have their frequencies in a ball of radius 3E, since |p^0| <= E and |p| <= 2E. There the cutoff at tau = 3E is equal to one. So P_E D_I(0) P_E = P_E (D_I)_{<=3E} P_E. The first inequality of the display, C tau^5 (1 + E/tau)^k, holds for every tau > 0; only the second needs tau <= E. At tau = 3E it gives B(E) <= C (3E)^5 (4/3)^k = 3^5 (4/3)^k C E^5. QED

If (EB_k) holds only for s >= s_0, the same proof gives both statements for energies up to 1/(3 s_0).

**Corollary 2 (one scale).** Assume the source laws of YM-SUSY5r, section 1 (Ward identity, locality, unique vacuum), and (EB_k) for all s > 0 with 0 <= k < 4. There is eps_0 > 0, depending on k, on the constants C_f for finitely many f, and on the fixed constants of the source iteration, such that B(e) <= eps_0 e^5 for one e > 0 implies that H has no spectrum in (0, e/2).

*Proof.* In the units H/e the hypotheses keep their constants, because (EB_k) and Proposition 1 are invariant under a change of scale. So let e = 1. The iteration of YM-SUSY2, section 2, in the form of YM-SUSY5r, Proposition 1 (c), is an input and is not reproved here. It uses

    alpha = 5 - k,   p = alpha/(1 + alpha) = (5-k)/(6-k),   r = 2p - 1 = (4-k)/(6-k) > 0,
    E_n = (1 + 2^(-n))/2,   b_n = B(E_n),   a charge of radius R_n = L 2^(2n),
    b_(n+1) <= C_1 L^(4p) 2^(8pn) b_n^(2p) + C_N L^((4-N)p) 2^((8-N)pn)      for L >= 4 and every integer N > 10.

C_1 and C_N depend on k, on the constants C_f of finitely many f, and on the fixed cutoff functions of the charge. The target is b_n <= a L^(-kappa) 2^(-lambda n) with

    kappa = 4p/r = 4(5-k)/(4-k),   lambda = 2 kappa,   N = 11 + ceil(8/r),   delta = (N-4)p - kappa > 0,
    a = min{1, (2^(-lambda-1)/C_1)^(1/r)},   L = max{4, (2^(lambda+1) C_N/a)^(1/delta)}.

Each of the two terms is then at most half of the target at n + 1, so the target passes from n to n + 1. Since E_0 = 1, the only entry condition is b_0 = B(1) <= eps_0 := a L^(-kappa). It follows that B(1/2) <= inf_n B(E_n) = 0, that is P_{1/2} D_I P_{1/2} = 0, and step (d) of YM-SUSY5r gives H psi = 0 for every psi of energy below 1/2. QED

*Two exponents.* kappa belongs to the iteration; it is neither the exponent k of (EB_k) nor the cost kappa of the lattice seed. As k tends to 4, r tends to 0 and kappa to infinity: the method ends at k = 4.

*Where all scales enter.* For one energy e the iteration uses (N2) at energies in (e/2, e] with every tau > 0, that is s from 1/e to infinity, and the bound B(Ke) <= C K^5 e^5 for every K >= 1, that is s = 1/(3Ke) down to zero. If (EB_k) is known only for s >= s_0, a polynomial bound B(E) <= C' s_0^(-5) (s_0 E)^m, m >= 5, for E >= 1/(3 s_0) replaces the missing part. The corollary then holds for e <= 1/(3 s_0), with N > 2m and an eps_0 that depends on C' and m as well.

*Converse.* If the vacuum is unique and H has no spectrum in (0, m), then for 0 < e < m the projection P_e is the one onto the vacuum vector Omega, so P_e D_I(0) P_e = <Omega, D_I(0) Omega> P_e. The compressions and vacuum derivatives are understood in the same quadratic-form and operator-valued-distribution sense used to define B; boundedness of D_I is not assumed. D_I consists of first derivatives of T, and <Omega, T(x) Omega> does not depend on x. So B(e) = 0. (YM-SUSY5r, section 4.) Under the hypotheses of the corollary the following are therefore equivalent: H has a gap; B(e) <= eps_0 e^5 for one e > 0; B(e) = 0 for one e > 0.

So a theory with these properties and without a gap has B(E) > eps_0 E^5 at **every** energy, and (N1') fails. It is the ratio B(E)/E^5, not B(E) itself, that cannot approach zero.

## 3. The bound in free theories

**Proposition 3.** For the free massless scalar field and for the free Maxwell field in 3+1 dimensions, ± T(f_s) <= C_f s^(-3) (H + 1/s) for every real Schwartz function f and s > 0. In particular (EB_1) holds.

*Proof for the scalar.* All operator inequalities in this section are initially on the finite-particle core and are extended as quadratic forms. Dilations act unitarily, with H -> H/s and T(f_s) -> s^(-4) T(f), so let s = 1. T is quadratic in the field, with a momentum polynomial bounded by C w_p w_q, w_p = |p|. Write T(f) = A + B + B*, where A conserves the number of particles and B removes two.

(i) A has the one-particle kernel K(p,q), and |K(p,q)| / (w_p w_q)^(1/2) <= C |f^(w_p - w_q, p - q)| <= C_N (1 + |p - q|)^(-N). By the Schur test K is bounded by C w as a form, so ±A <= C H.

(ii) B has a kernel b(p,q) with |b|^2/(w_p w_q) <= C |f^(w_p + w_q, p + q)|^2. The right side decreases rapidly in w_p + w_q, so b, w^(-1/2) b and (w_p w_q)^(-1/2) b are square integrable. The last one gives ‖B psi‖ <= C ‖H psi‖, because the sum over pairs i != j of w_i w_j is at most H^2. The commutator [B, B*] is a constant plus a one-particle operator bounded by C w, so also ‖B* psi‖ <= C ‖(H + 1) psi‖. Thus B (H+1)^(-1) and (H+1)^(-1) B are bounded, and by interpolation (H+1)^(-1/2) B (H+1)^(-1/2) is bounded.

*Proof for the Maxwell field.* The theory is that of the field strength F on the Fock space over L^2(R^3, d^3p; C^2), two transverse polarization components (equivalently, two helicities in a circular basis), with H the second quantization of w. The stress tensor T_mn = :F_ma F^a_n: - (1/4) g_mn :F_ab F^ab: (up to the sign convention) contains F only. So no potential, no gauge condition and no unphysical mode enters. For each p with p != 0 let e_1(p), e_2(p) be orthonormal vectors orthogonal to p, measurable in p. These real vectors form a transverse linear-polarization frame; literal helicity modes are obtained from eps_pm = (e_1 pm i e_2)/sqrt(2), a bounded measurable unitary change of basis that leaves the estimates unchanged. Then

    F_mn(x) = (2 pi)^(-3/2) sum_l integral d^3p (w_p/2)^(1/2) ( phi^l_mn(p) a_l(p) e^(-ipx) + h.c. ),
    phi^l_0j = i e_l,j(p),      phi^l_jk = i (u_j e_l,k - u_k e_l,j)(p),      u = p/|p|,

up to signs, and |phi^l_mn(p)| <= 1 because e_l and u x e_l are unit vectors. So T(f) = A + B + B* as above, where the kernels are 2 x 2 matrices in the helicities:

    K_ll'(p,q) = (w_p w_q)^(1/2) m_ll'(p,q) f^(w_p - w_q, p - q),      b_ll'(p,q) = (w_p w_q)^(1/2) m'_ll'(p,q) f^(w_p + w_q, p + q),

with bounded measurable m and m'. The bounds of (i) and (ii) for |K| and |b| hold, and (i) and (ii) use nothing else: the Schur test, the Hilbert-Schmidt norms and the bound for the pairs i != j are the same with a sum over two helicities. Two points that look delicate are harmless. The polarization vectors cannot be chosen continuously on the sphere, but no derivative of the kernels is taken; the decay in p - q comes from f^ alone. And there is no zero mode in infinite volume: p = 0 is a null set of the one-particle space, and the factors (w_p w_q)^(1/2) are those of the scalar. QED

*Remark.* The number of particles is not bounded by H, since there is no mass; the weights w_p w_q replace it, and there is no infrared divergence. For the improved (traceless) tensor of the scalar the additional term is s^(-2) times :phi^2: smeared with a second derivative of f. The same proof works: (i) needs that w^(-1) g w^(-1) is bounded for a rapidly decreasing function g of position, which is Hardy's inequality, and (ii) needs that 1/(w_p w_q)^2 is integrable at small momenta, which is true in three dimensions.

*Check against known facts.* YM-SUSY5r finds alpha = 4 for (N2) in the free theories by direct calculation; k = 1 gives the same exponent. It also reports B(E) >= c E^5 (YM-SUSY2, section 3). Without a comparison between c and eps_0 this lower bound does not show that item 2 fails. That follows from Corollary 2 itself: these theories have no gap, so B(e) > eps_0 e^5 for every e > 0. By dilations B(e) = B(1) e^5 in them, so eps_0 < B(1): every admissible eps_0 lies below the value of the free theories whose constants C_f it covers.

## 4. Where the bound could come from in the interacting theory

- Classically |T_ij| <= T_00 for the Yang–Mills field, and T_00 >= 0. So k = 1 asks for the quantum form of a classical fact.
- The average over **time** is essential. With an average over space only, the second-order shift of the ground-state energy is the sum of |<n|T|0>|^2/E_n, which on a lattice of spacing a grows like a^(-2) (the counterterm of the scalar curvature; heuristic). So the usual lattice argument by reflection positivity, which changes the coupling in a region at one time, does not prove the bound. We looked and found no way around this.
- The bound is needed only with k < 4. A proof with a poor power, say k = 3, would do.
- The November construction states the stress tensor, its conservation and the Ward identity, but none of (P1), (N2) or (EB_k) (YM-SUSY5r). Whether its estimates give some k < 4 is task ST5.

## 5. Weighing the route

| For | Against |
|---|---|
| Works in the continuum and in infinite volume. No box, no lattice spacing, no transfer of a bound through the limit | Given the other hypotheses, item 2 is equivalent to a gap (Corollary 2 and its converse). The route restates the problem; it does not solve a part of it |
| The conditional theorem was accepted by two model families | No mechanism is supplied here. In Xu's theory supersymmetry supplies the smallness; this note identifies no analogous mechanism for the pure theory |
| The one-scale input is gap-sensitive in the conditional criterion: a gapless theory satisfying Corollary 2's hypotheses must fail item 2 at every scale | Axioms and Ward identities cannot suffice: the product of any theory with free Maxwell theory satisfies all of them and has no gap (YM-SUSY5r) |
| One scale is enough, with a scale-independent constant for fixed structural and energy-bound constants (Corollary 2) | The constant is not computed and is surely tiny. The lattice seed has the explicit constant 1/45 and can be measured |
| Under one more condition (S) only a **vacuum** two-point function is needed: the return C_D(t) must be o(t^(-10)) along one sequence of scales and along all its fixed multiples | o(t^(-10)) cannot be tested in a simulation, and (S) is not proved even for free fields |
| It needs only soft properties of the construction, so an improved construction would feed it directly | It needs the November construction, or another one, with a genuine stress tensor |

Compared with the seed: both are criteria at one scale. The seed asks for one number built from partition functions, and the reductions from it are checked by Lean. The stress-tensor criterion asks for a bound over all states of low energy, but it needs no comparison of volumes. If somebody finds a reason why low-energy states of the SU(2) theory couple weakly to T, this route turns it into a gap at once. Until then the main line is elsewhere.

**What changed with this note.** Given the source theorem, two unproved inputs remain in place of three: (EB_k), which gives (P1) and (N2) and holds in the free examples, so it is not by itself sufficient for a gap; and one inequality at one scale, which is equivalent to the gap under the stated hypotheses. The second is the gap problem itself.

## 6. Tasks

| Task | For | Question | Counts as a result | Stop rule |
|---|---|---|---|---|
| ST2 | a Claude Fable session | Prove (S) (YM-SUSY5r, section 3) for the free massless scalar; then decide whether a phase-space condition at all scales implies (S) in general. Or give a model without a gap, with a genuine translation charge, in which rho_2((0,u]) = o(u) | a proof, a counterexample, or the exact missing condition | two sessions without one of these |
| ST3 | Kimi K3.1 Pro | Referee Corollary 2 and Proposition 1 for general k. **Done December 24**, both found correct, from the bare statements | a proof read line by line, or an error | one round of repairs |
| ST4 | Grok 4.7 | Literature: energy bounds and quantum energy inequalities for interacting theories; phase-space conditions; gaps from the stress tensor. **Done December 24** | No opened source states the two-sided bound (EB). Proved are one-sided bounds: for free fields in four dimensions (Fewster, Eveson, gr-qc/9805024), for conformal and some integrable theories in 1+1 dimensions (Fewster, Hollands, math-ph/0412028; Bostelmann, Cadamuro, Fewster, arXiv:1304.7682), and with a high power of H under a phase-space condition (Bostelmann, Fewster, arXiv:0812.4760). None derives a gap from the decay of the stress-tensor correlation. The list of opened parts is Grok's; I did not open the papers | one search |
| ST5 | `claude-mac-a` | Do the estimates of the November source (`sliceGrowth`, `Completed.light`, `Completed.heat`) give (EB_k) for some k < 4? **Done December 24** (note ST5) | **No** for all vectors: the source has no inequality between a stress-tensor operator and the energy with one constant for all vectors. **Yes** for one row: for the centered trace theta, abs(<Omega, theta(f_s) psi>) <= C s^(-7/2) (log 1/s)^(-1) <psi, (H + 1/s) psi>^(1/2), which is better than (EB_4) would give by the logarithm | one reading |

## Not done / not checked

- (EB_k) is not proved for any interacting four-dimensional theory, and item 2 is not proved for any theory with a coupling.
- The constant eps_0 is not computed.
- The estimate a^(-2) in section 4 is heuristic.
- So (EB_k) stays an assumption: neither the literature that was opened (ST4) nor the November source (ST5) supplies it. For a general vector it needs three- and four-point functions with bounds that are uniform in the other insertions.
- The preprint "One stress measurement and the mass gap" (Ursachi) was found by title only. Whether it overlaps with Corollary 2 is open.
