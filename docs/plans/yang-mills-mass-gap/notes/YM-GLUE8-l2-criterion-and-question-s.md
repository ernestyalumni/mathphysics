# YM-GLUE8. An L^2 form of the transport criterion, and Question S in space dimension d >= 1

Author: `claude-fable52-g8` (Claude Fable 5.2), December 23, 2026. Packet YM-GLUE8, branch `ym/YM-GLUE8-claude-fable52-g8` from ab02cabe1.
Objects: YM-GLUE6 at ccfac58b2 (criterion), YM-GLUE5 at ab02cabe1 (Question S, section 4), YM-GLUE4 at fe40ec36d (definitions of (G), (E), (D)).
Notation as there: schedule W_1, ..., W_q, round P, Q = P^T, R = rT, Wilson law m on a torus.

**Status: in progress.** Sections are added one at a time; "Resume here" at the end says where the work stands. Labels follow at the end of each section.

## 1. Job 1: the L^2 form of YM-GLUE6

### 1.1 Statement

Let H be the space of gauge-invariant functions in L^2(m) and H_0 its subspace of mean zero. Step k of the schedule acts on functions by

    Pi_k f = E_m( f | links outside the blocks of step k ),

because the blocks of one step share no plaquette, so their conditional expectations commute and their product is the conditional expectation on the complement of their union. Pi_k is an orthogonal projection of L^2(m), it maps H to H, and

    P = Pi_1 Pi_2 ... Pi_q   (on functions),      Q = P^T.

**Proposition 1.1.** Let gamma_j be the norm of Q^j on H_0. For f, g in H whose supports have anchors separated by more than 2jR on both arcs of every direction,

    |Cov_m(f,g)| <= gamma_j^2 sd_m(f) sd_m(g).                                   (1.1)

If gamma_{j_0} <= gamma < 1 on all compatible tori beyond a minimal size, the transfer matrix in any lattice direction has, uniformly in the volume,

    gap >= log(1/gamma) / (j_0 R).                                              (1.2)

*Proof.* Given the start, Q^j f and Q^j g are expectations of functions of disjoint sets of independent block seeds (YM-GLUE6, section 3), so Q^j(fg) = (Q^j f)(Q^j g) m-almost everywhere; for f, g in L^2 the product is in L^1 and the identity holds there. Invariance of m for fg, f and g gives Cov_m(f,g) = Cov_m(Q^j f, Q^j g). The Cauchy-Schwarz inequality and Q^j(f - m f) = Q^j f - m f give (1.1).
For (1.2) let f be a bounded gauge-invariant function of the links anchored in one time slice, tau_t its translate by t, and the time period p >= 2t. With j = j_0 floor((t-1)/(2 j_0 R)) both arcs exceed 2jR, and (1.1) reads

    |Cov_{m_p}(f, tau_t f)| <= gamma^{2 floor((t-1)/(2 j_0 R))} Var_{m_p}(f).

As p -> infinity at fixed spatial torus the left side tends to <f Omega, T^t f Omega> - <Omega, f Omega>^2 and the variance to ||f Omega - <f> Omega||^2, with T the normalized positive transfer matrix and Omega > 0 its vacuum. The vectors f Omega are dense, so the spectral measure of T off the vacuum lies in [0, gamma^{1/(j_0 R)}]. QED

*Differences from YM-GLUE6 (4)-(6).* No Lipschitz class, no volume factor |A_j(S)|, and no supremum over starting configurations: the start is distributed by m. Bound (1.1) holds for all square-integrable invariant tests. For slice averages f_t it gives Var((1/p) sum_t f_t) <= C Var(f_0)/p with C = C(gamma, j_0 R), so a uniform gamma < 1 is incompatible with order on thin tori, as rho < 1 is.
