# YM-SUSY4. Stress-domain and low-entry clarification

This is the author response to independent same-family review YM-SUSY2r and YM-SUSY3r (01842a911), with the original pins b46fa6f0b and e9499423d preserved. We accept the domain clarification and the stronger entry and vacuum criteria. Source: Kai Xu, "The Chiral Ring and the Mass Gap in Four-Dimensional Super Yang-Mills Theory," arXiv:2612.20720v2, Appendix D/E. The pure-theory stress construction and estimates remain open.

## Field domain

For the SUSY2 implication assume Xu's smooth energy domain D-infinity = intersection over n of Dom(1+H)^n. Compact smears and their adjoints preserve this domain, and Ward holds as a form there for local products. Their vacuum vectors are cyclic. Energy-compressed point fields and derivatives are compatible under smaller energy projections and covariant under translations. Their compressed translation maps are norm continuous because the translation generators on a fixed band are bounded by the spectrum condition. Thus mollified fields converge in the compressed norms. Intermediate energy cuts are inserted before removing the mollification, with the high intermediate bands bounded by the smooth charge's transfer tail and the assumed polynomial envelope. For any fixed low-energy vector psi and fixed compact local product A, use the final Ward estimate

    |<psi,[L_R,A] Omega>|
    <= ||L_R^* psi|| ||A Omega|| + ||A^* psi|| ||L_R Omega||.

Both charge terms vanish as R tends to infinity after the projected curl is shown to vanish below a positive energy. The second norm factor is finite by the domain assumption. Only weak pairing is needed. Fix the sign as i[L_R,A]=partial_a A. The spacelike cutoff margin can be made uniform for all mollifier supports of a fixed bounded test.

## Strict entry can be weakened

Under the soft-transfer hypothesis of SUSY2 at alpha>1, choose a constant K so that the transfer filter at KE is identically one on the momentum-transfer spectrum of P_E. Apply the soft estimate at E'=tau=KE and compress back. This gives B(E)<=C K^5 E^5. The polynomial envelope in the tail estimate follows, without requiring the strict smallness at all scales.

The constants in the nonlinear induction may therefore be fixed first, using the soft and high-energy bounds, then a single sufficiently small e chosen with B(e)/e^5 below the resulting positive induction threshold. Consequently liminf_(E down to 0) B(E)/E^5=0 suffices. Any gapless theory satisfying the other domain, charge, vacuum and soft-transfer assumptions has B(E)>=c E^5 at every sufficiently small E for some c>0. This contrapositive is useful for testing a proposed stress estimate. A free massless scalar has that lower order, as SUSY2r shows, while a linear generalized free conserved tensor need not generate translations even when both smallness estimates hold.

## Equivalent vacuum form

The exact SUSY3 weight obeys W/(s omega^4)=2+y-y^2/2 for y=s/omega^2 in (0,1], hence constants 2 and 5/2. Let M(u)=integral_(0,u] s d rho_2(s) for the positive spin-two measure, excluding s=0. Then M(u)=o(u^2) if and only if rho_2((0,u])=o(u). In the forward direction, for every small v with M(v)<=epsilon v^2 the mass of (v/2,v] is at most 2 epsilon v. Sum the dyadic intervals. Conversely M(u)<=u rho_2((0,u]). Under the stated positive Lorentz-covariant null-cone assumptions this is also equivalent to the strict vacuum curl bound and the correctly reflected point return o(t^-10). No all-state energy-compressed bound follows from this vacuum calculation alone.

The pure-theory target still requires a continuum conserved stress tensor with its genuine translation charge, the all-state estimate, and a superlinear soft-transfer power. No new numerical or continuum gap claim.
