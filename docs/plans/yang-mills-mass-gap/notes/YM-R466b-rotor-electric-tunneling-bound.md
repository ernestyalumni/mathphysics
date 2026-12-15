# YM-R466b. Weak-coupling electric splittings at fixed spatial mesh

Fix the periodic spatial rectangle and untwisted SU(2)
Hamiltonian of R466. Denote the lowest eigenvalue in an electric
center sector e by \(E_e(u)\). Positivity improvement makes
the full ground state simple and neutral. The finite-volume
harmonic localization of R464 gives constants c,C>0 for which
\[
 0<E_e(u)-E_0(u)\le C\exp(-c u^{1/4}),\qquad e\ne0,       \tag{1}
\]
for sufficiently large u on this rectangle. This is an upper
bound on the splitting. It gives no tunneling prefactor.
The exponential weak-coupling scale is classical in the
finite-volume physics. See Koller and van Baal, *QCD on a
Torus and Electric Flux Energies from Tunneling*, Ann. Phys.
174 (1987), 299–371. The present route uses a support-restricted
harmonic bound on the regulated rotor.

Let \(G_h=-h^2\Delta/2+V\), \(h=u^{-1/2}\), and
\(\varphi_h\) its normalized neutral ground state. Its ground
energy is \(he_*+o(h)\). By the R464 oscillator comparison
there are disjoint center-related gauge-invariant neighborhoods
of the eight central flat orbits such that any function supported
outside their union has form energy at least
\(h(e_*+\delta)\) times its squared norm for small h.
This uses a finite IMS cover of supported functions and the
strict harmonic minimum at the central holonomies.

Choose a smooth, gauge- and center-invariant real F that
vanishes on slightly larger neighborhoods and is bounded below
by a positive constant on a disjoint family of cutoff collars
around those neighborhoods. Choose
\(\sup|\nabla F|^2/2<\delta/4\).
Use a fixed IMS partition into the region where F is zero and
the exterior region with harmonic margin. Its exterior factor
is one on the support of the gradient of F. For
\(w=e^{F/\sqrt h}\varphi_h\), the weighted eigenfunction
identity gives
\[
 q_h[w]-E(G_h)\|w\|^2
       =\tfrac h2\int|\nabla F|^2|w|^2 .
\]
The exterior term on the left gains a positive multiple of
\(h\|w_{\rm out}\|^2\), and the interior cost is bounded by
Ch because F vanishes there. The O(h²) IMS cost is absorbed.
It follows that the ground state has exponentially small mass
on the collars, with a bound of the form
\(C e^{-2c/\sqrt h}\). The localization rate is set by a
barrier of order h in the harmonic energy. The classical
potential can vanish between the wells.

Take one cutoff \(\chi_s\) in each center-related neighborhood,
equal to one on its inner component and varying only on its
collar. For electric character e set
\(\chi_e=\sum_s(-1)^{e\cdot s}\chi_s\).
Then \(\chi_e\varphi_h\) lies in sector e, with squared norm
tending to one. The cutoff eigenfunction identity is
\[
 q_h[\chi_e\varphi_h]-E(G_h)\|\chi_e\varphi_h\|^2
   = \tfrac{h^2}{2}\int |\nabla\chi_e|^2 |\varphi_h|^2
      \le C h^2 e^{-2c/\sqrt h}.
\]
Multiply by u and use min-max to prove the upper bound in (1).
The strict lower inequality follows from the neutral ground
state being simple. All constants depend on the fixed spatial
rectangle.

As an immediate full-trace consequence, for a rotor inverse
time B with \(B e^{-c u^{1/4}}\to0\), the ordinary
vacuum-normalized trace is at least \(8-o(1)\).
Its purity at B is at most the largest normalized weight,
and hence at most \(1/8+o(1)\). This contrasts two different
regulated questions directly: a neutral excitation scale as
in R466 and the full trace including all electric sectors.
The upper purity bound does not itself need the R466 refined
quartic comparison. The two claims use fixed spatial extent;
whether this phenomenon survives any joint physical
scale and lattice limit needs new quantitative bounds.
