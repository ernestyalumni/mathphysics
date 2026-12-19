# YM-SUSY1. Xu arXiv:2612.20720v2 and a conditional stress-tensor route for pure Yang–Mills

Source: Kai Xu, *The Chiral Ring and the Mass Gap in Four-Dimensional
Super Yang-Mills Theory*, arXiv:2612.20720v2, revised December 17, 2026,
38 pages, https://arxiv.org/abs/2612.20720v2. Reading of the abstract,
Sections 1–2, 4–5, 7–8 and Appendices C–E. This is a scope review
and a proposed research direction, not a line-by-line proof audit.

## What the preprint claims

The object is four-dimensional \(\mathcal N=1\) pure super Yang–Mills,
including an adjoint gluino. Equation (1.3) excludes positive energy
below a positive threshold in a selected supersymmetric vacuum sector,
including its fermionic states. The continuum existence construction
is a separate work in preparation. Section 8 explicitly requires a
nontrivial continuum sector with spectrum condition, energy bounds,
local currents and Ward identities, the local operator identities in
Section 4, and the short-distance matching/remainder hypotheses of the
appendices. It cites the November OpenAI pure Yang–Mills construction
as methodological background (reference 7), without supplying a
continuum construction for the gluino. The draft acknowledges
GPT-6.3 assistance in developing the argument and drafting its text.

The decisive chiral input is stronger than a numerical gluino
condensate or vacuum factorization. The simultaneous local finite
part of the separated product of \(h\) insertions of \(S\) satisfies
\(\Phi_0-\xi=qY\), \(\xi\ne0\), for the same supercharge used in
the differential relations (4.3)–(4.6). Splitting the product isolates
a single-supercurrent contribution with coefficient \(hv^{h-1}\),
\(v=\langle S\rangle\). The small-energy charge estimate in (3.2),
locality, Lorentz boosts, and the stated short-distance hypotheses
are then used to control a projected derivative of the stress tensor.
Section 2 itself distinguishes operator relations from condensate
values, and from knowledge of a single spectral channel.

## What may transfer to the pure theory

A useful subsection to isolate is the final translation bootstrap
(Section 7, Appendix E), independently of the chiral derivation.
For a symmetric conserved stress tensor \(T_{\mu\nu}\), consider
\(D=\Pi\partial T\), where \(\Pi\) takes the trace-free part
antisymmetric in the first two tensor indices and removes the
three-form part. In the super theory D also contains a dual-current
curl. For the pure theory, omit this additional current term.

The compact tensor test of Appendix E.1 is already in the range
of \(\Pi\). Consequently, pairing it against \(\Pi\partial T\)
and integrating by parts gives the term with
\(\partial_\gamma w_\beta T^{\beta\gamma}\) without requiring
vanishing trace of \(T\). The rest of that construction invokes
conservation, microcausality and the ordinary stress-tensor
translation Ward identity. This suggests a pure-theory
conditional translation generator from a projected derivative,
provided the requisite local stress tensor and domain properties
have been constructed. A full independent review must verify
the support/boundary argument and the normalization; this
observation does not assert an existing stress tensor on the
November lattice reconstruction.

A possible sufficient input to this conditional route is
\[
 B(E)=\max_I\|P_E D_I P_E\|=o(E^5),\qquad
 \|(D_I)_{\le \tau}\|_E\ \le C E^{7/2}\tau^{3/2}
 \quad (0<\tau\le E\ll1),
\]
with appropriate uniform polynomial energy bounds for off-band
states and the derivative/commutator tests of Appendix E.
The scaling and transfer shell are essential. Section 7 and E.2
combine division away from zero transfer, small-transfer control
and a local translation commutator to obtain a superlinear
iteration of normalized matrix-element bounds. The energy interval
shrinks by a summable amount. If the hypotheses were paid in our
pure theory and the iteration passed an independent audit, the
translation argument could exclude an entire positive-energy
interval rather than only the support of one interpolating field.

Neither of the displayed estimates is currently supplied by
ordinary lattice Wilson positivity. In particular the small
measurement estimate (D.4) and the ensuing uniform vacuum-to-state
argument (D.3 subsection) use the odd supercharges, their
anticommutators and the \(\sqrt E\) charge bound. Ordinary
Reeh–Schlieder at a fixed scale alone does not give that uniform
statement. The initial little-o estimate also uses the chiral
descent. A scale-invariant massless control with a nonzero
dimension-five stress-curl field is a necessary sanity check:
dilation covariance permits a nonzero normalized \(E^{-5}B(E)\)
at arbitrarily small energy. Pure Yang–Mills would need a
genuinely stronger physical input.

## Recommended bounded review tasks

1. Independently reconstruct E.1 with \(J=0\) and a possibly
   nonzero stress-tensor trace. Check the tensor projection,
   integration by parts, spacelike cutoff and stress-tensor
   Ward identity for products of local smears. Establish the
   precise energy/domain assumptions.
2. Read D.2–D.4 and E.2 as a contrarian. Audit the transfer-shell
   estimates, discarded zero-transfer term, promotion from
   vacuum bounds and dyadic remainder estimates. Determine
   which assumptions are supersymmetric and which are general.
3. Test the conditional pure-theory bootstrap on massless
   scalar or Maxwell stress-tensor comparators, including
   their strict scaling obstruction. Investigate whether a
   native bounded-mark or conditional-variance estimate could
   provide the necessary low-energy operator bound, and
   record the exact missing implication rather than assuming it.

This is a secondary research lane alongside R552 and N35.
The preprint's main supersymmetric argument cannot presently
be imported into ordinary pure Yang–Mills. No proof of the
stated conditional theorem, no pure-theory mass gap and no
priority claim are recorded here.
