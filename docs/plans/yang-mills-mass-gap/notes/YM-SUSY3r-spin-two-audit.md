# YM-SUSY3r — Vacuum spectral criterion and a control without a translation charge

## Result

**REVIEW accept, conditional** for YM-SUSY3, with a positive Lorentz-covariant stress spectral measure, ordered component sum, normalized antisymmetrization and a correctly reflected positive continuum return. The exact coefficient satisfies
\[
 W/(s\omega^4)=2+y-y^2/2,\qquad y=s/\omega^2\in(0,1].
\]
The strict vacuum criterion is also equivalent to \(\rho_2((0,u])=o(u)\), including for singular positive measures. This gives no bound on general low-energy matrix elements. A local generalized free tensor below meets even the operator estimates but fails the translation Ward identity.

## Labels

**Reproduced** by paper derivation for the conditional equivalences. **Source-claims** for the spectral conventions in [Karateev, equations (3.49)–(3.53), (4.13) and (5.15)](https://arxiv.org/pdf/2012.08538) and the null-cone discussion in [Xu, Appendix D.1, equation (D.3)](https://arxiv.org/abs/2612.20720v2). **Conjectured** pending separate review for the additional measure reformulation and generalized free control.

## Evidence

Dependency to gather alongside this review — `notes/YM-SUSY3-stress-spin-two-vacuum.md`, identified by blob `e5f589ffec2be2cfdbd6ac011599db66e5424c2b`, SHA-256 `0f834afa4e626a1bf1b634a55508a9a01609fdd9675bc4a7ddc7244c0aa240c7`. The charge convention is the one in SUSY2r at `c07914a22`. Inspect the source from the repository root by

```sh
git cat-file blob e5f589ffec2be2cfdbd6ac011599db66e5424c2b | nl -ba
git cat-file blob e5f589ffec2be2cfdbd6ac011599db66e5424c2b | sha256sum
```

**Independent contraction (lines 7–36).** The transverse scalar curl is entirely metric trace, and on transverse traceless tensors the hook removes nothing beyond antisymmetrization. Put \(a=K/s\) and \(M={\rm diag}(1,1,a)\) for the Euclidean Gram of the transverse basis. Write \(T=e Q e^t\), using all raised components. Uniform index lowering preserves the Euclidean squared sum. Expanding the two terms in the curl gives
\[
 \sum_I |D_I|^2=\tfrac12(K\|T\|_F^2-\|Tk\|_2^2)
\]
with Euclidean contractions here. The symmetric traceless projector gives
\[
 \sum_Q\|T\|_F^2=\tfrac12({\rm tr}\,M)^2+\tfrac16{\rm tr}(M^2),
 \qquad
 \sum_Q\|Tk\|_2^2=(K^2-s^2)s^{-1}(1+2a/3).
\]
For the second identity \(e^tk\) has only its third component, \(2p\omega/\sqrt{s}\). Hence the result before multiplication by \(s^2\) is \((3K+s+K^2/s)/2\). This yields the displayed ratio and sharp constants 2 and \(5/2\). Summing only one orientation of each antisymmetric pair would halve the answer.

**Null and zero momenta (line 15).** Assume a positive matrix-valued measure in the finite symmetric tensor representation and exact Lorentz covariance of the vacuum. The nonzero null orbit admits a covariant density relative to invariant cone measure by group smoothing as in Xu, source lines 1921–1939. Its positive range carries a unitary little-group action in the induced metric. Null rotations are unipotent, so they act trivially there. In a null frame \(k,n,e_1,e_2\), \(k\cdot n=1\), their generators fix \(k\), send \(n\) to \(e_i\), and send \(e_j\) to \(\delta_{ij}k\). Applying both to a general symmetric tensor leaves only \(kk\) and \(kn+nk-\sum_i e_i e_i=g\). Conservation excludes \(g\) and the curl kills \(kk\). Positivity excludes derivatives of a point mass at the origin, and the ordinary atom is killed by differentiation. Without these inputs restrict the conclusion to the timelike part.

**Measure and reflected return (lines 38–71).** Radial integration uses \(p^2dp/(4\pi^2\omega)\). The upper integral is \(O(E^2)\) before weighting. The band \(E/4\le p\le E/2\) gives a uniform lower multiple of \(E^2\) for \(s\le E^2/4\), and \(\omega\ge E/4\) there. Thus \(M(u)=\int_{(0,u]}s\,d\rho_2\) obeys
\[
 c E^6 M(E^2/4)\le V(E)\le C E^6 M(E^2).
\]
Using \(2E\) on the left handles endpoint atoms. If \(M(v)\le\epsilon v^2\) for all \(v\le u\), each interval \((v/2,v]\) has measure at most \(2\epsilon v\). Summing over \(v=2^{-j}u\) gives \(\rho_2((0,u])\le4\epsilon u\). The converse uses \(M(u)\le u\rho_2((0,u])\). This step needs positivity and excludes \(s=0\). A positive constant conformal spin-two density in four dimensions fails the strict test.

For a positive Laplace return, \(V(E)\le {\rm e}C_D(1/E)\). Conversely Tonelli gives \(C_D(t)=\int_0^\infty e^{-x} V(x/t)\,dx\). The small-energy region is bounded by \(\epsilon\,10!\,t^{-10}\) and polynomial growth makes the rest exponentially small. The reflection must implement the adjoint with time-index signs. A raw sum of Euclidean components without the reflected adjoint need not be positive. The equivalence refers only to \(D\Omega\), as in the first part of Xu (D.3).

**Gapless control.** Take a Hermitian generalized free symmetric tensor \(S\) with just the timelike spin-two measure \(d\rho_2=s\,ds\) in the convention of SUSY3. Its positive polarization representation defines the vacuum Fock space generated by the smears. Conservation and tracelessness hold. Locality follows because \(s^2\) clears the projector denominators, so at each mass the commutator is a polynomial differential operator on the Pauli–Jordan distribution; integration against \(s\,ds\) converges on Schwartz tests. The spectrum has positive energies arbitrarily near zero. Scaling gives \(V(E)=c E^{12}\), \(c>0\), hence a strict vacuum estimate without a gap.

Even the hook \(D=\Pi\partial S\) on the full Fock band obeys the strict and soft estimates. It is linear in creation and annihilation operators. For each component the one-particle kernel cut to momentum transfer \(O(\tau)\) has squared inverse-square-root energy weighted norm bounded by
\[
 C\int_0^{C\tau}\omega^{-1}dV(\omega)=O(\tau^{11}).
\]
Cauchy–Schwarz against \(H^{1/2}\) bounds the annihilation operator on the band by \(C\sqrt E\,\tau^{11/2}\), and adjunction gives the compressed creation bound. Taking the entire transfer band gives \(B(E)=O(E^6)\). For \(0<\tau\le E\le1\), \(\sqrt E\,\tau^{11/2}\le E^{7/2}\tau^{3/2}\). However a linear charge smeared from \(S\) has scalar commutator with a smeared \(S\), while the translated derivative is a nonconstant linear field. The Ward identity fails. This is a counterexample to inferring a gap from a conserved tensor and the estimates without identifying the translation generator.

## Not done / not checked

No all-state promotion from a vacuum estimate for a genuine stress tensor, no pure Yang–Mills identification, and no comparison of renormalized continuum fields with bare lattice returns. No numerical test. This review is independent within the same model family.

## Resume here

Keep the vacuum test, the all-state promotion, the transfer estimate and the translation charge identification as distinct obligations.
