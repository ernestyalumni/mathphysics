# YM-R461. Local Wilson seam bridge with a conditional link integral

For a fixed partial 01 center seam, compare two adjacent stages
that differ on a set J of plaquettes. Put the coupling of those
plaquettes at zero in a common Wilson ensemble and call its measure
`P_drop`. If the other signed plaquettes are held fixed, then
\[
 Z_-/Z_+=E_{\rm drop}F_-/E_{\rm drop}F_+,\qquad
 F_\pm=\exp(\pm\beta\sum_{P\in J}\tau(U_P)).
\]
This is the finite positive splice already used in staged center
calculations. See de Forcrand, D'Elia and Pepe, Phys. Rev. Lett. 86
(2001), 1438–1441, arXiv:hep-lat/0007034, and the staged comparison
in R83j. Here the objective is to measure the effect of conditioning
on a native finite sample after the global active bridge of R453
showed zero overlap on one sampled box.

For every changed face take its direction-zero link at the face
start as a marked link. A checkerboard-separated set of transverse
face starts has no two marked links in one plaquette. Given all
unmarked links, the marked links have independent Wilson conditional
densities with staples A_P. Write the face half trace as
\(\tau(U_P)=\tau(U_{\ell(P)}B_P)\), where B_P is its ordered
three-link detour. With Q(x)=2 I_1(x)/x and Q(0)=1, the conditioned
weights are exactly
\[
 \widehat F_\pm =
   \prod_{P\in J}\frac{Q(\beta\,|A_P\pm B_P|)}
                         {Q(\beta\,|A_P|)}.
\]
The factorization follows from the actual plaquette incidences.
It fails when the selected direction-zero links share a Wilson
plaquette. This is an SU(2) multi-hit link integration; Parisi,
Petronzio and Rapuano, Phys. Lett. B 128 (1983), 418–420, is cited
for the general variance-reduction setting. The use of a common
conditional bridge for a swap appears in R15.

Both expected weights agree with the raw ones. Furthermore
\(E(F_-/\mu_- - F_+/\mu_+\mid\mathcal F) =
\widehat F_-/\mu_- -\widehat F_+/\mu_+\), where
\(\mu_\pm=E F_\pm>0\). Therefore the single-draw influence
variance for the log ratio cannot increase. This is an exact
one-draw inequality. Integrated Markov autocorrelation and
computational cost also matter. The registered pilot will compare
two definitions on matched fields, with independent readers,
and quantify the variance effect on the sampled chains. It does
not infer a total seam ratio or provide uncertainties for a
continuum seed.
