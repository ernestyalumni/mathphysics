# YM-R463b. Conditional two-sided magnetic area scale

Take even periodic spatial cubes of side L, at fixed nonzero
bare Wilson couplings in the small magnetic strong-electric
window. Let \(\kappa>0\) be the fundamental electric logarithmic
step cost in the original time direction. In addition to R463,
assume the following already stated regulated inputs, with
constants uniform in L.

- The untwisted vacuum-normalized thermal trace satisfies
  \(Z_0(p)/\lambda_0^p-1\le D L^3 e^{-\alpha p\kappa}\) for
  \(p\kappa\ge q_0\). This is the decay consequence needed from
  the band and connected pressure estimates in K7b. It follows
  when the first band has rank at most \(CL^3\), has normalized
  cost uniformly bounded below, and the K7b pressure error has
  its stated bound. In using \(\log(Z_0/\lambda_0^p)\) to get
  this tail, take p large enough that the logarithmic bound is
  at most one.
- The restored scalar in R455b satisfies its absolute
  magnetic Fourier bound. Its limit at large p on each fixed
  cube then bounds the magnetic energy difference above by
  \(C\kappa L^3\omega^{L^2}\), with \(0<\omega<1\).

Under these inputs there are constants \(A,c_1,c_2>0\)
independent of L such that every nonzero magnetic background obeys
\[
 \frac{c_1\kappa}{L^2}e^{-A L^2}
 \ \le\ \log(\lambda_0/\lambda_m)
 \ \le\ c_2\kappa L^3\omega^{L^2}.                         \tag{1}
\]
The constants in the lower bound may depend on the fixed bare
couplings. The estimates identify an exponential area scale
up to different constants in the exponent. A leading coefficient
and a controlled remainder of relative size less than one
uniformly in L are unnecessary for this consequence.

Indeed the rotated straight loop in R463 has k=ell=L. Each
erased plaquette contributes at most the largest fixed bare
coupling, and there are at most 4L such plaquettes. The loop
eigenvalue is \(r^L\) with \(r>0\) depending on the chosen
rotated temporal orientation. The one-link \(K_e\) is bounded
by the corresponding one-step trace, finite at that coupling.
There are only finitely many orientation choices. Therefore
the c of R463 is uniformly at least \(c_L=\tfrac14 e^{-A L^2}\)
for a fixed A. After one nonzero rotated insertion and
ordinary partition domination for the remaining partial
background, \(Z_m(p)/Z_0(p)\le1-2c_L\).

Choose the smallest positive integer p satisfying
\(p\kappa\ge q_0\) and \(D L^3 e^{-\alpha p\kappa}\le c_L\).
At the fixed couplings its size is at most \(C'L^2/\kappa\).
Use the top eigenvalue as a lower bound on \(Z_m(p)\) and the
untwisted tail as an upper bound on \(Z_0(p)/\lambda_0^p\):
\[
 (\lambda_m/\lambda_0)^p
  \le (1-2c_L)(1+c_L)\le1-c_L .
\]
This gives the lower half of (1). No control of individual
excited states in a twisted sector is needed for this step.

The result also distinguishes two orders in this regulated
window. At fixed L the raw ratio \(Z_m(p)/Z_0(p)\) tends to
zero as p grows. Along growing cubes with \(p\kappa\) of order
\(\log L\), the joint twist bound of R455b instead makes that
raw ratio tend to one. These are distinct changes of parameters.
Neither gives the ordinary first excitation gap after a
spatial continuum limit. The lower-bound budget uses the
largest bare couplings in the rotated slicing, so no uniform
Hamiltonian-step limit is claimed either.

The leading strong-coupling area term has classical antecedents
in Münster, Phys. Lett. B 95 (1980), 59–62, already discussed in
R456. Status: conditional consequence. It requires independent
reviews of R463, R455b and the thermal bound, and makes no
claim of priority for the area scaling.
