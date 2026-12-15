# YM-R489a. Enlarging the mesoscopic response window with patch entropy

For the smooth localized source of R489 assume R487 and
R487b. If \(\ell/\log\beta\to\infty\), then (20) holds
under the weaker condition \(\ell^{d/2+2}/\sqrt\beta\to0\).
This permits \(\ell=\beta^\alpha\) with
\(0<\alpha<1/(d+4)\), in particular \(\alpha<1/8\)
in dimension four. The classical contribution is
subtracted exactly as in (20).

## Localize the derivatives

Let \(m=O(\ell^d)\) count the coarse edges in a ball
containing the source. The first two stationary responses
have bounded link sup norm and an \(\ell^1\) tail outside
distance \(R\) of that ball bounded by \(Cm e^{-cR}\).
Use the uniform exponentially decaying inverse in R483b
on the differentiated stationary equations. The order-two
source is a sum of local products of the first responses,
whose sup norm and summed envelope give the same tail.
The differentiated plaquette Hessians and cubic Taylor
bounds inherit these envelopes.

Take \(R=C_0\log\beta\) with \(C_0\) sufficiently large.
Truncate the quadratic derivative \(\phi=\beta Q_s'\)
to links in this enlarged patch, keeping every color.
The patch size is \(M=O(\ell^d)\), and the \(L^2\)
error of the discarded part is \(O(m e^{-cR})\) in
both laws by their uniform fourth moments. The matrix
of the remaining scaled-coordinate quadratic \(\phi\)
has bounded norm. Its mean is zero in both laws
because a global color rotation changes the sign of
the source color and preserves both measures.
The marginal relative entropy from Wilson to Gaussian
is \(D_M\le CM/\beta\) by R487b.

## Variance comparison

Diagonalizing the whitened Gaussian quadratic gives
\(\Pr_\gamma(|\phi|>t)\le
 2\exp[-c\min(t^2/M,t)]\). The centered normal-square
factors give a log moment generating function at most
\(CMs^2\) for small fixed \(|s|\), since all its
eigenvalues are bounded. In the Wilson law (18) gives
\(\Pr_\nu(|\phi|>t)\le \exp(CM-ct)\), because
\(|\phi|\le C\sum_{e\ {\rm in\ patch}}|X_e|^2\).
With a sufficiently large fixed \(A\), the second
moments restricted to \(|\phi|>AM\) are at most
\(CM^2 e^{-c'M}\) in both laws.

For the Gaussian, \(f=\min(|\phi|,AM)^2/M\) has a
bounded exponential moment of fixed positive order.
Apply the Gaussian tail bound at \(\sqrt{Mu}\) for
\(u\le A^2 M\) to bound \(\Pr(f>u)\) by \(Ce^{-c_Au}\).
The centered log moment generating function of \(f\)
is therefore bounded by \(Cs^2\) near zero for both
signs. Using the variational entropy bound at
\(|s|\) of order \(\sqrt{D_M}\), and restoring the
discarded terms, gives
\[
 |\mathbb E_\nu\phi^2-\mathbb E_\gamma\phi^2|
      \le C M\sqrt{M/\beta}+CM^2e^{-c'M}.
\]
In particular \(\phi\) has \(L^2\) norm \(O(\sqrt M)\)
in both laws when \(M/\beta\to0\).

The scaled cubic remainder \(\beta(H_s'-Q_s')\) is
\(O(m/\sqrt\beta)\) in Wilson \(L^2\) by weighted
Minkowski and the uniform sixth moments. Its contribution
to the variance is at most \(C M^{3/2}/\sqrt\beta\)
when \(M/\beta\to0\). The exponentially localized
quadratic tail is negligible at this scale by the choice
of \(R\). For the expectation of the scaled second
derivative, R487b and Hellinger Cauchy--Schwarz give
\(O(\beta^{-1/2})\) discrepancy for each two-link
quadratic entry before its coefficient. Summation and
the cubic estimate contribute \(O(m/\sqrt\beta)\).

The exact expectation-minus-variance formula at zero
therefore bounds the whole source centered Hessian error
by \(O(\ell^{3d/2}/\sqrt\beta)\), plus the negligible
exponential term in \(M\). With the R489 normalization
\(\ell^{d-2}\) this proves the stated condition.
The estimate controls one growing patch. Estimating the
error kernel uniformly in momentum would require
summability in source separation.
