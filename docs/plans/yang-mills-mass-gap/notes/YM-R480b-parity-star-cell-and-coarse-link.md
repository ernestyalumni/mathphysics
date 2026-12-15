# YM-R480b. Exact cell stiffness and a two-link coarse quadratic test

One coordinate-parity star elimination has two distinct
low-momentum interpretations. The finite period-cell coefficient
at a prescribed constant curvature is exact for every coupling.
A quadratic minimization at fixed straight two-link coarse
observations retains the same first large-\(\beta\) correction.
Both statements reference the single R480 star step.

## Exact constant-curvature periodic cell problem

Impose a constant oriented plaquette two-form \(F\) and allow
arbitrary periodic retained edge correctors \(a\) in a
period-two cell. Evaluate the eliminated Hessian at \(F+d_1a\).
An arbitrary extension of \(a\) to eliminated edges gives
the same value because a change of such an edge is a graph
gradient on its own star. This cell problem is a quadratic
response to imposed curvature, not the curl of a periodic
potential at momentum zero.

A constant \(F\) lies in sector \(C\) at every star.
Let \(m_{ab}\) be the zero-one mask of the plaquettes of
orientation \(ab\) touched by an eliminated star. It equals
one when the transverse coordinates are all even. In particular
it is independent of coordinates \(a,b\). The exact cross
term against a periodic corrector, up to the common factor
two, is
\[
  \beta\langle F,d_1a\rangle+
          (\lambda_C-\beta)\langle mF,d_1a\rangle .
\]
Both terms vanish by periodic summation by parts:
\(d_1^*F=0\) and \(d_1^*(mF)=0\), using the mask's
independence in each plaquette direction. The remaining
pure corrector quadratic is nonnegative by R479.
Therefore \(a=0\) minimizes the cell energy exactly and
the value per fine volume is
\[
          [(1-2^{2-d})\beta+2^{2-d}\lambda_C]\|F\|^2.
\]
This is an exact variational cell stiffness with prescribed
flux. R480's normalized low-momentum periodic plane-wave
test tends to it. No comparison to a particular finite Bloch
band is required.

## Straight two-link observations

Take the retained coarse grid with all coordinates odd.
Its straight two-link paths do not meet an eliminated
all-even vertex for \(d\ge2\). Work at coarse momentum \(2k\)
near zero, with fine aliases \(\ell=k+\pi m\) indexed by
\(m\in\{0,1\}^d\). Fix the coarse link observation in the
transverse subspace, so gauge gradients are quotiented out.
In midpoint link coordinates the low fine mode supplies the
diagonal map \(2\cos(k_a/2)\) from fine to coarse link
amplitudes, followed by the coarse transverse projection.
Call its restriction \(D_k\). The map sends the fine
longitudinal vector \(2\sin(k_a/2)\) to the coarse
longitudinal vector \(2\sin k_a\). On the transverse
quotients it is invertible at small nonzero \(k\), with
\(\|D_k^{-1}v\|^2=(1/4+O(|k|^2))\|v\|^2\).
The other aliases contribute bounded linear maps \(B_m\).
Their explicit midpoint signs depend on the odd-grid
origin, and their norms are at most two.

Use the bare classical fine Hessian at unit stiffness.
In each fine transverse quotient its diagonal multiplier
is \(|2\sin(\ell/2)|^2\). With the coarse amplitude \(v\)
fixed, write the low mode as
\(D_k^{-1}(v-\sum_{m\ne0} B_m u_m)\).
The high-alias multipliers are uniformly bounded below
away from zero. The stationarity equations in those
variables give \(u_m=O_d(|k|^2\|v\|)\) at the classical
minimum. This follows by differentiating the eliminated
low quadratic, whose multiplier is \(O(|k|^2)\), and
inverting the uniformly coercive high block.
The low mode then equals \(D_k^{-1}v+O(|k|^2\|v\|)\).


## Relative Schur perturbation bound

Represent the decimated quadratic minimization over all fine
links by its classical quadratic plus the R480 correction
on retained connectors. The correction is independent of
the eliminated star gradients. It is bounded relative to the
unit-stiffness fine curl quadratic, since each cycle
projection is orthogonal and each channel correction is
bounded. Write the rescaled problem as \(Q_0+\eta E\)
with \(\eta=\beta^{-1}\), and incorporate the
\(O(\beta^{-1})\) channel corrections into \(E\).
On the physical quotient let \(u_0\) minimize \(Q_0\)
subject to the coarse observation. The minimizing change
satisfies
\[
 \|u_\eta-u_0\|_{Q_0}
       \le \frac{C|\eta|}{1-C|\eta|}\|u_0\|_{Q_0}
\]
by the normal equations on the constraint kernel.
Therefore the rescaled minimum is
\(Q_0(u_0)+\eta E(u_0)+O(\eta^2 Q_0(u_0))\), uniformly
in small nonzero \(k\). This argument does not require a
gap independent of \(k\) in the full fine stiffness.

The high-alias part of the classical minimizer has curl
of order \(|k|^2\|v\|\), so the bounded curl correction
can be evaluated at its low mode to relative error
\(O(|k|)\). Apply R480 there. In dimension four the
fine-volume low-mode curl norm squared is
\((|k|^2/4+O(|k|^4))\|v\|^2\). The coarse cell density is
\(1/16\), and the coarse curl norm squared is
\((4|k|^2+O(|k|^4))\|v\|^2\). Thus the \(-71/576\)
one-star shift has the same normalization in the
two-link coarse observation. This is the first
correction from one partial integration, defined after
quadratic relaxation of retained aliases.

The full nonlinear integration of the remaining links
also has a fluctuation determinant. That determinant
is outside this quadratic minimization and can
contribute to the final order-one coupling shift.
The exact cell calculation was supplied by an
independent Codex review of R480. The two-link
observation result is a separate conditional author
calculation awaiting review. No iterated running
coupling or continuum statement follows.
