# YM-CMV6b. Joint marginal TV comparison transfers the bisection defect

Let \(P,Q\) be arbitrary probability laws of \((H,A,B)\)
on standard measurable spaces with regular conditional laws,
where \(H,A,B\) are precisely the retained conditional
information and the two exclusive hidden coordinate regions
of CMV6a (1). The averaged conditional TV defect is
\[
   \eta(P)=\mathbb E_{P_{H,A}}
      {\rm TV}(P_{B\mid H,A},P_{B\mid H})
      ={\rm TV}(P_{HAB},P_{HA}P_{B\mid H}) .
\]
All TVs use supremum over events convention. For
\(d={\rm TV}(P_{HAB},Q_{HAB})\), one has
\[
                         |\eta(P)-\eta(Q)|\le4d.                 \tag{1}
\]
Indeed,
\[
 \begin{split}
 {\rm TV}(P_{HA}P_{B\mid H},Q_{HA}Q_{B\mid H})
 &\le {\rm TV}(P_{HA},Q_{HA})
     +\mathbb E_{Q_H}{\rm TV}(P_{B\mid H},Q_{B\mid H})\\
 &\le {\rm TV}(P_{HA},Q_{HA})
      +{\rm TV}(P_{HB},Q_{HB})+{\rm TV}(P_H,Q_H)\le3d .
 \end{split}
\]
For the second inequality compare \(Q_HP_{B\mid H}\) to
\(Q_HQ_{B\mid H}=Q_{HB}\) through \(P_HP_{B\mid H}=P_{HB}\);
using the same conditional kernel when changing \(H\)'s law
costs no more than its marginal TV. The conditional versions
on null sets can be arbitrary; the bound tolerates the mass
of such sets. Equation (1) follows by two triangle inequalities.
The disintegration equality for \(\eta\) follows directly by
integrating the conditional total variation with respect to
the common \(P_{HA}\) marginal.

In a comparison on a finite hidden-observed window, one
may set \(P\) to the ordinary actual joint marginal and
\(Q\) to a trial law, then take \(H=(Y_{\mathrm{obs}},
Z_{\Lambda\setminus R})\) and the two disjoint complementary
hidden pieces for each CMV6a split. The joint-window TV
upper bound \(d\) controls every resulting marginal by data
processing, so a trial estimate \(\eta(Q)\le\delta_{\rm trial}\)
gives the actual averaged conditional TV
\(\eta(P)\le\delta_{\rm trial}+4d\).
No comparison of normalizing integrals at atypical pins,
or conditional likelihood ratio at a fixed observation,
is needed for this transfer. It is essential that the
approximated joint law retain all variables in \(H,A,B\),
not only the output field or the two disjoint pieces.
If \(d\) and the trial's conditional dependence decay
superpolynomially in the mesh, so does the conditional
TV defect in the exact finite-window posterior bisection.

This elementary comparison supplements CMV6a at 3f165a626.
The trial-law existence, local native conditional mixing and
quantitative joint-window approximation remain separate
physical inputs. Same-family paper argument for review.
