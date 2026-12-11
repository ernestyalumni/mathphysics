# A measurable obstruction to reconstructing time boundaries from center signs alone

**Conjectured under the program's paper-proof standard.** Fix the native untwisted SU(2) Wilson law at finite positive coupling on a periodic \(n\times(2n)^3\) box, \(n\) even. Denote the opposite spatial-link configurations by \(X,Y\). On each slice choose one fundamental spatial Wilson line winding around each of the three periodic axes, based on fixed lines. The triple \(U=U(X)\) of signs of the three real normalized traces is valued in \(\{\pm1\}^3\); let \(V=U(Y)\). Zeroes have probability zero, since the finite-coupling law has a positive density with respect to link Haar measure and each line has an absolutely continuous trace distribution. Fixed spatial center cuts act transitively on the signs and leave the marginal law of each boundary invariant.

Let \(A=A(X)\), \(B=B(Y)\) be any gauge-invariant measurements also invariant under all three center cuts: vectors of contractible spatial plaquette readings, including gauge-covariant spatial smoothing, are examples. Then \(A\) and \(U\) are independent in the one-boundary marginal. Indeed the center cuts give the same probability for \(\{A\in E,U=u\}\) at all eight \(u\); summing over \(u\) gives the product law. The same holds for \(B,V\). No independence between the two boundaries is assumed.

Consider an arbitrary coarse joint reference \(q(u,v)\) lifted to the full boundaries using separate reconstruction laws \(K_X(dx\mid u),K_Y(dy\mid v)\) supported on the appropriate sign fibers. Among all such references the true coarse law \(p_{UV}\) and the true single-boundary conditional marginals minimize the forward relative entropy. Indeed subtracting the entropy for that choice from the entropy for any other choice leaves
\[
 D(p_{UV}\Vert q)+\mathbb E_U D(p_{X|U}\Vert K_X)
                    +\mathbb E_V D(p_{Y|V}\Vert K_Y)\ge0 .
\]
By the independence just established, the minimizing reference induces \(p_A p_B\) on \((A,B)\). Data processing therefore gives the uniform lower bound
\[
 D(p_{XY}\Vert qK_XK_Y)\ \ge\ D(p_{AB}\Vert p_Ap_B).
\]
This bound holds even for reconstructions that do not respect center symmetry: it was enough to test the minimizer. The class of coarse labels here is specific. A blocking map retaining center-neutral spatial information has a different comparison.

For any preselected test event \(H(A,B)\in\{0,1\}\), write \(v=p_{AB}(H=1)-p_Ap_B(H=1)\). A second data-processing step and Pinsker's inequality in nats give \(D(p_{AB}\Vert p_Ap_B)\ge2v^2\). For two independent equilibrium replicas with paired observations \((A_1,B_1),(A_2,B_2)\), the expectation of
\[
       [H(A_1,B_1)+H(A_2,B_2)-H(A_1,B_2)-H(A_2,B_1)]/2
\]
is exactly \(v\). Measurements within each replica are correlated; uncertainty must respect the chain pairs and autocorrelation. A certified lower bound on \(v>0\) yields a lower bound on the discarded entropy. Finite-sample error bars are statistical evidence only.

In YM-R124, the largest possible allowance in its swap-based sufficient criterion is \(B(d,0)=-\log\cos(h(d))\), \(h(d)=\arcsin\sqrt{(1-e^{-d})/2}\). It is approximately 0.00552469 at \(d=1/45\). A statistically significant excess of \(2v^2\) over that value would challenge this specific center-sign reconstruction on the measured box, even granting an ideal coarse purity. The entropy is an upper-bound route to \(\kappa\). A lower bound on the entropy is never by itself a lower bound on \(\kappa\), and a small measured \(v\) gives no upper bound on the entropy. The Yang–Mills seed requires its own estimate on the appropriate regulators.
