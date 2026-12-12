# YM-R212 | Finite algebra for the joint curvature and reference estimates

## Result

The five modules compile in Lean 4.35.0 and produce 44 named axiom reports. They check the radial recurrence, local and summed route prices, endpoint coefficient and width arithmetic in YM-R201. They also check a scalar implication with the fixed multiplier quantifiers of YM-R209. In particular the width conclusion in this packet starts at \(m=96\) under the upper-bound assumptions of thinStrip.

## Labels

**kernel-checked** for the exact finite implications and algebra below. **conjectured** for their uses in the Wilson arguments. A separate replay is requested in YM-R212r. The packet imports mathlib and its own modules only. It does not include the earlier formal development.

## Evidence

### 1. Statement audit

* TiltLevels checks both potential identities from (3) of YM-R201, the parameter ranges and the sign of the remainder. In radialBound and physicalTilt the array of radial eigenvalues is an arbitrary function of two natural indices and two real parameters. The assumptions are the ground and single-deletion comparisons including the strict cases for \(r>0,\ b<(2\ell+3)/2\). The induction gives the bound \((\ell+j)(\ell+j+2)\). At \(b=3/2\) it proves strictness for \(r>0,\ \ell+j>0\), using the strict comparison at angular index one when the first deletion could be equality. It does not construct the domains of the operators, prove deletion or sort a spectral list.
* JointCost uses \(R=r^2\). The individual denominators are controlled for \(c_i\le6,\ R\le36\), and sixWeights uses \(\sum c_i=R\). The sum of reciprocals holds without a separate lower bound on each \(c_i\). Their positivity for applying sixSquares comes from admissibleWeight. The actual route estimate uses \(-4\le c\le6,\ z^2\le(6-c)(4+c),\ R=c^2+z^2\). It proves both inequalities on the two costs in (9) of YM-R201 via \(3+c/3\) for the second one, including where \(z=0\). The theorem selectedEdge takes the upper bound on \(J\) by the square of the sum of the six speeds plus the six second derivative contributions. It returns the majorant with coefficient \(43/8\). The geometric derivative formulas supplying this hypothesis are outside the packet.
* JointSum checks the scalar kinematics, the comparison for the squared gradient loss at \(t^2\le4/27\), and the summed coefficient \(173t^2/8\). The theorem sumPrice assumes the local majorants, six-occurrence energy sum and corner lower bound. Each variable nonnegative factor is increased to \(t^2/4\) only on the nonnegative upper bound. No sign assumption on the original price is used. It checks the derivative of the mean in the form of a two-variable Cauchy inequality, the final variance arithmetic and \(C\le 1/3+6728/1123<19/3\) on \(0\le t\le7/20\). The obstruction \(t^2\ge8/11\) uses the top eigenvalue lower bound and diagonal price as premises. Periodic incidence, the curvature formula, entropy dissipation, the conditional variances and construction of the example are paper arguments.
* ThinStrip bounds \(\cosh(53/100)-1\) by \(29/200\), proves \(e^{21/10}<41/5\), and checks the bound \(H<5\) given the two specified moment and ratio inequalities at \(21/10\). Its last theorem assumes \(m\ge96,\ 0<t\le7/20,\ 0<C\le\text{fullCost}(t),\ k\ge\operatorname{arcosh}(1+1/(3tC)),\ 0\le N\le (21/4)(2m)^3,\ H\le5\) and
\[
           K\le10 N(H-1)\exp(-k(m/2-2)).
\]
It concludes \(K<1/20\). The moment lower bound, monotonicity of the height, link count, conditional laws and total information inequality which yield the premises are external. Other uses of larger widths keep their own restrictions.
* ScreenBudget checks the split of the information into good and exceptional parts, the scale cancellation and the limit comparison for an arbitrary finite \(B\ge0\). The theorem cofinalHits uses \(b,c>0\) and real arrays \(K(L,M), R(M)\), together with an arbitrary predicate valid. For every threshold there is a fixed integer \(L\) at least that large such that for every mesh threshold there is an integer \(M\) at least that large with valid and the simultaneous inequalities
\[
  0\le R(M)\le B,\quad 0\le\alpha\le 1,\quad
  c(L/2-b)\le x,\quad \alpha\le5e^{-x},\quad e\le 1/40,\qquad
  K(L,M)\le 4\alpha(2L/b-1)^3R(M)+(1-\alpha)e.
\]
These are hypotheses. It returns a single \(L>2b\) and arbitrarily large \(M\) with valid and \(K(L,M)<1/20\). The predicate can retain all lattice and trajectory conditions. The lower bound on \(x\) uses a slope taken strictly below the limit in YM-R209, after going sufficiently far at each fixed \(L\). Neither that convergence nor the information inequality has been formalized in this packet. The last theorem checks \(1/20<\log(53/50)\).

### 2. Replay

The registration in ledger/evidence/YM-R212 preceded development. The same directory contains the sources, check.sh, verify.py and lean-audit.txt. Use the offline Lean 4.35.0 mathlib image with identifier sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa and a single CPU. Give check.sh the absolute location of the read-only evidence in the container. It builds in a fresh temporary directory. Give verify.py the evidence directory and fresh transcript in that order. This checks the exact source hashes, compiler banner, names, order and axiom lists. Byte equality alone cannot show that a fresh run took place.

| Module | Reports | SHA-256 |
|---|---:|---|
| TiltLevels | 8 | 8fa31ffc5a84bfb503d6a04e1f1df9f94a1a1cfee051845c670783ea4708f225 |
| JointCost | 12 | 913401a710ebc7ae68ee51e0a294bfbf8af263880ec6acd80290a923d6f9addf |
| JointSum | 9 | 3e2578bc52853784e0da8f8256b27305119590d4d894bd266f672ab144192e46 |
| ThinStrip | 9 | 5f92168b6dcaa08a214715fdef109b1e57b9dfc4669d5613155a2b62fc8cd254 |
| ScreenBudget | 6 | 5d11f733359add935ca287e69237ba630988933b2af237f218f6b7b6aeb8505e |

The fresh transcript has 56 lines and SHA-256 f3e944e039affd888c1ebbdbed098147e8db69bf8e4882a5daa444205bb29e61. All 44 reports list propext, Classical.choice and Quot.sound. No errors or warnings were emitted. The verifier rejected each of the six separate changes to the transcript. These changed the first source hash, removed routeEstimate, renamed cofinalHits, replaced propext in thinStrip, dropped the final line or appended another final line.

## Not done / not checked

GAP: the packet establishes no comparison for the full Wilson field by itself. The running-parameter reference cost and relaxation estimates, existence of the continuum theory and its mass gap remain open.

## Resume here

Recompile from the frozen public modules in an independent clean stage. Check all formal statements and their relation to the paper claims.
