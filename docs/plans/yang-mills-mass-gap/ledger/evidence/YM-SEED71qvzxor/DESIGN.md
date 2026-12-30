# SEED71qvzxor resolvent count calibration

## Frozen design

Use the local standard-library Python interpreter, a single CPU process, a 120 second wall limit and 256 MiB address cap. No random sampling or lattice inputs. This is a directed arithmetic check of an exact spectral enclosure. It cannot test physical smallness or replace a proof.

Take an isolated unit vacuum. On the two-dimensional excited block put
\(D=\operatorname{diag}(1/2,0)\) and \(A=c(1,1)^T(1,1)\), where \(x=1-j/p\) and \(c=x(x-1/2)/(2x-1/2)\). Add M diagonal entries 1/2 to D. The vacuum belongs to A. Use \(p=128,512,2048,8192,\ j=3,4\) and \(M=32,2^p\). These sixteen instances share the same two-column data at each p,j across both values of M. The exact excited count is
\(S=x^p+(c/(2x))^p+M2^{-p}\) by the trace and determinant. Use all instances and report all failures.

## Decision rule and predictions

Use \(l=2\log_2 p\). Form G and H in the excited column by summing \(V^* D^a V\) and \((a+1)V^*D^aV\) respectively from a=0 through l−1 for \(V=\sqrt c(1,1)^T\). Upper-bound the tails by the corresponding geometric tails with coefficient \(2c\). Write \(v=H/(H+1-G)\). Use \(v_-^p\) as lower bound and
\((M+1)2^{-p}+[1/(2-v_+)]^p\) as upper bound. The latter uses \(\|D\|/(1-\|D\|)=1\). Require the whole exact reference interval to lie between these bounds, all denominators to have the stated sign, and \(2c+1/2>1\) so a direct additive norm estimate is inconclusive. Use exact rational bases and consecutive squarings rounded out to 160 binary places, including at the input. Print integer bounds in millionths rounded out.

For M=32, predict that j=4 certifies \(S<.030\) from the upper bound and j=3 certifies \(S>.040\) from the lower bound. The registered cutoff for j=3 is .040. For \(M=2^p\), require the reference S to exceed 1 and the upper gate to stay open in all eight cases. The j=4 retained data alone must still look favorable. Use the rigorous lower estimate \(K\ge2\log(1+S)-\log(1+S^2)\) for \(S<1\) and \(K\ge\log(1+S)\) always to interpret a .040 failure control. A missing summary or nonzero exit status fails the check. Archive stdout, stderr and return code. Any change requires new registration. Treat this author-side check as provisional pending an independent reduction by another model family. The paper argument does not rely on its output.
