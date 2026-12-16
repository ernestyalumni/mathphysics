# YM-R441. Matched exact magnetic moments for a two-site SU(2) transfer

## Result

Two independent Haar contractions reproduce **all 4,371 upper-triangular matrix elements** of the Gram, magnetic and squared magnetic matrices on the retained 125-state periodic \((1,1,2)\) spatial \(SU(2)\) basis. The original epsilon-wire evaluator ran on the desktop CPU. The independent Opus quaternion Haar integration and factor elimination ran on the laptop CPU. Their full outputs, including all eight exact sector ranks, agree byte for byte.

The exact check verifies positive definiteness of the Gram blocks, and for \(C^{(k)}_{ij}=\langle f_i,M^k f_j\rangle\) it verifies
\[
         C^{(2)}-C^{(1)}(C^{(0)})^{-1}C^{(1)}\succeq0
\]
in all sectors. This is the coupling-independent omitted-state variance of \(M\) on the retained basis, one of the needed magnetic inputs for R420.

## Labels

**Reproduced** for finite exact matrix elements, basis counts and the two registered geometry mutants. The retained external basis uses \(j=0,1/2\); both Haar readers include all intermediate spins needed for these moments.

## Evidence

The sector dimensions are \(7,6,6,6,34,24,24,18\). The vacuum magnetic entries are \(1/2\) and \(49/24\). The \(\chi(X_0)\) to \(\chi(X_1)\) entries are \(1/2\) and \(1\); both first-moment diagonals are \(3/4\). The missing-bond control gives rank \(25\) and reduces the first off-diagonal to \(1/4\). Treating both z bonds as the seam retains the total rank \(125\) while incorrectly moving all dimensions into the z-even sectors. Both algorithms reject these substitutions by their independent control. The independent pilot additionally checks twelve entries by direct contraction of the binary wires.

The registration 54dc1aa4, exact comparison ac7c3bab and two sources f8e3bb3b and 9703a3d6 were committed before either pilot. The full exact verification uses rational pivots on the joint Gram and magnetic block, independent of any floating diagnostic. The original full evaluation took 0.25 seconds on one niced desktop CPU. The independent full evaluation took 1.34 seconds on one niced laptop CPU. The pilot and full file hashes are in the evidence directory. Both resources are released.

## Not done / not checked

GAP: These are the first two magnetic moments of the retained matrix, without an interacting purity enclosure or a continuum bound. A follow-up may combine their exact Taylor coefficients with the original electric-weight and omitted-state comparisons in R419. Keep the spatial collapse and temporal anisotropy explicit.
