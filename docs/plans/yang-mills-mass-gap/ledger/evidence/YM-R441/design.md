# YM-R441. Registered two-site SU(2) magnetic moment oracle

## Scope and basis

Supply exact matrix inputs to the separately owned YM-R420. Use the \((1,1,2)\) graph of YM-R419 at de5096d9. Keep \(j=0,1/2\) in the retained external basis only and do not truncate the intermediate integrals. Order links \(X_0,Y_0,Z_0,X_1,Y_1,Z_1\) where \(Z_i:i\to1-i\). Use site-major indexed spatial words \([X_i,Y_i]\), \(X_iZ_iX_{1-i}^{-1}Z_i^{-1}\), \(Y_iZ_iY_{1-i}^{-1}Z_i^{-1}\). Let \(M=\tfrac12\sum_p\operatorname{Tr}U_p\).

A selected link contributes \(U_e\epsilon\) with \(\epsilon_{01}=1,\epsilon_{10}=-1\). This makes both ends fundamental since \(g^{-1}\epsilon=\epsilon g^T\). At each site order the incidences by link index, with tail before head if both occur. Contract with all noncrossing perfect pairings of the incidence slots, each epsilon oriented from earlier to later. Iterate pairings in lexicographic order of their ordered lists of ascending pairs. Enumerate basis vectors by sector \(e_x+2e_y+4e_z\), then increasing support mask, then site-zero pairing as major index and site-one pairing as minor index. Use zero-based indices within each sector. The x,y bits are the respective XORs of loop selections. The z bit is the selection of the \(Z_1\) seam alone. An odd incidence count contributes no invariants.

The Gram block for one support is \(2^{-|S|}G_{v_0}\otimes G_{v_1}\) by fundamental Schur orthogonality. Each vector has norm one because the squared norm of each epsilon is two. The unique vector with just one selected self-loop is its unscaled fundamental character. Gram blocks on different supports vanish.

## Two bounded independent routes

Evaluate \(C^{(k)}_{ij}=\langle f_i,M^k f_j\rangle\) at \(k=0,1,2\). For the original route, convert \(U^{-1}=\epsilon U^T\epsilon^{-1}\) and the bra conjugates to fundamental occurrences with epsilon factors. Odd Haar degree vanishes. For degree \(2r\) write the exact probability-Haar projector as
\[
 \sum_{\pi,\sigma\in\operatorname{NC}_2(2r)}
          |\epsilon_\pi\rangle (G_r^{-1})_{\pi\sigma}\langle\epsilon_\sigma| .
\]
Only \(r\le3\) can occur. The leftover wires form cycles, each evaluated as the trace of the product of its identity and epsilon matrices, transposing a factor when that wire is traversed backward. A link with \(r=2\) requires at least two of the eight magnetic occurrences; \(r=3\) requires at least four. Thus at most 625 products of left-right pairing choices occur per nonzero two-word term, from the alternatives \(4^4,4^2\cdot25,25^2\). There are six indexed faces and only two magnetic words in a term.

For the independent route construct Haar tensors directly from the four real quaternion coordinates. Odd coordinate powers integrate to zero and
\[
 \mathbb E\prod_{\mu=0}^3 q_\mu^{2b_\mu}
 =\frac{\prod_\mu (2b_\mu-1)!!}{4\cdot6\cdots(2+2\sum_\mu b_\mu)} .
\]
Generate the matrix element and index contractions independently of the original code. An alternative independent group projector method is admissible with a distinct arithmetic construction and contraction. Either reader may use exact rationals or fixed integral scales and CRT with a pre-data range bound. Each absolute \(C^{(k)}\) value is at most \(6^k\) by the unit basis norms.

## Schema, controls and gates

Emit eight rows \(\texttt{rank S N}\), then \(\texttt{entry K S ROW COL VALUE}\) in order of k, sector, row and column in the upper triangle. Use reduced canonical fractions without a header. A pilot emits the counts, vacuum diagonal and both x-loop diagonals plus their off-diagonal at k=0,1,2. Require exact pilot matching and the following predictions. Freeze both readers and post a claim before pilot execution. Use one niced CPU per reader, maximum 180 seconds and less than 1 GiB. For full matrices require a pilot-based bounded cost and matching full results before reliance. Give any later CUDA implementation its own pre-data device gate.

- Ranks \(7,6,6,6,34,24,24,18\). Gram diagonals one and all support blocks positive definite.
- Vacuum diagonal \(C^{(1)}=1/2\) and \(C^{(2)}=49/24\). For \(C^{(2)}\) the two commutator squares give \(2/3\), their ordered cross term \(1/8\), the four intersite face squares one, and the two same-axis intersite pairs \(1/4\) after both orders. Other pairs vanish by Haar or independent link signs.
- Between \(\chi(X_0)\) and \(\chi(X_1)\), the \(k=1\) off-diagonal is \(1/2\); the two diagonal values are \(3/4\). The \(k=2\) off-diagonal is one. Each of the four distinct mixed pairs containing one x-z face and one commutator contributes \(1/8\) in each order by integrating the other x loop first. The other terms vanish after signs or the integral of an unmarked y-loop. This attaches the R440 derivative.
- Removing one z link and its two indexed faces leaves rank 25 and reduces the \(k=1\) x-loop off-diagonal to \(1/4\). Marking both z bonds instead as the z seam hides the nontrivial z sectors while retaining 125 states. Catch and distinguish both mutants.
- Every exact \(C^{(2)}\) block satisfies \(C^{(2)}\succeq C^{(1)}(C^{(0)})^{-1}C^{(1)}\), the positivity of the omitted-state component of \(M P\).

## Later transfer attachment

The approximation \(P(1+sM+(sM)^2/2)P\) is positive. Its uniform absolute error for \(P e^{sM}P\) is at most \(e^{6|s|}(6|s|)^3/6\). Replace s by \(2s\) for the second magnetic moment used in the leakage enclosure. In the nonorthogonal basis let \(G=C^{(0)}\), then operator coordinates are \(G^{-1}\) times the bilinear matrix. The electric diagonal commutes with G, and the trace of the symmetrically weighted step is computed by its similar product with that electric diagonal. Keep omitted electric states, magnetic Taylor remainder and arithmetic error as distinct inputs. This attachment belongs to R420 after independent agreement.
