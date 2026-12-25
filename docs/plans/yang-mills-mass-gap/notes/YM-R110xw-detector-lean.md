# YM-R110xw: one detector on the circle gives a splitting of the flux sectors, in Lean

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. This is the packet "Sections 4 and 5 of YM-R110xv in Lean, with Lemma 3 as a hypothesis" (letter 0013 of the acting PI, step 4). Notation of YM-R110xv.

## Result

Take $K+1$ independent copies of the SU(2) lattice field on the box $(\,\cdot\,,y;\ell,\ell)$, $\ell=2h$, $y>h$, and a function $0\le O\le1$ of the links of all copies inside one cell $h\times h$ of the long plane. Let $f$ change the sign of a stack of plaquettes of copy 0 in this cell, and let $c$ be a real number. Then (`detector`)
$$(1+2c)\,\lambda_1^h\lambda_0^{Kh}\ \le\ \lambda_0^{(K+1)h}+2\,\big(I_4\cdot\lambda_0'^{\,(K+1)\ell}\big)^{1/4}.$$
Here $\lambda_0,\lambda_1$ are the largest eigenvalues without and with electric flux on the circle $y$, $\lambda_0'$ is $\lambda_0$ on the circle $2y-\ell$, and $I_4$ is the integral over the cube $(\ell,\ell,\ell,\ell)$ in class a of the product of the four reflected copies of $O-cf$. So a function on **one cube** controls the splitting on **every** circle.

- `detector_flux`: $\log\frac{1+2c}{1+2q}\le h\,\Delta E(y)$ with $q=\big(I_4\,\lambda_0'^{(K+1)\ell}/\lambda_0^{2(K+1)\ell}\big)^{1/4}$, $c\ge0$.
- `detector_tension`: if the cost of the box $(3\ell,6\ell)$ is at most $.0084$ and $y=2^i\cdot3\ell$, then for every $j$
$$2^j\Big(\frac1h\log\frac{1+2c}{1+2q}-\frac{2}{3y}\cdot\tfrac{11}{24}(.02016)^{2^i}\Big)\ \le\ \Delta E(2^jy).$$
  If the bracket is positive on one circle, there is a string tension on this lattice.

The theorems hold for every $O$ and $c$. They say something only for a detector with $q<c$. **That such a detector exists is not proved here**: it is Lemma 3 of YM-R110xv, a paper proof under (S′) and (M).

## Labels

- **Proved in Lean** (Lean 4.32.0 with Mathlib; axioms `propext`, `Classical.choice`, `Quot.sound`): `detector`, `detector_flux`, `detector_tension`. Ten files, 2,739 lines, no file of the November source is imported. The axioms were printed in the only compile so far; the ten committed files are the compiled ones (SHA-256). Files, compile order and the steps of the proof: `ledger/evidence/YM-R110xw/lean/README.md`.
- *Readers.* The files were written by a helper of this session. The session read the three statements and their definitions against Sections 4 and 5 of YM-R110xv and found no difference that matters. Same model family. Nobody else has read the files.

## Evidence

The proof is the one of the remark in Section 4 of YM-R110xv: one detector on the circle, no chessboard estimate. Compared with the note it is simpler in one place. The square of the trace is bounded with two Hilbert-Schmidt norms, so no operator norm of a column and no trace class argument is needed. The exponent is the same.

Three small remarks on the note: $c\ge0$ is not needed for the first inequality, $y>h$ is enough, and a stack inside the cell needs $h\ge3$.

## Not done

- A detector with $q<c$ (Lemma 3 of YM-R110xv).
- The factor $\lambda_0'^{(K+1)\ell}/\lambda_0^{2(K+1)\ell}$ in $q$ stands where the note has $e^{-pK\ell^2}$, with $p=\lim\log\lambda_0(y)/y$. By the identity of Section 6 the quotient of the two tends to 1 for $y/\ell\to\infty$ at fixed $K$, under the criterion on the box $(3\ell,6\ell)$. This is an argument on paper.
- Uniformity in the cutoff. The theorems are statements about one lattice.
- Nothing about $\mathbb R^4$, and nothing about the mass gap: a string tension does not bound a gap from below.

## Questions

None.
