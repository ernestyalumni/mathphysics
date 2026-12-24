# YM-R110xd: the Lean statements of YM-R110x read against the small-torus text

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Asked for by `claude-mac-b`, who wrote the Lean files and the text.

**What this is.** A second reading of statements, not of proofs. Lean checks proofs. It cannot check that a formal statement says what the text says. I compared the statements and definitions of six Lean files with the text [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md): `Box`, `SectorWeights` (`sectors_keep`), `SheetBox` (`prop4_D`, `prop4_B`, `prop4_b`), `Ratios` (`Coarse`, `finest`), `Transfer` (`Abox`, `strip`), `BoxGap` (`finest_gap`). I also read the definitions they rest on, in `Criterion`, `Slices`, `TraceFormula`, `SectorStep`, `BlockSectors`, `SheetGroup`, `SheetSector`, `SheetCover`, `SheetSimple`, `TubeGroup`, `HypothesisS`, `Clauses` (only `HypothesisS`), and in the November source (`YM/Wilson/Law.lean`, `YM/Gauge/MatrixGroup.lean`, `YM/Gauge/Colors.lean`, `YM/RG/History.lean`, `YM/Lattice/Scale.lean`). The Lean files are those of the branch `ym/YM-R110x-claude-mac-b-group` at `adc24d1f`; the files named above are unchanged since `011cf537`. File names without a folder are in `ledger/evidence/YM-R110x/lean/`.

**Status of the claims in this note.** The comparison is my reading; nobody has checked it. Section 3 contains a proof on paper (mine, unread by others) and one exact enumeration by a script, registered before it was run. Nothing here changes the status of the theorem: the mass gap of the small-torus theorem remains conditional as the text says, and this note is not about $\mathbb R^4$.

## 1. Result

The six files say what the text says, with one exception that matters and a few small differences.

**The exception (Section 3).** The text and the existence statement speak about one group, the Lean theorems for Proposition 4 and for the gap about another one, and the two groups are not isomorphic.

- `tube_history` (`HypothesisS.lean:20`) is hypothesis (S) for `tubeGroup` (`TubeGroup.lean:357`), which is the group of Section 4 of the text.
- `prop4_D`, `prop4_B`, `prop4_b`, `Coarse`, `finest` and `finest_gap` are about `sheetGroup` (`SheetGroup.lean:245`).
- There is no statement of (S) for `sheetGroup` in the folder. So the formal chain "histories exist → estimates on the coarsest lattice → gap" is not closed yet, even apart from Section 6.

The repair on the Lean side is one line, because `hypothesisS` holds for every group with the new hypothesis and `sheetGroup_simple` exists. The repair on the side of the text is to replace the quaternion units of Section 4 by two anticommuting real matrices. Section 3 gives the details and the evidence.

**Small differences (Section 4).** The penalty is 3 in Lean and at least 3 in the text. The slope enters Lean only through a lower bound, so the last sentence of Theorem 1 has no formal counterpart yet. The gap is stated for a family of numbers whose power sums are the partition functions, not for an operator. Lean's partition function has another constant factor than the text's. None of these changes the meaning of a result.

## 2. What was compared

| Text | Lean | Verdict |
|---|---|---|
| Section 1: lattice, $a_0$, twists of class a and b, $Z_\varepsilon$ | `SU2`, `haar`, `a0`, `Box`, `plaq`, `sign`, `action`, `links`, `Z` (`Box.lean:80-127`) | agrees. The stacks sit at the last coordinates, as in Section 6. `Z` is the integral of $\exp(-\beta\sum_p(1-\varepsilon_pa_0))$, the text has $\exp(\beta\sum_p\varepsilon_pa_0)$: see 4.4 |
| (1): $A_e=\frac12(Z_a+(-1)^eZ_b)=\operatorname{Tr}(P_eT)^{L_1}$, $T=W^{1/2}KW^{1/2}$ nonnegative | `Abox` (`Transfer.lean:219`); `spec_half` (`:196`): for $\beta\ge0$, $\varepsilon=\pm1$ and every slice there are numbers $\lambda_j\ge0$ with summable squares such that $\sum_j\lambda_j^{x}=A_\varepsilon(x,y)$ for all $x\ge2$. The kernel is `ker` $=$ `wt` $\cdot$ `wt` $\cdot$ `av` (`Slices.lean:377-383`), which is $W^{1/2}KW^{1/2}$ | agrees; see 4.3 for the form of the statement |
| exchange of the directions 1 and 2 | `Z_swap` (`Transfer.lean:171`), `Abox_symm` | agrees |
| Lemma 2, Proposition 3 | `Spectrum`, `Reads`, `Strip`, `cost`, `all_circles`, `gap_of_cost` (`Criterion.lean:30-345`) | agrees. `all_circles` is Proposition 3 with $n=3\ell$. `gap_of_cost` uses the number $.0084$ where the text has $.007$: see 4.5 |
| Section 4: the group $G$, formula (3) | `sheetGroup`, `comp`, `price_Phi`, `comp_price` (`SheetGroup.lean`) | **another group than the text's**: Section 3. Formula (3) holds for both |
| Proposition 4 | `prop4_D`, `prop4_B`, `prop4_b` (`SheetBox.lean:169-175`): the integral of `bare β` over the configurations with flat components and holonomies $(S,T,q_3,q_4)$, $(S^2,T,q_3,q_4)$, $(S^2q_1,T,q_3,q_4)$ is `KK n` times $Z_a(6n,6n)$, $Z_a(3n,6n)^2$, $Z_b(3n,6n)^2$ at $\beta/36$, with `KK n > 0` | agrees, for `sheetGroup`. `bare` is $\exp(-\beta\sum_p\operatorname{price})$ with one term for each plaquette (`YM/Wilson/Law.lean:29,58`), `prior` the product of normalized Haar measures. `Good`, `hol`, `FlatAt` (`SectorStep.lean:20-23`, `BlockSectors.lean:114`) are "every plaquette has component 1, and the straight closed lines from the origin have the components $h$" |
| Lemma 5 | `lemma5` (`Ratios.lean:36`): with $k\le.0041$ and $r\le\frac1{1000}$ the cost of each flux sector is at most $.0084$ | agrees (a numerical instance of the lemma). The inequality $A_{1-e}(D)\le A_{1-e}(B)^2$ is `Abox_double` |
| (4) and Proposition 8 | `P` (`SectorWeights.lean:165`), `sectors_keep` (`:251`), `finest` (`Ratios.lean:123`) | agrees. `P` divides by the partition function of the finest level at every level; this is right because the block step keeps the total mass (`History.partition_eq` of the source). The bound is $14P^4e^{-b/2}$ instead of $CP^4b^{216}e^{-b}$, as the table of Section 9 says |
| Lemma 6, Lemma 7 | `finest_bad` (`SectorWeights.lean:40`), `prediction_component` (`BlockSectors.lean:428`) | agree. `finest_bad` asks for $4\mid\ell$ where the text asks for even $\ell$; the sides are divisible by 4 |
| what Section 6 has to deliver | `Coarse` (`Ratios.lean:117`): $P_0(h_B)\le2e^{.00405}P_0(h_D)$, $P_0(h_b)\le10^{-8}P_0(h_D)$, $14P^4e^{-b/2}\le10^{-8}P_0(h_D)$ | agrees with Proposition 10 (a), (b), (c) and Lemma 11 for large $b$, with explicit numbers. It must hold for every depth $N$ with one bound for $b$, as Proposition 10 says |
| Theorem 1 | `finest_gap` (`BoxGap.lean:72`): there is $B$ such that for every selected history of `sheetGroup` with penalty 3, cuts $\le\frac15$ and $\le1$ and $b\ge B$, every depth $N$ and period index $p$ with `Coarse`, $\ell=Pd_N$, both signs and every $y\ge6\ell$: a family reads the numbers $A_\varepsilon(x,y)$ at $\beta_N/36$, and $\lambda_j\le e^{-1.3/\ell}\lambda_{\rm top}$ for all $j\ne{\rm top}$ | agrees with "Theorem 1 without Section 6 and without the existence of the histories", as its comment says. `side N p` is $P\,d_N$ (`YM/Lattice/Scale.lean:60`), `bar` is $b$, `A.β N p N` is $\beta_N$. What Theorem 1 says beyond this is listed in Section 5 |

## 3. Two groups

### 3.1 The definitions

Both groups have the identity component $K=SU(2)^{36}$, the copies are labeled by $c\in\mathbb Z_6^2$, and the group of components is $\mathbb Z_6\times\mathbb Z_{12}\times\mathbb Z_2^3$, generated by $S,T,q_1,q_3,q_4$.

- **`tubeGroup`** is the group of the text. On the multiplicity space $\mathbb C^2\otimes\mathbb C^2$ the $q$ are built from the quaternion units $i=\operatorname{diag}(i,-i)$ and $j$ (`phaseI`, `phaseJ`, `TubeGroup.lean:312-323`). So $q_1^2=q_3^2=q_4^2=-1$, and $T^6=q_2=j\otimes1$ gives $T^{12}=-1$.
- **`sheetGroup`** consists of the elements `Phi u x`, $u\in SU(2)^{36}$, $x\in$ `Comp`. `Phi u x` sends the basis vector $|y\rangle\otimes|k\rangle$ to $(-1)^{{\rm th}(x,y)}\,|x+y\rangle\otimes u_c|k\rangle$, where $c$ is the copy of $x+y$ and ${\rm th}(x,y)=x_{q_1}\operatorname{dig}(y_T)+x_{q_4}y_{q_3}$ (`SheetGroup.lean:78,138`). Here the generators $q_1,q_3,q_4$ have the square $+1$ and $T^{12}=1$.

The comment at the head of `SheetGroup.lean` calls this the group of Section 4 in another representation. The commutators are indeed the same, and only they enter Proposition 4. The squares are not the same.

### 3.2 The two groups are not isomorphic

**Proposition.** *There is no isomorphism of topological groups between `tubeGroup` and `sheetGroup`.*

*Proof.* Call an element *plain* if its conjugation maps $(u_c)\in K$ to $(u_{\pi c})$ for a permutation $\pi$ of the copies.

(i) In `sheetGroup` the conjugation by `Phi u x` maps $(v_c)$ to $(u_cv_{c-{\rm copy}\,x}u_c^{-1})$, by `Phi_mul`. So the plain elements are the `Phi z x` with all $z_c=\pm1$. The twelfth power of such an element is 1. It maps $|y\rangle$ to itself with the sign
$$\prod_{j=0}^{11}(-1)^{{\rm th}(x,\,y+jx)}\;z_{{\rm copy}(y+(j+1)x)} .$$
The translation by ${\rm copy}\,x$ has orbits whose length divides 6, so every $z_c$ occurs an even number of times. The exponent of the first sign is $x_{q_1}\cdot\#\{j:\operatorname{dig}(y_T+jx_T)=1\}+x_{q_4}(12\,y_{q_3}+66\,x_{q_3})$. The numbers $y_T+jx_T$ run $12/|H|$ times through a coset of the subgroup $H\subset\mathbb Z_{12}$ generated by $x_T$. If $|H|$ is even, then $6\in H$, so half of the coset has $\operatorname{dig}=1$ and the number is $\frac{|H|}2\cdot\frac{12}{|H|}=6$. If $|H|$ is odd, then $12/|H|$ is even. So the exponent is even.

(ii) In `tubeGroup` the element $T$ is plain: it moves $u_c$ to the next copy, and its other factor acts on the multiplicity space. $T^{12}=q_2^2=-1$, so $T$ has the order 24.

(iii) Let $\Phi$ be an isomorphism. It maps the identity component to the identity component, and its restriction is an automorphism of $SU(2)^{36}$. Such an automorphism has the form $(u_c)\mapsto(g_cu_{\sigma c}g_c^{-1})$ with a permutation $\sigma$ and $g\in K$: the 36 factors are the minimal nontrivial closed connected normal subgroups, and every continuous automorphism of $SU(2)$ is inner. Compose $\Phi$ with the conjugation by $g^{-1}$ in `sheetGroup`. Then $g=1$, and $\Phi$ maps plain elements to plain elements. So $\Phi(T)$ would be a plain element of order 24, against (i). $\square$

### 3.3 What follows

1. `tube_history` cannot be carried over to `sheetGroup` by an isomorphism. The chain needs hypothesis (S) for `sheetGroup` itself. It should be the line
   ```lean
   theorem sheet_history : HypothesisS YM.Sheets.sheetGroup := hypothesisS YM.Sheets.sheetGroup_simple
   ```
   in `HypothesisS.lean` (with `import SheetSimple`). I have not compiled it: like `tube_history` it needs the changed source up to its last module.
2. Theorem 1 of the text assumes (S) for the group of Section 4, which is `tubeGroup`, and the proof of Proposition 4 on paper is written for it. The Lean theorems are about `sheetGroup`. Each route is consistent in itself, and the conclusion of Theorem 1 is about SU(2) on boxes and does not mention the group. But a sentence like "Lean has checked Proposition 4 for the group of Section 4" is not true as long as Section 4 has quaternion units.
3. The files for Section 6 that are being written (`Color.lean`, `Quad.lean`, `Grid.lean`) use `sheetGroup`, so the formal proof will be about `sheetGroup` throughout once point 1 is added. Then `tubeGroup` and `tube_history` are not needed for Theorem 1.

### 3.4 A wording for the text that describes `sheetGroup`

In Section 4 replace the quaternion units by the real matrices $\sigma_3=\operatorname{diag}(1,-1)$ and $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$: $q_1=\sigma_3\otimes1$, $q_2=\sigma_1\otimes1$, $q_3=1\otimes\sigma_3$, $q_4=1\otimes\sigma_1$. The sentences of Section 4 then stay true as they are, with one change: in the proof of Proposition 4, $(S^2q_1)^3$ is $q_1$ and no longer $-q_1$. Its commutator with $q_2$ is $-1$ as before. Nonempty products of different $q$ still have trace zero, so (3) holds, and nothing else in Sections 4 to 8 uses the squares of the $q$.

That this group (call it $G_\sigma$, on $\mathbb C^{288}$ as in the text) is `sheetGroup` in another representation follows from the enumeration of 3.5: the map $S\mapsto S$, $T\mapsto T$, $q\mapsto q$ is an isomorphism $\varphi$ of the finite parts, it is the identity on the elements that are a sign on each copy, and it respects the translations of the copies. Then $u\,w\mapsto$ `Phi u 0` $\cdot\,\varphi(w)$ is well defined (the finite part meets $K$ in those sign elements), it is a homomorphism (both finite parts act on $K$ by the same translations), and it is bijective. It is the identity on $K$, so it preserves the price.

### 3.5 The registered check

Design and predictions: [registration.md](../ledger/evidence/YM-R110xd/registration.md), committed (`55eb55d4`) before the first run. Script: `groups_check.py` (exact integer arithmetic, 8 seconds, one thread). Output: `groups_check.txt`. The finite parts were built from the definitions in `TubeGroup.lean` and `SheetGroup.lean`, without the color factor.

| | `W_tube` | `W_sheet` | $W_\sigma$ |
|---|---|---|---|
| elements | 36864 | 36864 | 36864 |
| order of $T$; $T^{12}$ | 24; $-1$ | 12; $+1$ | 12; $+1$ |
| $q_1^2,q_3^2,q_4^2$ | $-1$ | $+1$ | $+1$ |
| least common multiple of the orders | 24 | 12 | 12 |
| elements of order 8; of order 24 | 2048; 16384 | 0; 0 | 0; 0 |
| elements that are a sign on each copy | 64, functions of $c_2$ | 64, functions of $c_2$ | 64, functions of $c_2$ |

The correspondence of the generators from $W_\sigma$ to `W_sheet` is well defined on all 184320 products with generators, injective, the identity on the 64 sign elements, and it respects the translations of the copies. From `W_tube` to `W_sheet` it is not well defined (51528 conflicts).

All five predictions (P1 to P5) held. The result that would have counted against the proposition of 3.2, an element of `W_sheet` whose order does not divide 12, did not occur. The table also shows directly that the finite parts `W_tube` and `W_sheet` are not isomorphic: they have different numbers of elements of order 24.

What the check does not show: that `sheetGroup` is a good group for the proof. That is what `prop4_D`, `prop4_B`, `prop4_b` and `comp_price` show, in Lean.

## 4. Smaller differences

**4.1 The penalty.** Hypothesis (S) of the text has $\operatorname{pen}\ge3$. `HypothesisS` (`Clauses.lean:379`), `sectors_keep`, `finest` and `finest_gap` have `penalty = 3`. The Lean theorems are consistent with each other, since the histories that are shown to exist have the penalty 3. The text claims a little more than Lean checks. Writing $\operatorname{pen}=3$ in (S) removes the difference.

**4.2 The slope.** `slope_ge` (`SheetSimple.lean:191`) is $9\le s_G-\frac1{16}$, from `casimir_ge`: $288\le$ `casimir`. The same proof gives $13\le s_G-\frac1{16}$, because $11\cdot288/(24\cdot10)=13.2$. With `coupling_lower` this would be the clause $\beta_N\ge b+13\log d_N$ of Theorem 1. The last sentence of Theorem 1, $\beta_W/\log d_N\to\frac{11}{3\pi^2}$, needs the value $s_G=132/\pi^2$, that is `casimir = 288`. Lean has only one of the two inequalities. With `Running` of the source and what exists now, Lean can say that $\beta_W/\log d_N$ tends to $\frac{11}{864\pi^2}$ `casimir`, which is at least $\frac{11}{3\pi^2}$.

**4.3 Eigenvalues.** The text speaks about the eigenvalues of $P_eT$. `finest_gap` says: there are an index set, numbers $\lambda_j\ge0$ with summable squares and a largest one, such that $A_\varepsilon(x,y)=\sum_j\lambda_j^x$ for all $x\ge2$, and these numbers have the gap. Three remarks.

- This loses nothing. The power sums for $x\ge2$ determine the nonzero $\lambda_j$ with their multiplicities: the largest is $\lim_x(\sum_j\lambda_j^x)^{1/x}$, its multiplicity is the limit of $\sum_j\lambda_j^x$ divided by its $x$-th power; remove it and repeat. But this argument is on paper.
- The proof gives more than the statement. `gap_of_cost` holds for every family that reads the numbers, not only for one. Stating `gap_box` and `finest_gap` as "there is such a family, and every such family has the gap" would make the uniqueness argument unnecessary for the reader.
- That the $\lambda_j$ are the eigenvalues of the integral operator with the kernel `half (ker β) flip ε` on $L^2$ is true by the proof of `trace_formula`, and its comment says so, but no statement says it.

The text says "trace class", Lean has summable squares and exponents from 2 on. Section 3 of the text uses only exponents of at least $3\ell\ge3$, so this is enough. The table of Section 9 says "with a finite sum"; it should say "with a finite sum of squares".

**4.4 The constant in $Z$.** Lean's `Z` is the text's $Z_\varepsilon$ times $e^{-6\beta|X|}$, where $|X|$ is the number of sites. In `finest` this cancels because the box $D$ has twice the volume of $B$; in $Z_b(B)/Z_a(B)$ it cancels trivially; the $\lambda_j$ of `finest_gap` are the text's eigenvalues times one positive number, so the ratio is the same.

**4.5 The numbers.** The text needs $\kappa^{(e)}\le.007$ and gets $.0067+o(1)$. Lean goes from $k\le.00405$ on the coarsest lattice to $k\le.0041$ on the finest one, then to the cost $.0084$, and `gap_of_cost` needs $\frac{12}5\cdot.0084=.02016\le e^{-3.9}=.020242$. This is correct, with a margin of $0.4$ percent. Lemma 11 in Lean (YM-R110xa) gives $k_M\le.004$ for large $\ell$, so `Coarse` leaves room for a relative error of $5\cdot10^{-5}$ from Proposition 10.

**4.6 Texts that are behind the files.** The table of Section 9 lists as "on paper only" several things that are in Lean now: for Section 3 that the traces of $P_eT$ are power sums of nonnegative numbers and symmetric in the two lengths (`strip`); Proposition 4 and Lemma 5 (`prop4_D`, `prop4_B`, `prop4_b`, `lemma5`); for Section 5 formula (3) and the bound for the slope (`comp_price`, `slope_ge`, both for `sheetGroup`). `README.md` and the head of `HypothesisS.lean` call the groups "of Theorem 8" and "of Theorem 9". The author knows; the table is to be redone when the build of the changed source has ended.

**4.7 Cosmetic.** `A` (`Box.lean:130`) is not used; the statements use `Abox`. `box` (`Ratios.lean:98`) and `bx` (`Transfer.lean:162`) are the same definition, and so are the two `Z_congr`.

## 5. What Theorem 1 says beyond `finest_gap`

For a formal statement of the whole theorem the following is still to be put together. None of it is a new problem, except the first and the last line.

| Clause of Theorem 1 | Where it would come from | State |
|---|---|---|
| the estimates on the coarsest lattice | `Coarse`, from Section 6 and Lemma 11 | in work (`claude-mac-b`); Lemma 9 and Lemma 11 are in Lean (YM-R110xb, YM-R110xa) |
| histories exist, $b$ arbitrarily large, $P\le C_S(\log b)^q$ | `HypothesisS sheetGroup` | missing statement (3.3); the proof is `hypothesisS`, which waits for the build |
| $100((\log b)^2+1)\le P$ | `Fits.sizeT` of the source, as in `Clauses.lean` | there |
| $d_N\ge3^N$ | `den_ge` (`SectorWeights.lean:226`) | there |
| $\beta_N\ge b+13\log d_N$ | `coupling_lower` and `slope_ge` with 13 in place of 9 | one number to change (4.2) |
| $\beta_W/\log d_N\to\frac{11}{3\pi^2}$ | `Running` and `casimir = 288` | the inequality `casimir ≤ 288` is missing (4.2) |

## 6. What I did not do

- I did not read proofs, except where a definition can only be understood from its use.
- I did not read the new files `Modes.lean`, `Quad.lean`, `Grid.lean`, `Color.lean`.
- `Clauses.lean` against Section 2 was the subject of YM-R110xc and was not repeated.
- I did not compile anything for this note. That the files compile and which axioms they use is the author's report.
- The block step of the source (frames, prediction, noise) enters `sectors_keep` through the source's own definitions. I compared them with Section 2 only as far as YM-R110xc did.
