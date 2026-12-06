# YM-G03b — Cross-family review of the source-family obstruction

Reviewer: Claude Opus 5.5 (tracker session `claude-opus55-g03b-review`), request R-6 of the PI, December 6, 2026. Reviewed packet: `notes/YM-G03b-source-families-codex.md` and `ledger/evidence/YM-G03b/` at commit `d541c3b`. This review is supplementary; it is not an independent derivation of YM-G03.

## Result

1. **Verdict: accept with corrections.** Every identity, Jacobian and exact entry of YM-G03b that I checked is correct, and both controls replay exactly. Corrections C1–C5 (Evidence §6) restrict the summary and the verdict line; C1–C3 must be applied before the verdict enters the kill rule of `03-MASS-GAP-STRATEGY.md` §9.
2. The obstruction (8a) holds for sources fixed in **independently averaged vertex frames**. In a common gauge-fixed frame it fails: on the $2\times1$ torus in tree gauge, $Z(g_1,g_2)=Z(g_1g_2,1)$, so every ordinary coboundary $(X,-X)$ is exactly null at every coupling.
3. In a tree frame, in any dimension, a change of a non-tree link $(x,i)$ induces deterministic face insertions exactly when the links entering $x$ in the other directions are tree links. On comb-tree tori this makes the row coboundaries exact, and N1 (2.10)–(2.12) hold on them verbatim.
4. Normalized, the curvature in (8a) is at most $C(\beta)q(\beta)^{F-1}$ with $q<1$ and $F$ faces, and it vanishes if one face is deleted. At $\beta=2$ on $L\times L$ tori it is $0.63$, $3.5\times10^{-2}$, $1.5\times10^{-6}$, $5.5\times10^{-24}$ for $L=1,2,4,8$. Thus (8a) excludes an exact gradient identity, not an approximate one.
5. Scope (Evidence §5): the direct Ward proposal fails as an exact identity for vertex-frame sources on two-dimensional tori and on lattices with one two-dimensional sheet of non-small couplings. No general impossibility for R1 is established, and nothing for isotropic three- or four-dimensional lattices.

## Labels

- Item 1: the replay of the YM-G03b exact computations is **reproduced**; with this review by a second model family they are **verified**. The natural-language proofs of YM-G03b that I followed (listed in Evidence §3) remain **conjectured** in the program ledger, pending expert acceptance or formal verification. I found no error in them.
- Items 2–4: **conjectured** (short paper proofs in Evidence §4), each with an exact or two-method computation in `ledger/evidence/YM-G03b-claude-review/`. These computations await a second-family check.
- Item 5: **conjectured** (a statement of scope assembled from items 2–4 and YM-G03b). The assessment of four-dimensional relevance in Evidence §5 is speculation and is marked as such.

## Evidence

### 1. Replay

From the repository root, with `CARGO_TARGET_DIR` exported to an external build directory (the private replay output):

```sh
docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03b/run.sh
```

The script exited with status 0 and `diff -u` against `ledger/evidence/YM-G03b/exact.txt` was empty; all fourteen recorded lines were regenerated, including `2x1 external-source Hessian beta^2 diagonals -1/16, -1/16` and `direct four-flow Jacobian and action jets matched on 72 link nodes x 3 tori x 3 couplings`. The build and run took 37 s of wall time on CPU.

YM-G03b changed the shared manifest `ledger/evidence/YM-G03/Cargo.toml` (a second binary and `default-run`). I therefore also replayed the YM-G03 control with the same `cargo run --offline --locked --release` command that its `run.sh` uses, writing to the external build directory. It exited with status 0 and its diff against `ledger/evidence/YM-G03/exact.txt` was empty, so the manifest change leaves the earlier control intact.

### 2. Sources opened in this session

- N1, `openai/math@4eaee87:preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex`, lines 1–300. Lemma 2.1 (gradient estimates) proves $W(t(df)g)=1$ for a deterministic gradient twist with a common axis and $R(h,df)=R(df,h)=0$. Here $W$ is defined on deterministic edge forms in the global frame of $\mathbb R^3$. Proposition 2.2 uses $W(dF)=W(B)$ (2.10), the quadratic residual (2.11), the fourth-order cancellation (2.12) and the identity (2.14)–(2.15). Its nonnegative square is the display `eq:rotation-positive-square`, inside $D^4W$ along external deterministic directions.
- N1, `annulus.tex` at the same pin, lines 340–370. The external twist curvature is bounded as $-Z''(t)/Z(t)=R_t(h,h)\le\delta_N$, and $Z(t)$ is not constant.
- `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/conventions.md:3` (plaquette orientation $+\mu,+\nu,-\mu,-\nu$, twist inserted on the right in the base frame), `ledger/evidence/YM-N09/design.md:9` ($T_{-z}=C_kT_z$ and the sector decomposition), `notes/YM-R01-n1-digest.md:18–40` (equation concordance: (2.4) is $R$, Lemma 2.1 carries (2.5)–(2.6)), and `03-MASS-GAP-STRATEGY.md:98–123` (route R1) and §9 (kill rule). Commit `63b204f` is an ancestor of the reviewed commit.

### 3. Checks by hand of YM-G03b

- §1, criterion (1): $\prod_jL_jD_j=P\,\prod_{j=1}^4S_j^{-1}D_jS_j$ with the factors in increasing $j$; checked by moving each $D_j$ to the right. The differential test: $Q_t\circ\psi_t=P$ along the flow of $-Y_t$, and $\psi_t=\Phi_t^{-1}$ when $Y_t=(d\Phi_t)^{-1}\dot\Phi_t$. Identity (2) follows by the substitution $U=\Phi_t(V)$. Identity (3) is the fourth-order Faà di Bruno formula. Identity (4) is the set-partition expansion of $\partial_I\langle e^H\rangle$.
- §2, fields on the quotient. The generators $e=\operatorname{Im}V/|\operatorname{Im}V|$ and $p$ are built covariantly, so $A$ and $B$ are equivariant (on $2\times1$ through the tree link set to $1$). From $[Y_f,Y_g]=Y_{Y_fg-Y_gf-[f,g]}$ one obtains $C$ with generator $-e\times p$, $[A,C]=-B$ and $[B,[A,C]]=0$. I checked the divergences without the $(h,k,\arg p)$ chart: both velocity fields are homogeneous of degree two in the components of $U$ and tangent to $S^3$, so their divergence on $S^3$ is the ambient divergence. This gives $\operatorname{div}B=2h$ and $\operatorname{div}C=-2k$.
- (5) is $\int\mathcal L_Y(\cdot)=0$. In $K(s,t)$ the logarithm has no $s^2t^2$ term: it would be $\tfrac14[\mathcal L_B,[\mathcal L_A,[\mathcal L_A,\mathcal L_B]]]=\tfrac14\mathcal L_{[B,-B]}=0$, from the $t^2$ term of the Baker–Campbell–Hausdorff formula applied to $e^{t\exp(s\,\mathrm{ad}\mathcal L_A)\mathcal L_B}e^{-t\mathcal L_B}$. The $s^2t^2$ coefficient of the exponential is therefore $\tfrac12\mathcal L_C^2$, which gives (6). The pointwise one-cell values $(0,4)$ and $(6272/15625,-2556/625)$ agree with $\sigma_C=2k(2\beta L-1)$.
- §3: the Schur integral $\int D_m([U,V])\,dU\,dV=I/d_m^2$, (8), $Z(1)-Z(-1)=2\sum_{m\ \rm odd}c_m/d_m$, and the derivative formulas (7). The factorization behind (8a) uses one positive face per vertex, so that the vertex-frame averages decouple. The second moment of the normalized character weights is $m(m+2)/3$. The $2\times1$ diagonal $-1/16$ follows from $\langle\tau_1^2\rangle_0=1/4$ and $\langle\tau_1\tau_2\rangle_0=1/16$: $(1-\tfrac14)/3-(\tfrac14+\tfrac1{16})=-\tfrac1{16}$.
- §4: (9) follows by direct differentiation. In (10) I checked the bound $0\le(\log t_+)'\le\beta M\tanh(\beta Mz)$, using that $y\tanh(zy)$ is even and increasing in $|y|$, and $zt_-'\ge t_-$. On one cell: the density $p(u)=\tfrac12+\arcsin(u)/\pi$, the moments $(1/4,1/3,5/32,1/5)$, $r=x/4-x^3/64$ and $\Delta=x/2-x^3/48$.

### 4. Independent test

Command, from the repository root with `CARGO_TARGET_DIR` exported to an external build directory:

```sh
docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03b-claude-review/run.sh
```

It exited with status 0 and its diff against [the recorded output](../ledger/evidence/YM-G03b-claude-review/exact.txt) was empty; the run takes under one second after a three-second build. The [code](../ledger/evidence/YM-G03b-claude-review/src/main.rs) shares nothing with the YM-G03b evidence. It has its own checked `i128` rationals, quaternions, polynomial arithmetic and Haar moments. The moments are $\mathbb E\prod_ix_i^{2a_i}=\prod_i(2a_i-1)!!/(2^A(A+1)!)$ on $S^3$, checked against $\mathbb E(x\cdot x)^n=1$ for $n\le6$.

**A. A source not used by YM-G03b: the $2\times1$ torus in a common frame.** Use tree gauge with the first horizontal link equal to $1$, faces $P_1=WV^{-1}$ and $P_2=UVU^{-1}W^{-1}$, and right insertions $g_1,g_2$ fixed in the common frame. Put
$$
Z(g_1,g_2)=\int e^{b_1\tau(P_1g_1)+b_2\tau(P_2g_2)}\,dU\,dV\,dW .
$$
*Proof of item 2.* The substitution $W\mapsto g_2W$ preserves Haar measure. It maps $\tau(P_1g_1)$ to $\tau(WV^{-1}g_1g_2)$ and $\tau(P_2g_2)$ to $\tau(P_2)$. Hence $Z(g_1,g_2)=Z(g_1g_2,1)$, and by characters
$$
Z(g_1,g_2)=\sum_m\frac{c_m(b_1)c_m(b_2)}{d_m^3}\,\chi_m(g_1g_2).
$$
With independent vertex frames the same lattice gives $\sum_m c_m(b_1)c_m(b_2)\chi_m(g_1)\chi_m(g_2)/d_m^4$, which is (8a). At equal couplings put $\kappa=\sum_m(c_m/d_m)^2m(m+2)/3$. The Hessian on $(v_1,v_2)\in\mathfrak{su}(2)^2$ is then $-\kappa\begin{pmatrix}1&1\\1&1\end{pmatrix}\otimes I_3$ in the common frame, with kernel equal to the ordinary coboundaries $(v,-v)$. In independent vertex frames it is $-\kappa\,I_6$. The change $W\mapsto g_2W$ is exactly the lift (1) of YM-G03b: in tree gauge both transports of the increment are trivial.

*Computation, two methods, coefficients of $\beta^0,\dots,\beta^6$, unnormalized probability Haar, $|X|=1$.* Method 1 expands the integrands as integer polynomials in the twelve quaternion components of $U,V,W$ and integrates them exactly with the moments above. Method 2 uses the character series $c_m(\beta)=\sum_n\beta^nN(n,m)/(n!\,2^n)$, where $N(n,m)$ is the multiplicity of spin $m/2$ in the $n$-th tensor power. The program asserts equality of the two methods for each line:

```
Z        [1, 0, 5/16, 0, 11/288, 0, 31/12288]
H11=H22  [0, 0, -1/16, 0, -13/864, 0, -163/110592]
H12      [0, 0, -1/16, 0, -13/864, 0, -163/110592]   (common tree frame)
-kappa   [0, 0, -1/16, 0, -13/864, 0, -163/110592]   (characters)
direction (X,-X), common tree frame:          [0, 0, 0, 0, 0, 0, 0]
direction (X,-X), independent vertex frames:  [0, 0, -1/8, 0, -13/432, 0, -163/55296]
```

The diagonal entries are the same in both prescriptions. In independent vertex frames the cross entry vanishes exactly, since each factor averages to zero over its own frame. The coefficient $-1/8$ is the value stated by YM-G03b.

**B. A lattice outside the examples: the $3\times2$ torus with a comb tree.** The tree consists of $Y(0,0)$ and $X(0,j),X(1,j)$; the program uses exact rational unit quaternions on the seven free links, for two configurations.

*Proof of item 3.* With base at the lower corner and the orientation of `conventions.md`, a link $(x,i)$ occurs in its incident faces at positions 1 and 4 with trivial transport. In face $(x-\hat\mu;\mu,i)$, $\mu<i$, it occurs at position 2 and is transported by $U_\mu(x-\hat\mu)$. In face $(x-\hat\nu;i,\nu)$, $\nu>i$, it occurs at position 3 and is transported by $U_\nu(x-\hat\nu)$, by (1) of YM-G03b. In tree gauge these transports are $1$ exactly when the incoming links at $x$ in the directions other than $i$ are tree links. Left insertions at the base enter the trace as right insertions.

On the comb tree the row faces read $P_{(x,y)}=Y(x+1,y)Y(x,y)^{-1}$ for $x\le L_1-2$. Each row is a one-dimensional $SU(2)$ chain with the spine link as a pinned spin, so the substitution of N1 (2.10) applies to it verbatim. The program confirms exact deterministic insertions $g$ and $g^{-1}$ for both off-spine vertical links in the first row. For the wrapping link $X(2,0)$ it confirms that face $(2,1)$ receives $Y(2,1)g^{-1}Y(2,1)^{-1}$: the insertion is $[1/5,-14/15,-2/15,4/15]$ in one configuration and $[1/5,-38/245,-22/245,-236/245]$ in the other. In the first configuration the trace is $533/2835$, whereas the deterministic insertion $g^{-1}$ would give $1373/2835$. In any tree at most $V-1$ links satisfy the criterion. A vertex with $n<d-1$ incoming tree links carries none, a vertex with $n=d-1$ carries at most one, and a vertex with $n=d$ carries at most $d$; and $\sum_xn_x=V-1$.

**C. Square and remainder by a second method.** On one cell with $V=v_0+re_3$, all integrands are functions of $(h,k)$, uniform on the unit disk, and of $R=r^2$, with $\mathbb E[R^c]=2(2c+1)!!/(2c+2)!!$. From the field formulas,
$\sigma_B=2h(1-2\beta RL)$, $B\sigma_B=-L(2-4\beta RL+8\beta Rh^2)$, $\sigma_C=2k(2\beta RL-1)$ and $C\sigma_C=L(4\beta RL-2-8\beta Rk^2)$, with $L=1-h^2-k^2$.
The program integrates them by disk moments, a method different from the cubature of YM-G03b:

```
1x1 D2 square [1, -1/2, 11/24, -7/96, 31/960]  remainder [-1, 1/2, -11/24, 7/96, -31/960]
1x1 D4 square [2, -1, 11/12, -7/48, 31/480]    remainder [-2, 1, -11/12, 7/48, -31/480]
```

The first three coefficients reproduce the table of YM-G03b, and the cancellation persists through $\beta^4$.

**D. Size of the obstruction.** By (8a), the normalized one-face curvature in vertex frames is $\sum_{m\ge1}\rho_m\,m(m+2)/3\big/\sum_m\rho_m$, where $\rho_m=\prod_pa_m(b_p)$ and $a_m(b)=c_m(b)/(d_mc_0(b))$.

*Proof of item 4.* Since $|\chi_m|<d_m$ almost everywhere, each $a_m<1$. From $N(n,m)\le2^n$ one gets $c_m(\beta)\le\beta^me^\beta/m!$, so $a_m\to0$. Hence $q=\sup_{m\ge1,\,b\le\beta}a_m(b)<1$, and the normalized curvature is at most $q^{F-1}\sum_{m\ge1}a_m\,m(m+2)/3$, a convergent sum. If some $b_p=0$, then $\rho_m=0$ for $m\ge1$ and $Z$ does not depend on any insertion.

Numerically $a_m=I_{m+1}(\beta)/I_1(\beta)$. The program checks this Bessel ratio against the character series to relative accuracy $4.4\times10^{-16}$ in double precision and prints, for $L\times L$ tori:

```
beta=1: a_1=0.2402  L=1: 2.906e-1  L=2: 3.324e-3  L=4: 1.227e-10  L=8: 2.270e-40
beta=2: a_1=0.4331  L=1: 6.308e-1  L=2: 3.482e-2  L=4: 1.534e-6  L=8: 5.539e-24
beta=4: a_1=0.6580  L=1: 1.348e0   L=2: 1.883e-1  L=4: 1.235e-3  L=8: 2.336e-12
```

### 5. Scope of the obstruction

The direct Ward proposal is the transport of N1 Lemma 2.1 and Proposition 2.2 to plaquette sources. It requires a functional $W(B)$ on fixed face sources, an exact invariance $W(dA)=1$ on coboundaries, so that the Hessian annihilates them, and the exact residual identity (2.10) with deterministic $B$.

**Proved to fail, as exact identities** (YM-G03b, checked here):

- (F1) **The one-cell torus**, for every positive coupling and independently of the color frame, since it has one vertex. Every deterministic one-face path with nonzero velocity has strictly negative second derivative, so no deterministic residual of degree at least two reproduces it. The one cell has no nonzero ordinary coboundary, so (F1) concerns single-face sources, not gradient directions.
- (F2) **Every finite periodic $L_1\times L_2$ square torus with all couplings positive**, for sources fixed in independently averaged vertex frames. The Hessian is $-\kappa\,I_{3F}$ on $\mathfrak{su}(2)^F$, with $F=L_1L_2$ and $\kappa>0$, so no nonzero ordinary coboundary is null. The normalized magnitude is at most $C(\beta)q^{F-1}$.
- (F3) **Four-dimensional (or any) lattices** with positive couplings on a two-dimensional periodic sheet, the same prescription, and couplings elsewhere positive and below a threshold that depends on the sheet and on the direction. This is not uniform over the weakening class, and the magnitude is again exponentially small in the sheet area.
- (F4) No Jacobian-corrected link pullback maps the untwisted density to the center-twisted one wherever $Z_{\rm tw}\neq Z$, proved on the one cell. N1 does not implement its twist by a change of variables either. Its $Z(t)$ is not constant, and its argument bounds the twist curvature (annulus, $-Z''/Z=R_t\le\delta_N$). Item (F4) is therefore not an obstruction to an N1-type estimate.

**Not excluded:**

- (N1) Fixed sources in a common gauge-fixed frame. Exact null coboundaries exist: all of them on $2\times1$, the row coboundaries on comb-tree tori, and in any dimension the coboundaries of links that satisfy the criterion of item 3. N1 (2.10)–(2.12) hold verbatim on that subspace. GAP: the curvature of the remaining coboundaries in a tree frame was not computed on any lattice.
- (N2) Approximate gradient relations whose error tends to zero with the volume. On two-dimensional tori the violation in (8a) is exponentially small.
- (N3) Configuration-dependent (link-induced) sources. YM-G03b (2)–(4) are correct identities; no inequality has been derived from them, nor excluded.
- (N4) Isotropic three- or four-dimensional lattices, in any prescription: no deterministic-source Hessian has been computed. In $d\ge3$ several positive faces share a base vertex, so the factorization behind (8a) is unavailable.
- (N5) Versions of R1 that do not rest on exact Ward identities for fixed sources, such as comparison inequalities, the positive-plaquette model, the embedded $\mathbb Z_2$ representation or the sector ratio of YM-G03b §4.

*Speculation.* Both phenomena found here are two-dimensional. Axial gauge decomposes two-dimensional gauge theory into one-dimensional chains, which produces the exact directions in (N1), and twist responses decay with the area, which makes (F2) small. Neither phenomenon is evidence about four dimensions.

### 6. Corrections requested

- C1 (frame). Result item 3, the paragraph after (8a), and the final verdict should name the prescription: right insertions fixed in independently averaged vertex frames. The sentence "No nonzero deterministic face direction is a null direction, including a nonzero ordinary link coboundary" should be restricted to that prescription, and the common-frame counterexample of Evidence §4A should be mentioned.
- C2 (quantifiers and size). State that (8a) requires every $b_p>0$ (the Hessian vanishes if one face is deleted), that the normalized curvature is at most $C(\beta)q^{F-1}$, and that (8a) therefore excludes an exact identity, not an approximate one. The same applies to the four-dimensional sheet embedding.
- C3 (verdict line). Replace "R1 is obstructed" by the statement (F2)–(F3) of Evidence §5. Add that (F4) concerns implementing the twist by pullbacks, which N1 does not do.
- C4 (§2 interpretation). State that the square in (6) is the score of the pullback commutator and cancels by (5) for $Y=C$. That is the Ward identity of the preserved integral itself. It is not the square of N1 Proposition 2.2, which lies in $D^4W$ along external deterministic directions. For the item-2 vocabulary of `tasks/YM-G03.md`: square present for link pullbacks (formula (6)) but cancelled identically; the transport of N1 (2.10) fails in vertex frames ((8a)) and holds on exact links in tree frames.
- C5 (wording). Replace "receipt" (lines 150 and 208) by "record" or "evidence", as the operating rules require.

## Not done / not checked

- GAP: The tree-frame curvature of coboundaries that are not exact (for example the column coboundaries on $L_1\times2$ comb tori) was not computed. Whether the exact-link subspace of a four-dimensional tree frame, which has at most $V-1$ links per color, can carry N1's multi-scale test families was not examined.
- GAP: No deterministic-source Hessian was computed on an isotropic three- or four-dimensional lattice, in either prescription.
- The $2\times1$ and $1\times1\times1$ rows of the YM-G03b table were replayed but not recomputed by a second method; Part C covers the $1\times1$ row only. The pointwise flow check of YM-G03b was replayed, not reimplemented.
- In §1 of YM-G03b I did not check the sentences on rank changes and on projectable fields beyond the main implications. In §4 I did not check the positivity argument for the transfer coefficients $a_j\ge0$ in full detail. I followed its steps (Gram kernels of tensor powers, compression by the gauge projector, $\operatorname{Tr}(T^{n-1}K_j)\ge0$), but did not verify the temporal-gauge bookkeeping of the seam against the YM-N09 code.
- The Bessel identity $c_m=2(m+1)I_{m+1}(\beta)/\beta$ is used only for the printed illustration in Part D and is checked there numerically against the character series. The proof of item 4 does not use it.

## Questions for the strategist

1. Which color frame does R1 intend for its fixed sources? The literal $W(B)$ of `tasks/YM-G03.md`, an integral over all links without gauge fixing, is the vertex-frame prescription that YM-G03b excludes. The global frame of N1 corresponds more closely to a gauge-fixed common frame, in which exact coboundaries exist only for the links of item 3.
2. Should the kill rule of §9 count a failure of an exact identity whose violation is exponentially small in the volume (F2) as "no sign-definite structure"? This review recommends against it, and recommends that the verdict of YM-G03b enter the kill-rule decision only in the scoped form of Evidence §5.
