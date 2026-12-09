# YM-R104r. Independent review of YM-R104 (physical thermal tubes) at b5dbbad

Reviewer: Claude Opus 5.5 (session `claude-r104r`), a cross-family review of a Codex packet. The object of review is `notes/YM-R104-physical-thermal-tubes.md` and `ledger/evidence/YM-R104/` at commit b5dbbad. Line numbers below refer to that note at that commit.

## Result

**Verdict: accept with changes.** I rederived every step of bound (1), the exponent $4m$ and the leading coefficient (2), and found no error. The changes asked for concern the statement of the coupling window (finding 2), wording (findings 3 and 4) and the protocol format (finding 5); finding 1 is an optional sharpening.

- Strongest surviving statement (conjectured: paper proof, reviewed). For the four-dimensional SU(2) Wilson measure with weight $\exp(\beta\operatorname{Tr}U_p/2)$, take $L\ge4$, $m\ge3$ and $0<\beta<\beta_*=\tfrac12\log(1+1/2048)\in(2.44081,2.44082)\cdot10^{-4}$. Then $0\le H_m\le 24\,S L^3 m\,(Dh)^{4m}$, and also $0\le H_m\le 12\,S L^3 (Dh)^{4m}$, with $D=2048$, $h=e^{2\beta}-1$ and $S=e/(D-400e)=2.8295\ldots\cdot10^{-3}$. Hence $\lambda_1/\lambda_0\le(Dh)^4$ on every such torus, i.e. $\Delta_L\ge4\log\bigl(1/(2048h)\bigr)$, uniformly in $L$.
- The program's seed at $L=2m$ ($H_m\le1/45$ for every $m\ge3$) follows from (1) exactly for $0<\beta\le\beta_{\rm seed}=1.2967546\ldots\cdot10^{-4}$, and from the sharpened form for $\beta\le1.5055482\ldots\cdot10^{-4}$ (certified brackets). The note shows only the point $\beta=10^{-4}$.
- The limit $\Delta/|\log\beta|\to4$ holds. The lower half is explicit. The upper half is qualitative: it rests on Cauchy estimates with no stated radius.
- This is a fixed-coupling, deep-strong-coupling statement. It does not reach the tuned trajectory and gives no mass in physical units.

## Labels

- Bound (1), its sharpened form, the spectral consequence and the limit (3): **conjectured** (paper proofs; rederived here, not kernel-checked).
- The numbers $\beta_*$, $\beta_{\rm seed}$, the seed values at $\beta=10^{-4}$, $(d+1)S<1$, the four-cycle counts and the plaquette degree: **reproduced** by an exact-rational Rust check (`ledger/evidence/YM-R104r`). They would become **verified** after a review of that check by another model family.
- The finite computations of the YM-R104 evidence (cycle counts, binary doubled-period partitions, quaternion multiplicities): **verified**. The named check was replayed and is reviewed here by a different model family.
- The leading coefficients $2\cdot4^{-4m}$ of $H_m$ and $\tfrac14(\beta/4)^4$ of $C_\beta(1)$ on the SU(2) single-square model: **reproduced**. That model checks the tube mechanism and its Haar values. It is not the four-dimensional lattice.

## Evidence

### 1. Replay of the committed evidence

All computations were run with `flock <shared lock> nice -n 19`, single-threaded, on the desktop CPU.

    cd ledger/evidence/YM-R104
    python3 -I thermal_tubes.py > replay.txt     # 0.25 s, 11 MB
    diff checks.txt replay.txt                    # empty

The output is identical to `checks.txt`: 240, 375 and 648 four-cycles at $L=4,5,6$; first term $4u^{4m}$ for $m=3,4,5,7$; quaternion multiplicities $[(0,1),(4,2)]$; and 64 contraction identities.

I read the script. The binary part is a $\mathbb Z_2$ high-temperature expansion on two adjacent squares times a circle; the horizontal filling between successive cut cycles is unique because the face boundary map of the open strip is injective. The quaternion part counts site-projected invariants with exact characters of $Q_8$, and the electric eigenvalues $t/(2-t^2)$ and $t^2/(2-t^2)$, $t=\tanh(\beta/2)$, follow from the class sums. These controls test the combinatorial mechanism. As the note says (line 66), they do not test the SU(2) four-dimensional statements themselves.

### 2. Rederivation, step by step

Notation: $\tau=\operatorname{Tr}/2$, $\chi=\operatorname{Tr}$, $x=Dh$.

| | Step (note line) | Verdict |
|---|---|---|
| S1 | $\int v\,dU_\ell=0$ for each link of the plaquette; $\lvert v\rvert\le h$ (31) | Holds. Since $1\le J\le e^{\beta}$, $v\in[e^{-2\beta}-1,e^{\beta}-1]$ and $1-e^{-2\beta}\le e^{2\beta}-1$. The bound is crude; see finding 7. |
| S2 | Exact hard-core gas, $\lvert a(A)\rvert\le h^{\lvert A\rvert}$, $J^{6L^3m}$ cancels between $2\log Z_m$ and $\log Z_{2m}$ (31) | Holds |
| S3 | Leaf lemma: in a polymer of nonzero activity every vertex of a cut graph has degree $\neq1$ (33) | Holds. The temporal link at $(x,j)$ lies only in the vertical plaquettes of cut $j$ on edges at $x$; integrating it at a leaf gives zero. Checked combinatorially: each temporal link lies in exactly 6 plaquettes, all vertical at its own cut. |
| S4 | Girth 4 for $L\ge4$ (33) | Holds; checked for $L=4,\dots,8$. Fails at $L=3$ (27 straight triangles), so $L\ge4$ is necessary for the exponent 4. |
| S5 | Plaquette degree $d=20$; at most $d^{2(k-1)}$ connected sets of size $k$ through a plaquette (35) | Holds for $m\ge3$ (checked). At $m=2$ the degree is 19. |
| S6 | Cluster expansion with weight $\lvert A\rvert$ and tilted majorant $D^{-\lvert A\rvert}$ (35) | Holds; see below. |
| S7 | Good lists cancel between base and double cover (39) | Holds; see below. |
| S8 | Each bad list has $\sum_i\lvert A_i\rvert\ge4m$ (41) | Holds: each projected cut carries at least four vertical plaquettes of one nonzero member. |
| S9 | Bound (1) with prefactor $24=2\cdot6+12$ (41) | Holds. The sharper prefactor $12$ without the factor $m$ also holds (finding 1). |
| S10 | $H_m\ge0$ (41) | Holds. The physical transfer is positive and $Z_{2m}=\sum\lambda_i^{2m}\le(\sum\lambda_i^m)^2$. |
| S11 | Seed numbers at $\beta=10^{-4}$ (41) | Hold exactly; Rust check, section C. |
| S12 | At order $4m$: exactly one tube polymer in the base, nothing in the cover (43) | Holds; see below. |
| S13 | Tube activity $(\beta/4)^{4m}+O(\beta^{4m+1})$, multiplicity one (45) | Holds; see below. |
| S14 | $N_4(L)=3L^3+\mathbf 1_{L=4}3L^2$ (19) | Holds; two independent counts (the author's path enumeration and my common-neighbor formula). |
| S15 | $(\lambda_1/\lambda_0)^m\le e^{H_m}-1$, hence $\lambda_1/\lambda_0\le(Dh)^4$ (49) | Holds. With $s_m=1+\sum_{i\ge1}r_i^m$, $s_{2m}\le s_m$ gives $H_m\ge\log s_m$. |
| S16 | $C_\beta(0)=\tfrac14+O(\beta)$, $C_\beta(1)=\tfrac14(\beta/4)^4+O(\beta^5)$ (54, 58) | The leading coefficients hold. The uniformity of the remainders in $L$ is asserted qualitatively (finding 4). |
| S17 | $e^{-\Delta}\ge C_\beta(1)/C_\beta(0)$ (60) | Holds, by the spectral measure of the centered word. |
| S18 | Infinite-volume local limits, density, simple vacuum (56, 60, 62) | Read; not rederived in full (Not done). |

**S6.** Two polymers are incompatible if they share a link. A polymer $A'$ incompatible with $A$ contains one of at most $(d+1)\lvert A\rvert=21\lvert A\rvert$ plaquettes. Therefore
$$\sum_{A'\not\sim A}D^{-\lvert A'\rvert}e^{\lvert A'\rvert}\le21\lvert A\rvert\sum_{k\ge1}400^{k-1}(e/D)^k=21\,S\,\lvert A\rvert\le\lvert A\rvert ,$$
which is the Kotecký–Preiss condition with $a(A)=\lvert A\rvert$. The pinned bound $\sum_{X\ni A}\lvert\Phi_D(X)\rvert\le D^{-\lvert A\rvert}e^{\lvert A\rvert}$ follows from the Penrose tree bound and induction on tree height, as the note says (the standard theorems are cited from memory, unverified). The induction itself I rederived. Summing over $A$ through a plaquette $p$ gives $\sum_{X:\,p\in\cup X}\lvert\Phi_D(X)\rvert\le S$. The certified values are $(d+1)S\le0.059420$ and $400e/D\le0.53092$ (check, section A). The condition is far from tight: $D=1145$ already satisfies it.

**S7.** A list whose union misses the projected cut $c$ does not wind in time. Its preimage under the twofold covering consists of two disjoint isomorphic copies inside the two cylinders obtained by deleting cuts $c$ and $c+m$. No link is shared between the two cylinders: the spatial links of slice $c+m$ and slice $c+m+1$ are distinct. The lifts therefore have the same activities, incompatibility graph and factorial. Conversely, a cover list missing both $c$ and $c+m$ lies in one cylinder and projects isomorphically. The lift does not depend on which missed cut is used: for a list missing $c_1<c_2$, both choices produce the same two preimages. So the "first missed cut" in line 39 is a convenience, not a source of double counting.

**S12–S13.** At total size exactly $4m$ the union has exactly four vertical plaquettes at each cut, no horizontal plaquette, and no overlaps. Two members meeting the same cut would need eight plaquettes there, so each cut belongs to one member. A vertical-only nonzero member must repeat its edge set at the next cut: otherwise a spatial link at the intervening slice occurs once. It is therefore a full tube; in the cover a full tube costs $8m$. Its leading activity is as follows. With $v=\beta\chi/2+O(\beta^2)$, integrate for each edge $x\to y$ of the cycle the $m$ spatial links, using $\int\chi(AU)\chi(U^{-1}B)\,dU=\chi(AB)/2$. This gives $(1/2)^m\chi(W_x)\chi(W_y)$, where $W_x$ is the Polyakov line at $x$. Over the four edges each vertex appears twice. Then
$$a(\text{tube})=(\beta/2)^{4m}\,2^{-4m}\prod_{x\in C}\int\chi(W_x)^2\,dW_x+O(\beta^{4m+1})=(\beta/4)^{4m}+O(\beta^{4m+1}).$$
The same holds for the straight winding four-cycles at $L=4$. With the factor 2 from $2\log Z_m$ this is (2).

The SU(2) single-square model (check, section G) computes $H_m$ as an exact power series from the Bessel coefficients. It includes the horizontal face at every slice and all capped histories. The coefficients vanish below $\beta^{4m}$, and the leading coefficient equals $2\cdot4^{-4m}$ for $m=3,4,5$. The series does not change when the truncation is doubled.

### 3. Independent check (Rust, exact rationals)

    cd ledger/evidence/YM-R104r
    cargo build --offline -j 1 --release --target-dir <private folder>
    <private folder>/release/ym-r104r-check > check.txt   # 0.41 s, 3.8 MB; ends "ALL ASSERTIONS PASSED"

Every inequality is decided by `assert!` on exact rationals. The constant $e$, $h(\beta)$ and the logarithms enter through certified enclosures (Taylor sums with Lagrange remainder; alternating or artanh series with explicit tails). No floating point is used. Decisive outputs (from `check.txt`):

- A: $S\in[2.829517905,2.829517906]\cdot10^{-3}\le11/3792$; $(d+1)S\le5.9419876\cdot10^{-2}$.
- B: $\beta_*=\tfrac12\log(1+1/2048)=2.4408103975067\ldots\cdot10^{-4}$.
- C: $h(10^{-4})=2.0002000133340\ldots\cdot10^{-4}\le1/4999$. At $L=2m$, bound (1) is at most $9.82515\cdot10^{-4}$ at $m=3$ and $8.74395\cdot10^{-5}$ at $m=4$. The note's majorant $192\cdot\tfrac{11}{3792}\cdot3^4(2048/4999)^{12}=1.008491844\cdot10^{-3}<1/45$. The one-step ratio is $(4/3)^4(2048/4999)^4=8.903119623\cdot10^{-2}<1$.
- D: largest $\beta$ for the seed at $L=2m$ for all $m\ge3$: $1.296754606\cdot10^{-4}$ from (1), $1.505548216\cdot10^{-4}$ from the sharpened form. Brackets of width below $10^{-14}$. At the lower end the bound and its monotonicity in $m$ are certified with upper enclosures; at the upper end the $m=3$ bound is certified to exceed $1/45$.
- F: girth 3 at $L=3$ and 4 at $L=4,\dots,8$. Four-cycle counts equal $3L^3+\mathbf1_{L=4}3L^2$ (240, 375, 648, 1029, 1536). Plaquettes number $6L^3m$, with degree exactly 20 for $m\ge3$ (19 at $m=2$). The link incidences are 6 vertical at the own cut for a temporal link, and 4 horizontal plus 2 vertical for a spatial link.
- G: $H_3[\beta^{12}]=1/8388608=2\cdot4^{-12}$, $H_4[\beta^{16}]=2\cdot4^{-16}$, $H_5[\beta^{20}]=2\cdot4^{-20}$, all lower coefficients zero. The vacuum correlation on the same model: $C(0)=\tfrac14-\tfrac1{32}\beta^2+\dots$ and $C(1)=\tfrac1{1024}\beta^4-\tfrac5{12288}\beta^6+\dots$, i.e. $\tfrac14(\beta/4)^4$ at leading order. Periods 5 and 6 agree through $\beta^8$.
- H: at $\beta=10^{-4}$ the explicit bound gives $\Delta\ge4\log(4999/2048)\ge3.5694967$, against the leading-order value $4\log(4/\beta)=42.386538$. The explicit ratio is $\Delta/\lvert\log\beta\rvert\ge0.387553$.

### 4. Attempts to break the result

- Small sizes. $L=3$ breaks the exponent (girth 3), and the note excludes it. $L=4$ adds the $3L^2$ windings, which the note includes. $m=2$ lowers the plaquette degree to 19, so (1) is not endangered there; the note's restriction to $m\ge3$ appears to be convenience (question 2).
- Ends of the window. As $Dh\uparrow1$, (1) stays true but tends to $24S\,L^3m$. The seed fails at $m=3$ above $\beta_{\rm seed}$; between $\beta_{\rm seed}$ and $\beta_*$, (1) holds but does not give $1/45$.
- Quantifiers. (1) holds for all $L\ge4$, $m\ge3$; it is extensive ($L^3$) and not uniform in $L$, as $H_m$ itself must be, since $H_m\sim6L^3(\beta/4)^{4m}$. The gap bound is uniform in $L$. (2) is a fixed-box statement, and the note says so (line 45).
- Constants quoted from other packets. None enter the proof. The comparison with YM-R96 (line 14) was checked at ddee775 (finding 3). The seed definition $2\log Z(t;2t,2t,2t)-\log Z(2t;2t,2t,2t)\le1/45$ was checked in `notes/YM-O09-claude-series-review.md` line 34; it matches $H_m$ at $L=2m$.
- Claimed reviews. The note claims no review that does not exist: line 27 says "pending independent review", which is accurate.
- Loss in the constant. At $\beta=10^{-4}$, $L=6$, $m=3$, the leading term of $H_3$ is $2\cdot648\cdot(2.5\cdot10^{-5})^{12}\approx7.7\cdot10^{-53}$ (floating arithmetic). Bound (1) gives $9.8\cdot10^{-4}$. The method is lossy by about $(16384)^{12}$, from $D$ and from $h\approx2\beta$ against $\beta/4$. This loss is the reason for the tiny window.

### 5. Findings

1. **(lines 10–12, 41; optional sharpening.)** Every bad list meets cut 0 in the base, and cut 0 or cut $m$ in the cover. Rooting at the $3L^3$ vertical plaquettes of one cut instead of all $6L^3m$ plaquettes gives
   $$0\le H_m\le 2\cdot3L^3S\,x^{4m}+6L^3S\,x^{4m}=12\,S L^3 (Dh)^{4m}.$$
   This removes the factor $m$ and halves the constant, and it moves the seed window from $1.2968\cdot10^{-4}$ to $1.5055\cdot10^{-4}$.
2. **(lines 10, 14; change requested.)** The note states the window only as $0<Dh<1$ and shows the seed only at $\beta=10^{-4}$. It should state $0<\beta<\tfrac12\log(1+1/2048)=2.44081\cdot10^{-4}$ for (1), and $0<\beta\le1.29675\cdot10^{-4}$ for the seed at $L=2m$ and all $m\ge3$. A figure such as $3.6\cdot10^{-3}$ does not occur in the pinned note, and the note's argument does not reach it. Within the method, the smallest admissible $D$ is 1145 (window $\beta<4.365\cdot10^{-4}$). An optimized Kotecký–Preiss weight $a\lvert A\rvert$ with $a=41/200$ gives an admissible tilt $y\ge1/616.76$ (window about $\beta<8.10\cdot10^{-4}$; check, section E). Beyond that one needs a lattice-animal bound sharper than $400^{k-1}$, or the sharper single-link bound of finding 7. Neither is in the note.
3. **(line 14; wording.)** "The useful coupling range of YM-R96 extends much farther" is true but incomplete. YM-R96 (ddee775, note line 5) gives the seed only for $m\ge65$ at $\beta=0.16$ and $m\ge433$ at $\beta=0.168$. YM-R104 gives it for every $m\ge3$, but only for $\beta\le1.3\cdot10^{-4}$. The two results are complementary; the sentence should say so.
4. **(lines 21–25, 51–62; wording.)** "The bounds establishing (3) are uniform in $L\ge4$" holds explicitly only for the lower half, $\Delta_L\ge4\log(1/(2048h))$. The upper half uses Cauchy estimates on an unspecified polydisk. The note should say that $\limsup\Delta/\lvert\log\beta\rvert\le4$ is qualitative, with no explicit $\beta_1$ below which $\Delta\le4\log(4/\beta)+c$. Since $h\ge2\beta$, the explicit lower ratio stays below $4-4\log4096/\lvert\log\beta\rvert\approx4-33.27/\lvert\log\beta\rvert$. It is $0.3876$ at $\beta=10^{-4}$ and exceeds 2 only for $\beta<6\cdot10^{-8}$.
5. **(lines 27, 64–66; protocol.)** The note has no separate Labels or "Not done / not checked" sections (06-AGENT-PROTOCOL §5, lines 100–106). The labels are inline in line 27. The parts not done (explicit analyticity radius, infinite-volume reconstruction details) are not listed.
6. **(line 5; question, not an error.)** $L\ge4$ is necessary for the exponent 4 (S4). $m\ge3$ does not appear to be needed for (1): the leaf lemma uses only temporal links, and the degree bound $d\le20$ holds at $m=2$.
7. **(line 31; optional.)** $\lvert v\rvert\le h=e^{2\beta}-1\approx2\beta$ is crude. From $J=\sum_k(\beta/2)^{2k}/(k!(k+1)!)\in[1,e^{\beta^2/8}]$ (using $(k+1)!\ge2^k$), one gets $\lvert v\rvert\le e^{\beta+\beta^2/8}-1\approx\beta$. That would roughly double every window above. The Bessel series for $J$ is consistent with the check (section G prints $a_0=1+\beta^2/8+\beta^4/192+\dots$).

### 6. What the result does not give

Every statement is at fixed bare coupling $\beta\le2.44\cdot10^{-4}$, deep in the strong-coupling region. The gap there is about $4\lvert\log(\beta/4)\rvert\approx42$ in lattice units, so the correlation length is a small fraction of a lattice spacing. The seed $H_m\le1/45$ is obtained at a fixed bare coupling and at $L=2m$ lattice units. It is not the seed of the conditional theorem, which asks for $\kappa\le1/45$ at a fixed physical length along the regulator sequence. Nothing here reaches the logarithmically tuned weak-coupling trajectory, a continuum limit, or a mass in physical units. The note says this correctly (line 25).

## Not done / not checked

- The infinite-volume paragraphs (lines 56, 60, 62) were read but not rederived in full: local limits along the exhaustion, density of word vectors, simplicity of the infinite-volume vacuum. I checked by hand only the counting condition with degree 22 and activity $1/4096$ per label ($23\cdot(e/4096)/(1-484e/4096)\approx0.023<1$).
- No explicit radius for the complex-$\beta$ polydisk was derived (finding 4).
- The Penrose tree bound and the Kotecký–Preiss pinned-cluster bound are cited from memory (unverified). I rederived the tree induction the note uses, not the literature statements.
- The single-square SU(2) model checks the tube mechanism and its Haar values, not the four-dimensional lattice. The four-dimensional leading coefficients rest on the paper argument of §2.
- The source of the figure $3.6\cdot10^{-3}$ was not located; it is not in the pinned note.
- Nothing is kernel-checked.

## Questions for the PI

1. Should YM-R104 adopt the $m$-free form $12\,S L^3(Dh)^{4m}$ (finding 1) and state both windows in $\beta$ (finding 2)?
2. Is $m\ge3$ required anywhere in the argument, or can (1) be stated for $m\ge2$ (finding 6)?
3. The limit (3) is the classical strong-coupling glueball mass $-4\log(\beta/4)$ (from memory, unverified: Osterwalder–Seiler 1978 for the gap; Münster 1981 for the leading term). Should the note cite it as a benchmark?
