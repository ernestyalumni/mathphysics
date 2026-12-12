# YM-A07A08s | Statement audit of the finite transfer and vortex estimates

## Result

**Accept** the A07 and A08 abstract declarations within their hypotheses. The earlier replay records match the submitted source and transcripts.
A07 gives the spectral weight at physical length $LM$ and a small full-period tail. The original R48 observable rows need a further argument.
The stronger reading as a uniform one-lattice-step bound fails even for all-box transfer data satisfying all four seeds.
A08 supplies two conditional records. A10r subsequently binds both to explicit finite SU(2) integrals for $\beta>0$.
The initial physical seed and the attachment to a selected continuum theory remain separate obligations.

## Labels

* **Kernel-checked** in the archived Lean 4.35 replays are `YMA07.nominated_native_margin`, `YMA07.frequent_native_rows`, `YMA08.r112_hyp`, `YMA08.r118_from_paired_kernel`, `YMA08.missing_common_center` and the other explicitly cited declarations in those packets. The finite binding is recorded separately in `YM.GraphWilson.Seam.Audit.both_inputs`.
* **Reproduced** here are the byte comparisons, arithmetic and field checks below. A07r and A08r were kernel replays. The present note adds a content review and records the limits of the separate Opus 5.5 source readings.
* **Conjectured** under the program's convention are the additional hand controls and cross-packet compositions, including `notes/YM-A07A08s-seed-scales.md`. **Inconclusive** on the truth of the physical seed.

## Evidence

The original tasks are `tasks/YM-A07.md` and `tasks/YM-A08.md`. References below use `mathphysics@9509291e` under the Yang–Mills plan, with `A07/Foo` denoting `ledger/evidence/YM-A07/Foo.lean` and similarly for other packets. The A07 and A08 sources are unchanged from `ccfeb22a` and `233d8f7d` respectively. For the separately archived A06, A10, A10r and R134L/S directories use the tree identifiers in `ledger/evidence/YM-A07A08s/static-audit.md`. That receipt contains the comparison commands, output and response digests. Source statements were examined by line number with `nl -ba`, or `git show "$tree:$file" | nl -ba`.

### A07. What survives the limits

For a positive integer box $x$ let $D_ix$ double side $i$, $g=\log Z$, $p_i(x)=2g(x)-g(D_ix)$. The four seeds use the four permutations with side $b$ in direction $i$ and all three other sides $2b$. Each doubled box is the same cube of side $2b$ (`R56/BoxRules:49–54,151–157`). All costs must be $\le1/45$ on **one** regulator.

In `A07/Regulator:19–27`, positive $Z$ is supplied separately. `HasTransfers` requires a sequence for every positive box and axis, including sides 1 and 2. At fixed transverse lengths, the same finite complex positive semidefinite matrices $K_q$ provide
$$
 \operatorname{Re}\operatorname{Tr}K_q^t\longrightarrow Z(x[i:=t])
 \qquad(t=1,2,\ldots).
$$
The dimension can vary with $q$. There is no division by dimension. No rate, uniform choice across boxes or assertion at $t=0$ occurs. A factor $c^t$ cancels in a doubling cost but would change the specified trace target.

**Pressure and collision.** In `A07/Transfer:13–15,47–52,61–65,104` the finite inequality $(\sum\lambda^v)^s\le(\sum\lambda^s)^v$ for $1\le s\le v$ gives coordinatewise decrease of $g(x)/\prod x_i$ after the two limits. For $u_i=\lambda_i^t$ and $A,B,C$ the sums of $u_i,u_i^2,u_i^4$, respectively,
$$
 A^2-B=2\sum_{i<j}u_i u_j,\qquad
 2(B^2-C)=4\sum_{i<j}u_i^2u_j^2\le(A^2-B)^2.
$$
This gives nonnegative cost and a bound on the next cost by $-\log(1-(e^p-1)^2/2)$ when the logarithm has positive argument. The actual scalar comparisons give $(29/50)p^2$ for $p\le1/9$ and $(5/8)p^2$ for $p\le3/16$ (`A07/Regulator:56–99,108–161`).

**Corrected mixed boxes.** The exchange rule is $p_i(D_hx)=2p_i(x)-2p_h(x)+p_h(D_ix)$. In the last term shorten the $h$ side first so its own doubling estimate applies. This gives the iteration $A\mapsto2A+(29/50)A^2$ on the one-short boxes (`R56/BoxRules:18–20,96–149`). Starting at $\kappa\le1/45$, the successive coefficients multiplying $\kappa$ can be taken as
$$
 c=(1,2013/1000,408/100,838/100).
$$
The first three inputs are within $1/9$, and $8.38/45<3/16$. Thus the final contraction gives $(5/8)(8.38)^2=43.89025<44$, accounting for the constant in `R56/BoxRules:212–246`. With $z_j=(44/45)^{2^j}$ the allowance $z_0/44=1/45$ propagates to $z_{j+1}/44=44(z_j/44)^2$.

For a bracket $4r\le N<8r$, $r=2^k b$, set $j=k+1$, $m=2r$, $z=z_j$. At the four steps for the cube of side $m$, the preceding short boxes have the current side $r$, earlier sides $4r$ and later sides $2r$. The weighted sum with weights $1,1/2,1/4,1/8$ telescopes to twice $m^4$ times the cube pressure drop. The two cube scales $m,2m$ have squared allowances $z/44^2,z^2/44^2$. For $X=(m,N,N,N)$, both $X$ and $D_0 X$ lie between the $m$ and $4m$ cubes. Hence
$$
 S=\sum_{h=0}^3 c_h^2/2^h=31931469/2000000\le15(21/20)^2,\qquad
 p_0(X)\le\frac{(5/8)S}{44^2}(64z+4z^2)
 \le\frac{22491}{61952}z<\frac38 z .
$$
The slack is $741/61952$ in the coefficient. This checks `notes/YM-R127-native-periods.md:15–36` against `A07/MixedBox:17–23,44–104,123–138` and `A07/Pressure:30–89`.

**Finite spectrum.** Since $(1+3z/5)(1-3z/8)\ge1$, the limiting trace ratio minus one is at most $3z/5$. The sampled ratio minus one is eventually $<3z/4$ with positive denominator (`A07/Pressure:90–113`). Normalize by the top eigenvalue, choose a top index $o$, and put $S_m=\sum_{i\ne o}w_i^m$. Then
$$
 S_{2m}\le\min(S_m,S_m^2),\qquad
 1+S_m\le\frac{(1+S_m)^2}{1+S_{2m}}<1+3z/4.
$$
Taking the $2^j$-th root yields $w_i^b\le44/45$ off the top. The top is consequently simple and the full-period tail is $\le S_{2m}<9z^2/16$. This includes the boundary $N=4b$ and odd $N$ (`A07/NativeMargin:13–25,34–66`, `MatrixMargin:63–75`, `NativeRows:11–16,38–71`).

**Filter order.** For fixed $L>0$ one needs eventual $M>0$, $P\to\infty$, and frequent simultaneous positivity, transfers and seeds. Set $b=LM$, $N=PM$. For each $\varepsilon>0$, frequently there is a bracket and a nonempty set of possible strip quadratures. For **each** nominated quadrature, eventually in its index the margin holds with tail $<\varepsilon$. The `ok` clause intersects another eventual predicate on that index. In particular `ok = True` recovers the margin. `bracket_recedes` is used here, while `bracket_tendsto` is a separate result. No mesh divergence or common cutoff over quadratures is assumed (`A07/Geometry:36–55,78–86`, `NativeRows:76–109`).

### A07. Hand controls and original attachment

1. **An inner index need not be uniform.** Let $Z=1$ on all boxes. For any cutoff $R$ take $K_q=I_2$ before $R$, then $\operatorname{diag}(1,0)$. All positive-time trace limits are one, and every seed vanishes. Before $R$ the tied top violates the margin. Taking $R=P^2$ independently at each regulator shows why an arbitrary diagonal choice $q=P\to\infty$ need not work.
2. **All four seeds allow a one-step level approaching one.** `A07/Controls:8–12` uses $(1,49/50)$ and $b=64,j=1$ for the ratio premise alone. For the full abstract hypotheses take $L=1,b=M,N=PM$ and
   $$
   Z_M(x)=1+\exp(-\prod_i x_i/M^4),\qquad
   K_i=\operatorname{diag}\left(1,\exp(-\prod_{h\ne i}x_h/M^4)\right).
   $$
   Use this matrix for all $q$ at the given transverse lengths. Every trace identity is exact. Each seed is $2\log(1+e^{-8})-\log(1+e^{-16})\le2e^{-8}<1/45$. The normalized strip level is $w=e^{-P^3/M}$. For $M=P^4$ it tends to one, whereas $w^M=e^{-P^3}$ and $w^N=e^{-P^4}$. The same obstruction holds with $P=4(k+1)$ and $M=3^\ell$ on the ordered filter taking late periods and then late meshes, since eventually $M\ge P^4$ at each fixed period. A fixed orthogonal change to the sum and difference basis even makes every entry strictly positive. This is an abstract control, with no Wilson identification.

The initial Opus reading left the full-seed obstruction open. The supplemental reading checked the $M=P^4$ construction. The earlier interpretation had treated the scale in the exponent of $Z_M$ as fixed when varying $M$.

**Correction to the A07 opening.** The output has exactly the weight in `R48/Rows:12–25` at $t=LM$. The existing `RectanglesAtScale` in `R48/SelectedRows:21–28` additionally demands $N=2^{j+1}b$, a limiting ratio excess at most $2z_j/44$, and the tolerance test $(3z_j/44)^2\le\delta$. The A07 conclusion does not establish that predicate. The original selection needs the actual `wilsonQuad`, joint tests at both shifts, reflected mean and pair errors with fixed constants and half-period identities. `limit_from_rows` at `R48/Rows:27–37` asks for a row at each tolerance. The paper substitution in `YM-A07A08s-seed-scales.md` §3 retains those inputs, with evenness from the original schedule. No Wilson integral or selected table was instantiated by the A07 replay itself. Its project import from earlier packets is `R56/BoxRules`, with earlier collision and spectral arguments adapted locally.

### A08. Audit of the two records

Use indices $0,1,2,3$ in the formulas. The field suffixes $1,2,3,4$ are one-based. `Along Z i` requests the A07 quadrature for each positive box in axis $i$. `Swap Z i` means exchanging axis 0 with $i$. The chosen extension sets the output logs and flux to zero if any side vanishes. Doubling or permuting sides preserves that condition, so all costs involving a zero face vanish. The target records quantify over natural sides and do not specify that convention themselves (`A08/ZeroFaces:13–26,41–58,76–109`).

**R112.** `A08/ZeroFaces:96–109` requires positivity, `Along Z 0` and the three swaps. The target `R112/SeedAllWidths:69–76` consists of those three log symmetries, nonnegative first cost, own-axis monotonicity and the sharp $29/50$ estimate below $1/9$ inclusive. For the monotonicity, put $D=\sum u_i^3$ in the A07 notation. Cauchy–Schwarz gives $B^2\le AD$, $D^2\le BC$, hence $B^3\le A^2 C$ including $B=0$. Pass to the three positive targets and take logs. No smallness is used in this step (`A08/AxisCost:12–15,24–51,88–118`).

**R118.** `A08/PairedKernel:48–71` takes $0<V<Z$ on positive boxes, both swaps of axes 0 and 1, ordinary transfers of $Z,V$ on axes 2 and 3, and paired transfers at axis 0. The involution $c_q$ preserves $K_q$ under simultaneous replacement of both indices. The signed closure is the real part of $\sum_a(K_q^t)(c_q a,a)$ tending to $V$ for every $t>0$. The **same** matrix powers have ordinary traces tending to $Z$. The permutation matrix $J$ is self-adjoint, commutes with $K_q$ and squares to one. The orthogonal projections $P_\pm=(I\pm J)/2$ give positive compressions $P_\pm K_q=P_\pm K_qP_\pm$ with powers $P_\pm K_q^t$ at positive times. This yields transfers for $E=(Z+V)/2$ and $O=(Z-V)/2$ (`A08/Seam:15–32`, `Center:15–74`). Strict odd-sector positivity uses $V<Z$ separately. For example $c_q$ equal to the identity realizes $V=Z$.

The following is the field order in `R118/WideTori:64–66,144–156` and `A08/FieldBridge:22–38,40–67`.

| Fields | Check |
|---|---|
| `le` | $F^v\le F$ follows from $V\le Z$ on positive boxes. |
| `f3, f4` | Ordinary transverse costs of $F$ are nonnegative. |
| `v3, v4` | Each transverse `Tr` for $F^v$ requires nonnegativity and the sharp doubling estimate when the cost is $\le1/9$. |
| `rho_nonneg, rho_le, le_rho` | With $\rho=O/E$ the log difference is $2\operatorname{artanh}\rho$. It is at least $2\rho$ and at most $2\rho/(1-\rho^2)\le2.01\rho$ for the upper comparison when $\rho\le1/100$. |
| `base, plane` | Conditional on the periodic first cost $p\le1/200$ at $(n,2n,c,d)$, the bounds are $1/300$ there and $1.02\rho^4$ at $(2n,4n,c,d)$. |

**The $p/2$ step.** On the positive starting rectangle let $A=E,B=O$, and $C,D$ be the two values after doubling the first side. Positive sector traces give $C\le A^2,D\le B^2$. Write $r=B/A<1$ and $T=e^p=(A+B)^2/(C+D)\le200/199$. Thus $2r\le(T-1)(1+r^2)$. First $r\le1/199$, then $r\le(1+1/199^2)/398<1/300$. Also $TC\ge(A+B)^2-2B^2\ge A^2$, giving neutral cost at most $p$ (`A08/FluxScalar:52–87`).

For the fixed transverse sides, the two sector logs have `TwoDir` by axis-zero transfers and plane symmetry. In `R107/TwoDirectionAt:303–316` take $\kappa=p/2\le1/400<1/38$, initial floor $v=\log E-\log O$ and one scale step. The neutral hypothesis is precisely cost $\le2\kappa$. Reversing sign yields
$$
 \log\rho(2n,4n,c,d)\le4\log r+(68/25)p.
$$
Since $(68/25)p\le17/1250$, the exponential factor is at most $1250/1233<1.02$. Both odd-direction nonnegativity statements occur in the underlying step (`R107/TwoDirectionAt:75,164–178`). The odd sector needs no small seed. See `A08/SectorPlane:19–36,52–110` for the application and zero cases.

### A08. Hand controls on the premise set

* For the submitted `A08/Countermodel:22–72`, $Z=1,V=2^{-\prod x_i}$, the box $(1,2,1,1)$ has $p=0$ and $\rho=3/5$. More directly, a common seam would give $E(1)=5/8$, $E(2)=17/32>25/64=E(1)^2$, impossible for positive trace limits. Separate ordinary transfers do not imply the paired input.
* Conversely a valid paired slice with eigenvectors proportional to $(1,1),(1,-1)$, eigenvalues $1,1/2$ and the exchange involution gives $V(t)=1-2^{-t}$. Then $V(2)=3/4>V(1)^2$. The signed closure need not be an ordinary positive transfer along the marked axis.
* The transverse premises carry independent information. Put $Z=z(c),V=v(c)$ for positive sides $(a,b,c,d)$. Take $K=I_z$ on axis 0 and an involution fixing $v$ indices and swapping all others in pairs. With $v=1$, $z=3$ except $z(2)=11$, the axis-2 periodic cost at $c=1$ is $\log(9/11)<0$. With $z=5$, $v=1$ except $v(2)=3$, the axis-2 twisted cost there is $-\log3<0$. In each case the other function has constant positive integer levels on that axis and both have them on axis 3. Swapping the transverse coordinates gives the other two failures. Full R112 exchange symmetry for $Z$ is extra information beyond the plane swap in R118.
* A paired input is sufficient for the sector transfers. Algebraically the reverse construction also works for these abstract matrices. Pad the separate sector matrices at each index with zeros to equal size, take their direct sum and conjugate by the two-by-two normalized sum and difference transform on the copies. Swapping the copies then gives the required involution and the signed difference of traces. Zero padding preserves every positive-time trace. This construction alone gives no geometric interpretation of the swap.
* The target record is weaker. For constant $Z=2,V=1$, all separate ordinary transfers exist, $\rho=1/3$ and $\log 2\ge2/3$. The positive-box plane and base antecedents fail, and the other record fields hold with the stated zero extension. Yet $O=1/2$ cannot have a positive transfer since $1/2>(1/2)^2$. Thus a common seam is not necessary for every instance of `YMR118.Hyp`.

### What the later finite attachment settles

**Correction to the A08 opening and table.** A08's $Z,V$ are arbitrary functions. R54–R57 were intended physical sources, with no direct import in A08. The initial review's broader claim that this binding was missing in every toolchain is outdated. The following separate results concern the staged October definitions.

1. `A10/WilsonAttachment:39–57,72–124` gives positivity and the swaps, `ordinary_axes` for A07, transverse positivity for the marked partition and the paired SU(2) sample at $\beta\ge0$. `A10/StrictWilson:18–37` and `A10r/FiniteCheck:15–48` give $0<V<Z$, both records and $0<\rho<1$ on positive sides for SU(2) at $\beta>0$.
2. The stack agrees with `notes/YM-R107b-seed-implies-tube-area-law.md:39–41` and `notes/YM-R118-wide-tori-area-law.md:7–9` after indexing from zero. By `R54/GraphTorus:15–19` each site has six based terms. In `A10/FieldVortex:20–32` the price $1-a_0$ becomes $1+a_0$ exactly on the $(0,1)$ plaquettes based at $x_0=x_1=0$, where $a_0=\operatorname{ReTr}U/2$. Against the convention using the Boltzmann weight $\exp(\beta\sum a_0)$ with the corresponding sign change, **both** integrals acquire $e^{-6\beta\prod x_i}$. This cancels in $\rho$, the log difference and every doubling cost. It must be retained when identifying raw traces. The probability Haar and price conventions are in `OpenAI-YM-20261028@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Gauge/MatrixGroup.lean:73,112,186–191`, `YM/Next/FOUNDATIONS/SU2.lean:35–39`, `R54/GraphTrace:11–12` and `R55/AxisCut:73–76`.
3. At $\beta=0$ both probability integrals are one. The strict input fails and the odd log is unavailable. The abstract records still hold directly with $F=F^v=\rho=0$, by evaluating every field. This degenerate case gives no strictly positive flux.
4. `R112/SeedAllWidths:343–346` still takes an initial cost $\le\kappa\le1/80$. `R118/WideTori:295–304,487–496` has separate plane and two transverse cost families. At the particular dyadic grid of `all_widths`, A06 already derives those families from the one $1/80$ seed. The companion note distinguishes that grid from arbitrary schedules and shows where the same seed can be obtained at a **larger** length. A numerical bound $\le1/45$ alone is weaker at the original length.

## Not done / not checked

**GAP:** No joint build links A07's row output to the pinned October selected table in this audit. The separate R134S `RowLimit:17–30,52–88` and `ReturnHeat:21–49` route already handles common graph samples under its own assumptions. It takes eventual $2n=PM$, diverging $P,M$, and simultaneous first, pair and fourth controls in `HaarData:22–27`. That input and the frequent physical seed are not supplied by A07 or A08.

**GAP:** This review performed static checks only. No independent compilation, complete October or November source comparison, continuum reconstruction, uniqueness or nontriviality theorem follows. A finite flux bound alone does not establish a physical mass gap.

## Resume here

The two conditional readings of `notes/YM-A07A08s-seed-scales.md` and subsequent source corrections are recorded in `ledger/evidence/YM-A07A08s/static-audit.md`. For a joint formalization, first instantiate the exact positive-box functions and keep the zero extensions at the record boundary. Then check the scale change, transverse swap and nominated R48 sample as separate declarations.
