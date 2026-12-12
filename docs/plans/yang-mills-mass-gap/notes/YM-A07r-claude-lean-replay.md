# YM-A07r. Independent review of YM-A07: native-period strip and finite-row margins

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignments 16 and 19, tracker 125). Reviewed: [YM-A07](YM-A07-native-margin.md) and its Lean evidence at commit `22ef99dc`. The November construction was compared as text only.

## Verdict

**Accept, as a conditional theorem.**

- The kernel replay is byte-identical to the recorded audit.
- Every step of the argument was rechecked by hand, and the exported statements say what the note says.
- Two adversarial controls confirm that the positivity premise and the threshold $\frac1{45}$ are both used.
- No physical premise is discharged by this packet. The four seed bounds remain the open input. The transfer premise holds for the periodic Wilson theory by known facts, but is not yet proved in the kernel.
- A07 does not establish the November hypothesis `RectanglesAtScale`: its strip bound is about eight times weaker than that hypothesis's tolerance. It replaces that hypothesis at the row selection, which therefore has to be proved again (Section 4).

## 1. Replay

- Command: `ledger/evidence/YM-A07/check-native.sh` in the pinned offline image `claw-work/lean-agent:lean4.35.0-mathlib`, local ID `sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa`, Lean 4.35.0.
- Settings: no network, a read-only root, one CPU and a 6 GB memory cap, with the evidence tree mounted read-only and a fresh temporary output directory. The run took 86 s.
- Result: 10 files compiled. The transcript ([replay.txt](../ledger/evidence/YM-A07r/replay.txt), SHA-256 `f087f818acb8c04b0125e592d1062b5e2e36d3ac1ee2dbf1af04ce3416f25c9e`) is byte-identical to the recorded `ledger/evidence/YM-A07/lean-audit.txt`, including the SHA-256 of every source file.
- Axioms: every reported declaration depends only on `propext`, `Classical.choice` and `Quot.sound`; `YMA07.bracket_tendsto` depends only on `propext` and `Quot.sound`.
- A scan of the sources finds none of the following: `sorry`, `admit`, an `axiom` declaration, `native_decide`, `implemented_by`, `unsafe`, `opaque`, `extern`.

## 2. The exported statements and their premises

**Premises.** All the premises are hypotheses of the theorems; there is no unproved field inside a structure.

| Premise | Content | Status for the Wilson theory |
|---|---|---|
| `zp` | $Z(x)>0$ for every positive box $x$ | true: the integrand is positive |
| `HasTransfers` | For every positive box $x$ and axis $i$, an `AxisQuadrature`: finite positive semidefinite complex matrices $K_q$, of any dimension, with $\operatorname{Re}\operatorname{Tr}K_q^t\to Z(x\text{ with side }i\text{ set to }t)$ for **every** $t\ge1$, on the **same** sequence and without normalization | true by known facts, not proved in the kernel (see below) |
| `seed` | $2\log Z(b_i,2b,2b,2b)-\log Z((2b)^4)\le\frac1{45}$ for the four short directions | open: this is the seed |
| `mesh`, `escape`, `good` | $M>0$ eventually; $P\to\infty$; the three premises above hold **frequently**, at $b=LM$ | schedule |

The transfer premise holds for the periodic Wilson theory for the following reasons:

- The transfer operator along any axis is self-adjoint and positive (Lüscher). Restricted to gauge-invariant states, it is an integral operator with a continuous kernel on a compact space, hence of trace class.
- $Z=\operatorname{Tr}T^t$ for every $t\ge1$. This includes $t=1$, where the timelike plaquettes close on the same spatial links and the trace is the kernel on the diagonal.
- Spectral truncations, or positive quadratures of the kernel, then give an `AxisQuadrature`.

**`frequent_native_rows`.** Fix $\varepsilon>0$. Then frequently along the regulator filter there is a $k$ with $4\cdot2^kb\le N<8\cdot2^kb$, where $N=PM$, and the following hold:

- a quadrature exists for the strip $(2^{k+1}b,N,N,N)$ along axis $0$;
- for **every** such quadrature $Q$ and every eventually true inner predicate, eventually in $q$ the predicate holds together with `RowMargin`$(K_q,b,N,\varepsilon)$.

Here `RowMargin` means:

- $K_q/L=U\operatorname{diag}(w)U^*$, with a unitary $U$ and $0\le w\le1$;
- the top entry is $w_o=1$, and $w_i^b\le\frac{44}{45}$ for every $i\ne o$;
- the tail satisfies $\sum_{i\ne o}w_i^N<\varepsilon$.

In physical units, with $b=LM$ lattice units, the normalized gap is at least $\log(45/44)/L$.

**The quantifiers.**

- The order is right. $\varepsilon$ is fixed first. Then `eventual_tail_room` chooses $c$ such that $9z_{k+1}^2/16<\varepsilon$ for all $k\ge c$.
- Escape of $P$ forces $PM\ge8\cdot2^cLM$, so `bracket_recedes` gives $k>c$.
- The frequent premise is intersected with the eventual ones (`and_eventually`).
- The inner limit is taken at a fixed outer regulator, for the nominated sequence, and any eventual inner predicate may be added on the same index. The November `selected_rows` uses the same pattern, `(quadrature.and (wilson_sample_margin …)).exists`. No uniformity of the inner index across regulators is needed or claimed.

## 3. The argument, checked by hand

1. **Exchange.** `cost_swap` is $c_i(e+\hat j)=2c_i(e)-2c_j(e)+c_j(e+\hat i)$. This is the correct form, the one that YM-R126 first misstated. In `oneShort_step` it gives $c_i(e)\le2A+\frac{29}{50}A^2$, using $c_h\ge0$ and the contraction (S) on the one-short box $z$ with $z+\hat h=y+\hat i$.
2. **Coefficients.** The steps $2A+0.58A^2\le c'A$ with $c'=2.013$, $4.08$ and $8.38$ need $\kappa\le0.022414$, $0.022979$ and $0.022792$ respectively. All hold at $\kappa=\frac1{45}=0.022222$. The terminal condition $8.38/45=0.18622\le\frac3{16}$ holds.
3. **Telescoping.** $\sum_i2^{-i}(2G_i-G_{i+1})=2G_0-G_4/8$. Here $S=\sum_i c_i^2/2^i=15.9657345=31931469/2000000$, and the strip coefficient is $64\cdot\frac58\cdot15(\frac{21}{20})^2\cdot\frac{17}{16}/44^2=22491/61952=0.36304<\frac38$.
4. **The strip sandwich**, for $2m\le N<4m$, uses three facts:
   - antitonicity, since cube $m\le$ strip $(m,N)$ and strip $(2m,N)\le$ cube $4m$ componentwise;
   - the bound $2mN^3\le128m^4$;
   - the split $128m^4=64\cdot2m^4+4\cdot2(2m)^4$.

   It gives $2\log Z(m,N^3)-\log Z(2m,N^3)<\frac38z_j$ with $m=2^{k+1}b$ and $j=k+1$. Both cube drops come from the seed: the allowance at scale $2^lb$ is $z_l/44$, with $z_0/44=\frac1{45}$ and $44(z_l/44)^2=z_{l+1}/44$.
5. **From trace ratio to margin.**
   - `exp_room`: $p\le\frac38z\Rightarrow e^p-1\le\frac35z$, because $(1+\frac35z)(1-\frac38z)-1=\frac9{40}z(1-z)\ge0$.
   - The sampled ratio is therefore eventually below $\frac34z$, which leaves strict room.
   - With $S=\sum_{i\ne o}w_i^m<\frac34z_j$, each $w_i^{2^jb}<z_j=\alpha^{2^j}$, so $w_i^b\le\alpha$.
   - The tail satisfies $\sum_{i\ne o}w_i^N\le\sum_{i\ne o}w_i^{2m}\le S^2<\frac9{16}z_j^2$.
   - A degenerate top level is excluded, because it would make the ratio exceed $2$.
6. **The first bracket**, $4b\le N<8b$ ($k=0$, $j=1$), uses the seed at $b$ and one recurrence step at $2b$. Its tail bound is $\frac9{16}z_1^2=0.514$, so a small $\varepsilon$ is reached only when $k$ escapes, which the outer limit supplies.

## 4. Comparison with the November construction (R48 `SelectedRows.lean`, as text)

- **The hypothesis that is replaced.** `RectanglesAtScale` asks, for every $\delta>0$ and frequently along `order.fuse`, for the following:
  - $\beta\ge0$;
  - a $j$ with the period equality $2\cdot2^jb=n$;
  - $(3z_j/44)^2\le\delta$;
  - $\operatorname{Re}\big(Z_{\rm strip}(2^jb)^2/Z(n^4)\big)-1\le2z_j/44$.

  A07 does not imply the last inequality. Its bound $e^{3z/8}-1\le\frac35z$ is about $13$ times the tolerance $z/22$, or about $8$ times it to first order in $z$. A07 instead replaces the use of `wilson_sample_margin` inside `selected_rows` by its own margin, which needs only the weaker ratio.
- **Period.** The source uses the period equality to obtain `even : 2*(n/2)=n`, which the reflected half-length identities (`native_mean_error`, the pair tour) need. A07 allows any $N$ in the bracket, odd included. The adapter must take evenness of $n=PM$ from the schedule.
- **Powers and factors.** The two constructions agree here:
  - both use $\frac{44}{45}$ at power $b=LM$ in the row weight, and $z_j=(\frac{44}{45})^{2^j}$ with allowance $z_j/44$;
  - the source's tail control $(3z_j/44)^2\le\delta$ and A07's $\frac9{16}z_{k+1}^2<\varepsilon$ both vanish as the exponent escapes;
  - A07's range $0\le w\le1$ contains the source's $0\le w$.
- **Axis.** A07 fixes axis $0$ for the strip, while the source has a general axis $a$. The adapter relabels the coordinates; the four seed bounds are symmetric, so they carry over.

**What still needs a source-to-kernel adapter**, exactly:

1. $Z_a(x)$: the original periodic Wilson partition function at `C.beta`, on **every** positive box rather than only cubes and strips, with positivity. This requires R54 `graph_positive` and R55 `box_axis` on mixed rectangles.
2. `HasTransfers` for $Z_a$: on every positive box and every axis, one positive quadrature sequence whose traces converge at all times $t\ge1$, including $t=1$ and transverse sides $1$ and $2$. This requires R54 `graph_trace_limit`, R37 `strip_matrix_limit` and R55 `uniform_graph`.
3. The nominated native kernel `wilsonQuad G a n q`, recognized as an `AxisQuadrature` for the strip $(2^{k+1}b,n)$ along $a$. It must keep the same index $q$, the finite basis `Fin size` and the unnormalized trace.
4. A port between Lean 4.32 (the pinned construction) and 4.35, in either direction.
5. `selected_rows` proved again with the new margin and tail: evenness from the schedule; `meanNear`, `pairNear`, `meanErr` and `pairErr` with uniform constants; then R48 `limit_from_rows`, its support tests and the O09/O10 attachments for the actual selected theory.
6. The seed itself, frequently at $b=LM$. This is physics and is open.

## 5. Adversarial controls

The controls are in [AdversarialA07r.lean](../ledger/evidence/YM-A07r/AdversarialA07r.lean); the transcript is [control.txt](../ledger/evidence/YM-A07r/control.txt). They ran in the same offline image and compiled with the standard axioms only.

1. **Positivity is used.** Take the signed spectrum $(1,-\frac{99}{100})$, with $j=0$, $b=1$ and $N=2$.
   - The trace-ratio hypothesis of `native_margin` holds: the ratio is $-0.99995<\frac34z_0=0.733$.
   - The tail conclusion fails: $0.9801\not<\frac9{16}z_0^2=0.538$.
   - The second level lies outside $[0,1]$.

   So the positive-semidefinite field of `AxisQuadrature` carries weight, and with it Lüscher positivity at every period.
2. **The threshold $\frac1{45}$ is used.** At $\kappa=\frac1{44}$ the first induction step fails, since $2\kappa+\frac{29}{50}\kappa^2>2.013\kappa$. At $\kappa=\frac1{45}$ it holds, with a margin of $2.5\cdot10^{-6}$.
3. **The author's `stronger_margin_fails`, rechecked numerically.** For $a=\frac{49}{50}$, $b=64$, $j=1$:
   - the ratio is $0.14982<\frac34z_1=0.71704$;
   - $a^{64}=0.27447\le\frac{44}{45}$;
   - $(\frac{44}{45})^{64}=0.23733<a^{64}$.

   So the margin cannot be strengthened to $w_i\le\frac{44}{45}$ per lattice unit.

## Labels

| Statement | Label |
|---|---|
| Replay and axioms | **reproduced** (kernel replay by a second family) |
| Sections 2 and 3 | a review by a second family; the argument is **reproduced** by hand |
| The transfer premise for the Wilson theory | standard (Lüscher positivity, trace class), not kernel-checked |
| Section 4 | a comparison by reading; the adapter list is a proposal |
| Section 5 | **reproduced** (kernel-checked controls) |
