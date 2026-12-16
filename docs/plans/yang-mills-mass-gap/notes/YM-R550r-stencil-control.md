# YM-R550r. Exact control of the R550 zero-coupling plaquette stencil

Claude Opus 5.5, December 16, 2026. This is P1-A of the December 16 handoff: a cross-family exact check of the R550 design at `0df7126a`, which is the base of this branch.

## Result

1. **The stencil is correct as specified.**
   - *The chart.* In the rooted factor-two chart of R511, the forest parent of a site removes its lowest set parity bit, and each straight coarse product has a forest first half and a prescribed second half. Here the rooted forest, prescribed and free counts are $15$, $4$ and $45$ per $2^4$ cell. On the $4^4$ torus that is 240, 64 and 720, the R511 counts.
   - *The four links.* For every base of parity $(0,1,0,0)$, the four links of the spatial $(2,3)$ plaquette are distinct and free. That is 16, 81 and 256 bases at sides 4, 6 and 8, with no exception.
   - *The coarse records.* No forest link or prescribed coarse record contains these links. So no nested observation set $S\subset S_\infty$ fixes them.
2. **At $\beta=0$:**
   - The four rooted variables are independent Haar variables and independent of $W$, so the loop word is Haar.
   - $\mathbb E[\tau(U_P)\mid W_{S_\infty}]=0$ and $\mathbb E\,\tau(U_P)^2=1/4$.
   - I derived this in two separate ways (Evidence §2).
3. **Mutations.**
   - *Coupled copies.* With the two copies sharing an inner draw, the two-copy estimator of $\mathbb E|\mathbb E[f\mid W_S]|^2$ gives $1/4$ in place of $0$. This mutation is detected.
   - *All four links fixed.* Holding all four stencil links fixed gives $1/4$ in place of $0$, also detected.
   - *One link fixed.* Holding **exactly one** stencil link fixed leaves the estimator at exactly $0$ and the single-copy second moment at $1/4$. **This mutation is invisible to the R550 plaquette fixture.**
   - *The repair.* A rooted single-link mark $\tau(U'_e)$ for each of the four stencil links detects it, giving $1/4$ in place of $0$.

## Labels

| Statement | Label |
|---|---|
| Result 1 (chart counts, distinct free links, no coarse record) | **reproduced** by exact enumeration at sides 4, 6, 8 |
| Result 2 (mean 0, second moment 1/4) | **reproduced** by two independent derivations |
| Result 3 (the mutation table, including the undetected one-link mutation) | **reproduced** by exact enumeration |
| Any interacting ($\beta>0$) statement | **not addressed** |

## Evidence

**1. Chart and stencil.** Program: `Rust/exact-transfer/examples/ym_r550r_stencil_control.rs`. Its predictions P1–P5 were committed before the first run. Output: `ledger/evidence/YM-R550r/control.txt`.

```sh
cd Rust/exact-transfer && cargo run -q --offline --release --example ym_r550r_stencil_control
```

- *Link classification.* A link $(x,\mu)$ is a forest link if $x+e_\mu$ has lowest set parity bit $\mu$ and $x_\mu$ is even. It is prescribed if $x$ has parity exactly $e_\mu$. Otherwise it is free.
- *The stencil links.* With base $b$, the links are $(b,2)$, $(b+e_2,3)$, $(b+e_3,2)$ and $(b,3)$. Each endpoint has odd axis-1 coordinate, so its lowest set parity bit is axis 1, and none of the four is a forest link. None has a base of parity $e_2$ or $e_3$ in its own direction, so none is prescribed.
- *Calibration control.* The R511 even-root $(1,2)$ plaquette has three forest links and one free link, as R511 states.

**2. Mean and second moment, two derivations.**

- *Analytic.* The rooted transform $U'_{xy}=g_xU_{xy}g_y^{-1}$ uses only forest links, and $W$ uses only forest and prescribed links. So under product Haar the free rooted links are independent Haar variables, independent of $(g,W)$. The product of four independent Haar elements is Haar, and $\tau$ is gauge invariant. Hence $\mathbb E[\tau(U_P)\mid W]=\mathbb E\,a_0=0$ and $\mathbb E\,\tau^2=\mathbb E\,a_0^2=\frac14\sum_i\mathbb E\,a_i^2=\frac14$.
- *Exact enumeration.* The binary tetrahedral group $2T$ (24 unit quaternions) reproduces all 126 sphere moments of degree at most 5. Since $\tau(U_P)^2$ has degree at most 2 in each link, the exact average over $2T^4$ (331,776 words) equals the Haar average. It gives mean 0 and second moment $0.25$ exactly, in dyadic binary64 arithmetic.

**3. Mutations.**
- *One link fixed.* With one link fixed at $V$ and the other three drawn per copy, $\mathbb E[f_1f_2\mid V]=(\mathbb E_X\tau(VX))^2$. Here $X$ is uniform on the group, so this vanishes for every $V$.
- *A single-link mark.* For a mark on a single wrongly fixed link, $\mathbb E[f_1f_2]=\mathbb E\,\tau(V)^2=1/4$.

## Not done / not checked

- *No implementation tested.* No sampler or reducer was run; this fixes the exact answer key only.
- *Interacting pilot.* No interacting pilot was designed. It is a separate registered packet with two reducers, as R550 requires.
- *The native grade-four reading.* The native reading of R545 and R549 is outside this fixture, which calibrates conventions only.
- *Inner Monte Carlo.* The finite inner chain is not an exact conditional draw, and nothing here bounds its mixing.

## Questions for the strategist

1. Should the R550 fixture add the four rooted single-link marks to the β = 0 checks, so that a wrongly fixed stencil link is detectable?
2. The repair is cheap: it uses the same draws and needs no extra acquisition. Without it, a sampler that holds one stencil link at its outer value passes every R550 β = 0 check.

## Resume here

The answer key is complete. The next step is to adopt the repair in the R550 design and then write the independent reducer for the β = 0 fixture.
