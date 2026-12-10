# YM-R111r reproduction

The input is YM-R111 at `eccfa26`. Run the shell block from the repository root with `OUT` set to an absolute, writable external output directory. The run used Linux x86-64, rustc 1.97.1 (8bab26f4f), Python 3, one CPU and nice level 19. The two Rust checks have no crate dependencies. Binaries, per-chain means and full run output go to `OUT`. The interpretation and the eight paired correlation measurements are in `notes/YM-R111r-codex-review.md` relative to the Yang–Mills plan.

```sh
set -eu
: "${OUT:?set OUT to an external output directory}"
P=docs/plans/yang-mills-mass-gap
REF="$P/ledger/evidence/YM-R111"
REV="$P/ledger/evidence/YM-R111r"
cpu() { nice -n 19 taskset -c 0 "$@"; }

mkdir -p "$OUT/monitor-tools"
monitor=$(command -v ym-mon)
for utility in date df pgrep getconf hostname
do
    ln -sf "$(command -v "$utility")" "$OUT/monitor-tools/$utility"
done
cpu env PATH="$OUT/monitor-tools" "$monitor" -1 > "$OUT/monitor.txt"

cpu python3 "$REV/field_check.py" > "$OUT/field.txt"
cpu python3 "$REV/box_check.py" > "$OUT/box.txt"

cpu rustc -O -C codegen-units=1 "$REF/pinned_field.rs" -o "$OUT/pinned_field"
cpu "$OUT/pinned_field" > "$OUT/pinned_field.txt"
cmp "$REF/pinned_field.txt" "$OUT/pinned_field.txt"

cpu rustc --edition 2021 -O -C codegen-units=1 "$REV/block_search.rs" -o "$OUT/block_search"
cpu "$OUT/block_search" > "$OUT/block.txt"

cpu rustc -O -C codegen-units=1 "$REV/layer_mc.rs" -o "$OUT/layer_mc"
cpu "$OUT/layer_mc" control > "$OUT/sampler.txt"
cpu "$OUT/layer_mc" > "$OUT/mc.txt" 2> "$OUT/chains.txt"

(cd "$OUT" && sha256sum pinned_field.txt field.txt box.txt block.txt sampler.txt mc.txt chains.txt)
```

The restricted tool path applies only to `ym-mon`. It requests a CPU, memory and disk sample with its optional GPU and Docker executables unavailable. CPU 0 was in the allowed affinity mask. The Rust programs execute serially.

| Output | SHA-256 of the review run |
|---|---|
| `pinned_field.txt` | `388eff81eb6c91f6fd5d150ad63a79484fd48fe14e9e809b65f56ccc70f0b190` |
| `field.txt` | `fb92b1c3f66d877c9d404537fe43fe3c239e52d90e5368f56d07787ae942f6ef` |
| `box.txt` | `5be4d25979a38dd56412b35e9620e3e198e1195e957c5a0656f8e7ee494d66a0` |
| `block.txt` | `0b235e223729384a51977eb6b8c7387067966d7de64726974aba3d263a263a95` |
| `sampler.txt` | `353c47a69c10fe77ff246612bb65bc01c93570d92aa7f26916af01bfa3665efd` |
| `mc.txt` | `ba3a9c957923d10ea36553d44da7678228f3204b3afecaa7400a91388378a123` |
| `chains.txt` | `d7b7cc42cd9ef5cec01ec9b43873b821139c79b058b378a5e36a43510edbde73` |

## Checks and estimators

- `field_check.py` implements Hamilton multiplication on integer four-tuples and checks the directed period table, both reflection axes, inverse links, the plaquette signs, the trivial-link graph, the common fixed coordinate axes, the three paths and the threshold arithmetic. Its field input is the four nonidentity entries in §1.
- `box_check.py` enumerates every proper nonempty connected $C$ and every component $D$ of its complement on the open grids of sides 2 and 4. It checks that the vertices of $D$ adjacent to $C$ are star-connected, separate $C$ from the rest of $D$, and meet the window bound for all candidate endpoints. Bit sets encode vertices. The proof for arbitrary side is in the review.
- `block_search.rs` evaluates the half-weighted bond energy by squared mismatches. It samples log-uniform amplitudes around both poles and gives every fifth trial a scalar sign defect. Then it uses simultaneous projected negative gradients, an adaptive step and normalization on the product of spheres. The anchored site's imaginary coordinates have radius $\sqrt{3}/2$. Three starts per site restrict the imaginary perturbations to one axis each and five start with all components varying. The program reports the tangent residual for the best of the eight starts at each site. All four corner estimates round to 0.2820535582. Fifteen starts finished at the iteration cap. The initial xorshift64 state is `0xe5973b82f047a5d1`.
- `layer_mc.rs` uses SplitMix64 with distinct stream seeds determined in `main` by side, coupling, field flag and chain index. For a site with local field $h$, the heat-bath axial coordinate $t$ has density proportional to $e^{a t}\sqrt{1-t^2}$, $a=\kappa|h|$. For $a<1$ it uses tilted Haar rejection. Otherwise it proposes $u=1-t$ from a gamma distribution of shape $3/2$ and rate $a$, rejects $u>2$, and accepts the remainder with probability $\sqrt{1-u/2}$. A uniform transverse direction and a Householder isometry orient the spin along the specified field. One deterministic local overrelaxation sweep and one scalar-sign cluster update follow each heat-bath sweep. The `control` command compares all four sampled mean components against angular quadrature at $a=0,0.5,1,8,64$, with 100,000 independent draws at each.
- `chains.txt` has one row per chain giving $L,\kappa$, field flag, zero-based chain index and the mean of 2,000 post-burn observations. Even chain indices start aligned and odd indices start from independent Haar spins. `mc.txt` reports the mean, standard error across 20 independent chains, and both starting-condition means. The initial 1,000 sweeps of each chain are discarded. Site pairs are translated over the torus and are averaged within a sweep. No error estimate treats these pairs or successive sweeps as independent replicates.

## Source locations

Friedli and Velenik, *Statistical Mechanics of Lattice Systems*, Chapter 10, revised August 22, 2017, pp. 441–445 and 445–450 (Definition 10.5, Lemma 10.8, Example 10.9, Theorem 10.11, Lemma 10.12 and Remark 10.14). Timár, *Boundary-connectivity via graph theory*, arXiv:0711.1713v2, pp. 2–4 (chordal generators, visibility and Lemma 2). Durhuus and Fröhlich, *Communications in Mathematical Physics* **75** (1980), pp. 109–110 and 113 (1.19), (1.22)–(1.23) and (1.35), Theorems 1.1 and 1.2. The prior review YM-R109r was read from its Git object because the file is absent from the reviewed tree.
