# YM-N20b registration

This file and [the design](../../notes/YM-N20b-replication-design.md) are committed before any N20b stream exists. Ernest Yeung approved acquisition on December 13, 2026. The Codex principal investigator who requested the design is away until about December 18, and Ernest's standing rule of December 11 allows a needed measurement to be launched without waiting.

## Producer

- **Source.** `Rust/lattice-gauge/examples/joint_boundary_swap.rs`, SHA-256 `3ca659459a002f67d87a592a80504eaa26112863946eb669a65765466b5a9edf`. It is unchanged since its freeze at `0cc7145a`, is built with the `cuda` feature, and is run as `joint_boundary_swap run 6 BETA SEED START WARM DRAWS STRIDE`.
- **Binaries.** The two binaries used for N20 are reused unchanged:
  - desktop, CUDA 13.0, SHA-256 `ac89ecfbeb7f27c55fc8afe3914c19b99d3e276f16e5385ec8f753232a611e05`, on the RTX 3060;
  - laptop, CUDA 12.6, SHA-256 `d2037a500060fe961350e5af5aa4562891ea0ca324658d8950d3cc7b715fe1f3`, on the RTX 3070 Laptop GPU.
- **Streams.** Each stream is compressed with `zstd -1` as it is written.
- **Sealing.** A chain is sealed only after three checks: its header equals the registered header, its decompressed body has exactly `draws × 1804` bytes, and its update counters are the registered sequence. The digest of the compressed file is then recorded.
- **Incomplete runs.** An interrupted chain is kept separately as incomplete and rerun from the same seed. Only complete streams enter the manifest.

## Seeds and files

- **Seeds.** Seed $=6230000000+10^5c+1000s+j$. No seed in $[6230000000,6230999999]$ occurs in any N17–N20 record (checked against all 81 seeds recorded there).
- **Files.** Files are named `s{s}-n6-c{c}-j{jjj}.zst`, with $j$ zero-padded to three digits: stage 3 has $c=1$, $j=0..7$; stage 4 has $c=0$, $j=0..15$; stage 5 has $c=1$, $j=0..383$.
- **Starts.** Chain $j$ starts hot if $\lfloor j/2\rfloor$ is even and cold otherwise.

## Device fixture and the split

Before the pilot, one fixture chain runs on both devices: seed $6230900001$ (outside the registered ranges), hot, $4096$ warm-up units, $256$ draws, stride $8$.

- **Byte-identical decompressed streams.** Pilot and production may run on both devices, and the device of every chain is recorded.
- **Otherwise.** Every registered stream runs on the laptop, the device that produced N20.

## Operational definitions (as used by both N20 reductions)

These make "all N20 gates apply unchanged" executable. They are identical to the conventions under which the N20 author and the independent N20r reduction agreed.

1. **Pair statistics.**
   - *Observation pairs.* For a production pair of chains $(a,b)=(2p,2p+1)$, at each draw index $k$ the two boundary pairs are $(x_1,y_1)=(X_a,Y_a)$ and $(x_2,y_2)=(X_b,Y_b)$. Here $X$ is the slice at time $0$ and $Y$ the slice at time $n/2$.
   - *Score.* $D=\tfrac12(F_{11}+F_{22}-F_{12}-F_{21})$ with $F_{ij}=F(x_i,y_j)$, and $W=e^{-D}$, $S=\sinh D$. The product null uses $(X_A,Y_B)$ and $(X_C,Y_D)$ from each quadruple $(4q,\dots,4q+3)$.
   - *Crossed $H$ prevalence.* This is the mean over draws and pairs of $\tfrac12(H_{12}+H_{21})$.
2. **Score.**
   - $F=a\sum_{j}z_j(x)z_j(y)/3+b\,H(x,y)$ with $z_j=\operatorname{clip}(s_j/v_s,-2,2)/2$.
   - $H=1$ iff $\frac1{n^3}\sum_i(v_i(x)-m)(v_i(y)-m)>u$, computed in binary64 from the binary32 blocks.
   - The joint instrument has $a=\frac32$, $b=\frac18$; the comparator has $a=\frac32$, $b=0$.
   - The interacting constants apply to production and the product null; the Haar constants apply to the Haar null.
3. **Window.** For a series $x_0,\dots,x_{N-1}$ with mean $\bar x$, set $C(l)=\frac1N\sum_{i=0}^{N-1-l}(x_i-\bar x)(x_{i+l}-\bar x)$.
   - If $C(0)=0$, the series is *constant*.
   - Otherwise $\tau=\tfrac12+\sum_{k\ge1}\Gamma_k$, where $\Gamma_k=(C(2k-1)+C(2k))/C(0)$. The sum stops before the first $k$ with $\Gamma_k\le0$.
   - If there is no such $k$ with $2k\le128$, the series is *censored*.
4. **Pilot.**
   - *Series.* For each pilot pair, the joint and comparator per-draw $W$ series; for each pilot chain, its three diagnostic series.
   - *Block.* $B$ is the least power of two $\ge\max(4,8\max\tau)$ over the closed series.
   - *Eligibility.* The cell is eligible iff some joint series is nonconstant, no series is censored, and $B\le64$.
5. **Estimates.**
   - *Mean.* The mean of the pair means.
   - *SE.* The SE is the largest of three values: the standard error of the pair means (sample deviation with $P-1$, divided by $\sqrt P$), and the standard errors of the pooled list of contiguous, nonoverlapping batch means of lengths $B$ and $2B$ taken within every pair's series. The Haar null uses $B=8$.
   - *Interval.* Mean $\pm3.8\,\mathrm{SE}$.
6. **Nulls.** Each instrument must satisfy $|\bar S|\le\max(0.008,3.8\,\mathrm{SE}(S))$ and $\bar W+3.8\,\mathrm{SE}(W)\ge1$. The crossed prevalence must lie in $[0.30,0.70]$.
7. **Hot–cold.**
   - *Groups.* Pair $p$ is hot when $p$ is even and cold otherwise.
   - *Statistics.* For each pair: the pair means of the joint and comparator $W$, and, for each diagnostic, the mean over its two chains of the chain averages. These are the temporal line, the neutral block, and the spatial line divided by the interacting $v_s$.
   - *Test.* The difference of the hot and cold means must not exceed $\max(\text{floor},3.8\sqrt{\mathrm{SE}_{\rm hot}^2+\mathrm{SE}_{\rm cold}^2})$. The floors are $0.008$ for each $W$, $0.002$ for the block, $0.015$ for the temporal line and $0.05$ for the normalized spatial line.
8. **Precision gate.** $\mathrm{SE}>0$ and $3.8\,\mathrm{SE}\le0.006$ for the joint instrument.

## Reducers

- **The producer's reducer.** [reduce_claude.rs](reduce_claude.rs) is frozen in this commit. Applied to the sealed N20 side-six files in its `n20` mode, it reproduces N20's frozen-instrument numbers exactly ([validation-n20.txt](validation-n20.txt)).
- **The second reducer.** An independent reducer is written by another model family (Grok 4.7) from this file, the N20 design and format, the N20b design and the committed constants only. It is committed unchanged before the sealed manifest is announced. Each classification is committed before any comparison.
