# GLUE6r preflight receipt and prospective T1-only lattice dispatch

## Build and geometry

Original executed source 4b56583dc, root-class prospective amendment
b31bfa558. The CPU-only CUDA build completed exit0, 17.99 s,
peak RSS 285184 KiB. Binary SHA-256

    675486ec94be3906b83565033bb195a346ecaf6a808f1209ef2f84bb1af1412e

The pinned GLUE3 include and both GLUE6r source hashes are in
the local source inventory SHA
ca2868605e38e8cdc12accab89b07c16c177a57481a9bdf540e99fd7cb66365a.
No source repair was needed for compilation.

The exact geometry preflight executed all eight T1 root classes,
then T2 class0 (the trivial cone), all exit0. The following
nontrivial T2 class1 geometry hit the registered 60 s cap (124),
with no completed geometry output. The empty log and exit status
are retained; no later T2 geometry was attempted. The independent
geometry reader reports all nontrivial T2 closures exceed the
frozen 500000-link limit. Stop T2 acquisition, including the
four strong-repeated and one physical T2 cells. The next T2
strategy requires a newly registered geometry/memory design;
no change of cap or extrapolation.

All completed geometry file hashes are sealed by inventory

    4d05971243636c0ef357cd65d4eddc25d05b53f0e35ffb1765af82535fdabc34

The primary T1 counts, prior to independent comparison:

| root class (mu,par) | links | events summed over stages | max events/stage | terminal possible Hamming |
|---|---:|---:|---:|---:|
| (0,0) | 1 | 0 | 0 | 0 |
| (0,1) | 77621 | 30471 | 8342 | 2215 |
| (1,0) | 67191 | 25239 | 7198 | 1619 |
| (1,1) | 63887 | 23965 | 6812 | 1461 |
| (2,0) | 65403 | 24557 | 6986 | 1539 |
| (2,1) | 65899 | 24753 | 7046 | 1567 |
| (3,0) | 65885 | 24801 | 7042 | 1551 |
| (3,1) | 65821 | 24771 | 7034 | 1549 |

B8 explicit device bytes from the program's layout are 42,520,680
for root(0,1) and 36,042,160 for root(3,1), under the
512MiB limit. The least even injective endpoint periods are
(16,22,22,20) and (18,20,20,18), respectively. Root0 is the
trivial exact coalescence control. T1 geometry root(0,1) 2.90 s
RSS45356 KiB, root(3,1) 2.32 s RSS41804 KiB.

All eight manufactured local GPU cells returned exit0 and sealed
their 8192-row raw CSV. Per invocation 0.24–0.34 s wall,
peak RSS103300 KiB. The local raw hash inventory SHA is

    6535be68503ce44c9a9dcef70f9f5a351166b562831d10d0eb62458415a79324

The independent geometry and local statistical gate verdicts
must be recorded separately before any lattice acquisition.
No physical lattice cell has been run. All CPU/GPU claims
from compilation, geometry and local controls were released.

## T1-only dispatch proposal

Exact original seeds, sizes and modes are retained for every
T1 cell after the root-class amendment. Use the registered B8,
120 s wall cap per cell; nice19; desktop RTX3060 only.
For the separate T1 physical group, retain the original
600 s total cap. Each group requires a fresh ym-mon sample,
recorded claim and release. Stop on any invalid cell, preserve
raw partial data and logs, no silently recovered retry.

The prospective ordering is:

1. Eight beta0 T1 lattice controls, N64 each, seeds
   7326060200..7326060207, modes maximal then mixture,
   starts cold then haar, root classes (0,0),(3,1) in that
   nested order. All terminal Hamming exactly zero, and
   initial class coalescence stage as in original source.
2. Two beta=2.3898 T1 class(0,0) structural zero controls,
   mixture, cold then haar, N64, seeds 7326060250/1.
   All post-stage0 costs zero by the exact trivial geometry;
   local manufactured tests exercise the actual common draw.
3. Eight beta=.02 T1 strong-coupling cells, N256 each,
   seeds 7326060300..7326060307, modes maximal then mixture,
   starts cold then haar, root classes (0,1),(3,1). Use
   the preregistered sample mean, SE, zero fraction and
   analytic influence recursion diagnostics. Require all
   independent structural and local control gates before
   proceeding to the optional physical group. Retain every
   sample and stage.
4. Four beta=2.3898 T1 physical cells, mixture, N128,
   seeds 7326060500..7326060503, starts cold then haar,
   root classes (0,1),(3,1). No pooling, no additional
   exploration, no T2 or maximal physical acquisition.
   The decision is empirical for each stipulated fixed start
   class and coupling. A strict three-SE upper diagnostic
   below one describes the particular sampled start/algorithm
   class only, and failure to obtain it does not exclude
   the desired global quotient transport contraction.

This registration does not dispatch any computation.
The PI authorizes each subsequent group after receiving the
independent control comparisons. Use the exact binary and
geometry files sealed above. No source modification or
sample-dependent parameter choice.
