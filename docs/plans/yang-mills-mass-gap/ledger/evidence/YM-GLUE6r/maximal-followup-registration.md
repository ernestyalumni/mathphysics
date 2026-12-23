# GLUE6r adaptive maximal T1 follow-up (prospective)

## Prior T1 mixture result

The separately gated frozen mixture pilot at 2f83928eb completed
all four physical beta2.3898 T1 mixture cells, N128 each.
The exact source and shared binary remain 4b56583dc and
675486ec94be3906b83565033bb195a346ecaf6a808f1209ef2f84bb1af1412e.
The four complete raw CSVs have 4608 data rows (512 independent
trials ×9 stage checkpoints), raw hash inventory SHA

    82ee762b8063bddba5dd8af3021e70a54630e7290062f0bbe50babed5f4058e0

All four exit0, wall 0.44–0.60 s per cell, peak host RSS
105980 KiB, largest explicit device allocation 42520680 bytes.
GPU claim released. The independent complete physical gate
passed, reporting terminal raw Hamming mean ± SE (rounded):

| Start and root class | mixture mean ± SE |
|---|---:|
| cold (0,1) | 53.21 ± 3.17 |
| cold (3,1) | 45.32 ± 2.02 |
| Haar (0,1) | 344.45 ± 7.27 |
| Haar (3,1) | 212.05 ± 6.11 |

This particular finite-history coupling is ineffective at producing
low raw terminal mismatch cost at these sampled starts. The result
leaves the infimum over couplings and global quotient rho_T
unresolved. In particular it supplies no lower bound on rho_T.

The earlier independent local, geometry and all lattice control
gates passed. T2 remains omitted after its nontrivial geometry
exceeded the registered feasibility limit; no T2 extension here.

## Separate adaptive follow-up

After seeing the above mixture result, test the already frozen
and globally exact-target maximal normalized-density-ratio coupling
at the same four stipulated T1 starts. This is a new adaptive
research packet with independent RNG streams and no pooling with
the mixture pilot. There is no source or geometry change. Use
the existing verified binary, matched T1 geometry ids and hashes,
identical Haar/cold starting rules and negative replacement.

Exact run table in this order:

| beta | T | mode | base start | (mu,par) | N | B | seed |
|---|---:|---|---|---|---:|---:|---:|
| 2.3898 | 1 | maximal | cold | (0,1) | 128 | 8 | 7326060700 |
| 2.3898 | 1 | maximal | cold | (3,1) | 128 | 8 | 7326060701 |
| 2.3898 | 1 | maximal | Haar | (0,1) | 128 | 8 | 7326060702 |
| 2.3898 | 1 | maximal | Haar | (3,1) | 128 | 8 | 7326060703 |

For p_h(u)=exp(h dot u)/Z(|h|), call ell=log(q/p) using the
two normalized fields. The common outcome acceptance is
min(1,exp(ell(X))) with X~p. On failure sample from q with
residual acceptance

    max(0, -expm1(-ell(Y))) / (-expm1(-2d)),
    d = |h_q-h_p|.

The denominator is a proved valid rejection envelope because
logZ is 1-Lipschitz in the field vector. It changes efficiency
without changing the q-p residual law. Equal fields share a
single draw, including the d=0 case. Numerical envelope
violations, any sampler or coupling loop exceeding4096,
or any counter, norm, resource or device failure stop the cell
and group; preserve partial raw rows and logs. No cap-dropped
trial or alternate marginal fallback may enter the result.
The code and previously passed local maximal overlap/marginal
tests are unchanged.

Prediction recorded before new data: each maximal terminal raw
mean will be lower than the corresponding mixture terminal
mean, because local equality is maximal, but the repeated
dynamics may break this ordering, and the prediction is
empirical. Each maximal mean is predicted still above one.
Report terminal mean, independent-trial SE, zero fraction and
all stage costs separately per cell. For each independent
comparison use difference mean(maximal)-mean(mixture) and
combined independent SE. Report descriptive three-SE intervals.
A maximal mean plus three SE below one is a narrow sampled
start/coupling diagnostic only; no uniform contraction, no
confidence guarantee over all starts. Regardless of outcome,
stop at the four registered cells and no pooled estimate.

After prospective independent reducer registration and PI
coordination approval, one desktop RTX3060, fresh ym-mon
claim/release, nice19, 120 s wall cap per cell and 600 s
group cap. B8 and same memory bounds as the mixture pilot.
Run the same lattice CLI, only mode and seed change. No laptop
GPU, no additional primary cells, no T2. No follow-up data has
been generated for this registration.
