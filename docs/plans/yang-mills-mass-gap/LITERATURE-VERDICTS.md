# Literature verdicts

One entry for every paper or code repository that somebody proposed as useful for the mass-gap program and that was then examined. Its purpose is to save time: look here before reading a source, and add an entry afterwards, also when the source turns out to be of no use.

**Question asked of every source:** does it help to prove a mass gap for four-dimensional Yang–Mills theory, or to solve a problem on the way to it?

**Verdicts.** USE: contains a statement or a method that a current line of work needs. BACKGROUND: correct and worth knowing, but it supplies nothing that a proof needs. NOT USEFUL: do not spend further time on it for this program. The column "read" says how much of the source the verdict rests on. A verdict is one reader's judgment, not a review of the source's proofs.

| Source | Verdict | Read | Entry |
|---|---|---|---|
| Misumi, arXiv:2612.00849v1 | **USE** | statements, outlook, global bounds, set-up of the expansion | [1](#1-misumi-arxiv261200849v1) |
| Levin and Nave, arXiv:cond-mat/0611687v2 | BACKGROUND | complete (four pages) | [2](#2-levin-and-nave-arxivcond-mat0611687v2) |
| Ebel, Kennedy and Rychkov, arXiv:2506.03247v2 | BACKGROUND; method to watch | theorem, method, ranges for the Ising and XY models | [3](#3-rigorous-tensor-renormalization) |
| Rizi and Rychkov, arXiv:2612.09847v1 | BACKGROUND; read next | abstract and introduction | [3](#3-rigorous-tensor-renormalization) |
| Chen, Duan, Jia and Lee, arXiv:2612.01496v1 | NOT USEFUL for a proof | abstract, introduction, assumptions | [4](#4-chen-duan-jia-and-lee-arxiv261201496v1) |
| Cotellucci, `Lattice-QCD-for-novice` (GitHub) | NOT USEFUL for a proof | file list, the Wilson-loop program and both result files | [5](#5-cotellucci-lattice-qcd-for-novice) |
| Kai Xu, arXiv:2612.20720v2 | USE as a last step only | see the stress-tensor notes YM-SUSY1 to YM-SUSY7 | those notes |
| OpenAI math release, `0364b3e` | **USE** for planar proof templates and finite formal lemmas | Full catalog screen, selected papers, Comparator scopes and Lean bodies | [December audit](notes/YM-OAIMATH-0364b3e-reuse-audit.md) |

Sources examined earlier are in `notes/YM-LIT41-finite-certificate-literature.md`, `notes/YM-L01-literature-priority-check.md`, `notes/YM-R700-december-2026-papers.md` and `notes/YM-R702-continuum-tensor-networks.md`.


## Entry of December 28, 2026

The [OpenAI math release audit](notes/YM-OAIMATH-0364b3e-reuse-audit.md) records
the exact snapshot, reviewed sources, reusable declarations and deferred
families. The planar site-spin papers provide a useful sequence of proof
steps. Their correlation and spectral bounds require new estimates for the
actual four-dimensional plaquette law. Finite trace, conditional entropy and
quadrature lemmas can help verify parts of that work. The audit found no
direct Wilson seed or continuum mass-gap theorem in the release.

## Entries of December 23 and 24, 2026

Examined by the acting Claude investigator (Claude Opus 5.6) at Ernest's request. Nothing here was checked by a second reader.

### 1. Misumi, arXiv:2612.00849v1

*Glueball bound state and mass gap*; SU(2) lattice gauge theory on R² × T² with one unit of 't Hooft flux through the small torus.

- **What it proves (as stated there).** For a fixed number N of lattice sites in each small direction and bare coupling small enough: an infinite-volume vacuum, exponential clustering, unbroken compact center symmetries, and a·m → 2 arcsinh[sin(π/2N)]; also a glueball bound state.
- **What it does not prove.** Nothing at fixed physical size with the lattice spacing going to zero. The paper names this as its next step: a conjecture that the gap persists in the continuum for small L, with L·m → π, and a proposal to stop a Bałaban-type renormalization group at a scale comparable with L.
- **Why it matters here.** It treats the same system as `notes/YM-R107-twisted-tube-seed.md`, so it is both the closest related work and a competitor. Its global bounds are new to us: every field, not only a small one, satisfies bounds of the form |q|² ≤ c N⁴ S with c independent of N. A power of N is good enough for the line in `notes/YM-TW1-twisted-torus-continuum.md`.
- **Caution.** As written, the convergence weights of the expansion count the real components of a block (3N²), so the admissible bare coupling appears to be exponentially small in N². This is our reading, not a statement of the paper. The paper says that parts of its proofs were developed with a language model, so they need the same checking as our own notes.
- **Recommended.** Read together: the main theorems, the section on the continuum outlook, and the section with the global bounds. The rest can wait. Our board item YM-L03 (side-by-side comparison with R107; R107 should cite the paper) is still open.

### 2. Levin and Nave, arXiv:cond-mat/0611687v2

*Tensor renormalization group approach to 2D classical lattice models*; Phys. Rev. Lett. 99, 120601 (2007).

- **What it is.** The origin of tensor renormalization: a numerical algorithm for two-dimensional classical models. Each step replaces a tensor by one of fixed size D; the paper estimates the error (it falls like exp(−const·(log D)²)) but does not bound it.
- **What it assumes.** The estimate of the error rests on a gap: the authors argue that away from a critical point the state on the boundary of a large triangle is the ground state of a gapped one-dimensional system, and therefore weakly entangled.
- **Verdict.** A proof of a gap cannot use it, because the accuracy of the truncation presupposes the gap, and four-dimensional nonabelian gauge theory is outside its range. Worth four pages of reading as history. No parsing needed.
- **Do not return to it unless** a truncated four-dimensional tensor calculation is wanted as a numerical experiment; then start from the later algorithms listed in `notes/YM-R410-trg-roadmap.md`.

### 3. Rigorous tensor renormalization

These are the successors of entry 2 in which the error is controlled.

- **Ebel, Kennedy and Rychkov, arXiv:2506.03247v2.** Computer-assisted theorem in two dimensions: a tensor within .02 of the high-temperature fixed point in each of 63 sectors flows to that fixed point. Each step coarsens one direction by a factor two and then turns the lattice by a right angle. The reach is modest: inverse temperature .12 for the Ising model (transition at .44) and .18995 for the XY model (transition near 1.12). For the Ising model this is less than the authors' own quotation of the best cluster expansion (.151).
- **Rizi and Rychkov, arXiv:2612.09847v1.** Tensor renormalization of the two-dimensional O(N) sigma model at weak coupling; the effective coupling grows by a definite amount per step. Two dimensions only.
- **Verdict.** The proved ranges are deep in the high-temperature phase, so the theorems cannot be carried to four-dimensional SU(2) at the couplings we need. What is worth copying is the form of the argument: finitely many sectors, a bounding box per sector, interval arithmetic, one direction at a time. The one-direction step has the same shape as the coarsening step studied in `notes/YM-GLUE16-one-step.md`.
- **Next.** Board item YM-R702e (read this line of papers) stays open, at low priority.

### 4. Chen, Duan, Jia and Lee, arXiv:2612.01496v1

*Infrared TQFT and confining Yang–Mills*: the topological field theory and the boundary conditions at low energy for a theory with gauge group a quotient of SU(4).

- **What it assumes.** Confinement, a mass gap, and no topological order in the parent SU(4) theory.
- **Verdict.** It starts from what we want to prove, so it cannot help to prove it. No parsing needed.
- **Do not return to it unless** a gap is already established and the question is which topological theory remains at low energy for another global form of the gauge group.

### 5. Cotellucci, Lattice-QCD-for-novice

`https://github.com/AlessandroCotellucci/Lattice-QCD-for-novice`

- **What it is.** One student's solutions, in Python, to the exercises in Lepage's *Lattice QCD for Novices*: one-dimensional path integrals, then SU(3) on 8⁴ sites with the Wilson action at β = 5.5 and with an improved action, and the potential between static quarks.
- **What it contains.** Fourteen files, among them two short result files with small Wilson loops: .4995(10) for the a × a loop with the Wilson action, .5404(11) with the improved action. They are ordinary Monte Carlo averages over ten configurations. The programs for the one-dimensional exercises and for the static potential were not read.
- **Verdict.** Nothing for a proof, and our own Rust and CUDA programs already do more for SU(2), the group we work with, with independent checks. (We have no SU(3) program; if one is ever needed, write it from the lectures.) The repository has no license, so its code may be read but not reused.
- **Do not return to it.** For learning, Lepage's lectures themselves (arXiv:hep-lat/0506036) are the better source.

## Template for a new entry

- **What it is**, in one sentence, with version and date.
- **What it proves**, and under which assumptions.
- **What it does not give.**
- **Verdict**, and which of our notes uses it.
- **Do not return to it unless** …
