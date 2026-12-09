# YM-R98cr. Independent review of YM-R98c (infinite-space continuous-time SU(2) rotor at fixed spatial mesh)

Reviewed object: `notes/YM-R98c-infinite-space-rotor.md` and `ledger/evidence/YM-R98c/` at commit `fd6cbc2`. Reviewer: Claude Opus 5.5, cross-family to the author (Codex). Line numbers below refer to the files at that commit.

## Result

**Verdict: accept with changes.** No mathematical error was found. Finding F1 is required; F2, F5, F6 and F7 are recommended; the others are optional.

1. Both committed controls replay byte for byte (**reproduced**).
2. The main chain was rederived on paper step by step (table below). Every step holds as written. The threshold, the constants 32 and 17/16, and the rate $\gamma=\log2/(4B)$ are correct. They are also conservative (F3, F4) (**conjectured**: paper proof, rederived by the reviewer).
3. An independent Rust check with rational interval arithmetic certifies the decisive numbers. These are $\epsilon=S(e^{-6})\in[0.0099705512,0.0099705513]$, $\delta\le0.0723443<3/40$, $R=15/17$, $\zeta R=15/16$ and the pin constant $32$. The exact time-weighted row with the actual $\theta=2^{1/\ell}$ is at most $0.63011$ for $\ell\le64$, with limit $0.63648$. The supersolution holds on 32 finite strips with that $\theta$; the largest ratio is $0.4867$. The geometric influence count is 12. The free gauge-invariant gap is $6/B$ on $\mathbb Z^3$ and on tori with $L\ge4$, and drops to $4.5/B$ at $L=3$ (**verified** once the PI accepts this cross-family review: a named check run by a different family).
4. Strongest surviving statement, **conjectured**. Take $H=-(2B)^{-1}\sum_e\Delta_{S^3,e}-b\sum_p\tau(U_p)$ on the cubic lattice $\mathbb Z^3$ with fixed spacing, $\tau=\tfrac12\operatorname{Re}\operatorname{tr}$, $B>0$ and $0\le bB\le1/256$. Then the continuous-path Euclidean specification has exactly one Gibbs law, and the finite periodic laws (physical or unprojected) converge to it locally as $L,T\to\infty$. Let $F$ depend on $k$ link-times. Conditional expectations under different boundary data differ by at most $2\|F\|_\infty\sum 32[e^{-\gamma(t-a)}+e^{-\gamma(c-t)}+(16/17)^{d}]$, summed over the $k$ link-times. The reconstruction from gauge-invariant words, and also the one from all words, has a simple vacuum, non-vacuum states, and spectrum in $\{0\}\cup[\log2/(4B),\infty)$. For $\kappa B<3/2$ the gap is at least $\kappa$ when $bB<\sup_{\tau}(1-zs)/(28\tau z)$, with $z=e^{\kappa B\tau}$ and $s=S(e^{-3\tau/2})$. For example $\kappa B=1$ needs $bB<9.1\times10^{-5}$.
5. What it does not give. It is a statement at fixed spatial mesh, infinite anisotropy (continuous time) and strong coupling. At tree level $bB=\beta^2$, so the window is $\beta\le1/16$. The four-dimensional crossover is near $\beta\approx2.2$, and the tuned trajectory needs $\beta\to\infty$. The bound uses no gauge invariance and is about $1/34.6$ of the free physical gap $6/B$. It gives nothing about the isotropic Wilson theory, the tuned trajectory or the continuum mass gap.

### Findings

- **F1 (required).** At `YM-R98c-infinite-space-rotor.md:11` the note says the result was "independently rederived on paper in the cross-family review". Line 64 says "The independent review recomputed the threshold, the comparison constant 32, ...". Neither names a review note, an evidence path or a commit, and none exists in the repository. `git log --all` over the R98 notes and `git grep -i R98c` over all local branches find no review file. The tracker thread local:95, comment [476], calls it the "R79 independent rederivation". Under the PI rule of 2026-12-08 (tracker item 13, comment [525]), a text-only reading is not a review. Replace both sentences with a reference to this review, or delete them. The review YM-R98br records the same kind of defect in YM-R98b (its finding 1).
- **F2 (evidence scope).** At `ledger/evidence/YM-R98c/bulk_window.py:36` the strip check uses the weight $\theta=1+1/(2\ell)$, which is smaller than $2^{1/\ell}$. The theorem uses $\theta=2^{1/\ell}$ (note line 26). Line 75 of the note should say that the control tests a smaller weight. Part D of the YM-R98cr check covers $\theta=2^{1/\ell}$ with rigorous enclosures.
- **F3 (endpoint, optional).** At line 24 the note says "the strict inequality in $bB<1/256$ accommodates the ceiling in $\ell$"; line 19 makes the same assumption. The strict inequality is unnecessary. Take $h=4B/m$; then $\ell=m$ and $h\ell=4B$ exactly, so $bh\ell=4bB\le1/64$ also at $bB=1/256$. In this case the discrete rate already equals $\log2/(4B)$. The same constants 32 and 17/16 hold up to $bB\le0.0039265$, that is $1/254.68$. The rate $\log2/(4B)$ with some $\zeta>1$ holds up to $bB<1/228.56$. With the exact continuum row integral in place of the bound $\theta^r\le2$, it holds up to $bB<1/173.97$.
- **F4 (rate not optimized, informational).** The note's own general criterion (line 60) gives the closed form $bB<(1-zs)/(28\tau z)$. At $bB=1/256$ it certifies $\kappa B=0.415$ (with $T_0=2.17B$), against the stated $\log2/4=0.1733$. The approach to $3/(2B)$ is extremely slow. The criterion needs $bB<2.3\times10^{-13}$ for $\kappa B=1.4$ and $bB<5.4\times10^{-23}$ for $\kappa B=1.45$. The sentence "for all sufficiently small $bB$" at line 5 is correct, but it could say how small.
- **F5 (which limit).** Line 5 says the "finite physical periodic theories have a unique local Euclidean thermodynamic limit". It should say "as the side $L$ and the thermal period $T$ tend to infinity, jointly and in any manner". The comparison gives exactly this, since the window can be as large as $\min(T,L)$ less a margin. The positive-temperature state at fixed $T$ is not covered.
- **F6 (which theory).** Lines 5–7 should state the dictionary. With $\tau=\tfrac12\operatorname{Re}\operatorname{tr}$ (`notes/conventions.md:10`), the Hamiltonian is the limit of anisotropic Wilson couplings $\beta_t=B/h$, $\beta_s=bh$ (YM-R98 line 55). The tree-level relations $\beta_t=\beta\xi$, $\beta_s=\beta/\xi$ with $\xi=a/h$ give $B=\beta a$, $b=\beta/a$ and $bB=\beta^2$. In the Kogut–Susskind normalization, $bB=16/g^4$. The window is therefore the strong-coupling Hamiltonian regime $\beta\le1/16$ ($g^2\ge64$) at infinite anisotropy, where $\xi=\infty$, not $\xi=1$. In physical units the bound reads $\log2/(4\beta a)$, which diverges as $a\to0$ at fixed $\beta$. The tuned trajectory needs $bB\to\infty$.
- **F7 (physical versus unprojected).** The bound $\log2/(4B)$ (lines 5 and 64) uses no gauge invariance, so the ordering is: physical gap $\ge$ unprojected gap $\ge\log2/(4B)$. The method cannot exceed $3/(2B)$, the single-edge rate at $b=0$. The free physical gap is $6/B$ on $\mathbb Z^3$ and on tori with $L\ge4$. It is $4.5/B$ at $L=3$ (Polyakov loops of length 3) and $3/B$ at $L=2$ (doubled edges); these values come from the girth computation in Part A. The Result should state the unprojected bound in one sentence. The finite-volume improvement appears only at lines 11 and 64. It should become a numbered Result statement with its hypotheses: $E_1-E_0\ge\log2/(4B)$ for $bB\le1/256$, uniformly in periodic $L\ge4$. The influence count alone already holds for $L\ge3$.
- **F8 (label vocabulary, minor).** Line 11 uses "**Reproduced**" for rational inequality checks and toy controls. README §"Truth standard" reserves *reproduced* for recomputing a known result. After this review the constants qualify as *verified*, while the theorem stays *conjectured*.
- **F9 (controls, informational).** `bulk_rotor.py:50-55` confirms only the character identity $E[\cos\theta_t]=e^{-3t/(2B)}$. `bulk_rotor.py:19-46` tests a $\mathbb Z_2$ square. Neither touches the SU(2) many-link argument, as the note itself says at line 75.
- **F10 (measure theory, informational).** Lines 48–50 sketch three standard facts rather than prove them: tightness, weak continuity of compact heat bridges in their pins, and consistency of the space-time specification. I found no gap of substance, but I did not write out the consistency proof.

### Step-by-step rederivation

| step | note line | status |
|---|---|---|
| Feynman–Kac identification of the path law with $e^{-tH}$, including projection at the seam | 17 | holds (standard: bounded continuous potential, Brownian motion on a compact group) |
| $\sup\lvert k_{h\ell}-1\rvert\le S(e^{-6})$ for $h\ell\ge4B$, by $\lvert\chi_d\rvert\le d$ and $d^2-1\ge3(d-1)$ | 19 | holds; the exact deviation $\sum_{d\ge2}d^2e^{-2(d^2-1)}=0.0099160$ is below $\epsilon=0.0099706$ |
| $\delta=(u-l)/(u+l)=\tanh(\operatorname{artanh}\epsilon+4bh\ell)\le\epsilon+4bh\ell<3/40$ | 20–23 | holds; certified $\delta\le0.0723443$. Only $\ell-1$ interior potentials enter, so $4bh\ell$ is conservative |
| $a=\tanh(bh)$ for one neighbor edit | 24 | holds. Two distinct edges of $\mathbb Z^3$ share at most one plaquette (checked), and $\lvert\tau(uW)-\tau(uW')\rvert\le\lvert W-W'\rvert\le2$ on $S^3$. The oscillation is therefore $4bh$, and the ratio lemma of YM-R98 (line 33) gives $\tanh(bh)$ |
| $D(n)=\delta^{\lfloor\lvert n\rvert/\ell\rfloor}$, the pin version, gluing of edits | 24 | holds |
| $R=12a\sum D(n)\theta^{\lvert n\rvert}\le48bh\ell/(1-2\delta)\le15/17$, $\zeta R\le15/16$ | 26–30 | holds. Exactly, $\sum_{n\in\mathbb Z}D\theta^{\lvert n\rvert}=2/((\theta-1)(1-2\delta))-1\le4\ell/(1-2\delta)$ |
| supersolution $B_i(j)=32[\theta^{-j}+\theta^{-(M-j)}+\zeta^{-d_i}]$: direct pin cost $\le2[\theta^{-j}+\theta^{-(M-j)}]$; neighbors $\le\zeta RB_i(j)$ because $\lvert d_k-d_i\rvert\le1$ | 31–35 | holds; the max-norm displacement 1 is checked |
| random-update coupling: the excess contracts by the factor $1-(1-R)/N$ per update; the unweighted time sum is $\le R$ | 37 | holds; "contracts by at least $(1-R)/N$" means a relative decrease |
| comparison of systems of different size; total-variation bound $2\lVert F\rVert\sum\min(1,B)$ | 37 | holds |
| continuum limit and $\gamma=\lim2^{-1/(h\ell)}=e^{-\log2/(4B)}$ | 19, 41–45 | holds; exact at $h=4B/m$ |
| physical seam placed outside the window; the finite ground-state path law is positive and gauge invariant | 46 | holds |
| tightness, specification of the limit, uniqueness, clustering | 48–50 | holds in outline (F10) |
| OS reconstruction: contraction semigroup, strong continuity, $H\ge0$ | 54 | holds (standard) |
| gap from clustering: $0\le\langle[F],e^{-sH}[F]\rangle\le C_Fe^{-\gamma s}$, with $C_F\le64k\lVert F\rVert_\infty^2$ by the comparison | 56 | holds; the spectral-measure argument is correct |
| non-triviality from a centered time-zero plaquette | 56 | holds |
| general block criterion; the limit $\kappa\to3/(2B)$ as $bB\to0$ with a threshold depending only on $\kappa B$ | 60 | holds; the closed form and the thresholds are in F4 |
| free rates $3/(2B)$ (unprojected) and $6/B$ (gauge invariant); the finite-volume improvement via $\psi/\Omega_0$ | 64 | holds; $6/B$ requires girth 4, i.e. $L\ge4$ on tori |

### Statements of other packets

I rederived the following from YM-R98 and do not rely on its review status: the ratio lemma $(\sqrt R-1)/(\sqrt R+1)$ (YM-R98 line 33), the single-edit marginal coupling with $a=\tanh\beta_s$ (line 35), the random-update supersolution (line 43), and the eigenfunction test $f=\psi/\psi_0$ (line 45) in its continuous-time form. The YM-R98 value $\delta<0.072430$ is certified independently ($\le0.0724298$).

I did not review YM-R98 §3 (lines 53–68), the norm-resolvent identification of $H$ as the limit of the physical Wilson transfer, nor the auxiliary transfer of YM-R96. YM-R98c uses them only in its interpretive sentences (lines 11 and 17). The theorem itself is about $H$ and is proved directly through Feynman–Kac.

YM-R103, on its own branch, uses two things from YM-R98c: local convergence of the laws, and the uniformity of the constants for $bB$ in a closed neighborhood of zero inside $[0,1/256)$ (YM-R103 note, lines 14 and 65). Both are supported, because the constants 32, $17/16$ and $\gamma$ do not depend on $bB$ in the window.

Literature: the uniqueness and the gap of Euclidean lattice gauge theory at strong coupling go back to cluster expansions of Osterwalder and Seiler, 1978 (from memory, unverified). YM-R98c claims no priority, and none is assessed here.

## Labels

- Result 1: **reproduced**.
- Result 2: **conjectured** (paper proof by the author, rederived by the reviewer; no Lean).
- Result 3: **verified**, conditional on the PI's acceptance of this review; the evidence path is below.
- Result 4: **conjectured**.
- Result 5: a statement of scope with no truth claim beyond the dictionary in F6. That dictionary is a tree-level identification of bare couplings.
- F1: a record of the repository state at the pin and of the tracker thread.

## Evidence

Replay of the author's controls, run from `ledger/evidence/YM-R98c` at `fd6cbc2`. Each was single-threaded, at `nice -n 19` and behind the shared CPU lock:

~~~sh
python3 bulk_window.py                         # diff against window.txt: no output (identical)
OPENBLAS_NUM_THREADS=1 python3 bulk_rotor.py   # diff against rotor.txt: no output (identical)
~~~

Independent check in `ledger/evidence/YM-R98cr/`. It is Rust with `num-rational` intervals; every product and quotient is rounded outward to $2^{-320}$, and `ln 2`, `exp` and $2^{1/\ell}$ are enclosed by series with explicit remainders. The build output goes to a private folder:

~~~sh
cargo build --offline -j 1 --release
target/release/ym-r98cr-check > check.txt     # 5.3 s; two runs identical
~~~

Decisive lines of `check.txt`:

~~~text
Z^3: plaquettes per edge 4, distinct other edges 12, max plaquettes shared with one neighbor 1, influence multiplicity 12, max-norm base displacement 1
torus L=3: girth 3; least free gauge-invariant energy 4.5 / B (fundamental loop, 3/(2B) per edge)
torus L=4: girth 4; least free gauge-invariant energy 6 / B (fundamental loop, 3/(2B) per edge)
eps = S(e^-6) in [9.970551244685e-3, 9.970551244685e-3]
exact free-kernel deviation at block time 4B: [9.916021524735e-3, 9.916021524747e-3] (below eps)
delta <= tanh(artanh eps + 1/16) <= 0.072344274583 <= eps + 1/16 <= 0.072470551245 < 3/40 = 0.075
R <= (48/64)/(1-2*3/40) = 15/17; zeta R = 15/16; pin constant 2/(1 - zeta R) = 32 (exact)
rate gamma B = ln2/4 in [0.173286795139986, 0.173286795139986]
row(ell) <= 15/17 for ell = 1..64: max 0.630112949 (ell=1 0.253676471, ell=64 0.630112949); continuum limit (3/8)/(ln2 * 17/20) in [0.636483106, 0.636483106]
32 (ell, M) strips, all interior times, depths [1, 2, 3, 5, 8] and the periodic torus: max (direct + neighbor)/B = 0.486733296 <= 1
constants 32 and 17/16 (R <= 15/17) hold for x <= 0.003926518 (1/x = 254.6786); 1/256 = 0.003906250 is inside, endpoint included
kappa B = 1/1: tau = T0/B = 3.47, sufficient x = bB < 9.146761e-5 (certified lower end)
kappa B = 7/5: tau = T0/B = 14.52, sufficient x = bB < 2.322470e-13 (certified lower end)
at x = 1/256 the same criterion certifies kappa B = 0.415 (tau = 2.17), versus ln2/4 = 0.1733 stated
all assertions passed
~~~

The program's six parts are:

- A: enumeration of the plaquettes and neighbors of an edge on $\mathbb Z^3$ and on tori with $L=2,\dots,5$, and the girth by breadth-first search.
- B: the constants.
- C: the exact time-weighted row with $\theta=2^{1/\ell}$.
- D: the finite-strip supersolution with the actual $\theta$, with neighbors at depth $d-1$, and the torus variant with constant 17.
- E: the coupling thresholds of the chain.
- F: the general criterion of line 60 in closed form, certified at rational $(\kappa B,\tau)$.

Sources opened in this session at the pin: YM-R98 note lines 17, 33, 35, 43, 45 and 55; `notes/conventions.md:10`; YM-R96 note lines 15–17; the YM-R103 note lines 14, 20 and 65 on its branch; and tracker threads local:86, local:95 and item 13.

## Not done / not checked

- No Lean formalization.
- The measure-theoretic sketches at lines 48–50 are checked only for their logic (F10).
- YM-R98 §3 and YM-R96 were not reviewed; YM-R98c's theorem does not need them.
- The author's YM-R98 evidence (`column_constants.py`, `bridge_check.py`, `rotor_check.py`) was not replayed. Only its $\delta$ value is certified independently.
- No numerical test of the many-link SU(2) system itself; none is feasible in infinite volume.

## Questions for the PI

1. Should the author restate the window as $bB\le1/256$ and promote the finite-volume improvement to a numbered Result statement (F3, F7)?
2. YM-R103 line 20 contains a similar unreferenced "independent cross-family review" sentence. That belongs to YM-R103r, and I note it here only for coordination.
