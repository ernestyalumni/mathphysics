# YM-N09c: the inner twist interval of F6 (exploratory cell)

Claude Opus 5.5 (tracker name `claude-opus55`), December 6, 2026. An exploratory follow-up to the cell F6 of [YM-N09](YM-N09-twist-ratios.md), read at `66c6a15`. The registration below was committed before any run of this cell existed; the readout will be added in a separate commit.

## Registration (December 6, 2026, 16:00 UTC)

**Question.** The 12-point Gauss–Legendre rule of YM-N09 samples the even part of $\langle X\rangle_z$ only at $\lvert z\rvert\ge a$, $a=0.125233408511$. The quadrature check of the F6 reading found the fitted shapes compatible with a small bias but could not constrain a peak narrower than $a$. This cell samples the inner interval $[-a,a]$ directly. It does not change the F6 reading, which stands as registered, whatever the outcome here.

**Cell.** As F6: $n=6$ (box $12^3\times6$), $\beta=2.3467$, one twisted plane (axes `0`), the GPU path of `twist_node` with the same executables as F6 (identified by checksum in the private record). Nine signed nodes
$$z_j=-a,\ -\tfrac{3}{32},\ -\tfrac{1}{16},\ -\tfrac{1}{32},\ 0,\ \tfrac{1}{32},\ \tfrac{1}{16},\ \tfrac{3}{32},\ a\qquad(j=0,\dots,8),$$
with $\pm a$ written with the same twelve decimals as in the F6 job lines. Four replicas per node, $r=0,1,2,3$ (even: hot start, odd: cold start, by the replica parity of the program): replicas 0 and 1 on the desktop GPU and 2 and 3 on the laptop GPU, so that each machine has one hot and one cold start at every node. Each run: 3,000 updates of burn-in, 150,000 measured updates, one over-relaxation sweep per update, blocks of 100 (1,500 blocks). 36 runs, three at a time on each GPU. Label `F6in-a0`; files `F6in-a0-k<j>-r<r>.tsv`. Seeds $156\,020\,000+100j+r$, printed by `twist_reduce inner-jobs 0 2` (desktop) and `inner-jobs 2 2` (laptop); every seed of YM-N09 lies below $150\,000\,000$.

**Smoke test before registration.** At 15:56 UTC nine runs of 1,000 updates (burn-in 10) at the nine nodes ran on the desktop GPU to check the program at $z=0$ and at negative $z$, the runner and the reduction. Through a slip in editing their job lines they used the seeds $156\,010\,000+100j$ with replica 0, which were then the planned seeds of replica 0. The seed base was therefore moved to $156\,020\,000$ before this registration, so no seed of the cell has been used. The smoke-test values are not data of this cell and are not used.

**Integrand and sign.** As in YM-N09, $\log r=-\beta\int_{-1}^{1}\langle X\rangle_z\,dz$, with $z$ the coupling sign of the stack plaquettes and $X$ the sum of $a_0(U_p)$ over the stack. On a symmetric interval the odd part of $\langle X\rangle_z$ cancels: $\int_{-a}^{a}\langle X\rangle_z\,dz=\int_0^a g(z)\,dz$ with $g(z)=\langle X\rangle_z+\langle X\rangle_{-z}$.

**Primary diagnostic.** With $h=1/32$ and $h'=a-3h=0.031483408511$, the composite trapezoid weights on $[-a,a]$ (a node shared by two intervals counted once) are
$$t(\pm a)=\tfrac{h'}{2},\quad t(\pm\tfrac{3}{32})=\tfrac{h+h'}{2},\quad t(\pm\tfrac{1}{16})=t(\pm\tfrac{1}{32})=t(0)=h,\qquad \textstyle\sum_jt_j=2a .$$
Let $T=\sum_jt_j\langle X\rangle_{z_j}$ and $C=a\,(\langle X\rangle_{-a}+\langle X\rangle_a)$, which is $2a$ times the mean of the two end values. The diagnostic is
$$D=T-C=\sum_jd_j\langle X\rangle_{z_j},\qquad d_j=t_j-a\,[j\in\{0,8\}],\qquad\textstyle\sum_jd_j=0,$$
equivalently $D=\tfrac h2g(0)+h\,g(\tfrac1{32})+h\,g(\tfrac1{16})+\tfrac{h+h'}2g(\tfrac3{32})+(\tfrac{h'}2-a)\,g(a)$. $D=0$ if $g$ is constant on $[0,a]$; a peak of $g$ at small $\lvert z\rvert$ makes $D>0$. Converted to $\log r$ the excess is $-\beta D$: if the 12-point rule represents the integrand outside the inner interval correctly, an inner excess that it misses changes $\log r$ by about $-\beta D$. The weights are printed by `twist_reduce inner-nodes`. Primary estimator: the link-integrated one; the plain estimator is reported as well.

**Errors.** (a) *Blocked*: for each node the block means of all its runs are pooled, and the standard error is that of YM-N09 (standard deviation over blocks, times $\sqrt{2\tau}$ if the integrated autocorrelation time $\tau$ of the block series exceeds $1/2$); the error of $D$ is the quadrature sum over the nine independent nodes. It relies on the block autocorrelation estimate. (b) *Replica-based*: for each replica index $r$, $D_r$ is formed from the run means of replica $r$ at the nine nodes (nine independent runs); the mean of the four $D_r$ and its standard error, with three degrees of freedom, assuming independent runs of equal exposure. Both are reported.

**End nodes against F6.** The end nodes $\pm a$ coincide with the F6 nodes 5 and 6. The new values at $-a$ and $a$, and the even sum $g(a)$, are compared with F6 separately (different seeds, shorter runs). This is a consistency check of the F6 inner nodes; it does not enter $D$.

**Resolving power.** At the F6 node $z=a$ the standard deviation of $X$ per update, autocorrelation included, is about 12.1. With 600,000 updates per node the node error is about 0.016, the error of $D$ about 0.0027 and that of $\beta D$ about 0.0064. F6 gave $-\log r_1=0.0264(47)$. The cell can therefore show only an inner excess above about 0.013 in $\log r$ (two errors), about half the F6 value; a smaller excess, or a peak narrower than about $1/32$, would not be seen. No finite grid can bound an arbitrarily narrow peak.

**Cost and time cap.** The smoke test ran at 2.9 ms per update per run with three runs at a time on the desktop GPU, as F6 did; 153,000 updates take about 440 s per run, so the 18 desktop runs take about 45 minutes and the 18 laptop runs about 55 minutes (F6 ran 18% slower there). A run is started only while at least 1,200 s remain before 21:30 UTC, and a run still going at 21:30 UTC is stopped. The GPUs are released by 21:45 UTC.

**Integrity and exclusions, fixed now.** A run is used if and only if its file ends with the completion marker, its header matches its job line (sides, $\beta$, axes, $z$, seed, replica, burn-in, updates), and it has exactly 1,500 block rows with consecutive indices and three numerical fields each. A run that fails other than by the time cap is started once more with the same job line if the cap allows; the failure is recorded. Partial files are never used. Runs that are cut, failed or invalid are excluded and counted in the readout.

**Reading.** Once, when all 36 runs are complete: `twist_reduce inner <folder> 4 <F6 folder>`. Nothing is read before completion, and partial results are not used to stop or extend the campaign. If the cap stops it first, the reading is made with the complete runs, marked by the reducer as descriptive, and no extension is scheduled.

**Not predicted.** No value of $D$ is predicted.
