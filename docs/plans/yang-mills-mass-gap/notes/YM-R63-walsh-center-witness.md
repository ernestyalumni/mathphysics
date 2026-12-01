# A sharper necessary condition from the eight center sectors

**Kernel-checked finite theorem.** Let $p$ be any law on the three-bit difference table, $r$ the simultaneous mean of the three coordinate signs, and $P_c$ the R61 coarse purity. If $P_c\ge e^{-1/45}$, then $|r|<61/500=0.122$. Here $r$ is the average of the three coordinate means. The means can differ. This extends the R62 observable and lowers its necessary threshold. The compact Wilson identification retains the status stated in R49.

Write $v=\sqrt p$ and let $a$ be its orthonormal Walsh transform. Parseval gives $\sum a_k^2=1$, and the shift formula gives $P_c=\sum a_k^4$. Nonnegativity of $v$ makes $a_0$ dominate every $|a_k|$, hence $P_c\le m=a_0^2$. Bounding the sum of the remaining squares of spectral weights by their squared total gives $P_c\le m^2+(1-m)^2$. The first inequality selects the larger quadratic root. The proof obtains $m\ge 0.98888$ using the rational exponential lower bound $(2879/2880)^{64}\le e^{-1/45}$. [Exact transformation and concentration](../ledger/evidence/YM-R63/Walsh.lean).

Let $u$ be the constant unit vector and $f$ the average coordinate sign. Its eight entries have values $1,1/3,-1/3,-1$ with multiplicities $1,3,3,1$. For $z=28/5$, weighted Cauchy–Schwarz gives
$$m=\langle u,v\rangle^2\le h(z)(z-r),\qquad h(z)=\frac18\sum_x\frac1{z-f(x)}=\frac{963340}{5336529}.$$
Negating $f$ leaves $h$ unchanged. The rational lower bound on $m$ therefore yields $|r|\le1468965031/12041750000<0.122$. The certificate checks both signs, the complete quartic Walsh identity and the bitwise XOR table. Numeric agreement with an optimized dual is unnecessary. [Resolvent certificate](../ledger/evidence/YM-R63/Resolvent.lean) · [Eight-declaration replay](../ledger/evidence/YM-R63/lean-audit.txt).
