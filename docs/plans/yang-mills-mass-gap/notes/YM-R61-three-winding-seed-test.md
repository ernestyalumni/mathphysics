# A three-direction center test of the short Wilson box

**Kernel-checked finite theorem.** Record one winding sign per spatial axis on each of two opposite time slices. Let $p_x$ denote the probability that their three-bit labels differ by $x$. Invariance under simultaneous center flips makes the entry at labels $a,b$ equal to $p_{a\oplus b}/8$. For $v_x=\sqrt{p_x}$ the resulting coarse purity is
$$P_c=\frac18\sum_d\left(\sum_x v_x v_{x\oplus d}\right)^2.$$
The finite binning inequality gives $P\le P_c$. R65 and the [full-link result](../ledger/evidence/YM-O08-binning/README.md) give the compact inequality and identify the exact Wilson bin masses, including the ninth tie bin. The eight-label XOR reduction uses the paper Gibbs flip and null-tie arguments in the [winding audit](YM-O08-winding-recovery.md). Floating-point sign correspondence and statistical inference have their own evidence. The implementation checks each center flip on the sampled starting configuration and counts exact ties. The eight-cell calculation also agrees with explicit matrix and Walsh calculations on independent controls. [Finite proof](../ledger/evidence/YM-R61/CenterTable.lean) · [Seven-declaration replay](../ledger/evidence/YM-R61/lean-audit.txt) · [Observer](../ledger/evidence/YM-R61/observer.rs) · [Controls and reducer](../ledger/evidence/YM-R61/reduce.py).

**Exploratory statistics.** On the primary $n=4,\ \beta=2.4$ short box, eight separately seeded chains gave mean plug-in $P_c=0.953731$, standard error $0.002601$, 95% Student interval $[0.947581,0.959881]$, and pooled estimate $0.954341$. This met the preregistered flag below $e^{-1/45}=0.978023$. A one-direction diagnostic on independent chains did not flag this cell. At $n=2,\ \beta=2.4$ the three-direction interval was $[0.518928,0.549812]$. At $n=4,\ \beta=0$ the mean was $0.999425$ and the pooled value $0.999874$, while the exact value is one. This last check exposes the downward plug-in bias. The interchain interval measures sampling spread around the chain estimator and need not cover the exact purity. A fresh test on a linear observable addresses this issue in R62. [Preregistration](../ledger/evidence/YM-R61/design.md).

## Registered secondary cells

At $n=6,\ eta=2.27$, all eight chains finished by the original cutoff.
The mean coarse purity was 0.999720 (SE 0.000037), with interval
[0.999631, 0.999808] and pooled value 0.999950. This cell did not flag.
At $n=6,\ eta=2.285$, only four of eight chains were complete at the cutoff.
The original status is **incomplete**. A separate registered recovery finished
that cell and found no flag. [Recovery and scope](YM-O08-winding-recovery.md).
