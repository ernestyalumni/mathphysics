# Evidence for YM-R107br

Review of `notes/YM-R107b-seed-implies-tube-area-law.md` by tracker `grok-r107br`. The note under review is the file at commit `fb8c5b0`.

## Files

| File | Content |
|---|---|
| `twod_check.rs` | Independent exact check on two-dimensional SU(2) lattice gauge theory. Outward decimal interval arithmetic, 48 significant digits, Rust standard library only. |
| `twod_check.out` | Stdout of that program. No paths. |

The formulas are derived in the source header and in the review note. They are not a translation of `ledger/evidence/YM-R107/twod_exact_check.py`.

Character expansion: \(\exp(\beta a_0(U))=\sum_j \alpha_j\chi_j(U)\) with \(\alpha_j=2(2j+1)\beta^{-1}I_{2j+1}(\beta)\) and \(f_j=\alpha_j/(2j+1)=2I_{2j+1}(\beta)/\beta\). On a torus of area \(A\), \(Z=\sum_j f_j^A\). A center twist multiplies the weight of spin \(j\) by \((-1)^{2j}\), so \(A_0\) is the sum over integer \(j\) and \(A_1\) the sum over half-integer \(j\). Ratios depend only on \(w_k=I_k(\beta)/I_1(\beta)\), \(k=2j+1\): odd \(k\) in the sector without flux, even \(k\) in the sector with flux. \(\kappa=2\log Z(2n^2)-\log Z(4n^2)\) and \(-\log\rho=\log(A_0/A_1)\) on the area \(2\cdot 4^m n^2\).

A term that is negligible beside its own sector sum is omitted from the lower endpoint and charged to the upper endpoint by a proved tail. The leading character of each sector is always kept.

## Commands

From the repository root, one thread:

    nice -n 19 rustc --edition 2021 -O -o .grok-scratch/twod_check docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R107br/twod_check.rs
    nice -n 19 .grok-scratch/twod_check

The binary is a build product and is not evidence. The compiler may warn about unused helpers; `main` does not call them. Stdout of the second command is `twod_check.out`.

Replay of the author's scripts, with the project virtualenv interpreter that provides mpmath (the absolute path is omitted):

    nice -n 19 python docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R107/seed_constants_interval.py
    nice -n 19 python docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R107/twod_exact_check.py

Both replays matched the committed reports byte for byte.

## Result of the independent check

Grid: \(\beta\in\{1/2,1,3/2,2,5/2,3,4,5,6,7,8,10,12,14,16,20\}\), \(n\in\{1,2,3,4,5,8\}\), and \(m=0,\ldots,4\) for \(n\le 3\), \(m=0,\ldots,3\) otherwise. Cases with \(\kappa>1/19\), or with \(\kappa\) not resolved above \(10^{-18}\), are skipped and are not counted as tests.

213 cases with \(\kappa\le 1/19\) satisfy \(-\log\rho\ge 4^m c(\kappa)\), the floor \(\rho\le(y/2)(1+y^2)\), and \(\kappa^{(0)}\le\kappa\). 47 cases were skipped for \(\kappa>1/19\). The smallest margin per unit of \(4^m\) is \(9.21134786958\times 10^{-19}\), at \(\beta=2\), \(n=5\), \(m=3\), where \(\kappa=1.35460993612\times 10^{-18}\). The smallest ratio of that margin to \((17/25)\kappa\) is \(1.0000000\) at the printed eight digits, at \(\beta=6\), \(n=8\), \(m=3\).

The same run encloses \(c(1/19)\), \(c(1/45)\), \(c(1/45)-1/45\), \(4(1+e^{1/19})e^{1/19}<9\) and \(e^{1/19}e^{-c(1/19)}<1\), in agreement with `seed_constants_interval.report.txt` on every printed digit.
