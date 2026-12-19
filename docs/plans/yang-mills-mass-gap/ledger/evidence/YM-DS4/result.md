# DS4 independent-elimination first certificate search

Registered at 9b7871428, code fef9dc4e0, analytic pins fe2bb4305 and 4c802f6b5. One niced desktop CPU, single-thread BLAS, released after completion. No GPU. All selected candidate geometries were checked against the independent side-six reconstruction of the period-two stencil; their exact column vectors agreed, and the adjacent-class geometry mutant was rejected.

Selected exact rounded-weight upper bounds (full fractions, independent class patterns and weights in output.txt):

| Pattern | beta | Upper alpha | Sufficient certificate |
|---|---:|---:|---|
| universal | .24 | .727901583544026 | passes |
| universal | .25 | .759582913882558 | passes |
| universal | .26 | .791528656735703 | passes |
| universal | .27 | .823766820042597 | passes |
| universal | .28 | .856327118841186 | passes |
| universal | .29 | .889241115019869 | passes |
| G116 | .25 | .733045529895816 | passes |
| G116 | .26 | .765189331449352 | passes |
| G116 | .27 | .797802688759574 | passes |
| G116 | .28 | .831157219547480 | passes |
| G116 | .30 | .911472685897344 | passes |
| W4F | .3163 | .795731274105994 | passes |
| W4F | .32 | .809930662293107 | passes |
| W4F | .33 | .850221822217301 | passes |
| W4F | .34 | .893829624725627 | passes |
| W4F | .35 | .959002973527615 | passes |
| W4F | .36 | 1.017401075251317 | no pass |
| W4F | .38 | 1.140678663458988 | no pass |
| W4F | .40 | 1.282041217123744 | no pass |

All predicted lower passes held. The prediction that the universal .29 target would fail is false: it passes with unit survivor weights and a 16-class periodic eliminated pattern. The universal pattern has exactly one eliminated link per original plaquette because it is independent and has 16 classes each incident to six plaquettes, out of 96 plaquette classes per period-two cell. Thus for any surviving k there are twelve survivor partners and six eliminated partners, and each eliminated partner's shared plaquette has exactly two other survivors and fifteen other distinct survivor partners. In this geometry the unweighted universal formula simplifies to

alpha = 12 t + 6 max(0,2(C-t)+15 D),

where s uses r_h=6 in the DS4 analytic coefficient. This gives an exact hereditary comparison even when additional fixed/frozen patterns delete variables. For the W4F endpoint .35 the eliminated pattern has 13 classes, and the printed positive rounded weights are frozen.

These are strict sufficient upper bounds for the stated new survivor marginal condition, not a numerical estimation of actual maximal correlation. Conditional on the analytic comparison, they would yield the full hereditary strong-mixing decay and extend the previously reviewed fixed-coupling split geometry. The analytic multi-tilt and mediated-staple derivation and exact checker still require independent-family review before relying on the new endpoints. No weak-coupling tuning or physical mass gap is established. The no-pass targets do not exclude other independent sets, weights or inequalities.

Reproduction: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 search.py from this directory.
