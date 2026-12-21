# NA1rw primary synthetic controls

Primary source 50b3bafc5dc9b421af61043f595d8fea0ecfdfb3,
registration 5d984e1551ecbc574edf67b65cebdccb0116ae3f.
The PI reported the separate independent implementation and its
synthetic checks A–G passed before primary execution. The primary
control command was run with a fresh ym-mon sample, one nice-19
CPU, 60 s cap, 512 MiB address-space cap:

    python3 -B matrix_reduce.py --controls

Exit 0, 0.18 s wall, peak RSS 17,404 KiB.

    PASS rational_expectation
    PASS signed_control
    PASS rank_control
    PASS weighted_control
    PASS block_control

The stdout SHA-256 is
fea1445a8c90179fcd53f16396be851da8d4f9c7c6e6db00fb895a75ef350bf1.
The private run directory retains stdout, empty stderr, timing,
monitor sample and a SHA-256 manifest. CPU claim released.

No physical raw data or cross moments were accessed in this
execution. The two independently frozen synthetic control suites
passed. The PI must dispatch the exploratory replay separately.
