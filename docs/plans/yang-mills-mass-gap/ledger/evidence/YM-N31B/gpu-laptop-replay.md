# YM-N31B — Laptop CUDA replay

After the desktop result 076fe6ec0 and the previous laptop
allocations released, a fresh resource sample showed the laptop
RTX 3070 idle and cooled, with sufficient memory for a brief
calibration. The frozen CUDA and packet header sources were
rebuilt with CUDA 12.6 for capability 8.6. All six transferred
source and authenticated packet digests matched, before the
control phase and again before primary execution. The registered
signed control and its sign mutation passed before the two
primary cases. All four GPU launches, the independent CPU
comparisons and the device slot completed with zero exit status.

The four returned TSV files (both physical geometries and both
synthetic controls) are byte-identical to the desktop RTX 3060
CUDA 13 run. The complete comparison record is also byte-identical.
In particular all 4,239 physical entries and 216 synthetic entries
agree on both GPU devices, and the complete maximum-error table
in the desktop result holds for the laptop as well.

This completes the two-device calibration registered in b31b6e3a2.
Both actual device allocations have been released. The small
operational scratch and complete returned logs, tables and
comparison record are preserved in the private run data. A
different-model-family review remains necessary. Identical
device results validate the signed finite quadratic arithmetic;
they do not establish the interacting transfer spectrum or a
physical mass gap.
