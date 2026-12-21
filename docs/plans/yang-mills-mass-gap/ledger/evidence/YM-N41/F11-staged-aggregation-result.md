# F11 staged receipt aggregation control result

The frozen bookkeeping reader and controls at 2e5ba5dc0 passed all
registered synthetic cases. The 24 disjoint chart-target stages gave
96 passed roots for each of the three combined targets and a complete
allocation PASS. Removing one chart-target stage yielded unresolved;
a strict negative witness yielded FAIL. The duplicate receipt,
duplicate chart-target with changed digest, incompatible Fourier
digest, and incomplete root-list mutations were rejected. Exit 0,
0.07 s wall, 15,424 KiB peak RSS, one low-priority CPU released.

No physical certificate or moment data was read. This validates the
bookkeeping flow; it does not validate the leaf proof or imply any
physical sign.
