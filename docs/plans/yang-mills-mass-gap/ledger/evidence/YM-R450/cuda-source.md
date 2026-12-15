# CUDA active-plaquette oracle

Build from this directory after freezing the independent reader. Launch each command only under its registered machine claim.

```sh
nvcc -std=c++17 -O2 -arch=sm_86 active_twists.cu -o "$BUILD/active_twists"
"$BUILD/active_twists" pilot > "$OUT/primary-pilot.txt"
"$BUILD/active_twists" pilot --mutant wrong-01-23 > "$OUT/primary-mutant.txt"
```

After the pilot and mutant gates pass, run `active_twists full` under the full claim. The pilot emits 12,480 rows and the full run 798,912. Each row is `L FIELD ACTIVE_MASK RANK MASK64` in ascending shape, field, and mask order. The unsigned decimal allowed-set mask uses bit \(z\) for the integer twist class \(z\).

The geometry uses the indexed four-link plaquette order in `design.md`. Quaternion multiplication uses doubled integral coordinates and the sign of its scalar component. A repeated link cancels from the binary row independently of the quaternion product. Every mask is evaluated, including masks containing a zero-trace face. The high-coordinate pair defines each seam as in YM-R447, Section 1. Only link columns supply pivots. The residual rows constrain six twist bits by intersections of precomputed parity masks. A contradictory system still reports its link rank and emits a zero allowed-set mask.

The mutant exchanges the twist columns for planes 01 and 23. For \(L=1\), field 0, and active mask 1, the ordinary row has rank zero and allowed-set mask \(6148914691236517205\). The mutant has the same rank and allowed-set mask \(4294967295\).

The GPU streams at most 32,768 rows at once. It allocates one 512 KiB record buffer on the registered CUDA targets, with 584 bytes of constant tables. Each thread has at most twelve 32-bit pivot slots and two 64-bit residual equation masks. There is no dense geometry-dependent device allocation.
