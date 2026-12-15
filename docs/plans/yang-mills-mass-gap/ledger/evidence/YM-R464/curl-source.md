# R464a direct CUDA curl power traces

The producer constructs each row of the twisted curl from its four
signed indexed edge incidences. It constructs the adjoint by
transposing the same incidence table. On a side of length two the
parallel directed edges are distinguished by their base sites.
The original edge basis is propagated as a batch through the
curl and its adjoint for each power. Only the power diagonals are
copied back to the host. Each coefficient carries both registered
prime residues.

The producer checks the identity diagonal sum at power zero and the
trace `12V` at power one in both residues. It emits 400 canonical
`CURL SHAPE MASK M RESIDUE1 RESIDUE2` records in registered shape
order and ascending mask and power. The power-zero check is outside
the canonical stream.

The largest fixture has 1,536 edge coordinates and 1,536 face
coordinates. Its two dense residue buffers, incidence tables,
and eleven diagonals allocate 37,982,208 device bytes, about
36.3 MiB. The complete replay evaluates 437,391,360 four-term
rows across both incidence applications, with approximately 17.5 GB
of nominal field reads and writes before cache effects.

## Build and replay

Build from the frozen worktree once the independent reader is pinned.
Choose the architecture for the assigned device and put the binary
and output in the designated replay directory. The commands show
`sm_86` for the RTX 3060 and 3070.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R464/curl_trace.cu \
    -o "$R464_BUILD/curl-trace"
sha256sum "$R464_BUILD/curl-trace"
```

Under the registered single-device claim, expose the assigned GPU and
run the complete packet.

```sh
timeout 900 "$R464_BUILD/curl-trace" > "$R464_CURL_ROWS" 2> "$R464_CURL_LOG"
```
