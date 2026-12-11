# YM-A06 verification

Use the pinned offline image `claw-work/lean-agent:lean4.35.0-mathlib`.
Its local image ID for the recorded replay was
`sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa`.
The kernel reported Lean 4.35.0, commit
`eb6cafb7290e8bd5f2937522d8d804f58f02bafc`.

From the repository root, set the evidence directory as follows.

```sh
tree="$PWD/docs/plans/yang-mills-mass-gap/ledger/evidence"
docker run --rm --pull never --network none --read-only --cap-drop ALL \
  --security-opt no-new-privileges --cpus 1 --memory 6g --memory-swap 6g \
  --tmpfs /tmp:size=512m,mode=1777 \
  --mount "type=bind,src=$tree,dst=/src,readonly" \
  --mount "type=bind,src=$tree/YM-A06,dst=/check,readonly" \
  --entrypoint sh claw-work/lean-agent:lean4.35.0-mathlib /check/check-prop5.sh
```

`check-prop5.sh` creates the compiled modules only inside the container
and exits on the first error. The reference transcript is `PropFive.check.txt`.
It records SHA-256 for each of the three existing inputs and the two new
source files, followed by the declarations' axiom reports.
`TwoDirectionAt.lean` has two preexisting unused-variable warnings.
The proof files and the transcript are small enough to inspect directly.
