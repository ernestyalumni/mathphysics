# F11 exact held-out gate and initial combined chart receipts

**Result.** Full cap-two independently matched sealed Fourier input
has SHA-256
0b0d0540d84d72fc3e9ab6de9a8bd4d2ed16f9eb67e7a64293793301e17dfbd4.
The primary exact F1b invariant conversion and held-out gate at
10c72b5d1 passed all six prior E2d physical rational moments exactly.
The primary invariant CSV SHA-256 is
335d5959bc144cbfd152715ab286122b51a8f996e8f193d43d88aa3311a3e49c,
heldout receipt SHA-256
dd8a1f29171139168ceb64756a6c45e132bc191165b05f48aa954324450d44e6.
Exit zero, 3.57 s wall, 28,872 KiB RSS; one niced CPU released.
An independent direct conversion also checked all six exactly.

The original chart scheduler used the frozen primary combined
allocation and exact native root transform, with all-negative-node
companion witness evaluation. Each initial chart worker had the
same fixed limits (300 s, 512 MiB, roots 64 nodes/depth10) and
fresh machine claim. All active workers were reaped and released.
No negative witness appeared in these four original chart workers.

| Chart | Exit | All-three PASS root indices | PASS counts (u,ell,S) |
|---|---:|---|---|
| +++ | 0 | 0–11 | 12,12,12 |
| ++- | 124 | 0–8 | 10,9,9 |
| +-+ | 124 | 0–5 | 7,6,6 |
| +-- | 124 | 0–5 | 6,6,6 |

Original chart manifests in the same order have SHA-256:

- 96701188dde714746d3f92203cf68a5e9add7bfdd8b91564c94dbf3db1541129
- e47b5f856a54947323745177ce16d980fffc0e9c77e14b294f1c7494fa61fe2b
- cf6a5428b014526ceed4300443578e67d707d0467ea7a13980836cfb3a704b9c
- 2c8924077b2324ae9f572e12a48f29e6e0e8c01e2502440670609fda6930d6a4

The scheduler itself exited 130 by deliberate SIGINT to prevent
launching the remaining pending -++ and -+- old-source charts,
waited for both active workers and recorded their actual timeout
exits. No successful or active child was killed by that control
action. The separate optimized source retains all originals.
Unvisited and incomplete roots remain explicitly unresolved.

The +++ original chart independently passed direct-affine
certificate replay of all 36 roots and 98 accepted leaves
(u50, ell24, S24), checking all 6,548,850 exact Bernstein controls
nonnegative, no unresolved leaves. Independent receipt SHA-256
997256eca183821b406e2233060bff69a1bf3c9999ee80e1e13ecd6aa7883987.
Independent execution was 274.86 s, 180,516 KiB RSS, CPU released.
This is one complete chart of the required eight, not a uniform
cap-two sign. The three partial original charts supply exact
candidate root records for separately merged/replayed chart
certificates. The full-spin connected-row and spatial gluing
conditions, and the mass gap, remain open.
