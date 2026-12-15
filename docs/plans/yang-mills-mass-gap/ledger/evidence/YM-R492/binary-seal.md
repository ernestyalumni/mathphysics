# R492 pre-acquisition seal

Design 30a1801e and pre-data schedule amendments
b97c3a42 and e11d91d7. Source d405962a plus cadence
correction 9e64821a. Independent replay 5150f8fe.
The two acquisition binaries were compiled offline
from identical generated Rust and a verified native
crate. The matrix arithmetic and Haar posterior
normalization use the pinned Kimi source from R470.

| Object | SHA-256 |
|:---|:---|
| Assembled Rust source | a10f071c6cf6a6f86e66f763aacdc682a43823a5511ffe7053e80223a1c1fd35 |
| Desktop CUDA binary | be98aac0ad526d246ab28f53133c01da9c9b5c21ce069408c77259cf4fc3d731 |
| Laptop CUDA binary | 250076153c9d5e96171db5ed7ee651fb2ce52d8b64f3ab4bf59063c51c2e4f38 |
| Independent Kimi matrix/Haar module from R470 | aa079341396f47d70163f7de635895794dbd48e3681504846201d02d9909395c |
| Exchange and matrix audit driver | 7d115d222c97fcb63af8aebf2ee7fd989ab02b02b2f2fe4d54978c6db512535f |

Each complete chain produces 3808 swap proposals,
896 pre-swap binary field audits, and 256 reported
high-rung posteriors with 64 independent audited
post-swap posterior readings. The wider audited
cadence precedes any acquisition.
