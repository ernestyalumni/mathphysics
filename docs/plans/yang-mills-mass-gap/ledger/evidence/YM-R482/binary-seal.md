# R482 binary and reader seal

The design and forecasts were registered at 1945d40e.
The source adapter at 8c1ee373 checked the pinned R470
sampler, R470 support sources, and uncompromised native
crate tree. The complex-matrix independent reader is a
design-only delta to the Kimi R470 implementation
(36ab651f), followed by the provably equivalent switch
feasibility audit (a22c2197). The diagnostic reducer
at 98d41789 was frozen before running either control.

| Object | SHA-256 |
|:---|:---|
| Generated Rust, identical on both hosts | 0269aabc9cdd648e31344ed9b4c397bbd20cbc8b3bad7e7af80b92566389b376 |
| Generated quaternion reader | 15ecefcf13a6af6966b48bce6f06d1ad9e9b386ba7c2542dca55ad2f8ec125f2 |
| Bundled quaternion dependency | def5be528a98627ff52ea740dba59e7258150e2d8865d041471ac52105940a90 |
| Kimi matrix-based reader | f0dbb202f0b036ac696d36a22523a48f892691e510a6d578b56a52dd57785c40 |
| Diagnostic reducer | 9d0c1cdeb9d7a37d5266e17d96435baf540f1e5d60ddf6318800d6993aa92901 |
| Desktop sm_86 binary | e117e124eaa279e3a508083ad5fc785227293c540b4e453843c0ac3548adfd27 |
| Laptop sm_86 binary | 51461fc5965eed896e7295dd9b9f10b2acfeb519011f47f4792a6b530a04c411 |

Both CUDA binaries are offline cargo release builds with
the same native dependency source. The laptop build uses
CUDA 12.6. Link and quaternion storage follows R470.
