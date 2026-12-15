# R504 executable seal

Source freeze: design `f5d39f32`, sampler and C++
reader `a23d1104`, independent arithmetic and comparison
`1505bbaa`. All source digests in the two manifests
were checked prior to launching a device.

| Built executable | SHA-256 |
| --- | --- |
| RTX 3060 sampler | e52b23d25a52188c71911f740de69c63e923b4eafefca7a0f3dc3cc263e2ce41 |
| RTX 3070 sampler | c2997fbcce93064bbeb09c0069fcb90ae2a4706d18c899a2ac82d781d711d86f |
| C++ primary reader | c15f57f876f7268e5586581f02a03b57776896af43555dd48548ecfecc676bf9 |

The independent local-model prompt and result SHA-256
digests are respectively
`5270b7e0fffc7ebaa9969500b9f16b0551bf2ca089ea5893306270d138f2f449`
and
`3b0f909399222c78af798f71352ca4ff5fd070480eea0083f0dbce4f883b9b94`.
Their portable arithmetic appears in the frozen source.
