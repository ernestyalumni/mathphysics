# R511 executable seal

Design `b9331ede`, native sampler and primary reader
`00fbe25e`, independent geometry, Qwen-derived arithmetic
and comparator `c38c2c78`. Build verified on both hosts
before invoking either sampler.

| Executable | SHA-256 |
| --- | --- |
| RTX 3060 nested sampler | b998dbd3b4e156380ef20a8962c0363e51fa4afd493a6ae5cf5c091fb8379b1c |
| RTX 3070 nested sampler | 85b6a12259ad976938f97c809f283b616730c2aadf7f1987bc2b1123ebf690d5 |
| C++ primary reader | 2509a36d07612c591d683dfda6748ac6c54a86c35533903dc33c8106557542f1 |

The local model request and completion SHA-256 are
`b38b340ac539c512e75cc7f6d8c2aa29c42c3d9164176ee23b7a0b9d62bbe12f`
and
`30c54acb25d298ed416307398fb2a27c94c559c9c84f4752d7e0034d44af7fe2`.
The independent reader uses the checked paired moments and
its direct complex matrix audit.
