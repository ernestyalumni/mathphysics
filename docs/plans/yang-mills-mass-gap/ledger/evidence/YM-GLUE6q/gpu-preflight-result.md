# GLUE6q synthetic CUDA oracle preparation — result

The source amendment and synthetic comparison freeze `6e458b274e41e29adc16a5ea010fc3d2308f3b23` prepared the exact input/oracle as registered. The CPU-only generator exited 0 with 17 datasets, 198 queries, and 594 expected GPU records. Wall 0.95 s, max RSS 15604 KiB, one niced desktop CPU claimed/released after fresh ym-mon. No CUDA compilation or GPU use. The public source hashes and exact file seals follow:

- amended kernel SHA256 `e48b56a057e3c30da782bb1dc4db8d20c69195b63100abb5672297a5cccbb785`
- host fixture generator `c8acdeca69a2b18d3fc6d42a1de8aba10d4553ab4508871291309abd3954b0d6`
- host oracle verifier `001dccab1ebf892c76fa3c21354ffd0702bf39d88519e2c47093b2cdb810c8b5`
- prospective CUDA harness `f081152bceb0958641a9b9e1e9cf3eff19db4056fc7177e113dfaa2f601b4394`
- sealed input.txt SHA256 `268003807e122752b575582f6fc511cd6e8bda24b76be6275fc84274f4abfe7d`, 81775 bytes
- sealed oracle.json SHA256 `9fe91936b311d95cbe15dcc96ad0fb7acfa84d53b65b51d8cc1d5f1e1fb60fc9`, 120861 bytes

Exact inputs, rational oracle, log, exit status and SHA inventory remain in the local PI archive. Independent fixture/oracle reader and relevance review are still gates for any compiled validation. The previously independently reviewed CPU harmonic algorithm is unchanged. The GPU metadata amendment flags zero-rounded lower contributions even with positive aggregate lower. No GPU result, Wilson table, physical q, or tensor integral is obtained.
