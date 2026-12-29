# SEED71qvzo arithmetic check record

**Scope.** Author-side arithmetic calibration. An independent reduction by a different model family was requested on the local tracker. It is pending. The paper derivations give independent rational comparisons and do not assume this execution is reliable.

**Frozen source.** Commit `9c7ef91b5` in this directory contains the design and the only input, `guards.py`. A desktop resource check and the temporary CPU claim preceded execution. An initial bookkeeping wrapper exited before invoking the program. After another resource check the registered command ran once under the stated limits, and the CPU claim was released. The exit status was 0 with empty stderr.

~~~text
aspect-064 checks 14 failures 0
mixed-0645 checks 24 failures 0
old-aspect-limit checks 6 failures 0
exploratory-0648 checks 20 failures 0
SUMMARY failures 0
~~~

The SHA-256 digest of this stdout including the final newline is `20cf359b91c29d891684a48e54556622436bf186bee9ecae03b233210c5ff8c2`.

All four named groups passed the frozen decision. This includes correctly rejecting the negative control at 1/50000. The tighter .0648 group concerns the endpoint guards only. The proof must still account for the earlier grid and accumulated finite steps. There were no Wilson samples, eigenvalue measurements, or field-theory threshold crossings in this check.
