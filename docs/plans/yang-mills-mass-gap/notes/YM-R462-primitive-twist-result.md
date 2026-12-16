# YM-R462. Exact check with primitive twist measurement errors

The desktop and Mac implementations matched all 180 endpoint
records after the independent reader applied the declared
nonnegative lower endpoint to every grouped moment. Its first
reader had applied this only to the first moment. The first
output and source pin are preserved separately, and the
reconciled stream uses `004ae79c` and has SHA-256
`b9ea49fdce4a3423bf126d948eb18236d852246c6999c172b52a6445209efbd4`.
Both readers independently checked containment of the true
held period-eight purity. Exact zero-error values reproduce
R459 with the appropriate grouping.

Retaining dependence among the primitive input traces improved
at least one endpoint in 111 of the 180 rows. The largest
lower improvement was on A with all sectors and 5% input
uncertainty, from 0.349328683816 to 0.559811104946.
The largest upper improvement was on C with all sectors and
5% error, from 0.684898727550 to 0.575475737101.
The one-cut positivity constraint was sometimes tighter than
the two box methods. For B and cut 4 at 0.1% the upper endpoint
decreased from 0.871481140717 to 0.871269677735.

These intervals treat primitive ordinary and electric-inserted
traces as the uncertain inputs. R459 simulated independent
sector errors, a different input model. No new Wilson precision
claim follows from the collapsed binary-gauge control.
