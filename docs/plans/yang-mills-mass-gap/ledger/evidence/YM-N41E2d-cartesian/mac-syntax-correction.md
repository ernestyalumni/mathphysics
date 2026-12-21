# Cartesian oracle parse-only correction

The recovered Mac launcher aeb4da862 enforced its resource monitor but
the child Python interpreter exited status 1 at the parse stage.
A parenthesis was missing from the monomial-basis generator expression
in the stage-two basis() definition, preventing any function execution.
No H-stage output existed, and the remote stderr, launcher receipt and
resource release were preserved. The parse failure occurred even though
the requested first-stage command does not call basis().

Remove the extra generator opening parenthesis, preserving the exact
expression and iterator. Validate the complete file by ast.parse with
Python 3.9 grammar, without importing the module or running any
scientific function. The source has no other changes. Freeze before
any resumed acquisition. Neither primary spin-generated arrays nor
moment outputs were read.
