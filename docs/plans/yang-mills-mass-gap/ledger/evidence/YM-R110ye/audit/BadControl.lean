import Lean
/-! A control for the kernel checker: `bad : False`, added without the kernel.  It is not part of any proof. -/
open Lean Elab Command
set_option debug.skipKernelTC true in
run_cmd liftCoreM <| addDecl <| .thmDecl { name := `bad, levelParams := [], type := .const ``False [], value := .const ``True.intro [] }
#print axioms bad
