import Lake
open Lake DSL

package «cosmology-genesis» where
  version := v!"0.1.0"

require mathlib from git "https://github.com/leanprover-community/mathlib4" @ "v4.33.1"
require EvgenyTheorem from git "https://github.com/RFT-SIRM/Evgeny-Theorem" @ "3d998040849946e256611524d5b4245c28235d3f"

@[default_target]
lean_lib CosmologyGenesis
