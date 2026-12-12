# [Propagation](@id path-integral)

The module `Bifrost.PathIntegral`: the propagation problem and its solution, the accuracy
budgets, and the integrator beneath them.

| Requested quantity | Entry of the solution | Unit | Needs `labframe!` |
| :--- | :--- | :--- | :--- |
| `:J` | `J`, the Jones matrix in the lab's basis | none | yes |
| `:J_dw`, with `:J` | `J_dw`, its derivative with respect to angular frequency | s | yes |
| `:dgd` | `dgd`, the differential group delay | s | no |
| `:phase` | `phase`, the phase common to both polarizations | rad | no |

A quantity that was not requested holds a [`NotComputedError`](@ref) in its entry.

```@autodocs
Modules = [Bifrost.PathIntegral]
Order = [:type, :function, :constant]
Filter = api_entry
```
