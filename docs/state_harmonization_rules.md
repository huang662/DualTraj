# State Harmonization Rules

DualTraj currently collapses fine-grained T-cell labels into four harmonized classes used for cohort-level TRI analysis.

| Fine-grained pattern | Harmonized class | Rationale |
|---|---|---|
| contains `tex`, `ex` | `Exhausted` | exhaustion-like terminal or dysfunctional states |
| contains `act`, `eff`, `non-exhausted`, `xcl1` | `Activated` | activated or effector-like states |
| contains `naive`, `mem`, `tcm` | `Memory` | naive or memory-like states |
| contains `treg`, `tfh`, `th1`, `th17`, `tem`, `prolif` | `Intermediate` | regulatory, helper, proliferative or mixed-function states |
| everything else | `Intermediate` | conservative fallback |

## Sensitivity variants used in the current manuscript

- `default`: rule table above
- `treg_memory`: reassign `Treg`-like labels to `Memory`
- `th17_activated`: reassign `Th17`-like labels to `Activated`
- `prolif_activated`: reassign proliferative labels to `Activated`
- `tem_memory`: reassign `Tem`-like labels to `Memory`

These variants were evaluated in [outputs/harmonization_sensitivity/state_mapping_sensitivity.csv](D:/文档分析/轨迹分析/outputs/harmonization_sensitivity/state_mapping_sensitivity.csv).
