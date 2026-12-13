# Customized Risk-of-Bias & Appraisal Rubric for EREG Studies

Risk-of-bias (RoB) appraisal is recorded separately from overall evidence certainty (`Overall_Evidence_Grade`) in `data/templates/ereg_extraction_template.csv`.

## Study-Design Tool Mapping
| `Study_Design` | Required `RoB_Tool_Used` | Key Appraisal Domains |
| :--- | :--- | :--- |
| `Human_CrossSectional` / `Human_RCT` | `QUADAS-2` | Consecutive/random enrollment, exclusion of solid tumors/lymphomas/acute infection, covariate adjustment (age, sex, smoking, `CRP`, `LDH`), blinded `EREG` assays, pre-specified vs. post-hoc ROC cutoffs, serum vs. plasma matrix consistency, LLOD handling, validated clinical scoring (`DAS28`, `CDAI`, `PASI`). |
| `Human_Cohort_Prospective` / `MultiOmics_Reanalysis` | `ROBINS-I` or `QUADAS-2` | Confounding control, donor/sample independence, selection bias, missing data, outcome measurement. |
| `InVivo_Animal` | `SYRCLE` | Randomization, littermate/inbred strain background control (e.g., *Ereg*-null background effects), blinded dosing/histology (epidermal acanthosis, synovial pannus), rack/cage housing controls, complete reporting of inflammatory + proliferative endpoints. |
| `InVitro_Cell` | `InVitro_Checklist` | Donor-matched controls, passage/reagent standardization, technical vs. biological replicate separation. |

## Separation of Risk-of-Bias and Evidence Certainty
- `RoB_Patient_Selection` and `RoB_Assay_Conduct` (`Low`, `Unclear`, `High`, `Not_Applicable`) capture study-level methodological bias.
- `Overall_Evidence_Grade` (`High`, `Moderate`, `Low`, `Very_Low`, `NR`) summarizes overall certainty across study design, directness, consistency, precision, and oncology-confounder control.
