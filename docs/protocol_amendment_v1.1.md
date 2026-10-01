# Protocol Amendment v1.1 — Summary of Changes from v1.0

**Date:** 2026-09-30
**Status:** Proposed

---

## Change 1: Title and Framing

**Old:** "Mechanistic Superiority of the 4-Month HPMZ Regimen over the Standard 6-Month HRZE Regimen"

**New:** "Mechanistic Basis for Treatment Shortening: Why 4 Months of HPMZ Achieves Equivalent Outcomes to 6 Months of HRZE in Drug-Susceptible Pulmonary Tuberculosis — A Quantitative Systems Pharmacology Analysis"

**Rationale:** Study 31 demonstrated non-inferiority, not superiority (HPMZ 15.5% vs HRZE 14.6% unfavorable). "Superiority" is defensible only on specific mechanistic metrics, not on clinical outcomes. The core scientific question is WHY 4 months suffice, not WHETHER HPMZ is better.

---

## Change 2: Remove RQ4 (HIV-TB Coinfection)

**Removed:** Research Question 4, Hypothesis H4, Module 6 (HIV-TB Coinfection Pharmacology), all associated DDI/IRIS modeling, and the 800 virtual PLHIV sub-cohort.

**Rationale:**
1. Study population is drug-susceptible TB; the HIV subgroup in Study 31 was small (n=194) and all on efavirenz-based ART.
2. Several rifapentine DDI parameters (DTG AUC reduction, CYP3A4 induction magnitude) were circular — simultaneously used as model inputs and as the quantities H4 claimed to predict.
3. Dropping this module tightens the project scope and removes the weakest evidentiary link.

**Files affected:**
- `src/hiv_tb/` — retained for reference but removed from active pipeline
- `scripts/06_run_hiv_tb_analysis.jl` — replaced with new Module 6 (lesion PK)
- `data/parameters/hiv_params.csv` — retained, no longer loaded
- `data/clinical/vpop_demographics.csv` — remove HIV_status, CD4_if_HIV rows
- `scripts/07_generate_vpop.jl` — remove n_hiv parameter (VPop = 10,000 general only)
- `scripts/08_full_comparison.jl` — remove HIV composite outcome

---

## Change 3: Add RQ6 / Revised RQ5 — The Immune-Finishing Hypothesis

### New Research Question (RQ5, revised)

**Question:** What is the mechanistic basis for HPMZ achieving equivalent bacterial eradication in 4 months as HRZE does in 6?

**Hypothesis (H5, revised):** Treatment shortening by HPMZ is driven not by superior caseum sterilization, but by faster clearance of the intracellular (B_i) and persister (B_p) compartments, which frees immune capacity to contain the residual caseum-resident non-replicating population (B_nr). The "cure threshold" is not a fixed bacterial count but a dynamic function of remaining bacterial burden relative to available immune surveillance capacity. HPMZ reaches this threshold by month 4; HRZE requires month 6.

### Supporting Evidence

1. **Rifapentine penetrates caseum poorly.** Sarathy et al. (Sci Transl Med 2018) measured a caseum penetration coefficient of 0.25 for rifapentine vs 1.0 for rifampicin. This is driven by rifapentine's 98% protein binding — only free drug diffuses into avascular caseum.

2. **Moxifloxacin also struggles in caseum** but excels intracellularly. Sarathy et al. (AAC 2019) showed moxifloxacin achieves modest caseum concentrations but excellent cellular granuloma and macrophage accumulation (20:1 ratio).

3. **Post-cure relapse is persistence-driven.** A 2026 computational study (PMID 41542609) demonstrated that relapse after microbiological cure is almost exclusively driven by non-replicating bacteria in caseum that stochastically reactivate, not by residual replicating populations.

4. **Granuloma sterilization depends on immune balance.** Gideon et al. (PLoS Pathog 2015) showed that each granuloma's sterilization outcome depends on its local ratio of pro- to anti-inflammatory cytokines, i.e., on available immune capacity.

### Testable Predictions

| # | Prediction | Test |
|---|-----------|------|
| P1 | Free rifapentine concentration in caseum is comparable to or lower than free rifampicin | Module 6 output |
| P2 | B_i and B_p clear ~2 months earlier under HPMZ than HRZE | Module 2 trajectories |
| P3 | Caseum B_nr at end of treatment is similar under both regimens | Module 2 trajectories |
| P4 | Post-treatment immune surveillance succeeds for HPMZ at month 4 but fails for HRZE at month 4 | Post-treatment simulation |
| P5 | HPZ fails because B_i/B_p not cleared; REMoxTB fails because cellular lesion bacteria not cleared | Validation Gates 5 & 6 |

### New Module 6: Lesion-Compartment Pharmacokinetics

**Objective:** Model drug partitioning from plasma into distinct TB lesion compartments and compute site-specific concentrations that drive the bacterial kill terms.

**Compartments:**
1. Uninvolved lung / epithelial lining fluid (ELF)
2. Cellular granuloma (vascularized, immune-active)
3. Caseous granuloma core (avascular, necrotic)
4. Cavity wall (fibrotic)
5. Macrophage interior (phagolysosome)

**Model equation:**
```
C_compartment(t) = C_plasma(t) × f_u × Kp_compartment × accumulation_ratio
```

**Parameters:** Penetration coefficients from Sarathy 2018, Prideaux 2015, Zimmerman 2017, Sarathy 2019. All measured in rabbit or human surgical specimens using MALDI-MSI.

**Integration with Module 2:** Drug kill rates in the bacterial dynamics ODE use compartment-specific concentrations:
- B_r kill → C_cellular_granuloma
- B_nr kill → C_caseum
- B_i kill → C_macrophage_interior
- B_p kill → weighted average across compartments

### Immune Model Upgrade

**Old:** Constant immune kill rates (immune_r = 0.01/day, immune_i = 0.005/day).

**New:** Dynamic immune capacity that scales inversely with total bacterial burden:
```
immune_kill_per_compartment = k_immune_max × (M_activated × T_CD4) / (1 + α × B_total)
```

When B_total is high (many bacteria across compartments), immune capacity is spread thin. As drugs clear B_i and B_p, immune capacity frees up to focus on remaining populations.

**Post-treatment phase:** After drugs stop, simulation continues for 12 months. Caseum bacteria reactivate stochastically at rate σ_reactivation. Relapse occurs if any reactivating bacterium escapes immune interception and regrows above a detection threshold.

---

## Change 4: Validation Framework — Failed Regimens as Negative Controls

**Added requirement:** The model must correctly predict both successful and failed regimens from a single parameter set calibrated only on the HRZE control arm.

| Regimen | Expected outcome | Why |
|---------|-----------------|-----|
| HRZE 6 months | ~14.6% unfavorable | Calibration target |
| HPMZ 4 months | ~15.5% unfavorable | Primary validation |
| HPZ 4 months | ~17.7%, NI not met | Negative control: moxifloxacin is essential |
| REMoxTB 4 months | Higher relapse | Negative control: rifapentine is essential |

**Rationale:** A model that only predicts successes could be right for the wrong reasons. The failed regimens test whether the model captures the correct mechanism, not just the correct average outcome. HPZ and REMoxTB are computationally free — two additional simulations with drug substitutions and no parameter refitting.

---

## Change 5: MPC/MSW Analysis on Free, Site-Specific Concentrations

**Old:** H1 framed in terms of total plasma concentrations.

**New:** All resistance metrics (f_MSW, %T>MPC, fAUC/MIC) computed on free concentrations at the site of action using Module 6 outputs. Additional target: free AUC₂₄/MIC ≥ 53 for moxifloxacin resistance suppression (Gumbo et al. JID 2004).

---

## Change 6: Synergy Module — Data-Driven Interaction Terms

**Old:** Protocol implied computing Bliss synergy from the model's own additive kill rates (circular).

**New:** Interaction terms must come from measured combination data (checkerboard assays, HFS-TB combination kill slopes from Gumbo 2023). Subpopulation coverage (which drugs hit which population, and how hard) reported separately from true interaction scores.

Bliss sign convention corrected: positive synergy index = synergistic (H2 and §4.4.1 now consistent).

---

## Change 7: DILI Module — Uncertainty Treatment

RPT-specific parameters (BSEP_IC50, CYP2E1 induction, MRP2_IC50) are treated as uncertain with wide ranges in sensitivity analysis. The DILI module's conclusion is conditional, not definitive. RQ3 reframed as: "Under what parameter conditions does HPMZ show a hepatotoxicity advantage, and how sensitive is this conclusion to uncertain rifapentine-specific parameters?"

---

## Revised Module and Script Map

| Module | Script | Content |
|--------|--------|---------|
| 1. PopPK | 01 ✅ | Two-compartment PK for all drugs (RPT fix pending) |
| 2. Bacterial dynamics | 02 | 4-subpopulation ODE with dynamic immune model |
| 3. Resistance | 03 | MPC/MSW on free site-specific concentrations + stochastic GPU |
| 4. Synergy | 04 | Bliss + Chou-Talalay + Greco with data-driven interaction terms |
| 5. DILI | 05 | Mechanistic hepatotoxicity with uncertainty bands |
| **6. Lesion PK** | **06** | **Drug partitioning across lesion compartments (NEW)** |
| 7. Virtual population | 07 | 10,000 patients (HIV sub-cohort removed) |
| 8. Comparison | 08 | Head-to-head with failed-regimen negative controls |
| 9. Sensitivity | 09 | Sobol/Morris with emphasis on uncertain RPT parameters |

---

## Revised Publication Plan

**Primary manuscript:** "The immune-finishing mechanism: why 4 months of HPMZ achieves equivalent TB cure to 6 months of HRZE — a lesion-resolved quantitative systems pharmacology analysis"
— Target: CPT: Pharmacometrics & Systems Pharmacology or Nature Communications

**Companion manuscript:** "Lesion-compartment pharmacokinetics reveal that rifapentine's treatment-shortening advantage is not driven by caseum sterilization"
— Target: Antimicrobial Agents and Chemotherapy

**Methods manuscript:** Unchanged.
