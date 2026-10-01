# Parameter Audit & Calibration Plan

## Principle: Every number must trace to a published source or be explicitly flagged as fitted

Parameters are organized by module. Status codes:
- ✅ SOURCED: published value with citation
- 🔧 FIX: value in CSV is wrong or inconsistent, specific correction identified
- 🎯 FIT: will be fitted to clinical data (must pass identifiability check first)
- ⚠️ ESTIMATED: currently a guess; need to source or flag as uncertain
- 🗑️ DROP: no longer needed (HIV module removed)

---

## Module 1: Population Pharmacokinetics

### Isoniazid (H) — both regimens
| Parameter | CSV value | Status | Issue / Source |
|-----------|-----------|--------|----------------|
| ka | 2.5 /h | ✅ | Wilkins et al. AAC 2011 |
| CL_slow | 10.4 L/h | ✅ | Wilkins et al. AAC 2011 |
| CL_fast | 23.0 L/h | ✅ | Wilkins et al. AAC 2011 |
| Vc | 30.5 L | ✅ | Wilkins et al. AAC 2011 |
| Vp | 42.0 L | ✅ | Wilkins et al. AAC 2011 |
| Q | 15.0 L/h | ✅ | Wilkins et al. AAC 2011 |
| dose | 300 mg | ✅ | WHO guideline |
| F | 1.0 (implied) | ✅ | CL values are apparent CL/F |

### Rifapentine (P) — HPMZ
| Parameter | CSV value | Status | Issue / Source |
|-----------|-----------|--------|----------------|
| ka | 1.2 /h | ⚠️ | Need Savic 2014 full text to verify |
| CL | 1.8 L/h | 🔧 | Savic 2014: CL goes 1.2→2.2 L/h over 14d via auto-induction. Single value 1.8 is a midpoint; need time-dependent CL or at minimum use steady-state CL=2.2 |
| Vc | 25.0 L | 🔧 | Savic 2014 used one-compartment. Our two-compartment Vc/Vp/Q produce t½=31h vs ref 14.5h. Must re-derive from Savic or use one-compartment |
| Vp | 45.0 L | 🔧 | See above |
| Q | 5.0 L/h | 🔧 | See above |
| t_half | 14.5 h | ✅ | Savic; this is the TARGET, not the model output |
| protein_binding | 97.7% | ✅ | FDA label |
| dose | 1200 mg | ✅ | Study 31 protocol |

**Critical action:** Get Savic 2014 AAC paper. Model may need to be one-compartment with transit absorption + auto-induction, matching their published structure.

### Rifampicin (R) — HRZE
| Parameter | CSV value | Status | Issue / Source |
|-----------|-----------|--------|----------------|
| ka | 2.0 /h | ✅ | Zvada et al. AAC 2014 |
| CL | 8.5 L/h | ✅ | Zvada (steady-state with auto-induction) |
| Vc | 35.0 L | 🔧 | Zvada model → t½ model = 5.1h vs ref 2.5h. Need Zvada full text |
| Vp | 20.0 L | 🔧 | See above |
| Q | 10.0 L/h | 🔧 | See above |
| t_half | 2.5 h | ✅ | Reference target |
| protein_binding | 80% | ✅ | FDA label |
| dose | 600 mg | ✅ | WHO guideline |

### Pyrazinamide (Z) — both
| Parameter | CSV value | Status | Issue / Source |
|-----------|-----------|--------|----------------|
| ka | 1.8 /h | ✅ | Wilkins et al. |
| CL | 3.4 L/h | ✅ | Wilkins et al. |
| Vd | 40.0 L | ✅ | One-compartment appropriate |
| dose | 1500 mg | ✅ | WHO guideline |

### Moxifloxacin (M) — HPMZ
| Parameter | CSV value | Status | Issue / Source |
|-----------|-----------|--------|----------------|
| ka | 2.1 /h | ✅ | Peloquin et al. |
| CL | 11.5 L/h | ⚠️ | Need to verify against Peloquin full text |
| Vc | 110 L | ⚠️ | Large Vd is known for MOX; verify |
| Vp | 60 L | ⚠️ | Verify |
| Q | 20 L/h | ⚠️ | Verify |
| dose | 400 mg | ✅ | Study 31 protocol |
| intracellular_ratio | 20 | ✅ | Soman et al.; well-established |

### Ethambutol (E) — HRZE
| Parameter | CSV value | Status | Issue / Source |
|-----------|-----------|--------|----------------|
| ka | 1.0 /h | ✅ | Peloquin et al. |
| CL | 36.0 L/h | ⚠️ | Need Peloquin verification |
| Vc | 120 L | ⚠️ | Verify |
| Vp | 80 L | ⚠️ | Verify |
| Q | 15 L/h | ⚠️ | Verify |
| dose | 1100 mg | ✅ | WHO guideline |
| intracellular_ratio | 1.5 | ✅ | Soman et al. |

---

## Module 2: Bacterial Dynamics

### Growth and transition parameters
| Parameter | Current value | Status | Source / Plan |
|-----------|---------------|--------|--------------|
| g_r (growth rate) | 0.03 /day | ✅ | ~24h doubling; Ford 2011 replication clock |
| K (carrying capacity) | 1e9 CFU | ✅ | Canetti ~10⁸-10⁹ in cavity |
| mu_rn (repl→non-repl) | 0.01 /day | 🎯 | FIT to clinical sputum data |
| mu_nr (non-repl→repl) | 0.005 /day | 🎯 | FIT |
| phi_i (macrophage uptake) | 0.02 /day | 🎯 | FIT; constrained by intracellular fraction estimates |
| phi_e (macrophage release) | 0.005 /day | 🎯 | FIT |
| sigma_rp (repl→persister) | 0.001 /day | 🎯 | FIT; constrained by biphasic kill curve shape |
| sigma_pr (persister→repl) | 0.0005 /day | 🎯 | FIT; linked to post-treatment reactivation rate |
| sigma_np | 0.001 /day | 🎯 | FIT |
| sigma_pn | 0.0003 /day | 🎯 | FIT |
| immune_r | 0.01 /day | 🎯 | FIT; see immune model upgrade |
| immune_i | 0.005 /day | 🎯 | FIT; see immune model upgrade |

**Identifiability note:** 12 parameters to fit is too many. Strategy:
1. Fix g_r and K from literature
2. Reduce transition rates: set mu_nr = alpha × mu_rn, sigma_pr = beta × sigma_rp (biologically motivated ratios)
3. Immune terms replaced by dynamic immune model (2 free parameters)
4. Target: ≤6 free parameters for fitting

### Drug kill parameters (from kill_rate_params.csv)
| Drug | Subpop | kmax | EC50 | γ | Status | Source |
|------|--------|------|------|---|--------|--------|
| INH | replicating | 0.40 | 0.10 | 1.5 | ⚠️ | "Gumbo HFIM" — need specific HFS study values |
| INH | nonreplicating | 0.02 | 0.50 | 1.0 | ⚠️ | "estimated" |
| INH | intracellular | 0.25 | 0.20 | 1.2 | ⚠️ | "macrophage studies" |
| INH | persister | 0.01 | 1.00 | 1.0 | ⚠️ | "estimated" |
| RIF | replicating | 0.30 | 0.10 | 2.0 | ⚠️ | "Gumbo HFIM" |
| RIF | nonreplicating | 0.15 | 0.20 | 1.5 | ⚠️ | "Gumbo; Hu et al." |
| RIF | intracellular | 0.20 | 0.15 | 1.5 | ⚠️ | "macrophage studies" |
| RIF | persister | 0.10 | 0.30 | 1.2 | ⚠️ | "Hu et al." |
| RPT | replicating | 0.35 | 0.06 | 2.0 | ⚠️ | "Rosenthal HFIM; estimated" |
| RPT | nonreplicating | 0.18 | 0.12 | 1.5 | ⚠️ | "estimated from RIF scaling" |
| RPT | intracellular | 0.22 | 0.10 | 1.5 | ⚠️ | "estimated" |
| RPT | persister | 0.12 | 0.20 | 1.2 | ⚠️ | "estimated from RIF scaling" |
| PZA | replicating | 0.05 | 20.0 | 1.0 | ⚠️ | "Gumbo; Zhang" |
| PZA | nonreplicating | 0.25 | 10.0 | 1.5 | ⚠️ | "Zhang; Hu et al." |
| PZA | intracellular | 0.15 | 15.0 | 1.2 | ⚠️ | "estimated" |
| PZA | persister | 0.08 | 25.0 | 1.0 | ⚠️ | "estimated" |
| MOX | replicating | 0.30 | 0.50 | 1.5 | ⚠️ | "Gumbo HFIM; Nuermberger" |
| MOX | nonreplicating | 0.20 | 1.00 | 1.2 | ⚠️ | "Hu et al.; estimated" |
| MOX | intracellular | 0.35 | 0.30 | 1.5 | ⚠️ | "macrophage accumulation 20:1" |
| MOX | persister | 0.10 | 1.50 | 1.0 | ⚠️ | "estimated" |
| ETB | replicating | 0.10 | 2.00 | 1.0 | ⚠️ | "Gumbo; Srivastava" |
| ETB | nonreplicating | 0.01 | 10.0 | 1.0 | ⚠️ | "estimated" |
| ETB | intracellular | 0.03 | 5.00 | 1.0 | ⚠️ | "poor macrophage penetration" |
| ETB | persister | 0.005 | 15.0 | 1.0 | ⚠️ | "estimated" |

**Critical:** Nearly all are labelled "estimated" or have vague attributions. Primary source for calibration: Gumbo 2023 (dkad029.pdf — we have it) provides kill slopes per metabolic state for combination regimens. Individual drug HFS-TB studies provide monotherapy Emax curves. Need to extract numeric values from these papers.

---

## Module 6 (NEW): Lesion-Compartment PK

### Penetration coefficients (Kp: lesion-to-plasma ratio of free drug)
| Drug | Cellular granuloma | Cavity wall | Caseum | Source |
|------|-------------------|-------------|--------|--------|
| RIF | ≥1.0 | ≥1.0 | 1.0 | Sarathy 2018 Sci Transl Med |
| RPT | ≥1.0 | ≥1.0 | 0.25 | Sarathy 2018 |
| INH | ~1.0 | ~1.0 | high (acetyl-INH) | Prideaux 2015 Nat Med |
| PZA | ~1.0 | ~1.0 | high | Prideaux 2015 |
| MOX | favorable | favorable | poor | Sarathy 2019 AAC |
| ETB | 9-12 (total) | — | slow, sustained | Zimmerman 2017 AAC |

**Need full text of all four papers for exact numeric Kp values per compartment.**

### Immune dynamics parameters (NEW — replaces constant immune_r, immune_i)
| Parameter | Proposed | Status | Source / Plan |
|-----------|----------|--------|--------------|
| M_a0 (baseline activated macrophages) | — | 🎯 | FIT |
| T_CD4_0 (baseline T cells) | ~500/μL | ✅ | Normal range |
| k_immune_max | — | 🎯 | FIT to latent TB equilibrium |
| α (burden-scaling of immune dilution) | — | 🎯 | FIT |
| σ_reactivation (caseum exit rate) | — | 🎯 | FIT to post-cure relapse timing |

---

## Module 3: Resistance

### MIC/MPC values (from mic_mpc_values.csv)
| Drug | MIC (H37Rv) | MPC (H37Rv) | Status | Source |
|------|-------------|-------------|--------|--------|
| INH | 0.05 | 0.5 | ✅ | Dong et al. AAC 2000 |
| RIF | 0.06 | 0.5 | ✅ | Barcelli 2026 |
| RPT | 0.03 | 0.25 | ✅ | Barcelli 2026 |
| PZA | 16 (pH 5.5) | 64 | ✅ | Zhang & Mitchison |
| MOX | 0.25 | 1.0 | ✅ | Rodriguez et al. AAC 2004 |
| ETB | 1.0 | 8.0 | ✅ | Srivastava et al. |

**Note:** MPC/MSW analysis must use FREE concentrations at site of action (Module 6 output), not total plasma.

### Mutation rates
| Gene | Rate | Status | Source |
|------|------|--------|--------|
| rpoB (RIF/RPT resistance) | ~1e-8 /bp/repl | ✅ | Literature consensus |
| gyrA (MOX resistance) | ~1e-7 /bp/repl | ✅ | Gumbo 2004 (190-9-1642.pdf) |
| katG (INH resistance) | ~1e-8 /bp/repl | ✅ | Literature |
| embB (ETB resistance) | ~1e-7 /bp/repl | ✅ | Literature |

---

## Module 5: DILI

### CYP induction (critical for RIF vs RPT comparison)
| Parameter | Value | Status | Source |
|-----------|-------|--------|--------|
| CYP3A4_Emax_RIF | 12-fold | ✅ | Niemi et al. |
| CYP3A4_Emax_RPT | 6-fold | ⚠️ | "estimated from in vitro" — this IS the hypothesis |
| CYP2E1_Emax_RIF | 3.5-fold | ✅ | Ezhilarasan 2023 |
| CYP2E1_Emax_RPT | 2.0-fold | ⚠️ | "estimated" — this IS the hypothesis |
| BSEP_IC50_RIF | 12 μM | ✅ | Morgan et al.; DILIsym |
| BSEP_IC50_RPT | 25 μM | ⚠️ | "QSAR estimate" — this IS the hypothesis |
| MRP2_IC50_RIF | 8 μM | ✅ | Vesicular transport assays |
| MRP2_IC50_RPT | 18 μM | ⚠️ | "QSAR estimate" |

**CRITICAL WARNING:** Four RPT-specific parameters are "estimated" and are simultaneously the quantities H3 claims to predict. These must be treated as UNCERTAIN with wide ranges in sensitivity analysis, NOT as known inputs. The DILI module's conclusion will be conditional: "IF BSEP_IC50_RPT > X, THEN HPMZ has lower hepatotoxicity."

---

## Dropped: Module 6 (old) HIV-TB

All parameters in hiv_params.csv are no longer needed for the main analysis. The file will be retained for reference but removed from the active pipeline.

---

## Summary of free parameters to fit

After fixing all literature-sourced values, the parameters we actually optimize:

| # | Parameter | Fitted against | Module |
|---|-----------|----------------|--------|
| 1 | μ_rn (repl→non-repl rate) | Biphasic sputum kill kinetics | 2 |
| 2 | ratio μ_nr/μ_rn | Steady-state subpop fractions | 2 |
| 3 | φ_i (macrophage uptake) | Intracellular fraction estimates | 2 |
| 4 | σ_rp (persister formation rate) | Late-phase kill curve tail | 2 |
| 5 | k_immune_max | Latent TB equilibrium | 2 |
| 6 | α (immune burden-scaling) | Post-treatment relapse kinetics | 2 |
| 7 | σ_reactivation | Post-cure relapse timing | 2 |

Seven free parameters, fitted against ≥10 independent calibration targets (EBA slopes, week-8 conversion, 6-month relapse, latent equilibrium, relapse timing). The system is over-determined.
