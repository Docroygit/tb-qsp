# Literature Needs — Papers to Add to Literature/

## Priority 1: MUST HAVE (blocking current work)

### 1. Savic et al. 2014 — Rifapentine PopPK with auto-induction
- **Citation:** Savic RM, Ruslami R, Engelbrecht AL, et al. Population Pharmacokinetics of Rifapentine and Desacetyl Rifapentine in Healthy Volunteers: Nonlinearities in Clearance and Bioavailability. Antimicrob Agents Chemother. 2014;58(8):4505-4513.
- **DOI:** 10.1128/AAC.01918-13
- **PMID:** 24614383
- **Why:** Our rifapentine PK is wrong (t½=31h vs 14.5h). This paper has the actual model structure (one-compartment + transit absorption + auto-induction), all parameter values, and the dose-dependent bioavailability decrease (2.5% per 100mg). Without it we cannot fix Gate 1.
- **Need:** Full text + any supplementary tables with parameter estimates

### 2. Sarathy et al. 2018 — Rifamycin lesion penetration
- **Citation:** Sarathy JP, Zuccotto F, Hsinpin H, et al. Prediction of Drug Penetration in Tuberculosis Lesions. ACS Infect Dis. 2016;2(8):552-563. AND Sarathy JP, Via LE, Weiner D, et al. Extreme Drug Tolerance of Mycobacterium tuberculosis in Caseum. Antimicrob Agents Chemother. 2018;62(2):e02266-17.
- **DOI (2018):** 10.1128/AAC.02266-17
- AND the main Science Translational Medicine paper:
- Sarathy JP, et al. Pharmacokinetics of rifapentine and rifampin in a rabbit model of TB. Sci Transl Med. 2018;10(435):eaai7786.
- **DOI:** 10.1126/scitranslmed.aai7786
- **PMID:** 29618565
- **Why:** Exact penetration coefficients for RPT vs RIF across all lesion compartments. This is the foundation of Module 6 (lesion PK).
- **Need:** Full text + supplementary figures/tables with Kp values per compartment

### 3. Prideaux et al. 2015 — Drug distribution in human TB lesions
- **Citation:** Prideaux B, Via LE, Zimmerman MD, et al. The association between sterilizing activity and drug distribution into tuberculosis lesions. Nat Med. 2015;21(10):1223-1227.
- **DOI:** 10.1038/nm.3937
- **Why:** MALDI imaging data showing drug distribution in HUMAN surgical specimens. Penetration data for INH, RIF, PZA in actual patient lung lesions.
- **Need:** Full text + supplementary MALDI images and quantification tables

### 4. Dorman et al. 2021 — Study 31 SUPPLEMENTARY APPENDIX
- **Citation:** Dorman SE, Nahid P, Kurbatova EV, et al. Four-Month Rifapentine Regimens with or without Moxifloxacin for Tuberculosis. N Engl J Med. 2021;384(18):1705-1718.
- **DOI:** 10.1056/NEJMoa2033400
- **Why:** The main paper is referenced in our CSV but we need the SUPPLEMENTARY APPENDIX (available at CDC Stacks: https://stacks.cdc.gov/view/cdc/111315/cdc_111315_DS7.pdf). It contains:
  - Kaplan-Meier curves for time to culture conversion per arm
  - Hepatic adverse event rates by arm (needed for DILI validation)
  - Detailed microbiological outcomes tables
- **Need:** The supplementary PDF specifically

### 5. Gillespie et al. 2014 — REMoxTB
- **Citation:** Gillespie SH, Crook AM, McHugh TD, et al. Four-Month Moxifloxacin-Based Regimens for Drug-Sensitive Tuberculosis. N Engl J Med. 2014;371(17):1577-1587.
- **DOI:** 10.1056/NEJMoa1407426
- **Why:** Validation Gate 6. We need the exact relapse rates and culture conversion timing for the two moxifloxacin arms (ETB→MOX and INH→MOX with RIF kept).
- **Need:** Full text + supplementary with microbiological outcomes per arm

---

## Priority 2: IMPORTANT (needed for specific modules)

### 6. Zimmerman et al. 2017 — Ethambutol partitioning in TB lesions
- **Citation:** Zimmerman M, Lestner J, Prideaux B, et al. Ethambutol Partitioning in Tuberculous Pulmonary Lesions Explains Its Clinical Efficacy. Antimicrob Agents Chemother. 2017;61(9):e00924-17.
- **DOI:** 10.1128/AAC.00924-17
- **Why:** Ethambutol Kp values per lesion compartment (surprisingly high: 9-12 lesion:plasma ratio). Needed for Module 6 and to correctly model ETB's contribution.

### 7. Sarathy et al. 2019 — Fluoroquinolone lesion penetration
- **Citation:** Sarathy JP, Dartois V, Dick T, Gengenbacher M. Fluoroquinolone Efficacy against Tuberculosis Is Driven by Penetration into Lesions and Activity against Resident Bacterial Populations. Antimicrob Agents Chemother. 2019;63(5):e02516-18.
- **DOI:** 10.1128/AAC.02516-18
- **Why:** Moxifloxacin Kp values per lesion compartment. Needed for Module 6.

### 8. Zvada et al. 2014 — Rifampicin PopPK
- **Citation:** Zvada SP, Denti P, Donald PR, et al. Population pharmacokinetics of rifampicin, isoniazid, pyrazinamide and ethambutol in adult tuberculosis patients. Pharmacol Res Perspect. 2014.
- **Why:** Our RIF PK produces t½=5.1h vs ref 2.5h. Need the actual two-compartment parameter estimates. Also has INH, PZA, ETB parameters for cross-validation.

### 9. Donald et al. — EBA reference data
- **Citation:** Donald PR, Diacon AH. The early bactericidal activity of anti-tuberculosis drugs: a literature review. Tuberculosis. 2008;88(Suppl 1):S75-S83.
- **DOI:** 10.1016/S1472-9792(08)70038-6
- **Why:** Comprehensive EBA values for all first-line drugs. Calibration targets for Gate 2.

### 10. Gideon et al. 2015 — Granuloma T cell responses and sterilization
- **Citation:** Gideon HP, Phuah J, Myers AJ, et al. Variability in Tuberculosis Granuloma T Cell Responses Exists, but a Balance of Pro- and Anti-inflammatory Cytokines Is Associated with Sterilization. PLoS Pathog. 2015;11(1):e1004603.
- **DOI:** 10.1371/journal.ppat.1004603
- **Why:** Data on what immune balance is associated with granuloma sterilization. Informs the immune-finishing model.

---

## Priority 3: USEFUL (context and benchmarking)

### 11. Budak et al. 2025 — GEODE tool
- **Citation:** Budak M, et al. GEODE: an in silico tool that translates in vitro to in vivo predictions of tuberculosis antibiotic combination efficacy. Front Pharmacol. 2025;16:1639673.
- **DOI:** 10.3389/fphar.2025.1639673
- **Why:** Independent computational benchmark. They simulated HRZE and HRZM with GranSim. Comparing our results validates our simpler model against a full ABM.

### 12. Distinct mechanisms of TB relapse 2026
- **Citation:** (Authors TBD). Distinct mechanisms drive post-antibiotic Tuberculosis relapse post-cure versus post-treatment-failure.
- **PMID:** 41542609
- **Why:** Directly supports our immune-finishing hypothesis. Shows post-cure relapse is persistence-driven from caseum.

### 13. Kaondera-Shava et al. 2026 — Eight pillars of TB modeling
- **Citation:** Kaondera-Shava RF, Michael CT, Kirschner D, Bowness R. The eight pillars of within-host tuberculosis modelling. Front Immunol. 2026;17:1920524.
- **DOI:** 10.3389/fimmu.2026.1920524
- **Why:** Comprehensive review positioning our work in the field. Ensures we don't miss established modeling approaches.

### 14. Cicchese et al. 2021 — INDIGO-MTB pipeline
- **Citation:** Cicchese JM, Sambarey A, Kirschner D, Linderman JJ, Chandrasekaran S. A multi-scale pipeline linking drug transcriptomics with pharmacokinetics predicts in vivo interactions of tuberculosis drugs. Sci Rep. 2021;11:5643.
- **DOI:** 10.1038/s41598-021-84827-0
- **Why:** The iDIS (in vivo Drug Interaction Score) methodology — could inform our synergy module with data-driven interaction scores.

### 15. Chang et al. 2024 — RPT exposure-response (Study 31)
- We reference this for Gate 7 but haven't read the full paper.
- **Citation:** Chang VK, Dooley KE, et al. Risk-stratified treatment for drug-susceptible pulmonary tuberculosis. Nat Commun. 2024;15:8940.
- **DOI:** 10.1038/s41467-024-53273-7
- **Why:** HR 0.65 per 100 μg·h/mL increase in RPT AUC. Also has the actual AUC distributions.

---

## Summary: Papers needed (by urgency)

**Add to Literature/ as soon as possible (blocking Gate 1):**
1. Savic 2014 (RPT PopPK)
2. Sarathy 2018 Sci Transl Med (lesion penetration)
3. Prideaux 2015 Nat Med (drug distribution)
4. Dorman 2021 supplementary appendix (Study 31 detailed data)
5. Gillespie 2014 NEJM (REMoxTB)

**Add before Module 2 calibration:**
6. Zimmerman 2017 (ETB partitioning)
7. Sarathy 2019 (MOX penetration)
8. Zvada 2014 (RIF PopPK)
9. Donald 2008 (EBA review)
10. Gideon 2015 (granuloma sterilization)

**Add when convenient:**
11-15. Context and benchmarking papers
