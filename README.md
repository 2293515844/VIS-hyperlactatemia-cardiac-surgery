# Analysis code: VIS-related hyperlactatemia after cardiac surgery

Data-extraction and statistical-analysis code for the study "Vasoactive-Inotropic Score-related hyperlactatemia and its association with in-hospital mortality after cardiac surgery".

Contents:
- code/data_extraction.sql - PostgreSQL query extracting the cohort from MIMIC-IV v3.1.
- code/missData.R - missing-data handling (complete-case / MICE / Unknown category).
- code/table.R - main analysis: tables, logistic regression, RCS and sensitivity analyses.

No patient-level data are included. MIMIC-IV is restricted-access; obtain it from PhysioNet (credentialing + DUA).

Released under the MIT License.
