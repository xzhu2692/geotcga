# TCGA barcode notes

Common TCGA sample type codes:

- 01: Primary Solid Tumor
- 02: Recurrent Solid Tumor
- 03: Primary Blood Derived Cancer
- 06: Metastatic
- 10: Blood Derived Normal
- 11: Solid Tissue Normal

In many analyses:

- Tumor samples include codes 01, 02, 03, 05, or 06 depending on cancer type.
- Normal samples include codes 10 or 11.
- Patient barcode is usually the first 12 characters.
- Sample barcode is usually the first 16 characters.

Always verify sample type using official TCGA metadata.
