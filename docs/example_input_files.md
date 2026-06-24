# Example input files

## project_config.yaml

```yaml
geo:
  gse_ids:
    - GSEXXXXX
tcga:
  project: TCGA-BRCA
analysis:
  case_group: Tumor
  control_group: Normal
```

## GEO sample metadata template

```csv
sample_id,cohort,group,batch
GSM001,GSEXXXXX,Tumor,Batch1
GSM002,GSEXXXXX,Normal,Batch1
```

## expression matrix

```csv
gene_symbol,S001,S002,S003
TP53,6.2,7.1,5.8
EGFR,3.1,8.4,4.2
```

## clinical table

```csv
sample_id,patient_id,OS_time,OS_event,age,stage
TCGA-XX-0001-01A,TCGA-XX-0001,1200,1,62,Stage II
```
