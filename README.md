# Credibility by design: testing claims about physical contributions in water-environment AI

This repository contains the evidence and analysis code for our review of 40 published studies. We paired 52 claims with the comparisons or validation tests used to support them. The data combine information extracted from the publications with independent assessments and final classifications made for this review. The original environmental datasets used in the individual studies are not included.

## Data files

- [Supplementary Data 1](Supplementary_Data_1_studies.csv) lists the 40 studies with their identifiers, citations and DOIs.
- [Supplementary Data 2](Supplementary_Data_2_relations.csv) records each claim–test relation, including the diagnostic question, the authors’ statement, the evidence and its source location. Use `Study_ID` to link each relation to its publication.
- [Supplementary Data 3](Supplementary_Data_3_assessments.csv) contains five assessed fields per relation (260 rows). Use `Relation_ID` to link each assessment to Data 2. Columns `A` and `B` contain the independent ratings used to estimate agreement. Column `Classification` gives the final category used for the review counts and Figure 4.

## Reproduce the results

Download the repository and extract the ZIP file, or clone the repository. From the directory containing the three CSV files, run:

```bash
python reproduce.py
```

[reproduce.py](reproduce.py) uses only the Python standard library and was tested with Python 3.13. It recalculates the study and relation counts, agreement estimates, 95% confidence intervals and classification summaries, then compares them with [statistics.json](statistics.json). The bootstrap resamples studies with all their associated relations (10,000 resamples, seed 42).

A successful run prints a message beginning with `Verified: 40 studies, 52 relations, 260 paired fields`.
