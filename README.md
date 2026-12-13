# BMI5330_PKU_Project

# Predicting Phenylketonuria (PKU) from PAH Missense Variant Features

BMI 5330: Introduction to Bioinformatics 
Final Project (Fall 2026) by Ashley Anil
Tests whether AlphaMissense pathogenicity scores, conservation scores (phyloP), and residue burial (Relative Solvent Accessibility Values from AlphaFold) are associated with PKU severity based on APV severity classes. The project also tests whether a random forest model can predict PKU severity for 77 labeled PAH variants. 


## Folders
- scripts/ : Python scripts
- results/ : figures and tables with summary results
- clean/   : Processed data files


## Data Sources Used
- ClinVar: To search for PAH gene variants using single-gene filter and to do condition searches (Accessed Oct 27, 2026)
- UCSC Genome Browser / phyloP100 way  (hg38)  and accessed Nov 30 (UCSC Genome Browser) and Dec 3 (phyloP100way) , 2026
- GTEx (v11) : accessed Nov 30, 2026
- 1000 Genomes: high-coverage panel | 2022 release | GRCh38
- AlphaMissense : AlphaMissense_aa_substitutions.tsv.gz
- AlphaFold DB : PAH protein structure (AF-P00439-F1-model_v6)
- APV labels: Garbade et al. (2019) , Table 2 (see paper using the DOI link in references of report)

## Software
Python 3.10.12, pandas 2.3.3, NumPy 2.2.6, SciPy 1.15.3, scikit-learn 1.7.2, matplotlib 3.10.9, Biopython 1.88 and bcftools 1.13 

## Main Findings
AlphaMissense predicted pathogenicity scores differed by severity and was associated with PKU severity while conservation and residue burial were not associated with PKU severity. Random forest model trained on these three features had a balanced accuracy of 0.39 while the baseline model trained only on AlphaMissense had balanced accuracy of 0.41. Both models had balanced accuracies that were slightly better than chance (0.33). 

AI-Use disclaimer:
Used Claude Opus 5.5 and Sonnet 5.5 models to debug code errors, for planning the different tasks and for feedback on code and findings. All the analyses were ran by the author themselves. 
