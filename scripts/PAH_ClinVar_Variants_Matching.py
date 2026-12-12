import pandas as pd
import re

grouped=pd.read_csv("data/clean/pah_clinvar_grouped.tsv",sep="\t")
apv=pd.read_csv("data/raw/garbade_table2_apv.csv")
print(apv.shape)

#ClinVar variants protein change "p.R261Q" -> "R261Q"
apv["Protein change"]=apv["Variant Name"].str.replace("p.", "", regex=False)


#missense only: letter + digits + letter, and not synonymous (e.g. V399V)
is_missense=apv["Protein change"].str.fullmatch(r"[A-Z]\d+[A-Z]")
is_synonymous=apv["Protein change"].str[0]==apv["Protein change"].str[-1]
apv_missense=apv[is_missense & ~is_synonymous].copy()
print("APV missense:", apv_missense.shape)


#match to ClinVar missense variants
missense=grouped[grouped["molecular_consequence_group"]=="Missense"]
labeled=missense.merge(apv_missense, on="Protein change", how="inner")
print("Matched:", labeled.shape)
print(labeled["Phenotype"].value_counts())




#APV variants NOT in ClinVar
unmatched_variants=apv_missense[~apv_missense["Protein change"].isin(missense["Protein change"])]
print("Unmatched:",unmatched_variants["Protein change"].tolist())



dups = labeled[labeled["Protein change"].duplicated(keep=False)]
print(dups[["Name", "Protein change", "APV"]])


labeled = labeled[labeled["Name"] != "NM_000277.3(PAH):c.734_735inv (p.Val245Ala)"]
print(labeled.shape)
print(labeled["Protein change"].duplicated().sum())   # should be 0
labeled.to_csv("labeled_missense.csv", index=False)

print(labeled["Phenotype"].value_counts())




