import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import kruskal, spearmanr

pah_alpha_missense=pd.read_csv("data/clean/alphamissense_pah.tsv",sep="\t",header=None,names=["uniprot_id","protein_variant","am_pathogenicity","am_class"])

print(pah_alpha_missense.shape)
print(pah_alpha_missense.head())

labeled=pd.read_csv("data/clean/labeled_missense.csv")
labeled=labeled.merge(pah_alpha_missense[["protein_variant","am_pathogenicity","am_class"]],left_on="Protein change",right_on="protein_variant",how="left")

print(labeled.shape)
print(labeled["am_pathogenicity"].isna().sum())
print(labeled.groupby("Phenotype")["am_pathogenicity"].describe())


#Box plot showings severity and statistical test
order=["cPKU","mPKU","MHP"]
data=[labeled.loc[labeled["Phenotype"]==c,"am_pathogenicity"] for c in order]

plt.figure(figsize=(8,6))
plt.boxplot(data,tick_labels=order)
plt.xlabel("PKU Severity Class (From APV values)")
plt.ylabel("AlphaMissense Pathogenicity Score ")
plt.title("AlphaMissense scores by PKU Severity (n=77)")
plt.savefig("results/alphamissense_by_class.png",dpi=200,bbox_inches="tight")

# do the three severity classes differ?
print(kruskal(*data))


#does the AlphaMissense score track the continuous APV? (APV high=mild,so expect a negative correlation)
print(spearmanr(labeled["APV"],labeled["am_pathogenicity"]))

labeled.to_csv("data/clean/labeled_missense_features.csv",index=False)


