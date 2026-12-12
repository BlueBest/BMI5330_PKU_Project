import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import kruskal, spearmanr

rows=[]
with open("data/raw/pah_phyloP100way.txt") as f:
    for line in f:
        if line[0].isdigit():
            pos, score=line.split()
            rows.append((int(pos),float(score)))
phylop=pd.DataFrame(rows,columns=["POS","phyloP"])
print(phylop.shape)

#77 variants from AlphaMissense scores
labeled=pd.read_csv("data/clean/labeled_missense_features.csv")
labeled["POS"]=pd.to_numeric(labeled["GRCh38Location"],errors="coerce")
labeled=labeled.merge(phylop,on="POS",how="left")
print(labeled.shape)
print("Missing phyloP:",labeled["phyloP"].isna().sum())
print(labeled.groupby("Phenotype")["phyloP"].describe())

order=["cPKU","mPKU","MHP"]
data=[labeled.loc[labeled["Phenotype"]==c,"phyloP"].dropna() for c in order]


print(kruskal(*data))
print(spearmanr(labeled["APV"],labeled["phyloP"],nan_policy="omit"))

#plot
plt.figure(figsize=(8,6))
plt.boxplot(data,tick_labels=order)
plt.xlabel("PKU severity class (from APV)")
plt.ylabel("phyloP conservation score (100 vertebrates)")
plt.title("Conservation of PAH variant positions by PKU severity (n=77)")
plt.savefig("results/phylop_by_severity_class.png",dpi=200,bbox_inches="tight")

labeled.to_csv("data/clean/labeled_missense_features.csv",index=False)

