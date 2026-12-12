import pandas as pd
import matplotlib.pyplot as plt

cols = ["CHROM", "POS", "REF", "ALT", "AF", "AFR", "AMR", "EAS", "EUR", "SAS"]
kg=pd.read_csv("data/clean/pah_1000g_af.tsv",sep="\t",header=None,names=cols,na_values=".")
kg["variant"] = kg["CHROM"] + ":" + kg["POS"].astype(str) + ":" + kg["REF"] + ">" + kg["ALT"]
print(kg.shape)
print("Common (AF >= 1%):", (kg["AF"] >= 0.01).sum())
print("Rare (AF < 1%):", (kg["AF"] < 0.01).sum())

# match to ClinVar (works reliably for single-nucleotide variants)
clinvar = pd.read_csv("data/clean/pah_clinvar_grouped.tsv", sep="\t")
spdi = clinvar["Canonical SPDI"].str.split(":", expand=True)
clinvar["REF"], clinvar["ALT"] = spdi[2], spdi[3]
clinvar["POS"] = pd.to_numeric(clinvar["GRCh38Location"], errors="coerce")
both = kg.merge(clinvar, on=["POS", "REF", "ALT"])
print("1000G variants also in ClinVar:", len(both))
print(pd.crosstab(both["molecular_consequence_group"], both["class_group"]))
print(both.loc[both["class_group"] == "Pathogenic",["Name", "Protein change", "AF", "AFR", "AMR", "EAS", "EUR", "SAS"]])

#bar plot: 5 most common variants by population
top_5=kg.sort_values("AF",ascending=False).head(5).set_index("variant")[["AF", "AFR", "AMR", "EAS", "EUR", "SAS"]]
top_5.plot(kind="bar",figsize=(10,5))
plt.ylabel("Allele Frequency")
plt.xlabel("Variant (GRCh38)")
plt.title("Most common PAH gene variants in 1000 Genomes by population")
plt.xticks(rotation=30,ha="right")
plt.savefig("results/pah_1000_genomes_population_allele_frequency.png",dpi=250,bbox_inches="tight")

kg.to_csv("data/clean/pah_1000_genomes_allele_frequency_table.csv", index=False)
both.to_csv("data/clean/pah_1000_genomes_clinvar_overlap.csv", index=False)



path = both[both["class_group"] == "Pathogenic"].copy()
path["label"] = path["Protein change"].fillna(path["Name"].str.extract(r"(c\.[^ ]+)")[0])
path.set_index("label")[["AFR", "AMR", "EAS", "EUR", "SAS"]].plot(kind="bar", figsize=(10, 5))
plt.ylabel("Allele frequency")
plt.xlabel("ClinVar pathogenic variant")
plt.title("Pathogenic PAH variants in 1000 Genomes by population")
plt.xticks(rotation=30, ha="right")
plt.savefig("results/pah_1000g_pathogenic_by_population.png", dpi=200, bbox_inches="tight")