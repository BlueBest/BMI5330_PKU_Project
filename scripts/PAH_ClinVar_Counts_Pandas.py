import pandas as pd

variant_file=pd.read_csv("data/clean/pah_clinvar_grouped.tsv",sep="\t",index_col=False)
print(variant_file.shape)
print(variant_file.columns.tolist())
print(variant_file.head())

columns=["Name","Gene(s)","Protein change", "Variant type","Molecular consequence","Germline classification","dbSNP ID","GRCh38Location"]
print(variant_file[columns].head(10))

print(variant_file["Variant type"].value_counts(dropna=False))
print(variant_file["Molecular consequence"].value_counts(dropna=False))
print(variant_file["Germline classification"].value_counts(dropna=False))
print(variant_file["Protein change"].notna().sum())
print(variant_file["VariationID"].nunique())

#pd.crosstab(variant_file["Molecular consequence"],variant_file["Germline classification"]).to_csv("cross_tab.csv")
print(variant_file["dbSNP ID"].isna().sum())

molecular_consequence_groups = {
    "missense variant": "Missense",
    "missense variant|initiator_codon_variant": "Missense",
    "frameshift variant": "Loss-of-function",
    "frameshift variant|stop lost": "Loss-of-function",
    "nonsense": "Loss-of-function",
    "splice acceptor variant": "Loss-of-function",
    "splice donor variant": "Loss-of-function",
    "splice acceptor variant|splice donor variant": "Loss-of-function",
    "synonymous variant": "Synonymous",
    "inframe_deletion": "In-frame indel",
    "inframe_indel": "In-frame indel",
    "inframe_insertion": "In-frame indel",
    "intron variant": "Noncoding",
    "3 prime UTR variant": "Noncoding",
    "5 prime UTR variant": "Noncoding",
    "5 prime UTR variant|intron variant": "Noncoding",
}

class_groups = {
    "Pathogenic": "Pathogenic",
    "Likely pathogenic": "Pathogenic",
    "Pathogenic/Likely pathogenic": "Pathogenic",
    "Benign": "Benign",
    "Likely benign": "Benign",
    "Benign/Likely benign": "Benign",
    "Uncertain significance": "VUS",
}

variant_file["molecular_consequence_group"] = variant_file["Molecular consequence"].map(molecular_consequence_groups).fillna("Other")
variant_file["class_group"] = variant_file["Germline classification"].map(class_groups).fillna("Other")


grouped_crosstab = pd.crosstab(variant_file["molecular_consequence_group"], variant_file["class_group"], margins=True)
print(grouped_crosstab)
grouped_crosstab.to_csv("grouped_crosstab.csv")

import matplotlib.pyplot as plt
missense_variants=variant_file[variant_file["molecular_consequence_group"]=="Missense"]
missense_counts=missense_variants["class_group"].value_counts()
missense_counts.plot(kind="bar")
plt.xlabel("ClinVar Variant Classification")
plt.ylabel("Number of PAH missense variants")
plt.title("PAH missense variants by ClinVar Classification")
plt.tight_layout()
plt.savefig("Misssense_by_ClinVar_classification.png", dpi=220)

import os
os.makedirs("data/clean", exist_ok=True)
variant_file.to_csv("data/clean/pah_clinvar_grouped.tsv", sep="\t", index=False)

no_rs = variant_file[variant_file["dbSNP ID"].isna()]
print(no_rs["Variant type"].value_counts())
print(no_rs["molecular_consequence_group"].value_counts())

missense_vus = variant_file[
    (variant_file["molecular_consequence_group"] == "Missense") &
    (variant_file["Germline classification"] == "Uncertain significance")
]
print(missense_vus.shape)
print(missense_vus[["Name", "Protein change", "dbSNP ID"]].head(10))