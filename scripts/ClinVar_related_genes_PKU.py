import pandas as pd
hyperphenylalaninemia_PKU_type=pd.read_csv("data/raw/clinvar_hpa_condition.tsv",sep="\t",index_col=False)
print(hyperphenylalaninemia_PKU_type["Gene(s)"].value_counts())
print(pd.crosstab(hyperphenylalaninemia_PKU_type["Gene(s)"],hyperphenylalaninemia_PKU_type["Germline classification"]))




pku = pd.read_csv("data/raw/clinvar_pku_condition.tsv", sep="\t", index_col=False)
pku["gene"] = pku["Gene(s)"].str.split("|").apply(lambda g: [x for x in g if not x.startswith("LOC")][0])
print(f"PKU variant counts: \n{pku['gene'].value_counts()}")