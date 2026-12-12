import pandas as pd
from scipy.stats import kruskal, spearmanr

df = pd.read_csv("data/clean/labeled_missense_features.csv")
print(df.groupby("Phenotype")["rsa"].describe())

order = ["cPKU", "mPKU", "MHP"]
data = [df.loc[df["Phenotype"] == c, "rsa"].dropna() for c in order]
print(kruskal(*data))
print(spearmanr(df["APV"], df["rsa"], nan_policy="omit"))