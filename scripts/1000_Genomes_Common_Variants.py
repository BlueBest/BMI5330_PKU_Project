import pandas as pd

kg = pd.read_csv("data/clean/pah_1000_genomes_allele_frequency_table.csv")

top5 = kg.sort_values("AF", ascending=False).head(5)
print(top5[["variant", "AF", "AFR", "AMR", "EAS", "EUR", "SAS"]].to_string(index=False))

