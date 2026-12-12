import glob
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import kruskal, spearmanr
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

#load alphafold structure
pdb_PAH_structure=glob.glob("data/raw/AF-P00439-F1-model_v6.pdb")[0]
print("Using:",pdb_PAH_structure)
model=PDBParser(QUIET=True).get_structure("PAH", pdb_PAH_structure)[0]

#solvent accessibility per residue
ShrakeRupley().compute(model,level="R")

#maximun  accessible surface area per amino acid (Tien et al., 2013, theoretical)
max_asa = {"ALA":129,"ARG":274,"ASN":195,"ASP":193,"CYS":167,"GLN":225,"GLU":223,"GLY":104,
           "HIS":224,"ILE":197,"LEU":201,"LYS":236,"MET":224,"PHE":240,"PRO":159,"SER":155,
           "THR":172,"TRP":285,"TYR":263,"VAL":174}
rows=[]
for res in model["A"]:
    residue_name=res.get_resname()
    if residue_name in max_asa:
        plddt=sum(a.get_bfactor() for a in res)/ len (res)
        rows.append({"residue": res.id[1], "aa": seq1(residue_name),
                     "rsa": min(res.sasa/max_asa[residue_name], 1.0), "plddt": plddt})



burial=pd.DataFrame(rows)
print(burial.shape)
burial.to_csv("data/clean/pah_alphafold_rsa.csv", index=False)

# 3. merge 77 variants by residue number
labeled=pd.read_csv("data/clean/labeled_missense_features.csv")
labeled["residue"]=labeled["Protein change"].str.extract(r"(\d+)")[0].astype(int)
labeled["ref_amino_acid"]=labeled["Protein change"].str[0]
labeled=labeled.merge(burial,on="residue",how="left")

print("Missing relevant solvent accessibility:", labeled["rsa"].isna().sum())
print("Amino acid mismatches:", (labeled["ref_amino_acid"]!=labeled["aa"]).sum())

#compare severity classes
print(labeled.groupby("Phenotype")["rsa"].describe())
order=["cPKU","mPKU","MHP"]
data = [labeled.loc[labeled["Phenotype"] == c, "rsa"].dropna() for c in order]
print(kruskal(*data))
print(spearmanr(labeled["APV"],labeled["rsa"],nan_policy="omit"))

plt.figure(figsize=(8,6))
plt.boxplot(data,tick_labels=order)
plt.xlabel("PKU severity class (from APV)")
plt.ylabel("Relative solvent accessibility (0=buried, 1=exposed)")
plt.title("Residue burial of PAH variant positions by PKU severity (n=77)")
plt.savefig("results/rsa_by_severity_class.png", dpi=200,bbox_inches="tight")


labeled.to_csv("data/clean/labeled_missense_features.csv",index=False)

