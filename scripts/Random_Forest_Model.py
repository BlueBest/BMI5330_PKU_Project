import pandas as pd 
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import classification_report, confusion_matrix, balanced_accuracy_score, ConfusionMatrixDisplay

labeled=pd.read_csv("data/clean/labeled_missense_features.csv")
model_features=["am_pathogenicity","phyloP","rsa"] #alphamissense pathogenicity, phyloP conservation score, relevant solvent accessibility (rsa)
data=labeled.dropna(subset=model_features+["Phenotype"])
x, y = data[model_features], data["Phenotype"]
order=["cPKU","mPKU","MHP"]
print(x.shape,y.value_counts().to_dict())


cv=StratifiedKFold(n_splits=5,shuffle=True,random_state=42)
rf=RandomForestClassifier(n_estimators=500,class_weight="balanced",random_state=42)

#complete  model: Alphamissense features + phyloP + residue burial
predictions=cross_val_predict(rf,x,y,cv=cv)
print("All 3 features - balanced accuracy:",round(balanced_accuracy_score(y,predictions),3))
print(classification_report(y,predictions,labels=order))


#AlphaMissense only :baseline predictions
predictions_AM=cross_val_predict(rf,x[["am_pathogenicity"]],y,cv=cv)
print("AlphaMissense only - balanced accuracy:", round(balanced_accuracy_score(y,predictions_AM),3))
print(classification_report(y,predictions_AM,labels=order))


#confusion matrix  for complete random forest model
ConfusionMatrixDisplay(confusion_matrix(y,predictions,labels=order),display_labels=order).plot(cmap="Blues")
plt.title("Confusion matrix: random forest model\n(AlphaMissense, phyloP, RSA), 5-fold CV")
plt.savefig("results/rf_confusion_matrix.png", dpi=200,bbox_inches="tight")

#feature importance (model fit on all 77 missense PAH variants  that has  APV value (Severity label) and found in ClinVar)
rf.fit(x,y)
feature_importance=pd.Series(rf.feature_importances_,index=model_features).sort_values(ascending=False)
print(feature_importance)
