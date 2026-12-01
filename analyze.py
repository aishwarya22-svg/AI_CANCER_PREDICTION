# TCGA-BRCA Analysis - 1231 Samples
import os, glob
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, classification_report

# 1. Find all 1231 files
files = glob.glob("data/*/*.tsv")
print(f"Found {len(files)} files")

# 2. Combine all files into 1 big table
all_data = {}
for f in files:
    sample_id = os.path.basename(os.path.dirname(f))[:8]
    df = pd.read_csv(f, sep="\t", comment="#")
    df = df[["gene_name", "unstranded"]].drop_duplicates("gene_name")
    df = df.set_index("gene_name")
    all_data[sample_id] = df["unstranded"]

combined = pd.DataFrame(all_data)
print(f"Combined shape: {combined.shape}")
combined.to_csv("combined_counts.csv")
print("Saved combined_counts.csv")

# 3. Volcano Plot
log_data = np.log2(combined + 1)
mean_expr = log_data.mean(axis=1)
var_expr = log_data.var(axis=1)

plt.figure(figsize=(10,6))
plt.scatter(mean_expr, var_expr, alpha=0.3, s=10)
plt.xlabel("Mean Expression (log2)")
plt.ylabel("Variance Across 1231 Patients")
plt.title("TCGA-BRCA: Gene Expression Across 1231 Samples")
plt.savefig("volcano_plot.png", dpi=300)
print("Saved volcano_plot.png")

# 4. Heatmap - Top 50 Genes
top_genes = var_expr.sort_values(ascending=False).head(50).index
plt.figure(figsize=(14,10))
sns.heatmap(log_data.loc[top_genes].iloc[:, :50], cmap="coolwarm")
plt.title("Heatmap: Top 50 Variable Genes")
plt.savefig("heatmap.png", dpi=300)
print("Saved heatmap.png")

# 5. ML Model
if "TP53" in combined.index:
    y = (combined.loc["TP53"] > combined.loc["TP53"].median()).astype(int)
    X = log_data.T
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    X.columns = X.columns.astype(str)
    X_train.columns = X_train.columns.astype(str)
    X_test.columns = X_test.columns.astype(str)
model = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
model.fit(X_train.values, y_train)
pred = model.predict(X_test.values)
print("ML Accuracy:", accuracy_score(y_test, pred))
print(classification_report(y_test, pred))

print("DONE!")