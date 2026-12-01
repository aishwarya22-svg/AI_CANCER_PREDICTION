# AI Cancer Prediction using Gene Expression and Machine Learning

This project uses TCGA gene expression data to identify cancer-related genes and predict cancer using Machine Learning.

## What this project does
- Loads TCGA gene expression data
- Performs differential gene expression analysis
- Identifies top differentially expressed genes
- Visualizes results with Volcano Plot and Heatmap
- Builds a Machine Learning model for cancer prediction

## Files in this repo
- `analyze.py` - Main Python script for analysis and ML model
- `top_genes.csv` - Top differentially expressed genes
- `volcano_plot.png` - Volcano plot of differentially expressed genes
- `heatmap.png` - Heatmap of top genes

## Results

### Volcano Plot
![Volcano Plot](volcano_plot.png)

### Heatmap
![Heatmap](heatmap.png)

## How to run
```bash
pip install pandas numpy matplotlib seaborn scikit-learn
python analyze.py
