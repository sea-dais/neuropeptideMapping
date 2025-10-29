# Quick Start Guide
## Get Started in 15 Minutes

This guide will get you up and running with the neuropeptide mapping workflow as quickly as possible.

---

## ⚡ Fast Track Setup

### 1. Install Dependencies (5 min)
```bash
# Create conda environment
conda create -n neuropeptide python=3.9
conda activate neuropeptide

# Install tools
conda install -c bioconda blast seqkit
pip install biopython pandas requests

# For R analysis
# R -e "install.packages(c('Seurat', 'CellChat', 'dplyr'))"
```

### 2. Download Data (5 min)
```bash
# Create working directory
mkdir neuropeptide_project && cd neuropeptide_project

# Download Nematostella database
wget https://raw.githubusercontent.com/JekelyLab/Thiel_Yanez_Nematostella/main/data/Nvec_Dose_response_assays.csv

# Download Nematostella proteins from NCBI
# Visit: https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_932526225.1/
# Or use datasets CLI:
datasets download genome accession GCA_932526225.1 --include protein

# Download Orbicella proteins
datasets download genome accession GCA_036426605.1 --include protein
```

### 3. Run Basic Workflow (5 min)
```bash
# Extract protein files
unzip ncbi_dataset.zip
mv ncbi_dataset/data/*/protein.faa nematostella_proteins.fasta
# Repeat for Orbicella

# Run BLAST
makeblastdb -in orbicella_proteins.fasta -dbtype prot -out orbicella_db

blastp -query nematostella_proteins.fasta \
       -db orbicella_db \
       -out blast_results.txt \
       -evalue 1e-5 \
       -max_target_seqs 3 \
       -outfmt "6 qseqid sseqid pident length evalue bitscore qcovs" \
       -num_threads 4
```

---

## 🎯 Minimal Working Example

Here's a minimal Python script to get results:

```python
#!/usr/bin/env python3
import pandas as pd

# 1. Load Nematostella database
nematostella_db = pd.read_csv("Nvec_Dose_response_assays.csv")
print(f"Loaded {len(nematostella_db)} neuropeptide-receptor pairs")

# 2. Load BLAST results
blast_cols = ['qseqid', 'sseqid', 'pident', 'length', 'evalue', 'bitscore', 'qcovs']
blast_results = pd.read_csv("blast_results.txt", sep='\t', names=blast_cols)

# 3. Filter for quality hits
quality_hits = blast_results[
    (blast_results['pident'] >= 30) &
    (blast_results['qcovs'] >= 50)
].copy()

# 4. Get best hit per query
best_hits = quality_hits.sort_values('bitscore', ascending=False).groupby('qseqid').first().reset_index()
print(f"Found {len(best_hits)} ortholog pairs")

# 5. Map to Nematostella database
gene_map = dict(zip(best_hits['qseqid'], best_hits['sseqid']))

# Map ligands
nematostella_db['orbicella_ligand'] = nematostella_db['precursor_gene'].map(gene_map)

# Map receptors
nematostella_db['orbicella_receptor'] = nematostella_db['receptor_gene'].map(gene_map)

# Keep only complete pairs
mapped_db = nematostella_db.dropna(subset=['orbicella_ligand', 'orbicella_receptor'])
print(f"Mapped {len(mapped_db)} complete ligand-receptor pairs to Orbicella")

# 6. Create CellChat format
cellchat_db = pd.DataFrame({
    'ligand': mapped_db['orbicella_ligand'],
    'receptor': mapped_db['orbicella_receptor'],
    'family': 'Neuropeptide',
    'annotation': mapped_db['peptide_name']
})

# 7. Save results
cellchat_db.to_csv("orbicella_neuropeptide_db.csv", index=False)
mapped_db.to_csv("full_mapping_details.csv", index=False)

print("\n✅ Complete! Files created:")
print("  - orbicella_neuropeptide_db.csv (for CellChat)")
print("  - full_mapping_details.csv (detailed mapping)")
```

Save as `quick_map.py` and run:
```bash
python quick_map.py
```

---

## 📊 Use with Your scRNA-seq Data

### Option A: CellChat (R)
```r
library(Seurat)
library(CellChat)

# Load your data
seurat_obj <- readRDS("your_orbicella_scrna.rds")

# Load custom database
custom_db <- read.csv("orbicella_neuropeptide_db.csv")

# Create CellChat object
cellchat <- createCellChat(seurat_obj, group.by = "cell_type")

# Replace interaction database
cellchat@DB$interaction <- custom_db

# Run analysis
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat)

# Visualize
netVisual_circle(cellchat@net$count)
```

### Option B: Python/Scanpy
```python
import scanpy as sc
import pandas as pd

# Load your data
adata = sc.read_h5ad("orbicella_scrna.h5ad")

# Load database
lr_db = pd.read_csv("orbicella_neuropeptide_db.csv")

# Filter expression matrix for genes in database
genes_of_interest = set(lr_db['ligand']) | set(lr_db['receptor'])
genes_in_data = [g for g in genes_of_interest if g in adata.var_names]

adata_subset = adata[:, genes_in_data].copy()

# Calculate expression per cell type
cell_type_expr = pd.DataFrame(
    adata_subset.X.toarray(),
    columns=adata_subset.var_names,
    index=adata.obs['cell_type']
).groupby(level=0).mean()

# Identify active interactions
threshold = 0.1  # Adjust based on your data
for _, row in lr_db.iterrows():
    ligand = row['ligand']
    receptor = row['receptor']
    
    if ligand in cell_type_expr.columns and receptor in cell_type_expr.columns:
        # Check which cell types express both
        ligand_expr = cell_type_expr[ligand]
        receptor_expr = cell_type_expr[receptor]
        
        active = (ligand_expr > threshold) & (receptor_expr > threshold)
        if active.any():
            print(f"{ligand} -> {receptor}: Active in {active.sum()} cell types")
```

---

## 🔍 Verify Your Results

Quick checks to ensure everything worked:

```python
import pandas as pd

# Load your results
mapped = pd.read_csv("full_mapping_details.csv")
cellchat = pd.read_csv("orbicella_neuropeptide_db.csv")

print(f"✓ Total Nematostella pairs: {len(mapped)}")
print(f"✓ Mapped to Orbicella: {len(cellchat)}")
print(f"✓ Unique ligands: {cellchat['ligand'].nunique()}")
print(f"✓ Unique receptors: {cellchat['receptor'].nunique()}")

# Check identity scores
if 'ligand_pident' in mapped.columns:
    print(f"✓ Mean identity: {mapped['ligand_pident'].mean():.1f}%")
    print(f"✓ Median identity: {mapped['ligand_pident'].median():.1f}%")

# Sample some interactions
print("\nExample interactions:")
print(cellchat.head(10))
```

Expected results:
- 50-150 mapped ligand-receptor pairs (depends on thresholds)
- Mean identity: 35-55%
- Both neuropeptides and GPCRs represented

---

## 🚨 Common Issues

### No BLAST results?
```bash
# Check if sequences are protein (not nucleotide)
head nematostella_proteins.fasta
head orbicella_proteins.fasta

# Verify BLAST database created
ls orbicella_db.*
```

### Gene names don't match?
```python
# Check naming schemes
print("Nematostella genes:", nematostella_db['precursor_gene'].head())
print("Orbicella genes:", blast_results['sseqid'].head())

# May need to strip version numbers or modify IDs
blast_results['sseqid'] = blast_results['sseqid'].str.replace(r'\.\d+$', '', regex=True)
```

### Low number of matches?
```bash
# Try more permissive parameters
blastp -query nematostella_proteins.fasta \
       -db orbicella_db \
       -out blast_results.txt \
       -evalue 1e-3 \
       -max_target_seqs 5 \
       -outfmt "6 qseqid sseqid pident length evalue bitscore qcovs"
```

---

## 📚 Next Steps

Once you have basic results:

1. **Refine mappings**: Use reciprocal BLAST, phylogenetics
2. **Integrate with scRNA-seq**: Apply to your larval development data
3. **Validate**: Check expression patterns, co-expression
4. **Visualize**: Create network diagrams, heatmaps
5. **Extend**: Add more neuropeptide families, compare species

See `README.md` for detailed documentation.

---

## 💡 Pro Tips

1. **Start small**: Test with 10-20 genes first
2. **Check annotations**: Manually verify a few hits
3. **Use controls**: Include known conserved genes (housekeeping)
4. **Document thresholds**: Keep notes on what parameters worked
5. **Iterate**: Refine based on initial results

---

## 🎓 Learning Resources

- **BLAST tutorial**: https://www.ncbi.nlm.nih.gov/books/NBK279690/
- **CellChat tutorial**: https://htmlpreview.github.io/?https://github.com/sqjin/CellChat/blob/master/tutorial/CellChat-vignette.html
- **Cnidarian genomics**: http://cnidarians.bu.edu/
- **Neuropeptide biology**: Koch & Grimmelikhuijzen (2019) reviews

---

## ✅ Success Checklist

- [ ] Dependencies installed
- [ ] Downloaded Nematostella database
- [ ] Downloaded protein sequences (both species)
- [ ] Ran BLAST successfully
- [ ] Found >50 homolog pairs
- [ ] Created CellChat database
- [ ] Tested with scRNA-seq data
- [ ] Validated key interactions

Ready to go? Run the complete workflow:
```bash
python neuropeptide_mapping_workflow.py
```

Good luck! 🔬🧬
