# Neuropeptide-Receptor Mapping Workflow
## Nematostella vectensis → Orbicella faveolata

### Overview
This workflow maps neuropeptide-receptor interactions from *Nematostella vectensis* (starlet sea anemone) to *Orbicella faveolata* (mountainous star coral) for single-cell RNA-seq analysis.

---

## 📋 Prerequisites

### Software Requirements
```bash
# Install BLAST+
conda install -c bioconda blast

# Install Python packages
pip install biopython pandas requests numpy

# Install R and required packages
install.packages(c("Seurat", "CellChat", "dplyr", "ggplot2"))
```

### Alternative: Using HMMER
For more sensitive homology detection:
```bash
conda install -c bioconda hmmer
```

---

## 📁 Data Sources

### 1. Nematostella Neuropeptide-Receptor Database
- **Source**: JekelyLab GitHub Repository
- **Link**: https://github.com/JekelyLab/Thiel_Yanez_Nematostella
- **Key File**: `data/Nvec_Dose_response_assays.csv`
- **Reference**: Thiel et al. (2024) eLife. DOI: 10.7554/eLife.90674

### 2. Nematostella vectensis Protein Sequences
**Option A: NCBI** (Latest genome v2.0)
- Assembly: GCA_932526225.1
- Link: https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_932526225.1/

**Option B: StellaBase**
- Link: http://www.stellabase.org/

**Option C: Figshare** (v2.0 transcriptome)
- Link: https://figshare.com/articles/dataset/Nematostella_vectensis_transcriptome_and_gene_models_v2_0/807696

### 3. Orbicella faveolata Genome/Proteome
**Latest PacBio Assembly** (Recommended)
- **NCBI BioProject**: PRJNA970355
- **Assembly**: GCA_036426605.1
- **Protein count**: 32,172 genes
- **Reference**: Young et al. (2024) BMC Genomics. DOI: 10.1186/s12864-024-10092-w
- **GitHub**: https://github.com/benyoung93/orbicella_faveolata_pacbio_genome_transcriptome
- **Zenodo**: 10.5281/zenodo.10151798

**Download proteins**:
```bash
# Download from NCBI
datasets download genome accession GCA_036426605.1 \
  --include protein \
  --filename orbicella_proteins.zip

unzip orbicella_proteins.zip
```

---

## 🔄 Workflow Steps

### Step 1: Download Nematostella Database
```python
from neuropeptide_mapping_workflow import NeuropeptideMappingWorkflow

workflow = NeuropeptideMappingWorkflow()
workflow.download_nematostella_database()
```

Or manually download from:
https://github.com/JekelyLab/Thiel_Yanez_Nematostella/blob/main/data/Nvec_Dose_response_assays.csv

### Step 2: Prepare Sequence Files

**Extract gene IDs from database**:
```python
import pandas as pd

# Load database
db = pd.read_csv("Nvec_Dose_response_assays.csv")

# Get unique ligand and receptor gene IDs
ligands = db['precursor_gene'].unique()
receptors = db['receptor_gene'].unique()

# Save gene list
all_genes = list(set(ligands) | set(receptors))
with open("nematostella_genes.txt", "w") as f:
    f.write("\n".join(all_genes))
```

**Extract sequences from FASTA**:
```bash
# Using seqkit to extract specific genes
seqkit grep -f nematostella_genes.txt \
  nematostella_all_proteins.fasta > nematostella_neuropeptide_genes.fasta
```

### Step 3: Run Homology Search

**Option A: BLAST** (Faster, less sensitive)
```bash
# Create BLAST database
makeblastdb -in orbicella_proteins.fasta -dbtype prot -out orbicella_db

# Run BLAST search
blastp -query nematostella_neuropeptide_genes.fasta \
  -db orbicella_db \
  -out blast_results.txt \
  -evalue 1e-5 \
  -max_target_seqs 5 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore qcovs"
```

**Option B: HMMER** (Slower, more sensitive for divergent sequences)
```bash
# Build HMM profiles for each Nematostella gene
for gene in nematostella_neuropeptide_genes.fasta; do
  hmmbuild ${gene}.hmm ${gene}.fasta
  hmmsearch --tblout ${gene}_hits.txt ${gene}.hmm orbicella_proteins.fasta
done
```

### Step 4: Filter and Map Results

Use the provided Python workflow:
```python
from neuropeptide_mapping_workflow import NeuropeptideMappingWorkflow

workflow = NeuropeptideMappingWorkflow()

# Parse BLAST results with quality filters
blast_results = workflow.parse_blast_results(
    "blast_results.txt",
    min_identity=30,  # 30% identity threshold
    min_coverage=50   # 50% coverage threshold
)

# Create remapped database
remapped_db = workflow.create_remapped_database(
    nematostella_db="Nvec_Dose_response_assays.csv",
    blast_results=blast_results
)

# Create CellChat-formatted database
cellchat_db = workflow.create_cellchat_database(remapped_db)
```

### Step 5: Integrate with scRNA-seq Analysis

**Load your Orbicella scRNA-seq data**:
```r
library(Seurat)
library(CellChat)

# Load Seurat object
seurat_obj <- readRDS("orbicella_larval_scrna.rds")

# Load custom neuropeptide database
custom_db <- read.csv("orbicella_cellchat_db.csv")

# Create CellChat object
cellchat <- createCellChat(
  object = seurat_obj,
  group.by = "cell_type"
)

# Use custom database
cellchat@DB$interaction <- custom_db

# Run analysis
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat)
cellchat <- aggregateNet(cellchat)

# Visualize
netVisual_circle(cellchat@net$count)
```

---

## 📊 Quality Control Recommendations

### 1. Homology Search Thresholds
For cross-species comparisons between cnidarians, consider:
- **High confidence**: >50% identity, >70% coverage
- **Medium confidence**: 30-50% identity, 50-70% coverage  
- **Low confidence**: <30% identity (may need manual curation)

### 2. Reciprocal BLAST
Validate homology with reciprocal BLAST:
```bash
# Reverse BLAST: Orbicella hits back to Nematostella
blastp -query orbicella_hits.fasta \
  -db nematostella_db \
  -out reverse_blast.txt \
  -evalue 1e-5 \
  -max_target_seqs 1
```

### 3. Phylogenetic Validation
For key neuropeptide families, build phylogenetic trees:
```bash
# Align sequences
mafft sequences.fasta > aligned.fasta

# Build tree
iqtree -s aligned.fasta -m TEST -bb 1000
```

---

## 🔬 Alternative Approaches

### Using Pre-existing Cnidarian Neuropeptide Annotations
If available, leverage comparative Hexacorallia studies:
- Check ReefGenomics: http://reefgenomics.org/
- Cnidarian neuropeptide databases
- Published comparative transcriptomics

### Domain-based Annotation
For GPCRs, use domain architecture:
```bash
# Run InterProScan
interproscan.sh -i orbicella_proteins.fasta \
  -f tsv \
  -appl Pfam,SMART \
  -goterms
```

Look for:
- GPCR domains (Pfam: PF00001, PF00002, PF00003)
- Neuropeptide precursor signatures
- Signal peptides

---

## 📈 Expected Results

Based on the Nematostella deorphanization study:
- **Nematostella**: ~100 neuropeptides, 142 receptors validated
- **Expected Orbicella homologs**: 40-70% (due to evolutionary distance)
- **High-confidence mappings**: ~50-100 ligand-receptor pairs
- **Cell-cell communication**: Detectable in larval development stages

---

## 🐛 Troubleshooting

### Issue: Low number of homologs found
**Solutions**:
1. Relax identity/coverage thresholds (try 25% identity)
2. Use HMMER instead of BLAST
3. Use PSI-BLAST for more sensitive detection
4. Check if gene names match between databases

### Issue: Gene ID mismatches
**Solutions**:
1. Convert between naming schemes (NVE vs NEMVE)
2. Use sequence-based matching rather than ID matching
3. Cross-reference with multiple databases

### Issue: Missing genes in expression matrix
**Solutions**:
1. Check gene naming in scRNA-seq data
2. Verify genome annotation versions match
3. Map using sequence similarity if needed

---

## 📚 References

1. **Nematostella GPCR deorphanization**:
   Thiel et al. (2024). *eLife*. DOI: 10.7554/eLife.90674

2. **Orbicella faveolata genome**:
   Young et al. (2024). *BMC Genomics*. DOI: 10.1186/s12864-024-10092-w

3. **Nematostella genome v2.0**:
   Technau lab. Figshare. DOI: 10.6084/m9.figshare.807696

4. **CellChat**:
   Jin et al. (2021). *Nat Commun*. DOI: 10.1038/s41467-021-21246-9

---

## 💡 Tips for Success

1. **Start with a subset**: Test workflow on 10-20 genes first
2. **Manual curation**: Review low-confidence hits manually
3. **Experimental validation**: Consider in situ hybridization for key pairs
4. **Phylogenetic context**: Compare with other cnidarians if data available
5. **Documentation**: Keep detailed records of thresholds and decisions

---

## 🤝 Contributing

Found issues or improvements? 
- Open an issue on GitHub
- Submit a pull request
- Contact the workflow maintainer

---

## 📧 Support

For questions about:
- **Nematostella database**: Contact JekelyLab
- **Orbicella genome**: Contact authors (Young et al.)
- **This workflow**: Open a GitHub issue

---

## 📄 License

This workflow is provided as-is for research purposes.
Please cite the original papers when using this approach.
