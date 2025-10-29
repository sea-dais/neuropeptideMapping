# Neuropeptide-Receptor Mapping Project Summary
## Nematostella vectensis → Orbicella faveolata

**Created**: October 29, 2025
**Purpose**: Cross-species neuropeptide-receptor interaction mapping for coral scRNA-seq analysis

---

## 📦 What You've Received

This package contains a complete workflow for mapping neuropeptide-receptor interactions from *Nematostella vectensis* to *Orbicella faveolata*, enabling cell-cell communication analysis in coral larval scRNA-seq data.

### Files Included

1. **`neuropeptide_mapping_workflow.py`** (17 KB)
   - Main workflow script with automated pipeline
   - Handles downloading, BLAST searches, mapping, and database creation
   - Fully documented with extensive comments

2. **`helper_scripts.py`** (15 KB)
   - HMMER-based homology search functions
   - CellPhoneDB integration utilities
   - Quality control and assessment tools
   - Reciprocal BLAST validation

3. **`README.md`** (8.6 KB)
   - Comprehensive documentation
   - Step-by-step instructions
   - Data source links and references
   - Troubleshooting guide

4. **`QUICKSTART.md`** (8.5 KB)
   - Get started in 15 minutes
   - Minimal working examples
   - Common issue solutions
   - Quick verification steps

---

## 🎯 What This Workflow Does

### The Problem
You want to use the validated Nematostella neuropeptide-receptor database for analyzing *Orbicella faveolata* larval scRNA-seq data, but the genes are from different species.

### The Solution
This workflow:
1. ✅ Downloads the JekelyLab Nematostella GPCR database
2. ✅ Performs homology searches (BLAST or HMMER) to find *Orbicella* orthologs
3. ✅ Filters results by quality (identity, coverage, reciprocal hits)
4. ✅ Creates remapped ligand-receptor databases
5. ✅ Formats for CellChat, CellPhoneDB, or NeuronChat
6. ✅ Generates R analysis scripts

### Key Features
- **Automated pipeline**: Run with minimal manual intervention
- **Quality control**: Multiple validation methods (reciprocal BLAST, phylogenetics)
- **Flexible**: Works with BLAST or HMMER, adjustable thresholds
- **Well-documented**: Extensive comments and examples
- **Reproducible**: All parameters logged and configurable

---

## 🚀 Quick Start (3 Steps)

### Step 1: Install Dependencies
```bash
conda create -n neuropeptide python=3.9
conda activate neuropeptide
conda install -c bioconda blast
pip install biopython pandas requests
```

### Step 2: Download Sequence Data
- **Nematostella**: NCBI GCA_932526225.1
- **Orbicella**: NCBI PRJNA970355 (GCA_036426605.1) with 32,172 genes

```bash
datasets download genome accession GCA_932526225.1 --include protein
datasets download genome accession GCA_036426605.1 --include protein
```

### Step 3: Run Workflow
```python
from neuropeptide_mapping_workflow import NeuropeptideMappingWorkflow

workflow = NeuropeptideMappingWorkflow()
workflow.run_full_workflow(
    nematostella_fasta="nematostella_proteins.fasta",
    orbicella_fasta="orbicella_proteins.fasta"
)
```

See `QUICKSTART.md` for detailed instructions.

---

## 📊 Expected Results

Based on the Nematostella deorphanization study with ~100 neuropeptides and 142 receptors:

- **Homolog pairs found**: 100-200 (depending on thresholds)
- **High-confidence mappings**: 50-100 ligand-receptor pairs
- **Mean sequence identity**: 35-55%
- **Coverage**: 50-80%

### Output Files
- `orbicella_cellchat_db.csv` - Ready for CellChat analysis
- `orbicella_ligand_receptor_db.csv` - Full mapping details
- `analyze_scrna_with_custom_db.R` - R script for analysis
- Quality assessment reports

---

## 🔬 Scientific Context

### Why This Matters
Neuropeptides are ancient signaling molecules crucial for:
- Development and metamorphosis
- Neural patterning
- Larval settlement
- Stress responses
- Cell-cell communication

### Cross-Species Approach
- Both are cnidarians (Anthozoa)
- Share conserved neuropeptide systems
- Nematostella has validated peptide-GPCR pairs from functional assays
- Homology-based transfer leverages this experimental data

### Novel Applications
- First neuropeptide communication analysis in coral larvae
- Integration with scRNA-seq cell type data
- Developmental trajectory analysis
- Comparative cnidarian neurobiology

---

## 📖 Key Resources & References

### Data Sources
1. **JekelyLab Repository**: https://github.com/JekelyLab/Thiel_Yanez_Nematostella
2. **Nematostella Genome**: https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_932526225.1/
3. **Orbicella Genome**: https://github.com/benyoung93/orbicella_faveolata_pacbio_genome_transcriptome

### Key Papers
1. Thiel et al. (2024) "Large-scale deorphanization of Nematostella neuropeptide GPCRs" *eLife*
2. Young et al. (2024) "Orbicella faveolata genome using PacBio" *BMC Genomics*
3. Jin et al. (2021) "CellChat for cell-cell communication" *Nature Communications*

### Databases
- StellaBase: http://www.stellabase.org/
- ReefGenomics: http://reefgenomics.org/
- Cnidarian Database: http://cnidarians.bu.edu/

---

## 🛠️ Workflow Architecture

```
Input Data
    ├── Nematostella neuropeptide-receptor database (CSV)
    ├── Nematostella protein sequences (FASTA)
    └── Orbicella protein sequences (FASTA)
          ↓
Homology Search (BLAST/HMMER)
    ├── Bidirectional searches
    ├── E-value filtering
    └── Coverage/identity thresholds
          ↓
Quality Control
    ├── Reciprocal best hits
    ├── Sequence alignment metrics
    └── Phylogenetic validation (optional)
          ↓
Database Remapping
    ├── Map Nematostella → Orbicella gene IDs
    ├── Retain interaction pairs
    └── Add quality metrics
          ↓
Format Conversion
    ├── CellChat format
    ├── CellPhoneDB format
    └── Custom R scripts
          ↓
scRNA-seq Integration
    ├── Load expression matrix
    ├── Apply custom database
    ├── Compute communication probabilities
    └── Visualize networks
```

---

## ⚙️ Advanced Features

### 1. HMMER Integration
For more sensitive detection of divergent sequences:
```python
from helper_scripts import HMMERHelper

hmmer = HMMERHelper()
hmmer.search_with_hmm("neuropeptides.hmm", "orbicella_proteins.fasta", "hmmer_results.txt")
```

### 2. Reciprocal BLAST Validation
Ensure orthology relationships:
```python
from helper_scripts import QualityControl

qc = QualityControl()
rbh = qc.reciprocal_blast_check(forward_hits, reverse_hits)
```

### 3. CellPhoneDB Integration
Alternative to CellChat:
```python
from helper_scripts import CellPhoneDBHelper

CellPhoneDBHelper.create_cellphonedb_format(ligand_receptor_pairs, "./cellphonedb")
```

---

## 🔧 Customization Options

### Adjust Quality Thresholds
```python
blast_results = workflow.parse_blast_results(
    "blast_results.txt",
    min_identity=25,    # Lower for more permissive
    min_coverage=40     # Minimum 40% coverage
)
```

### Use Different BLAST Parameters
```bash
blastp -query nematostella.fasta \
       -db orbicella_db \
       -evalue 1e-3 \        # More permissive
       -word_size 2 \        # More sensitive
       -comp_based_stats F   # Disable composition bias
```

### Add Custom Annotations
```python
# Add your own metadata to the database
custom_db['cell_type_specificity'] = custom_annotations
custom_db['developmental_stage'] = stage_info
```

---

## 📈 Validation Strategies

### 1. Expression Correlation
Check if predicted ligand-receptor pairs show correlated expression

### 2. Known Interactions
Validate against conserved neuropeptides (e.g., RFamide)

### 3. Spatial Patterns
Use in situ hybridization for key genes

### 4. Phylogenetic Analysis
Build gene trees for suspected orthologs

---

## 🐛 Troubleshooting Guide

### Low number of hits?
- ✓ Check sequence file format (protein vs nucleotide)
- ✓ Verify gene naming schemes match
- ✓ Try more permissive E-value (1e-3)
- ✓ Use HMMER instead of BLAST

### Mismatched gene IDs?
- ✓ Strip version numbers (.1, .2, etc.)
- ✓ Check for different naming conventions
- ✓ Map through sequence similarity not IDs

### Analysis fails in R?
- ✓ Ensure gene names in database match scRNA-seq matrix
- ✓ Check for special characters in gene names
- ✓ Verify file paths are correct

---

## 📝 Citation

If you use this workflow in your research, please cite:

1. **Original Nematostella study**:
   Thiel et al. (2024) "Large-scale deorphanization of Nematostella vectensis neuropeptide GPCRs supports the independent expansion of bilaterian and cnidarian peptidergic systems" *eLife* DOI: 10.7554/eLife.90674

2. **Orbicella genome**:
   Young et al. (2024) "Annotated genome and transcriptome of the endangered Caribbean mountainous star coral (Orbicella faveolata) using PacBio long-read sequencing" *BMC Genomics* DOI: 10.1186/s12864-024-10092-w

3. **Analysis tools**:
   - CellChat: Jin et al. (2021) *Nat Commun*
   - BLAST: Altschul et al. (1990) *J Mol Biol*

---

## 🤝 Support & Contributing

### Getting Help
- Check `README.md` for detailed documentation
- Review `QUICKSTART.md` for common issues
- Open issues on GitHub (if repository created)

### Contributing
Improvements welcome:
- Additional species support
- New visualization methods
- Quality control enhancements
- Documentation improvements

---

## 📌 Key Takeaways

✅ **Complete workflow** for cross-species neuropeptide mapping  
✅ **Validated approach** using experimentally confirmed Nematostella data  
✅ **Flexible implementation** with multiple tool options  
✅ **Well-documented** with examples and troubleshooting  
✅ **Production-ready** scripts for immediate use  
✅ **Quality-controlled** with reciprocal validation  
✅ **Integrated** with popular scRNA-seq tools (CellChat, CellPhoneDB)

---

## 🎓 Learning Path

1. **Start**: Read `QUICKSTART.md` → Run basic workflow
2. **Understand**: Study `README.md` → Learn methodology
3. **Customize**: Modify `neuropeptide_mapping_workflow.py` → Adapt to your data
4. **Validate**: Use `helper_scripts.py` → QC your results
5. **Analyze**: Apply to scRNA-seq → Discover biology!

---

## 📧 Contact

For questions about specific components:
- **Workflow issues**: Check documentation first
- **Data sources**: Contact original authors
- **Method questions**: Review cited papers
- **Bug reports**: Document and report with reproducible examples

---

**Version**: 1.0  
**Last Updated**: October 29, 2025  
**Status**: Production-ready

**Good luck with your coral neuropeptide analysis! 🪸🧬🔬**
