#!/usr/bin/env python3
"""
Workflow for mapping Nematostella neuropeptide-receptor interactions to Orbicella faveolata
Author: Automated Workflow Generator
Date: 2025-10-29

This script performs cross-species mapping of neuropeptide-receptor interactions
from Nematostella vectensis to Orbicella faveolata for scRNA-seq analysis.

Requirements:
- BLAST+ (blastp, makeblastdb)
- BioPython
- pandas
- requests (for downloading data)
"""

import os
import sys
import subprocess
import pandas as pd
from pathlib import Path
from Bio import SeqIO
from Bio.Blast.Applications import NcbiblastpCommandline
import requests
import logging

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


class NeuropeptideMappingWorkflow:
    """
    Main workflow class for neuropeptide-receptor mapping between species
    """
    
    def __init__(self, work_dir="./neuropeptide_mapping"):
        """
        Initialize the workflow
        
        Args:
            work_dir: Working directory for all analysis files
        """
        self.work_dir = Path(work_dir)
        self.work_dir.mkdir(exist_ok=True, parents=True)
        
        # Define subdirectories
        self.data_dir = self.work_dir / "data"
        self.blast_dir = self.work_dir / "blast_results"
        self.output_dir = self.work_dir / "output"
        
        for dir in [self.data_dir, self.blast_dir, self.output_dir]:
            dir.mkdir(exist_ok=True)
        
        logger.info(f"Initialized workflow in {self.work_dir}")
    
    def download_nematostella_database(self):
        """
        Step 1: Download Nematostella neuropeptide-receptor database
        From JekelyLab GitHub repository
        """
        logger.info("Downloading Nematostella neuropeptide-receptor database...")
        
        # GitHub raw content URL
        base_url = "https://raw.githubusercontent.com/JekelyLab/Thiel_Yanez_Nematostella/main/"
        
        # Files to download (check repository for exact filenames)
        files = [
            "data/Nvec_Dose_response_assays.csv",
            # Add other relevant files as needed
        ]
        
        for file in files:
            url = base_url + file
            output_file = self.data_dir / Path(file).name
            
            try:
                logger.info(f"Downloading {file}...")
                response = requests.get(url)
                response.raise_for_status()
                
                with open(output_file, 'wb') as f:
                    f.write(response.content)
                logger.info(f"Saved to {output_file}")
            except Exception as e:
                logger.error(f"Failed to download {file}: {e}")
                logger.info("Please manually download from: https://github.com/JekelyLab/Thiel_Yanez_Nematostella")
        
        return output_file
    
    def prepare_nematostella_sequences(self, database_file):
        """
        Extract unique gene IDs from Nematostella database
        
        Args:
            database_file: Path to Nvec_Dose_response_assays.csv
        
        Returns:
            DataFrame with ligand and receptor gene information
        """
        logger.info("Processing Nematostella database...")
        
        # Load the database
        df = pd.read_csv(database_file)
        
        # Extract unique ligand and receptor genes
        # Adjust column names based on actual file structure
        ligand_genes = df['precursor_gene'].unique() if 'precursor_gene' in df.columns else []
        receptor_genes = df['receptor_gene'].unique() if 'receptor_gene' in df.columns else []
        
        all_genes = set(list(ligand_genes) + list(receptor_genes))
        
        logger.info(f"Found {len(ligand_genes)} unique ligand genes")
        logger.info(f"Found {len(receptor_genes)} unique receptor genes")
        logger.info(f"Total unique genes: {len(all_genes)}")
        
        return df, all_genes
    
    def download_sequences(self, gene_ids, species="Nematostella_vectensis", output_file=None):
        """
        Download protein sequences for given gene IDs from NCBI or other database
        
        Args:
            gene_ids: List or set of gene IDs
            species: Species name
            output_file: Output FASTA file path
        """
        if output_file is None:
            output_file = self.data_dir / f"{species}_sequences.fasta"
        
        logger.info(f"Downloading sequences for {len(gene_ids)} genes...")
        logger.info("NOTE: You may need to manually download sequences from:")
        logger.info("  - NCBI: https://www.ncbi.nlm.nih.gov/")
        logger.info("  - StellaBase: http://www.stellabase.org/")
        logger.info("  - Or the Nematostella genome project")
        
        # Placeholder for sequence download
        # In practice, you'd use Entrez or other APIs
        
        return output_file
    
    def run_blast_search(self, query_fasta, subject_fasta, output_file=None, 
                        evalue=1e-5, max_target_seqs=5):
        """
        Run BLAST search to find homologs
        
        Args:
            query_fasta: Query sequences (Nematostella)
            subject_fasta: Subject sequences (Orbicella)
            output_file: Output file for BLAST results
            evalue: E-value threshold
            max_target_seqs: Maximum number of target sequences
        
        Returns:
            Path to BLAST results
        """
        if output_file is None:
            output_file = self.blast_dir / "blast_results.txt"
        
        logger.info("Running BLAST search...")
        
        # Create BLAST database
        db_path = self.blast_dir / "orbicella_db"
        makedb_cmd = [
            "makeblastdb",
            "-in", str(subject_fasta),
            "-dbtype", "prot",
            "-out", str(db_path)
        ]
        
        try:
            subprocess.run(makedb_cmd, check=True, capture_output=True)
            logger.info("BLAST database created successfully")
        except subprocess.CalledProcessError as e:
            logger.error(f"Failed to create BLAST database: {e}")
            return None
        
        # Run BLAST
        blast_cmd = [
            "blastp",
            "-query", str(query_fasta),
            "-db", str(db_path),
            "-out", str(output_file),
            "-evalue", str(evalue),
            "-max_target_seqs", str(max_target_seqs),
            "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs"
        ]
        
        try:
            subprocess.run(blast_cmd, check=True, capture_output=True)
            logger.info(f"BLAST search completed. Results saved to {output_file}")
        except subprocess.CalledProcessError as e:
            logger.error(f"BLAST search failed: {e}")
            return None
        
        return output_file
    
    def parse_blast_results(self, blast_output, min_identity=30, min_coverage=50):
        """
        Parse BLAST results and filter by quality thresholds
        
        Args:
            blast_output: Path to BLAST output file
            min_identity: Minimum percent identity
            min_coverage: Minimum query coverage
        
        Returns:
            DataFrame with best hits
        """
        logger.info("Parsing BLAST results...")
        
        # Column names for BLAST output format 6
        columns = ['qseqid', 'sseqid', 'pident', 'length', 'mismatch', 
                  'gapopen', 'qstart', 'qend', 'sstart', 'send', 
                  'evalue', 'bitscore', 'qcovs']
        
        df = pd.read_csv(blast_output, sep='\t', names=columns)
        
        # Filter by quality thresholds
        df_filtered = df[
            (df['pident'] >= min_identity) & 
            (df['qcovs'] >= min_coverage)
        ]
        
        # Get best hit per query
        df_best = df_filtered.sort_values('bitscore', ascending=False).groupby('qseqid').first().reset_index()
        
        logger.info(f"Found {len(df_best)} high-quality homolog pairs")
        logger.info(f"  Mean identity: {df_best['pident'].mean():.1f}%")
        logger.info(f"  Mean coverage: {df_best['qcovs'].mean():.1f}%")
        
        return df_best
    
    def create_remapped_database(self, nematostella_db, blast_results, output_file=None):
        """
        Create remapped ligand-receptor database for Orbicella
        
        Args:
            nematostella_db: Original Nematostella database DataFrame
            blast_results: BLAST results DataFrame
            output_file: Output file path
        
        Returns:
            Remapped database DataFrame
        """
        if output_file is None:
            output_file = self.output_dir / "orbicella_ligand_receptor_db.csv"
        
        logger.info("Creating remapped database...")
        
        # Create mapping dictionary
        gene_mapping = dict(zip(blast_results['qseqid'], blast_results['sseqid']))
        
        # Create remapped database
        remapped_db = nematostella_db.copy()
        
        # Map ligand and receptor genes
        # Adjust column names based on actual database structure
        if 'precursor_gene' in remapped_db.columns:
            remapped_db['orbicella_ligand'] = remapped_db['precursor_gene'].map(gene_mapping)
        
        if 'receptor_gene' in remapped_db.columns:
            remapped_db['orbicella_receptor'] = remapped_db['receptor_gene'].map(gene_mapping)
        
        # Filter to keep only rows where both ligand and receptor have homologs
        remapped_db = remapped_db.dropna(subset=['orbicella_ligand', 'orbicella_receptor'])
        
        # Add quality metrics from BLAST
        remapped_db = remapped_db.merge(
            blast_results[['qseqid', 'pident', 'evalue', 'qcovs']].rename(
                columns={'qseqid': 'precursor_gene', 
                        'pident': 'ligand_pident',
                        'evalue': 'ligand_evalue',
                        'qcovs': 'ligand_qcovs'}
            ),
            on='precursor_gene',
            how='left'
        )
        
        logger.info(f"Remapped database contains {len(remapped_db)} ligand-receptor pairs")
        
        # Save to file
        remapped_db.to_csv(output_file, index=False)
        logger.info(f"Saved remapped database to {output_file}")
        
        return remapped_db
    
    def create_cellchat_database(self, remapped_db, output_file=None):
        """
        Format database for CellChat/NeuronChat
        
        Args:
            remapped_db: Remapped database DataFrame
            output_file: Output file path
        
        Returns:
            CellChat-formatted database
        """
        if output_file is None:
            output_file = self.output_dir / "orbicella_cellchat_db.csv"
        
        logger.info("Creating CellChat-formatted database...")
        
        # CellChat format: ligand, receptor, family, annotation
        cellchat_db = pd.DataFrame({
            'ligand': remapped_db['orbicella_ligand'],
            'receptor': remapped_db['orbicella_receptor'],
            'family': 'Neuropeptide',  # Adjust as needed
            'annotation': remapped_db.get('peptide_name', 'Neuropeptide_signaling'),
            'nematostella_ligand': remapped_db.get('precursor_gene', ''),
            'nematostella_receptor': remapped_db.get('receptor_gene', ''),
            'ligand_identity': remapped_db.get('ligand_pident', ''),
            'ligand_evalue': remapped_db.get('ligand_evalue', '')
        })
        
        cellchat_db.to_csv(output_file, index=False)
        logger.info(f"Saved CellChat database to {output_file}")
        
        return cellchat_db
    
    def generate_analysis_script(self):
        """
        Generate R script for scRNA-seq analysis using the custom database
        """
        r_script = self.output_dir / "analyze_scrna_with_custom_db.R"
        
        script_content = """
# R script for analyzing Orbicella scRNA-seq with custom neuropeptide database
# Generated automatically

library(Seurat)
library(CellChat)
library(dplyr)

# Load your Orbicella scRNA-seq data
# Replace with your actual data path
seurat_obj <- readRDS("path/to/your/orbicella_scrna.rds")

# Load custom ligand-receptor database
custom_db <- read.csv("orbicella_cellchat_db.csv")

# Create CellChat object
cellchat <- createCellChat(
  object = seurat_obj,
  group.by = "seurat_clusters"  # or your cell type annotation column
)

# Set custom database
cellchat@DB <- list(
  interaction = custom_db,
  complex = NULL,  # Add if you have complex information
  cofactor = NULL,
  geneInfo = NULL
)

# Preprocess expression data
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# Compute communication probability
cellchat <- computeCommunProb(cellchat)
cellchat <- computeCommunProbPathway(cellchat)

# Calculate aggregated network
cellchat <- aggregateNet(cellchat)

# Visualize
netVisual_circle(cellchat@net$count, vertex.weight = NULL, 
                weight.scale = T, label.edge = F, 
                title.name = "Number of interactions")

# Visualize specific pathways
pathways.show <- unique(custom_db$annotation)[1:5]
for(pathway in pathways.show){
  netVisual_aggregate(cellchat, signaling = pathway, layout = "chord")
}

# Save results
saveRDS(cellchat, "orbicella_cellchat_results.rds")

# Export interaction results
interactions <- subsetCommunication(cellchat)
write.csv(interactions, "orbicella_neuropeptide_interactions.csv", row.names = FALSE)

print("Analysis complete!")
"""
        
        with open(r_script, 'w') as f:
            f.write(script_content)
        
        logger.info(f"Generated R analysis script: {r_script}")
        return r_script
    
    def run_full_workflow(self, nematostella_db_file=None, 
                         nematostella_fasta=None,
                         orbicella_fasta=None):
        """
        Run the complete workflow
        
        Args:
            nematostella_db_file: Path to Nematostella database CSV
            nematostella_fasta: Path to Nematostella protein sequences
            orbicella_fasta: Path to Orbicella protein sequences
        """
        logger.info("=" * 60)
        logger.info("Starting Neuropeptide Mapping Workflow")
        logger.info("=" * 60)
        
        # Step 1: Download/load Nematostella database
        if nematostella_db_file is None:
            nematostella_db_file = self.download_nematostella_database()
        
        nematostella_db, gene_ids = self.prepare_nematostella_sequences(nematostella_db_file)
        
        # Step 2: Get sequences (if not provided)
        if nematostella_fasta is None or orbicella_fasta is None:
            logger.warning("You need to provide FASTA files for both species")
            logger.info("Download Nematostella proteins from: http://www.stellabase.org/")
            logger.info("Download Orbicella proteins from: NCBI PRJNA970355")
            return
        
        # Step 3: Run BLAST
        blast_results_file = self.run_blast_search(nematostella_fasta, orbicella_fasta)
        
        if blast_results_file is None:
            logger.error("BLAST search failed")
            return
        
        # Step 4: Parse BLAST results
        blast_results = self.parse_blast_results(blast_results_file)
        
        # Step 5: Create remapped database
        remapped_db = self.create_remapped_database(nematostella_db, blast_results)
        
        # Step 6: Create CellChat-formatted database
        cellchat_db = self.create_cellchat_database(remapped_db)
        
        # Step 7: Generate analysis script
        r_script = self.generate_analysis_script()
        
        logger.info("=" * 60)
        logger.info("Workflow completed successfully!")
        logger.info("=" * 60)
        logger.info(f"Output files in: {self.output_dir}")
        logger.info(f"  - Remapped database: orbicella_ligand_receptor_db.csv")
        logger.info(f"  - CellChat database: orbicella_cellchat_db.csv")
        logger.info(f"  - R analysis script: {r_script.name}")


def main():
    """
    Main entry point
    """
    # Create workflow instance
    workflow = NeuropeptideMappingWorkflow(work_dir="./neuropeptide_mapping")
    
    # Run workflow
    # You'll need to provide paths to your FASTA files
    workflow.run_full_workflow(
        nematostella_db_file=None,  # Will download from GitHub
        nematostella_fasta="path/to/nematostella_proteins.fasta",  # You need to provide
        orbicella_fasta="path/to/orbicella_proteins.fasta"  # You need to provide
    )


if __name__ == "__main__":
    main()
