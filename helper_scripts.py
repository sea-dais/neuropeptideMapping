#!/usr/bin/env python3
"""
Helper scripts for neuropeptide-receptor mapping
Includes HMMER-based analysis and CellPhoneDB formatting
"""

import pandas as pd
import subprocess
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class HMMERHelper:
    """
    Helper class for running HMMER-based homology searches
    More sensitive than BLAST for divergent sequences
    """
    
    def __init__(self, work_dir="./hmmer_analysis"):
        self.work_dir = Path(work_dir)
        self.work_dir.mkdir(exist_ok=True)
        
    def build_hmm_profile(self, alignment_file, output_hmm):
        """
        Build HMM profile from sequence alignment
        
        Args:
            alignment_file: Multiple sequence alignment (Stockholm or aligned FASTA)
            output_hmm: Output HMM file
        """
        cmd = ["hmmbuild", str(output_hmm), str(alignment_file)]
        
        try:
            result = subprocess.run(cmd, check=True, capture_output=True, text=True)
            logger.info(f"Built HMM profile: {output_hmm}")
            return output_hmm
        except subprocess.CalledProcessError as e:
            logger.error(f"hmmbuild failed: {e.stderr}")
            return None
    
    def search_with_hmm(self, hmm_file, target_fasta, output_file, evalue=1e-5):
        """
        Search sequences with HMM profile
        
        Args:
            hmm_file: HMM profile file
            target_fasta: Target sequence database
            output_file: Output file
            evalue: E-value threshold
        """
        cmd = [
            "hmmsearch",
            "--tblout", str(output_file),
            "-E", str(evalue),
            "--cpu", "4",
            str(hmm_file),
            str(target_fasta)
        ]
        
        try:
            result = subprocess.run(cmd, check=True, capture_output=True, text=True)
            logger.info(f"HMMER search completed: {output_file}")
            return output_file
        except subprocess.CalledProcessError as e:
            logger.error(f"hmmsearch failed: {e.stderr}")
            return None
    
    def parse_hmmer_output(self, hmmer_output, evalue_threshold=1e-5):
        """
        Parse HMMER tblout format
        
        Args:
            hmmer_output: Path to HMMER output file
            evalue_threshold: E-value threshold for filtering
        
        Returns:
            DataFrame with hits
        """
        hits = []
        
        with open(hmmer_output) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                fields = line.split()
                if len(fields) < 19:
                    continue
                
                target = fields[0]
                query = fields[2]
                evalue = float(fields[4])
                score = float(fields[5])
                
                if evalue <= evalue_threshold:
                    hits.append({
                        'query': query,
                        'target': target,
                        'evalue': evalue,
                        'score': score
                    })
        
        df = pd.DataFrame(hits)
        logger.info(f"Parsed {len(df)} hits from HMMER output")
        
        return df


class CellPhoneDBHelper:
    """
    Helper class for creating CellPhoneDB-compatible databases
    """
    
    @staticmethod
    def create_cellphonedb_format(ligand_receptor_pairs, output_dir="./cellphonedb"):
        """
        Create CellPhoneDB-formatted database files
        
        CellPhoneDB requires three files:
        1. gene_input.csv - Gene information
        2. protein_input.csv - Protein information  
        3. interaction_input.csv - Interaction pairs
        
        Args:
            ligand_receptor_pairs: DataFrame with ligand-receptor pairs
            output_dir: Output directory
        """
        output_dir = Path(output_dir)
        output_dir.mkdir(exist_ok=True)
        
        # 1. Gene input file
        genes = set()
        genes.update(ligand_receptor_pairs['ligand'].unique())
        genes.update(ligand_receptor_pairs['receptor'].unique())
        
        gene_df = pd.DataFrame({
            'gene_name': list(genes),
            'uniprot': '',  # Fill if available
            'hgnc_symbol': '',
            'ensembl': list(genes)
        })
        gene_df.to_csv(output_dir / "gene_input.csv", index=False)
        
        # 2. Protein input file
        protein_df = pd.DataFrame({
            'protein_name': list(genes),
            'protein_type': 'receptor',  # or 'ligand', adjust as needed
            'receptor': True,
            'receptor_desc': '',
            'integrin': False,
            'other': False,
            'other_desc': '',
            'tags': 'neuropeptide',
            'tags_reason': '',
            'tags_description': ''
        })
        protein_df.to_csv(output_dir / "protein_input.csv", index=False)
        
        # 3. Interaction input file
        interaction_df = pd.DataFrame({
            'partner_a': ligand_receptor_pairs['ligand'],
            'partner_b': ligand_receptor_pairs['receptor'],
            'annotation_strategy': 'cross_species_homology',
            'source': 'Nematostella_ortholog'
        })
        interaction_df.to_csv(output_dir / "interaction_input.csv", index=False)
        
        logger.info(f"Created CellPhoneDB files in {output_dir}")
        logger.info(f"  - {len(gene_df)} genes")
        logger.info(f"  - {len(interaction_df)} interactions")
        
        return output_dir
    
    @staticmethod
    def run_cellphonedb_analysis(counts_file, meta_file, database_dir, output_dir):
        """
        Run CellPhoneDB analysis with custom database
        
        Args:
            counts_file: Expression matrix (genes x cells)
            meta_file: Cell metadata with cell types
            database_dir: Directory with custom database files
            output_dir: Output directory for results
        """
        cmd = [
            "cellphonedb", "method", "statistical_analysis",
            str(meta_file),
            str(counts_file),
            "--counts-data", "gene_name",
            "--output-path", str(output_dir),
            "--database", str(database_dir)
        ]
        
        try:
            subprocess.run(cmd, check=True)
            logger.info(f"CellPhoneDB analysis completed: {output_dir}")
        except subprocess.CalledProcessError as e:
            logger.error(f"CellPhoneDB analysis failed: {e}")


class QualityControl:
    """
    Quality control functions for homology mappings
    """
    
    @staticmethod
    def reciprocal_blast_check(forward_hits, reverse_hits):
        """
        Check for reciprocal best hits
        
        Args:
            forward_hits: DataFrame with A -> B hits
            reverse_hits: DataFrame with B -> A hits
        
        Returns:
            DataFrame with reciprocal best hits only
        """
        # Create dictionaries of best hits
        forward_best = forward_hits.sort_values('evalue').groupby('qseqid').first()
        reverse_best = reverse_hits.sort_values('evalue').groupby('qseqid').first()
        
        reciprocal_hits = []
        
        for query, row in forward_best.iterrows():
            target = row['sseqid']
            
            # Check if reverse hit exists and matches
            if target in reverse_best.index:
                reverse_query = reverse_best.loc[target, 'sseqid']
                if reverse_query == query:
                    reciprocal_hits.append({
                        'query': query,
                        'target': target,
                        'forward_evalue': row['evalue'],
                        'forward_identity': row['pident'],
                        'reverse_evalue': reverse_best.loc[target, 'evalue'],
                        'reverse_identity': reverse_best.loc[target, 'pident']
                    })
        
        rbh_df = pd.DataFrame(reciprocal_hits)
        logger.info(f"Found {len(rbh_df)} reciprocal best hits")
        
        return rbh_df
    
    @staticmethod
    def assess_mapping_quality(blast_results):
        """
        Assess overall quality of homology mappings
        
        Args:
            blast_results: DataFrame with BLAST results
        
        Returns:
            Quality metrics dictionary
        """
        metrics = {
            'total_queries': blast_results['qseqid'].nunique(),
            'total_hits': len(blast_results),
            'mean_identity': blast_results['pident'].mean(),
            'median_identity': blast_results['pident'].median(),
            'mean_coverage': blast_results.get('qcovs', pd.Series([0])).mean(),
            'high_confidence': len(blast_results[
                (blast_results['pident'] >= 50) & 
                (blast_results.get('qcovs', 0) >= 70)
            ]),
            'medium_confidence': len(blast_results[
                (blast_results['pident'] >= 30) & 
                (blast_results['pident'] < 50)
            ]),
            'low_confidence': len(blast_results[blast_results['pident'] < 30])
        }
        
        logger.info("Mapping Quality Metrics:")
        for key, value in metrics.items():
            logger.info(f"  {key}: {value}")
        
        return metrics
    
    @staticmethod
    def generate_qa_report(blast_results, output_file="qa_report.txt"):
        """
        Generate detailed QA report
        """
        with open(output_file, 'w') as f:
            f.write("=" * 60 + "\n")
            f.write("Homology Mapping Quality Assessment Report\n")
            f.write("=" * 60 + "\n\n")
            
            # Summary statistics
            f.write("Summary Statistics:\n")
            f.write(f"  Total queries: {blast_results['qseqid'].nunique()}\n")
            f.write(f"  Total hits: {len(blast_results)}\n")
            f.write(f"  Queries with hits: {blast_results['qseqid'].nunique()}\n")
            f.write(f"  Mean identity: {blast_results['pident'].mean():.2f}%\n")
            f.write(f"  Median identity: {blast_results['pident'].median():.2f}%\n")
            
            if 'qcovs' in blast_results.columns:
                f.write(f"  Mean coverage: {blast_results['qcovs'].mean():.2f}%\n")
            
            # Identity distribution
            f.write("\nIdentity Distribution:\n")
            f.write(f"  >80% identity: {len(blast_results[blast_results['pident'] >= 80])}\n")
            f.write(f"  60-80% identity: {len(blast_results[(blast_results['pident'] >= 60) & (blast_results['pident'] < 80)])}\n")
            f.write(f"  40-60% identity: {len(blast_results[(blast_results['pident'] >= 40) & (blast_results['pident'] < 60)])}\n")
            f.write(f"  20-40% identity: {len(blast_results[(blast_results['pident'] >= 20) & (blast_results['pident'] < 40)])}\n")
            f.write(f"  <20% identity: {len(blast_results[blast_results['pident'] < 20])}\n")
            
            # Top hits
            f.write("\nTop 10 hits by bitscore:\n")
            top_hits = blast_results.nlargest(10, 'bitscore')
            for idx, row in top_hits.iterrows():
                f.write(f"  {row['qseqid']} -> {row['sseqid']} ({row['pident']:.1f}% identity)\n")
        
        logger.info(f"QA report saved to {output_file}")


def create_example_usage_script():
    """
    Generate example usage script
    """
    script_content = """
#!/usr/bin/env python3
# Example usage of helper functions

from helper_scripts import HMMERHelper, CellPhoneDBHelper, QualityControl
import pandas as pd

# Example 1: Using HMMER for sensitive homology detection
hmmer = HMMERHelper()

# Build HMM from aligned Nematostella neuropeptide sequences
hmmer.build_hmm_profile(
    alignment_file="nematostella_neuropeptides_aligned.sto",
    output_hmm="neuropeptides.hmm"
)

# Search Orbicella proteins
hmmer.search_with_hmm(
    hmm_file="neuropeptides.hmm",
    target_fasta="orbicella_proteins.fasta",
    output_file="hmmer_results.txt"
)

# Parse results
hmmer_hits = hmmer.parse_hmmer_output("hmmer_results.txt")

# Example 2: Quality control with reciprocal BLAST
qc = QualityControl()

# Load forward and reverse BLAST results
forward_hits = pd.read_csv("forward_blast.txt", sep='\\t', 
                           names=['qseqid', 'sseqid', 'pident', 'length', 
                                 'mismatch', 'gapopen', 'qstart', 'qend',
                                 'sstart', 'send', 'evalue', 'bitscore', 'qcovs'])

reverse_hits = pd.read_csv("reverse_blast.txt", sep='\\t',
                           names=['qseqid', 'sseqid', 'pident', 'length',
                                 'mismatch', 'gapopen', 'qstart', 'qend',
                                 'sstart', 'send', 'evalue', 'bitscore', 'qcovs'])

# Get reciprocal best hits
rbh = qc.reciprocal_blast_check(forward_hits, reverse_hits)
rbh.to_csv("reciprocal_best_hits.csv", index=False)

# Assess mapping quality
metrics = qc.assess_mapping_quality(forward_hits)

# Generate QA report
qc.generate_qa_report(forward_hits, "quality_assessment.txt")

# Example 3: Create CellPhoneDB database
cellphone = CellPhoneDBHelper()

# Load your mapped ligand-receptor pairs
lr_pairs = pd.read_csv("orbicella_ligand_receptor_pairs.csv")

# Create CellPhoneDB-formatted files
cellphone.create_cellphonedb_format(
    ligand_receptor_pairs=lr_pairs,
    output_dir="./cellphonedb_database"
)

# Run CellPhoneDB analysis
cellphone.run_cellphonedb_analysis(
    counts_file="orbicella_counts.txt",
    meta_file="orbicella_metadata.txt",
    database_dir="./cellphonedb_database",
    output_dir="./cellphonedb_results"
)

print("Analysis complete!")
"""
    
    with open("example_usage.py", "w") as f:
        f.write(script_content)
    
    logger.info("Created example_usage.py")


if __name__ == "__main__":
    # Generate example script
    create_example_usage_script()
    
    logger.info("Helper scripts module loaded successfully")
    logger.info("Available classes:")
    logger.info("  - HMMERHelper: For sensitive homology searches")
    logger.info("  - CellPhoneDBHelper: For CellPhoneDB integration")
    logger.info("  - QualityControl: For mapping quality assessment")
