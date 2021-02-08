"""
GATK Variant Calling Pipeline
Comprehensive GATK-based variant calling workflow
"""

import os
import subprocess
import logging
from pathlib import Path
from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass
import json
import tempfile

@dataclass
class VariantCallConfig:
    """Configuration for variant calling pipeline"""
    reference_genome: str
    dbsnp_vcf: str
    known_indels_vcf: str
    hapmap_vcf: str
    omni_vcf: str
    mills_vcf: str
    threads: int = 8
    memory_gb: int = 16
    temp_dir: str = "/tmp"

class GATKPipeline:
    """GATK variant calling pipeline implementation"""
    
    def __init__(self, config: VariantCallConfig):
        self.config = config
        self.logger = logging.getLogger(__name__)
        
        # Validate required files
        self._validate_config()
    
    def _validate_config(self):
        """Validate configuration and required files"""
        required_files = [
            self.config.reference_genome,
            self.config.dbsnp_vcf,
            self.config.known_indels_vcf
        ]
        
        for file_path in required_files:
            if not Path(file_path).exists():
                raise FileNotFoundError(f"Required file not found: {file_path}")
    
    def _run_command(self, cmd: List[str], description: str) -> bool:
        """Run a command and handle errors"""
        try:
            self.logger.info(f"Running: {description}")
            self.logger.debug(f"Command: {' '.join(cmd)}")
            
            result = subprocess.run(
                cmd, 
                capture_output=True, 
                text=True, 
                check=True
            )
            
            if result.stdout:
                self.logger.debug(f"STDOUT: {result.stdout}")
            
            return True
            
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Command failed: {description}")
            self.logger.error(f"Error: {e.stderr}")
            return False
    
    def align_reads(self, fastq_r1: str, fastq_r2: str, 
                   sample_id: str, output_bam: str) -> bool:
        """Align reads using BWA-MEM"""
        
        # BWA-MEM alignment
        bwa_cmd = [
            'bwa', 'mem',
            '-t', str(self.config.threads),
            '-M',  # Mark shorter split hits as secondary
            '-R', f'@RG\\tID:{sample_id}\\tSM:{sample_id}\\tPL:ILLUMINA',
            self.config.reference_genome,
            fastq_r1,
            fastq_r2
        ]
        
        # Convert to BAM and sort
        samtools_cmd = [
            'samtools', 'view', '-Sb', '-'
        ]
        
        sort_cmd = [
            'samtools', 'sort',
            '-@', str(self.config.threads),
            '-o', output_bam
        ]
        
        try:
            # Pipeline: BWA -> samtools view -> samtools sort
            bwa_process = subprocess.Popen(bwa_cmd, stdout=subprocess.PIPE)
            view_process = subprocess.Popen(samtools_cmd, stdin=bwa_process.stdout, 
                                          stdout=subprocess.PIPE)
            sort_process = subprocess.Popen(sort_cmd, stdin=view_process.stdout)
            
            bwa_process.stdout.close()
            view_process.stdout.close()
            
            sort_process.wait()
            
            if sort_process.returncode == 0:
                # Index the BAM file
                index_cmd = ['samtools', 'index', output_bam]
                return self._run_command(index_cmd, f"Indexing BAM: {sample_id}")
            else:
                self.logger.error(f"Alignment failed for sample: {sample_id}")
                return False
                
        except Exception as e:
            self.logger.error(f"Error in alignment: {e}")
            return False
    
    def mark_duplicates(self, input_bam: str, output_bam: str, 
                       metrics_file: str) -> bool:
        """Mark duplicates using Picard MarkDuplicates"""
        
        cmd = [
            'java', f'-Xmx{self.config.memory_gb}g',
            '-jar', os.environ.get('PICARD_JAR', '/opt/picard/picard.jar'),
            'MarkDuplicates',
            f'INPUT={input_bam}',
            f'OUTPUT={output_bam}',
            f'METRICS_FILE={metrics_file}',
            'CREATE_INDEX=true',
            'VALIDATION_STRINGENCY=SILENT',
            f'TMP_DIR={self.config.temp_dir}'
        ]
        
        return self._run_command(cmd, f"Marking duplicates: {input_bam}")
    
    def base_recalibration(self, input_bam: str, output_bam: str, 
                          recal_table: str) -> bool:
        """Perform base quality score recalibration"""
        
        # Generate recalibration table
        recal_cmd = [
            'gatk', 'BaseRecalibrator',
            f'-I', input_bam,
            f'-R', self.config.reference_genome,
            f'--known-sites', self.config.dbsnp_vcf,
            f'--known-sites', self.config.known_indels_vcf,
            f'-O', recal_table
        ]
        
        if not self._run_command(recal_cmd, "Generating recalibration table"):
            return False
        
        # Apply recalibration
        apply_cmd = [
            'gatk', 'ApplyBQSR',
            f'-I', input_bam,
            f'-R', self.config.reference_genome,
            f'--bqsr-recal-file', recal_table,
            f'-O', output_bam
        ]
        
        return self._run_command(apply_cmd, "Applying base recalibration")
    
    def call_variants_haplotypecaller(self, input_bam: str, output_gvcf: str, 
                                    intervals: Optional[str] = None) -> bool:
        """Call variants using GATK HaplotypeCaller"""
        
        cmd = [
            'gatk', 'HaplotypeCaller',
            f'-I', input_bam,
            f'-R', self.config.reference_genome,
            f'-O', output_gvcf,
            '-ERC', 'GVCF',
            '--native-pair-hmm-threads', str(self.config.threads)
        ]
        
        if intervals:
            cmd.extend(['-L', intervals])
        
        return self._run_command(cmd, f"Calling variants: {input_bam}")
    
    def joint_genotyping(self, gvcf_files: List[str], output_vcf: str,
                        intervals: Optional[str] = None) -> bool:
        """Perform joint genotyping using GenomicsDBImport and GenotypeGVCFs"""
        
        # Create temporary GenomicsDB workspace
        with tempfile.TemporaryDirectory() as temp_dir:
            genomicsdb_path = os.path.join(temp_dir, "genomicsdb")
            
            # GenomicsDBImport
            import_cmd = [
                'gatk', 'GenomicsDBImport',
                f'--genomicsdb-workspace-path', genomicsdb_path,
                '--batch-size', '50'
            ]
            
            # Add intervals if specified
            if intervals:
                import_cmd.extend(['-L', intervals])
            else:
                # Default to all chromosomes
                chromosomes = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
                for chrom in chromosomes:
                    import_cmd.extend(['-L', chrom])
            
            # Add GVCF files
            for gvcf_file in gvcf_files:
                import_cmd.extend(['-V', gvcf_file])
            
            if not self._run_command(import_cmd, "Creating GenomicsDB workspace"):
                return False
            
            # GenotypeGVCFs
            genotype_cmd = [
                'gatk', 'GenotypeGVCFs',
                f'-R', self.config.reference_genome,
                f'-V', f'gendb://{genomicsdb_path}',
                f'-O', output_vcf
            ]
            
            return self._run_command(genotype_cmd, "Joint genotyping")
    
    def variant_recalibration_snps(self, input_vcf: str, output_recal: str,
                                  output_tranches: str) -> bool:
        """Variant Quality Score Recalibration for SNPs"""
        
        cmd = [
            'gatk', 'VariantRecalibrator',
            f'-R', self.config.reference_genome,
            f'-V', input_vcf,
            f'--resource:hapmap,known=false,training=true,truth=true,prior=15.0',
            self.config.hapmap_vcf,
            f'--resource:omni,known=false,training=true,truth=false,prior=12.0',
            self.config.omni_vcf,
            f'--resource:dbsnp,known=true,training=false,truth=false,prior=2.0',
            self.config.dbsnp_vcf,
            '-an', 'DP', '-an', 'QD', '-an', 'FS', '-an', 'SOR',
            '-an', 'MQ', '-an', 'MQRankSum', '-an', 'ReadPosRankSum',
            '-mode', 'SNP',
            f'-O', output_recal,
            f'--tranches-file', output_tranches
        ]
        
        return self._run_command(cmd, "SNP variant recalibration")
    
    def variant_recalibration_indels(self, input_vcf: str, output_recal: str,
                                   output_tranches: str) -> bool:
        """Variant Quality Score Recalibration for INDELs"""
        
        cmd = [
            'gatk', 'VariantRecalibrator',
            f'-R', self.config.reference_genome,
            f'-V', input_vcf,
            f'--resource:mills,known=false,training=true,truth=true,prior=12.0',
            self.config.mills_vcf,
            f'--resource:dbsnp,known=true,training=false,truth=false,prior=2.0',
            self.config.dbsnp_vcf,
            '-an', 'DP', '-an', 'QD', '-an', 'FS', '-an', 'SOR',
            '-an', 'MQRankSum', '-an', 'ReadPosRankSum',
            '-mode', 'INDEL',
            f'-O', output_recal,
            f'--tranches-file', output_tranches,
            '--max-gaussians', '4'  # Fewer Gaussians for INDELs
        ]
        
        return self._run_command(cmd, "INDEL variant recalibration")
    
    def apply_vqsr(self, input_vcf: str, output_vcf: str, recal_file: str,
                   tranches_file: str, mode: str, sensitivity: float = 99.0) -> bool:
        """Apply Variant Quality Score Recalibration"""
        
        cmd = [
            'gatk', 'ApplyVQSR',
            f'-R', self.config.reference_genome,
            f'-V', input_vcf,
            f'--recal-file', recal_file,
            f'--tranches-file', tranches_file,
            f'-mode', mode,
            f'--truth-sensitivity-filter-level', str(sensitivity),
            f'-O', output_vcf
        ]
        
        return self._run_command(cmd, f"Applying VQSR ({mode})")
    
    def filter_variants(self, input_vcf: str, output_vcf: str,
                       filter_expressions: List[str]) -> bool:
        """Apply hard filters to variants"""
        
        cmd = [
            'gatk', 'VariantFiltration',
            f'-R', self.config.reference_genome,
            f'-V', input_vcf,
            f'-O', output_vcf
        ]
        
        # Add filter expressions
        for i, expression in enumerate(filter_expressions):
            filter_name = f"FILTER_{i+1}"
            cmd.extend(['--filter-expression', expression, '--filter-name', filter_name])
        
        return self._run_command(cmd, "Applying variant filters")
    
    def annotate_variants(self, input_vcf: str, output_vcf: str) -> bool:
        """Annotate variants with functional information"""
        
        # Use VEP for annotation
        cmd = [
            'vep',
            '--input_file', input_vcf,
            '--output_file', output_vcf,
            '--format', 'vcf',
            '--vcf',
            '--species', 'homo_sapiens',
            '--assembly', 'GRCh38',
            '--offline',
            '--cache',
            '--dir_cache', '/opt/vep/cache',
            '--fasta', self.config.reference_genome,
            '--everything',
            '--fork', str(self.config.threads)
        ]
        
        return self._run_command(cmd, "Annotating variants with VEP")
    
    def calculate_variant_stats(self, vcf_file: str) -> Dict:
        """Calculate variant statistics using bcftools"""
        
        cmd = ['bcftools', 'stats', vcf_file]
        
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            
            stats = {}
            for line in result.stdout.split('\n'):
                if line.startswith('SN'):
                    parts = line.split('\t')
                    if len(parts) >= 3:
                        key = parts[2].strip(':')
                        value = parts[3]
                        try:
                            # Try to convert to number
                            stats[key] = float(value) if '.' in value else int(value)
                        except ValueError:
                            stats[key] = value
            
            return stats
            
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Error calculating variant stats: {e.stderr}")
            return {}

class VariantCallPipeline:
    """Complete variant calling pipeline orchestrator"""
    
    def __init__(self, config: VariantCallConfig):
        self.gatk = GATKPipeline(config)
        self.config = config
        self.logger = logging.getLogger(__name__)
    
    def run_complete_pipeline(self, samples: List[Dict], output_dir: str) -> bool:
        """Run complete variant calling pipeline for multiple samples"""
        
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        aligned_dir = output_path / "aligned"
        processed_dir = output_path / "processed"
        variants_dir = output_path / "variants"
        
        for dir_path in [aligned_dir, processed_dir, variants_dir]:
            dir_path.mkdir(exist_ok=True)
        
        gvcf_files = []
        
        # Process each sample
        for sample in samples:
            sample_id = sample['sample_id']
            fastq_r1 = sample['fastq_r1']
            fastq_r2 = sample['fastq_r2']
            
            self.logger.info(f"Processing sample: {sample_id}")
            
            # File paths
            aligned_bam = aligned_dir / f"{sample_id}.aligned.bam"
            dedup_bam = processed_dir / f"{sample_id}.dedup.bam"
            recal_bam = processed_dir / f"{sample_id}.recal.bam"
            gvcf_file = variants_dir / f"{sample_id}.g.vcf.gz"
            
            # Step 1: Alignment
            if not self.gatk.align_reads(fastq_r1, fastq_r2, sample_id, str(aligned_bam)):
                self.logger.error(f"Alignment failed for sample: {sample_id}")
                continue
            
            # Step 2: Mark duplicates
            metrics_file = processed_dir / f"{sample_id}.dedup_metrics.txt"
            if not self.gatk.mark_duplicates(str(aligned_bam), str(dedup_bam), str(metrics_file)):
                self.logger.error(f"Duplicate marking failed for sample: {sample_id}")
                continue
            
            # Step 3: Base recalibration
            recal_table = processed_dir / f"{sample_id}.recal_data.table"
            if not self.gatk.base_recalibration(str(dedup_bam), str(recal_bam), str(recal_table)):
                self.logger.error(f"Base recalibration failed for sample: {sample_id}")
                continue
            
            # Step 4: Variant calling
            if not self.gatk.call_variants_haplotypecaller(str(recal_bam), str(gvcf_file)):
                self.logger.error(f"Variant calling failed for sample: {sample_id}")
                continue
            
            gvcf_files.append(str(gvcf_file))
            self.logger.info(f"Successfully processed sample: {sample_id}")
        
        # Joint genotyping
        if gvcf_files:
            joint_vcf = variants_dir / "cohort.vcf.gz"
            if not self.gatk.joint_genotyping(gvcf_files, str(joint_vcf)):
                self.logger.error("Joint genotyping failed")
                return False
            
            # Variant recalibration and filtering
            self._apply_variant_filtering(str(joint_vcf), str(variants_dir))
        
        return True
    
    def _apply_variant_filtering(self, input_vcf: str, output_dir: str):
        """Apply variant filtering and recalibration"""
        
        output_path = Path(output_dir)
        
        # SNP recalibration
        snp_recal = output_path / "snps.recal"
        snp_tranches = output_path / "snps.tranches"
        
        if self.gatk.variant_recalibration_snps(input_vcf, str(snp_recal), str(snp_tranches)):
            # Apply SNP VQSR
            snp_filtered_vcf = output_path / "cohort_snps_filtered.vcf.gz"
            self.gatk.apply_vqsr(input_vcf, str(snp_filtered_vcf), 
                               str(snp_recal), str(snp_tranches), "SNP")
            
            # INDEL recalibration
            indel_recal = output_path / "indels.recal"
            indel_tranches = output_path / "indels.tranches"
            
            if self.gatk.variant_recalibration_indels(str(snp_filtered_vcf), 
                                                    str(indel_recal), str(indel_tranches)):
                # Apply INDEL VQSR
                final_vcf = output_path / "cohort_filtered.vcf.gz"
                self.gatk.apply_vqsr(str(snp_filtered_vcf), str(final_vcf),
                                   str(indel_recal), str(indel_tranches), "INDEL")
                
                # Annotate variants
                annotated_vcf = output_path / "cohort_annotated.vcf.gz"
                self.gatk.annotate_variants(str(final_vcf), str(annotated_vcf))

if __name__ == "__main__":
    # Example usage
    config = VariantCallConfig(
        reference_genome="/data/reference/GRCh38.fa",
        dbsnp_vcf="/data/reference/dbsnp.vcf.gz",
        known_indels_vcf="/data/reference/known_indels.vcf.gz",
        hapmap_vcf="/data/reference/hapmap.vcf.gz",
        omni_vcf="/data/reference/omni.vcf.gz",
        mills_vcf="/data/reference/mills.vcf.gz"
    )
    
    pipeline = VariantCallPipeline(config)
    
    samples = [
        {
            'sample_id': 'SAMPLE001',
            'fastq_r1': '/data/fastq/SAMPLE001_R1.fastq.gz',
            'fastq_r2': '/data/fastq/SAMPLE001_R2.fastq.gz'
        }
    ]
    
    pipeline.run_complete_pipeline(samples, "/data/output")