"""
FASTQ File Processing Utilities
Handles FASTQ file validation, quality assessment, and preprocessing
"""

import gzip
import os
import logging
from typing import List, Dict, Tuple, Optional
from dataclasses import dataclass
from pathlib import Path
import subprocess
import json

@dataclass
class FastqQualityMetrics:
    """Data class for FASTQ quality metrics"""
    total_reads: int
    total_bases: int
    gc_content: float
    mean_quality: float
    q30_percentage: float
    adapter_content: float
    duplication_rate: float
    read_length_distribution: Dict[int, int]

class FastqProcessor:
    """FASTQ file processing and quality assessment"""
    
    def __init__(self, fastq_file: str):
        self.fastq_file = Path(fastq_file)
        self.logger = logging.getLogger(__name__)
        
    def validate_fastq_format(self) -> bool:
        """Validate FASTQ file format"""
        try:
            with self._open_file() as f:
                line_count = 0
                for line in f:
                    line_count += 1
                    if line_count > 1000:  # Check first 1000 lines
                        break
                    
                    # Check FASTQ format (4 lines per read)
                    if line_count % 4 == 1 and not line.startswith('@'):
                        return False
                    elif line_count % 4 == 3 and not line.startswith('+'):
                        return False
                        
                return line_count % 4 == 0
                
        except Exception as e:
            self.logger.error(f"Error validating FASTQ format: {e}")
            return False
    
    def _open_file(self):
        """Open FASTQ file (handles gzipped files)"""
        if self.fastq_file.suffix == '.gz':
            return gzip.open(self.fastq_file, 'rt')
        else:
            return open(self.fastq_file, 'r')
    
    def calculate_quality_metrics(self) -> FastqQualityMetrics:
        """Calculate comprehensive quality metrics for FASTQ file"""
        total_reads = 0
        total_bases = 0
        quality_scores = []
        gc_count = 0
        read_lengths = {}
        sequences = []
        
        try:
            with self._open_file() as f:
                while True:
                    # Read 4 lines (one FASTQ record)
                    header = f.readline().strip()
                    if not header:
                        break
                        
                    sequence = f.readline().strip()
                    plus = f.readline().strip()
                    quality = f.readline().strip()
                    
                    if not all([header, sequence, plus, quality]):
                        break
                    
                    total_reads += 1
                    total_bases += len(sequence)
                    
                    # GC content
                    gc_count += sequence.count('G') + sequence.count('C')
                    
                    # Read length distribution
                    read_len = len(sequence)
                    read_lengths[read_len] = read_lengths.get(read_len, 0) + 1
                    
                    # Quality scores
                    read_qualities = [ord(q) - 33 for q in quality]  # Phred+33
                    quality_scores.extend(read_qualities)
                    
                    # Store sequences for duplication analysis (sample)
                    if len(sequences) < 10000:
                        sequences.append(sequence)
            
            # Calculate metrics
            gc_content = (gc_count / total_bases) * 100 if total_bases > 0 else 0
            mean_quality = sum(quality_scores) / len(quality_scores) if quality_scores else 0
            q30_percentage = (sum(1 for q in quality_scores if q >= 30) / len(quality_scores)) * 100 if quality_scores else 0
            
            # Estimate adapter content (simplified)
            adapter_content = self._estimate_adapter_content(sequences)
            
            # Estimate duplication rate
            duplication_rate = self._estimate_duplication_rate(sequences)
            
            return FastqQualityMetrics(
                total_reads=total_reads,
                total_bases=total_bases,
                gc_content=gc_content,
                mean_quality=mean_quality,
                q30_percentage=q30_percentage,
                adapter_content=adapter_content,
                duplication_rate=duplication_rate,
                read_length_distribution=read_lengths
            )
            
        except Exception as e:
            self.logger.error(f"Error calculating quality metrics: {e}")
            raise
    
    def _estimate_adapter_content(self, sequences: List[str]) -> float:
        """Estimate adapter content in sequences"""
        # Common Illumina adapters
        adapters = [
            "AGATCGGAAGAGC",  # TruSeq Universal Adapter
            "CTGTCTCTTATACACATCT",  # Nextera Transposase Sequence
        ]
        
        adapter_count = 0
        for seq in sequences:
            for adapter in adapters:
                if adapter in seq:
                    adapter_count += 1
                    break
        
        return (adapter_count / len(sequences)) * 100 if sequences else 0
    
    def _estimate_duplication_rate(self, sequences: List[str]) -> float:
        """Estimate sequence duplication rate"""
        if not sequences:
            return 0
        
        unique_sequences = set(sequences)
        duplication_rate = (1 - len(unique_sequences) / len(sequences)) * 100
        return duplication_rate
    
    def run_fastqc(self, output_dir: str) -> Dict:
        """Run FastQC on the FASTQ file"""
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        cmd = [
            'fastqc',
            str(self.fastq_file),
            '-o', str(output_path),
            '--threads', '4',
            '--quiet'
        ]
        
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            
            # Parse FastQC results
            sample_name = self.fastq_file.stem.replace('.fastq', '')
            fastqc_data_file = output_path / f"{sample_name}_fastqc" / "fastqc_data.txt"
            
            if fastqc_data_file.exists():
                return self._parse_fastqc_results(fastqc_data_file)
            else:
                self.logger.warning(f"FastQC data file not found: {fastqc_data_file}")
                return {}
                
        except subprocess.CalledProcessError as e:
            self.logger.error(f"FastQC failed: {e.stderr}")
            raise
    
    def _parse_fastqc_results(self, fastqc_data_file: Path) -> Dict:
        """Parse FastQC results from data file"""
        results = {}
        current_module = None
        
        try:
            with open(fastqc_data_file, 'r') as f:
                for line in f:
                    line = line.strip()
                    
                    if line.startswith('>>'):
                        if line.startswith('>>END_MODULE'):
                            current_module = None
                        else:
                            current_module = line[2:].split('\t')[0]
                            results[current_module] = []
                    elif current_module and not line.startswith('#'):
                        results[current_module].append(line.split('\t'))
            
            return results
            
        except Exception as e:
            self.logger.error(f"Error parsing FastQC results: {e}")
            return {}
    
    def trim_adapters(self, output_file: str, adapter_file: Optional[str] = None) -> bool:
        """Trim adapters using Trimmomatic"""
        output_path = Path(output_file)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        cmd = [
            'trimmomatic', 'SE',
            str(self.fastq_file),
            str(output_path),
            'ILLUMINACLIP:TruSeq3-SE:2:30:10',
            'LEADING:3',
            'TRAILING:3',
            'SLIDINGWINDOW:4:15',
            'MINLEN:36'
        ]
        
        if adapter_file:
            cmd[4] = f'ILLUMINACLIP:{adapter_file}:2:30:10'
        
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            self.logger.info(f"Adapter trimming completed: {output_file}")
            return True
            
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Trimmomatic failed: {e.stderr}")
            return False
    
    def filter_by_quality(self, output_file: str, min_quality: int = 20) -> bool:
        """Filter reads by quality score"""
        output_path = Path(output_file)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        try:
            with self._open_file() as infile, open(output_path, 'w') as outfile:
                while True:
                    header = infile.readline()
                    if not header:
                        break
                        
                    sequence = infile.readline()
                    plus = infile.readline()
                    quality = infile.readline()
                    
                    # Calculate mean quality for this read
                    qualities = [ord(q) - 33 for q in quality.strip()]
                    mean_qual = sum(qualities) / len(qualities) if qualities else 0
                    
                    # Keep read if quality is above threshold
                    if mean_qual >= min_quality:
                        outfile.write(header)
                        outfile.write(sequence)
                        outfile.write(plus)
                        outfile.write(quality)
            
            self.logger.info(f"Quality filtering completed: {output_file}")
            return True
            
        except Exception as e:
            self.logger.error(f"Quality filtering failed: {e}")
            return False

class PairedEndProcessor:
    """Process paired-end FASTQ files"""
    
    def __init__(self, r1_file: str, r2_file: str):
        self.r1_file = Path(r1_file)
        self.r2_file = Path(r2_file)
        self.logger = logging.getLogger(__name__)
    
    def validate_pair_consistency(self) -> bool:
        """Validate that R1 and R2 files are consistent"""
        try:
            r1_processor = FastqProcessor(self.r1_file)
            r2_processor = FastqProcessor(self.r2_file)
            
            r1_metrics = r1_processor.calculate_quality_metrics()
            r2_metrics = r2_processor.calculate_quality_metrics()
            
            # Check if read counts match
            if r1_metrics.total_reads != r2_metrics.total_reads:
                self.logger.error("Read counts don't match between R1 and R2")
                return False
            
            return True
            
        except Exception as e:
            self.logger.error(f"Error validating pair consistency: {e}")
            return False
    
    def trim_paired_adapters(self, r1_output: str, r2_output: str, 
                           r1_unpaired: str, r2_unpaired: str) -> bool:
        """Trim adapters from paired-end reads using Trimmomatic"""
        cmd = [
            'trimmomatic', 'PE',
            str(self.r1_file), str(self.r2_file),
            r1_output, r1_unpaired,
            r2_output, r2_unpaired,
            'ILLUMINACLIP:TruSeq3-PE:2:30:10',
            'LEADING:3',
            'TRAILING:3',
            'SLIDINGWINDOW:4:15',
            'MINLEN:36'
        ]
        
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            self.logger.info("Paired-end adapter trimming completed")
            return True
            
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Paired-end trimming failed: {e.stderr}")
            return False

def process_fastq_batch(fastq_files: List[str], output_dir: str) -> Dict[str, FastqQualityMetrics]:
    """Process a batch of FASTQ files"""
    results = {}
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    for fastq_file in fastq_files:
        try:
            processor = FastqProcessor(fastq_file)
            
            # Validate format
            if not processor.validate_fastq_format():
                logging.warning(f"Invalid FASTQ format: {fastq_file}")
                continue
            
            # Calculate quality metrics
            metrics = processor.calculate_quality_metrics()
            results[fastq_file] = metrics
            
            # Run FastQC
            processor.run_fastqc(str(output_path / "fastqc"))
            
            logging.info(f"Processed: {fastq_file}")
            
        except Exception as e:
            logging.error(f"Error processing {fastq_file}: {e}")
    
    return results

if __name__ == "__main__":
    # Example usage
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: python fastq_processor.py <fastq_file>")
        sys.exit(1)
    
    fastq_file = sys.argv[1]
    processor = FastqProcessor(fastq_file)
    
    # Validate and process
    if processor.validate_fastq_format():
        metrics = processor.calculate_quality_metrics()
        print(f"Quality metrics for {fastq_file}:")
        print(f"Total reads: {metrics.total_reads}")
        print(f"Total bases: {metrics.total_bases}")
        print(f"GC content: {metrics.gc_content:.2f}%")
        print(f"Mean quality: {metrics.mean_quality:.2f}")
        print(f"Q30 percentage: {metrics.q30_percentage:.2f}%")
    else:
        print(f"Invalid FASTQ format: {fastq_file}")