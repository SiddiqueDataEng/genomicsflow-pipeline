"""
GenomicsFlow Pipeline - Variant Calling DAG
GATK-based variant calling pipeline for SNP and INDEL detection
"""

from datetime import datetime, timedelta
from airflow import DAG
from airflow.operators.python import PythonOperator
from airflow.operators.bash import BashOperator
from airflow.providers.postgres.hooks.postgres import PostgresHook
from airflow.models import Variable
import logging

default_args = {
    'owner': 'genomics-team',
    'depends_on_past': False,
    'start_date': datetime(2024, 1, 1),
    'email_on_failure': True,
    'retries': 1,
    'retry_delay': timedelta(minutes=10),
    'max_active_runs': 2
}

dag = DAG(
    'variant_calling_pipeline',
    default_args=default_args,
    description='GATK variant calling pipeline for genomics data',
    schedule_interval=None,  # Triggered by upstream DAG
    catchup=False,
    tags=['genomics', 'variant-calling', 'gatk']
)

def get_processed_samples(**context):
    """Get samples ready for variant calling"""
    postgres_hook = PostgresHook(postgres_conn_id='genomics_postgres')
    
    query = """
    SELECT sample_id, file_path 
    FROM samples 
    WHERE processing_status = 'quality_passed'
    AND sample_id NOT IN (
        SELECT DISTINCT sample_id 
        FROM processing_log 
        WHERE step_name = 'variant_calling' 
        AND status = 'completed'
    )
    """
    
    samples = postgres_hook.get_records(query)
    logging.info(f"Found {len(samples)} samples ready for variant calling")
    
    return [{'sample_id': s[0], 'file_path': s[1]} for s in samples]

def log_processing_step(sample_id, step_name, status, error_message=None):
    """Log processing step to database"""
    postgres_hook = PostgresHook(postgres_conn_id='genomics_postgres')
    
    if status == 'started':
        sql = """
        INSERT INTO processing_log (sample_id, step_name, status, start_time)
        VALUES (%s, %s, %s, NOW())
        """
        postgres_hook.run(sql, parameters=(sample_id, step_name, status))
    else:
        sql = """
        UPDATE processing_log 
        SET status = %s, end_time = NOW(), error_message = %s
        WHERE sample_id = %s AND step_name = %s AND end_time IS NULL
        """
        postgres_hook.run(sql, parameters=(status, error_message, sample_id, step_name))

# BWA Alignment Task
bwa_alignment_task = BashOperator(
    task_id='bwa_alignment',
    bash_command="""
    # BWA-MEM alignment for all samples
    REFERENCE="{{ var.value.REFERENCE_GENOME }}"
    INPUT_DIR="{{ var.value.GENOMICS_INPUT_DIR }}"
    OUTPUT_DIR="{{ var.value.GENOMICS_ALIGNED_DIR }}"
    
    mkdir -p $OUTPUT_DIR
    
    # Process each sample
    find $INPUT_DIR -name "*_R1_*.fastq.gz" | while read r1_file; do
        # Extract sample ID
        sample_id=$(basename "$r1_file" | cut -d'_' -f1)
        r2_file="${r1_file/_R1_/_R2_}"
        
        echo "Aligning sample: $sample_id"
        
        # BWA-MEM alignment
        bwa mem -t 8 -M -R "@RG\tID:${sample_id}\tSM:${sample_id}\tPL:ILLUMINA" \
            "$REFERENCE" "$r1_file" "$r2_file" | \
        samtools view -Sb - | \
        samtools sort -@ 4 -o "$OUTPUT_DIR/${sample_id}.sorted.bam"
        
        # Index BAM file
        samtools index "$OUTPUT_DIR/${sample_id}.sorted.bam"
        
        echo "Alignment completed for: $sample_id"
    done
    """,
    dag=dag
)

# Mark Duplicates with Picard
mark_duplicates_task = BashOperator(
    task_id='mark_duplicates',
    bash_command="""
    # Mark duplicates using Picard
    ALIGNED_DIR="{{ var.value.GENOMICS_ALIGNED_DIR }}"
    OUTPUT_DIR="{{ var.value.GENOMICS_PROCESSED_DIR }}"
    
    mkdir -p $OUTPUT_DIR
    
    find $ALIGNED_DIR -name "*.sorted.bam" | while read bam_file; do
        sample_id=$(basename "$bam_file" .sorted.bam)
        
        echo "Marking duplicates for: $sample_id"
        
        java -Xmx8g -jar $PICARD_JAR MarkDuplicates \
            INPUT="$bam_file" \
            OUTPUT="$OUTPUT_DIR/${sample_id}.dedup.bam" \
            METRICS_FILE="$OUTPUT_DIR/${sample_id}.dedup_metrics.txt" \
            CREATE_INDEX=true \
            VALIDATION_STRINGENCY=SILENT
        
        echo "Duplicate marking completed for: $sample_id"
    done
    """,
    dag=dag
)

# Base Quality Score Recalibration (BQSR)
bqsr_task = BashOperator(
    task_id='base_quality_recalibration',
    bash_command="""
    # GATK Base Quality Score Recalibration
    REFERENCE="{{ var.value.REFERENCE_GENOME }}"
    KNOWN_SITES="{{ var.value.DBSNP_VCF }}"
    PROCESSED_DIR="{{ var.value.GENOMICS_PROCESSED_DIR }}"
    
    find $PROCESSED_DIR -name "*.dedup.bam" | while read bam_file; do
        sample_id=$(basename "$bam_file" .dedup.bam)
        
        echo "Running BQSR for: $sample_id"
        
        # Generate recalibration table
        gatk BaseRecalibrator \
            -I "$bam_file" \
            -R "$REFERENCE" \
            --known-sites "$KNOWN_SITES" \
            -O "$PROCESSED_DIR/${sample_id}.recal_data.table"
        
        # Apply recalibration
        gatk ApplyBQSR \
            -I "$bam_file" \
            -R "$REFERENCE" \
            --bqsr-recal-file "$PROCESSED_DIR/${sample_id}.recal_data.table" \
            -O "$PROCESSED_DIR/${sample_id}.recal.bam"
        
        echo "BQSR completed for: $sample_id"
    done
    """,
    dag=dag
)

# GATK HaplotypeCaller for variant calling
haplotype_caller_task = BashOperator(
    task_id='haplotype_caller',
    bash_command="""
    # GATK HaplotypeCaller for variant calling
    REFERENCE="{{ var.value.REFERENCE_GENOME }}"
    PROCESSED_DIR="{{ var.value.GENOMICS_PROCESSED_DIR }}"
    VARIANTS_DIR="{{ var.value.GENOMICS_VARIANTS_DIR }}"
    
    mkdir -p $VARIANTS_DIR
    
    find $PROCESSED_DIR -name "*.recal.bam" | while read bam_file; do
        sample_id=$(basename "$bam_file" .recal.bam)
        
        echo "Calling variants for: $sample_id"
        
        # Call variants using HaplotypeCaller
        gatk HaplotypeCaller \
            -I "$bam_file" \
            -R "$REFERENCE" \
            -O "$VARIANTS_DIR/${sample_id}.g.vcf.gz" \
            -ERC GVCF \
            --native-pair-hmm-threads 4
        
        echo "Variant calling completed for: $sample_id"
    done
    """,
    dag=dag
)

# Joint Genotyping
joint_genotyping_task = BashOperator(
    task_id='joint_genotyping',
    bash_command="""
    # GATK GenotypeGVCFs for joint genotyping
    REFERENCE="{{ var.value.REFERENCE_GENOME }}"
    VARIANTS_DIR="{{ var.value.GENOMICS_VARIANTS_DIR }}"
    
    # Create GenomicsDB workspace
    gatk GenomicsDBImport \
        --genomicsdb-workspace-path "$VARIANTS_DIR/genomicsdb" \
        --batch-size 50 \
        -L chr1 -L chr2 -L chr3 -L chr4 -L chr5 -L chr6 \
        -L chr7 -L chr8 -L chr9 -L chr10 -L chr11 -L chr12 \
        -L chr13 -L chr14 -L chr15 -L chr16 -L chr17 -L chr18 \
        -L chr19 -L chr20 -L chr21 -L chr22 -L chrX -L chrY \
        $(find $VARIANTS_DIR -name "*.g.vcf.gz" | sed 's/^/-V /')
    
    # Joint genotyping
    gatk GenotypeGVCFs \
        -R "$REFERENCE" \
        -V "gendb://$VARIANTS_DIR/genomicsdb" \
        -O "$VARIANTS_DIR/cohort.vcf.gz"
    
    echo "Joint genotyping completed"
    """,
    dag=dag
)

# Variant Quality Score Recalibration (VQSR)
vqsr_task = BashOperator(
    task_id='variant_quality_recalibration',
    bash_command="""
    # GATK VQSR for variant filtering
    REFERENCE="{{ var.value.REFERENCE_GENOME }}"
    VARIANTS_DIR="{{ var.value.GENOMICS_VARIANTS_DIR }}"
    HAPMAP="{{ var.value.HAPMAP_VCF }}"
    OMNI="{{ var.value.OMNI_VCF }}"
    DBSNP="{{ var.value.DBSNP_VCF }}"
    
    # VQSR for SNPs
    gatk VariantRecalibrator \
        -R "$REFERENCE" \
        -V "$VARIANTS_DIR/cohort.vcf.gz" \
        --resource:hapmap,known=false,training=true,truth=true,prior=15.0 "$HAPMAP" \
        --resource:omni,known=false,training=true,truth=false,prior=12.0 "$OMNI" \
        --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "$DBSNP" \
        -an DP -an QD -an FS -an SOR -an MQ -an MQRankSum -an ReadPosRankSum \
        -mode SNP \
        -O "$VARIANTS_DIR/cohort_snps.recal" \
        --tranches-file "$VARIANTS_DIR/cohort_snps.tranches"
    
    # Apply VQSR for SNPs
    gatk ApplyVQSR \
        -R "$REFERENCE" \
        -V "$VARIANTS_DIR/cohort.vcf.gz" \
        --recal-file "$VARIANTS_DIR/cohort_snps.recal" \
        --tranches-file "$VARIANTS_DIR/cohort_snps.tranches" \
        -mode SNP \
        --truth-sensitivity-filter-level 99.0 \
        -O "$VARIANTS_DIR/cohort_snps_filtered.vcf.gz"
    
    echo "VQSR completed"
    """,
    dag=dag
)

def update_variant_stats(**context):
    """Update variant calling statistics in database"""
    import subprocess
    
    variants_dir = Variable.get("GENOMICS_VARIANTS_DIR")
    vcf_file = f"{variants_dir}/cohort_snps_filtered.vcf.gz"
    
    # Count variants using bcftools
    result = subprocess.run(['bcftools', 'stats', vcf_file], 
                          capture_output=True, text=True)
    
    # Parse statistics
    stats = {}
    for line in result.stdout.split('\n'):
        if line.startswith('SN'):
            parts = line.split('\t')
            if len(parts) >= 3:
                key = parts[2].strip(':')
                value = parts[3]
                stats[key] = value
    
    # Store in database
    postgres_hook = PostgresHook(postgres_conn_id='genomics_postgres')
    
    insert_sql = """
    INSERT INTO variant_stats (
        total_variants, snps, indels, multiallelic_sites,
        transition_transversion_ratio, created_at
    ) VALUES (%s, %s, %s, %s, %s, NOW())
    """
    
    postgres_hook.run(insert_sql, parameters=(
        stats.get('number of records', 0),
        stats.get('number of SNPs', 0),
        stats.get('number of indels', 0),
        stats.get('number of multiallelic sites', 0),
        stats.get('Ts/Tv', 0.0)
    ))
    
    logging.info("Variant statistics updated in database")

update_stats_task = PythonOperator(
    task_id='update_variant_statistics',
    python_callable=update_variant_stats,
    dag=dag
)

# Task Dependencies
bwa_alignment_task >> mark_duplicates_task
mark_duplicates_task >> bqsr_task
bqsr_task >> haplotype_caller_task
haplotype_caller_task >> joint_genotyping_task
joint_genotyping_task >> vqsr_task
vqsr_task >> update_stats_task