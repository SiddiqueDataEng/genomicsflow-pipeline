"""
GenomicsFlow Pipeline - Main Data Ingestion DAG
Handles FASTQ file processing, quality control, and initial data preparation
"""

from datetime import datetime, timedelta
from airflow import DAG
from airflow.operators.python import PythonOperator
from airflow.operators.bash import BashOperator
from airflow.providers.postgres.operators.postgres import PostgresOperator
from airflow.providers.postgres.hooks.postgres import PostgresHook
from airflow.models import Variable
import os
import logging

# DAG Configuration
default_args = {
    'owner': 'genomics-team',
    'depends_on_past': False,
    'start_date': datetime(2024, 1, 1),
    'email_on_failure': True,
    'email_on_retry': False,
    'retries': 2,
    'retry_delay': timedelta(minutes=5),
    'max_active_runs': 3
}

dag = DAG(
    'genomics_data_ingestion',
    default_args=default_args,
    description='Genomics data ingestion and quality control pipeline',
    schedule_interval='@daily',
    catchup=False,
    tags=['genomics', 'bioinformatics', 'quality-control']
)

def check_fastq_files(**context):
    """Check for new FASTQ files in the input directory"""
    import glob
    
    input_dir = Variable.get("GENOMICS_INPUT_DIR", "/data/genomics/input")
    fastq_files = glob.glob(f"{input_dir}/**/*.fastq.gz", recursive=True)
    
    logging.info(f"Found {len(fastq_files)} FASTQ files")
    
    # Store file list in XCom for downstream tasks
    return fastq_files

def validate_fastq_format(**context):
    """Validate FASTQ file format and integrity"""
    fastq_files = context['task_instance'].xcom_pull(task_ids='check_fastq_files')
    
    validated_files = []
    for file_path in fastq_files:
        try:
            # Basic FASTQ validation
            with open(file_path, 'rt') as f:
                lines = f.readlines()[:100]  # Check first 100 lines
                
            # Check FASTQ format (4 lines per read)
            if len(lines) % 4 == 0:
                validated_files.append(file_path)
                logging.info(f"Validated: {file_path}")
            else:
                logging.warning(f"Invalid FASTQ format: {file_path}")
                
        except Exception as e:
            logging.error(f"Error validating {file_path}: {str(e)}")
    
    return validated_files

def extract_sample_metadata(**context):
    """Extract sample metadata from FASTQ file names and headers"""
    validated_files = context['task_instance'].xcom_pull(task_ids='validate_fastq_format')
    
    samples = []
    for file_path in validated_files:
        filename = os.path.basename(file_path)
        
        # Extract sample ID from filename (assuming standard naming)
        sample_id = filename.split('_')[0]
        
        sample_info = {
            'sample_id': sample_id,
            'file_path': file_path,
            'file_size': os.path.getsize(file_path),
            'sequencing_platform': 'illumina',  # Default
            'read_type': 'paired' if '_R1_' in filename or '_R2_' in filename else 'single'
        }
        
        samples.append(sample_info)
        logging.info(f"Extracted metadata for sample: {sample_id}")
    
    return samples

def store_sample_metadata(**context):
    """Store sample metadata in PostgreSQL database"""
    samples = context['task_instance'].xcom_pull(task_ids='extract_sample_metadata')
    
    postgres_hook = PostgresHook(postgres_conn_id='genomics_postgres')
    
    for sample in samples:
        insert_sql = """
        INSERT INTO samples (sample_id, file_path, file_size, sequencing_platform, read_type, created_at)
        VALUES (%(sample_id)s, %(file_path)s, %(file_size)s, %(sequencing_platform)s, %(read_type)s, NOW())
        ON CONFLICT (sample_id) DO UPDATE SET
            file_path = EXCLUDED.file_path,
            file_size = EXCLUDED.file_size,
            updated_at = NOW()
        """
        
        postgres_hook.run(insert_sql, parameters=sample)
        logging.info(f"Stored metadata for sample: {sample['sample_id']}")

# Task Definitions
check_files_task = PythonOperator(
    task_id='check_fastq_files',
    python_callable=check_fastq_files,
    dag=dag
)

validate_format_task = PythonOperator(
    task_id='validate_fastq_format',
    python_callable=validate_fastq_format,
    dag=dag
)

extract_metadata_task = PythonOperator(
    task_id='extract_sample_metadata',
    python_callable=extract_sample_metadata,
    dag=dag
)

# Create database tables if they don't exist
create_tables_task = PostgresOperator(
    task_id='create_database_tables',
    postgres_conn_id='genomics_postgres',
    sql="""
    CREATE TABLE IF NOT EXISTS samples (
        id SERIAL PRIMARY KEY,
        sample_id VARCHAR(100) UNIQUE NOT NULL,
        file_path TEXT NOT NULL,
        file_size BIGINT,
        sequencing_platform VARCHAR(50),
        read_type VARCHAR(20),
        quality_score FLOAT,
        processing_status VARCHAR(50) DEFAULT 'pending',
        created_at TIMESTAMP DEFAULT NOW(),
        updated_at TIMESTAMP DEFAULT NOW()
    );
    
    CREATE TABLE IF NOT EXISTS quality_metrics (
        id SERIAL PRIMARY KEY,
        sample_id VARCHAR(100) REFERENCES samples(sample_id),
        total_reads BIGINT,
        total_bases BIGINT,
        gc_content FLOAT,
        mean_quality FLOAT,
        q30_percentage FLOAT,
        adapter_content FLOAT,
        duplication_rate FLOAT,
        created_at TIMESTAMP DEFAULT NOW()
    );
    
    CREATE TABLE IF NOT EXISTS processing_log (
        id SERIAL PRIMARY KEY,
        sample_id VARCHAR(100) REFERENCES samples(sample_id),
        step_name VARCHAR(100),
        status VARCHAR(20),
        start_time TIMESTAMP,
        end_time TIMESTAMP,
        error_message TEXT,
        created_at TIMESTAMP DEFAULT NOW()
    );
    """,
    dag=dag
)

store_metadata_task = PythonOperator(
    task_id='store_sample_metadata',
    python_callable=store_sample_metadata,
    dag=dag
)

# FastQC Quality Control
fastqc_task = BashOperator(
    task_id='run_fastqc',
    bash_command="""
    # Run FastQC on all FASTQ files
    INPUT_DIR="{{ var.value.GENOMICS_INPUT_DIR }}"
    OUTPUT_DIR="{{ var.value.GENOMICS_QC_DIR }}/fastqc"
    
    mkdir -p $OUTPUT_DIR
    
    find $INPUT_DIR -name "*.fastq.gz" | while read file; do
        echo "Running FastQC on: $file"
        fastqc "$file" -o "$OUTPUT_DIR" --threads 4
    done
    
    echo "FastQC analysis completed"
    """,
    dag=dag
)

# MultiQC Report Generation
multiqc_task = BashOperator(
    task_id='generate_multiqc_report',
    bash_command="""
    # Generate MultiQC report
    QC_DIR="{{ var.value.GENOMICS_QC_DIR }}"
    
    cd $QC_DIR
    multiqc . --filename genomics_qc_report --title "Genomics Pipeline QC Report"
    
    echo "MultiQC report generated"
    """,
    dag=dag
)

# Copy files to HDFS for big data processing
hdfs_upload_task = BashOperator(
    task_id='upload_to_hdfs',
    bash_command="""
    # Upload FASTQ files to HDFS
    INPUT_DIR="{{ var.value.GENOMICS_INPUT_DIR }}"
    HDFS_DIR="/genomics/raw_data/$(date +%Y%m%d)"
    
    # Create HDFS directory
    hdfs dfs -mkdir -p $HDFS_DIR
    
    # Upload files
    find $INPUT_DIR -name "*.fastq.gz" | while read file; do
        echo "Uploading to HDFS: $file"
        hdfs dfs -put "$file" "$HDFS_DIR/"
    done
    
    echo "Files uploaded to HDFS: $HDFS_DIR"
    """,
    dag=dag
)

# Task Dependencies
create_tables_task >> check_files_task
check_files_task >> validate_format_task
validate_format_task >> extract_metadata_task
extract_metadata_task >> store_metadata_task
store_metadata_task >> [fastqc_task, hdfs_upload_task]
fastqc_task >> multiqc_task