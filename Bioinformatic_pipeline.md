# Bioinformatic Pipeline

## Read-based analyses

### Trimmomatic

Paired-end reads were quality and adapter trimmed with Trimmomatic (v0.39, Java 11) using the following parameters:

| Parameter | Value | Description |
|---|---|---|
| `ILLUMINACLIP` | `nextera.fa:2:30:10:3:TRUE` | Adapter file, seed mismatches, palindrome threshold, simple clip threshold, minimum adapter length, keep both reads |
| `LEADING` | `3` | Trim bases below this quality from the start of the read |
| `TRAILING` | `3` | Trim bases below this quality from the end of the read |
| `SLIDINGWINDOW` | `4:15` | Window size and required mean quality |
| `MINLEN` | `36` | Discard reads shorter than this length |

```bash
adapters="nextera.fa"
leading=3
trailing=3
slidingwindow="4:15"
minlen=36

trimmomatic PE \
    -threads "${threads}" \
    "${read1}" "${read2}" \
    "${sample_id}.1P.fastq.gz" "${sample_id}.1U.fastq.gz" \
    "${sample_id}.2P.fastq.gz" "${sample_id}.2U.fastq.gz" \
    ILLUMINACLIP:"${adapters}":2:30:10:3:TRUE \
    LEADING:"${leading}" \
    TRAILING:"${trailing}" \
    SLIDINGWINDOW:"${slidingwindow}" \
    MINLEN:"${minlen}" \
    2> "${sample_id}.trimmomatic.stats.log"
```
Only paired end reads for which both mates passed quality control were included in downstream analyses.

## Taxonomic Classification

### Initial classification (core_nt)

Quality-filtered reads (`${sample_id}.{1,2}P.fastq.gz`) were classified in paired-end mode (`--paired`) with Kraken2 (v2.1.4) and a confidence threshold of 0.05 (`--confidence 0.05`). The prebuilt `core_nt` index (NCBI Core Nucleotide database, built 10/15/2025) was downloaded from [Ben Langmead's index collection](https://benlangmead.github.io/aws-indexes/k2).

```bash
confidence_level=0.05
kraken2_db="$db_path/core_nt/"

kraken2 --db "${kraken2_db}" \
    --paired "${read1}" "${read2}" \
    --confidence "${confidence_level}" \
    --output "${output_dir}/${sample_id}.kraken.result" \
    --threads "${threads}"
```

### Report generation

Reports were generated with `make_kreport.py` from [KrakenTools](https://github.com/jenniferlu717/KrakenTools).

```bash
results_suffix="kraken.result"
reports_suffix="kraken.report"
kraken_taxonomy_file="$db_path/core_nt/ktaxonomy.tsv"

python KrakenTools/make_kreport.py \
    -i "${kraken_results_dir}/${sample_id}.${results_suffix}" \
    -t "${kraken_taxonomy_file}" \
    -o "${kraken_reports_dir}/${sample_id}.${reports_suffix}"
```

Per-sample reports were combined into a wide-format count matrix.

```bash
python kraken2_long_to_wide.py \
    -i "${kraken_reports}"/*.kraken.report \
    -o "kraken_analytic_matrix.conf_${confidence_level}.csv"
```

### Read extraction

Reads assigned to Bacteria (TaxID 2) or Archaea (TaxID 2157), or left unclassified (TaxID 0), were extracted from the `core_nt` results with KrakenTools' `extract_kraken_reads.py`. `--include-children` retained all reads classified within these taxa, and `--include-parents` retained reads classified only as `root` or `cellular organisms`.

```bash
taxid="0 2 2157"  # 0 = unclassified, 2 = Bacteria, 2157 = Archaea
results_suffix="kraken.result"
reports_suffix="kraken.report"

python KrakenTools/extract_kraken_reads.py \
    -k "${kraken_results_dir}/${sample_id}.${results_suffix}" \
    -r "${kraken_reports_dir}/${sample_id}.${reports_suffix}" \
    -s1 "${trimmed_reads_dir}/${sample_id}.1P.fastq.gz" \
    -s2 "${trimmed_reads_dir}/${sample_id}.2P.fastq.gz" \
    -t ${taxid} \
    --include-children \
    --include-parents \
    --fastq-output \
    --max 300000000 \
    -o "${extracted_reads_dir}/${sample_id}_bac_arc_unclassified_1.fastq" \
    -o2 "${extracted_reads_dir}/${sample_id}_bac_arc_unclassified_2.fastq"
```

The extracted reads were compressed with `pigz`.

```bash
pigz -p "${threads}" *.fastq
```

### Reclassification (GTDB)

Extracted reads (`${sample_id}_bac_arc_unclassified_{1,2}.fastq.gz`) were reclassified in paired-end mode with a prebuilt Kraken2 index of bacterial and archaeal genomes from the Genome Taxonomy Database (GTDB release 232, index built **TODO: date**), using the same confidence threshold (0.05).

```bash
kraken2_db="$db_path/gtdb_R232/"
confidence_level=0.05

kraken2 --db "${kraken2_db}" \
    --paired "${read1}" "${read2}" \
    --confidence "${confidence_level}" \
    --output "${output_dir}/${sample_id}.kraken.result" \
    --report "${report_dir}/${sample_id}.kraken.report" \
    --threads "${threads}"
```

Reports were then regenerated with `make_kreport.py` from [KrakenTools](https://github.com/jenniferlu717/KrakenTools).

```bash
results_suffix="kraken.result"
reports_suffix="kraken.report"
kraken_taxonomy_file="$db_path/gtdb_R232/ktaxonomy.tsv"

python KrakenTools/make_kreport.py \
    -i "${kraken_results_dir}/${sample_id}.${results_suffix}" \
    -t "${kraken_taxonomy_file}" \
    -o "${kraken_reports_dir}/${sample_id}.${reports_suffix}"
```

Per-sample reports were combined into a wide-format count matrix.

```bash
python parallel_kraken_long_to_wide_gtdb.py \
    -i "${kraken_reports}"/*.kraken.report \
    -o "kraken_analytic_matrix_GTDB.conf_${confidence_level}.csv"
```


## Assembly-based analyses
### Assembly

Merged (`-r`) and unmerged (`--12`) reads from each sample were assembled together with MEGAHIT (v1.2.9).

```bash
megahit --presets meta-sensitive \
    -t "${threads}" \
    --12 "${read12}" \
    -r "${read3}" \
    -o "${sample_id}"
```

### Indexing and alignment

Contigs were indexed and reads aligned to them with BWA-MEM (v0.7.17), with unmerged reads in paired-end mode (`-p`) and merged reads in single-end mode.

```bash
sample_index="${index_dir}/${sample_id}/${sample_id}" # path + filename prefix for the index
mkdir -p "${index_dir}/${sample_id}" 
bwa index -p "${sample_index}" "${assembly}_file" # index the contigs, saved under that prefix

bwa mem -p -t "${threads}" "${sample_index}" "${read12}" > "${sam_dir}/${sample_id}.sam"
bwa mem -t "${threads}" "${sample_index}" "${read3}" > "${sam_dir}/${sample_id}_merged.sam"
```

### BAM processing

Alignments were converted to BAM, sorted, merged per sample and indexed with SAMtools (v1.18).

```bash
# Convert SAM to BAM
samtools view -@ "${threads}" -Sb -o "${bam_dir}/${sample_id}.bam" "${sam_dir}/${sample_id}.sam"
samtools view -@ "${threads}" -Sb -o "${bam_dir}/${sample_id}_merged.bam" "${sam_dir}/${sample_id}_merged.sam"

# Sort
samtools sort -@ "${threads}" -O bam -o "${sorted_dir}/${sample_id}_sorted.bam" "${bam_dir}/${sample_id}.bam"
samtools sort -@ "${threads}" -O bam -o "${sorted_dir}/${sample_id}_merged_sorted.bam" "${bam_dir}/${sample_id}_merged.bam"

# Merge and index
samtools merge -@ "${threads}" -o "${final_bam_dir}/${sample_id}.bam" \
    "${sorted_dir}/${sample_id}_sorted.bam" \
    "${sorted_dir}/${sample_id}_merged_sorted.bam"
samtools index "${final_bam_dir}/${sample_id}.bam"
```
