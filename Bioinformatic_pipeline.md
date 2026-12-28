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
kraken2_db="${db_path}/core_nt/"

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
kraken2_db="${db_path}/gtdb_R232/"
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


## Recovery of Metagenome-Assembled Genomes (MAGs)

### Read merging

Quality-filtered reads were merged with FLASH (v2.2.0) using a maximum overlap of 150 bp. Unmerged reads were kept in an interleaved file.

```bash
flash \
    "${trimmed_reads_dir}/${sample_id}.1P.fastq.gz" \
    "${trimmed_reads_dir}/${sample_id}.2P.fastq.gz" \
    -M 150 \
    -d "${output_dir}" \
    -o "${sample_id}" \
    --compress-prog=pigz \
    --suffix=gz \
    --compress-prog-args='-p 8' \
    --interleaved-output
```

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

Contigs were indexed and reads aligned to them using BWA-MEM (v0.7.17), with unmerged reads in paired-end mode (`-p`) and merged reads in single-end mode.

```bash
sample_index="${index_dir}/${sample_id}/${sample_id}" # path + filename prefix for the index
mkdir -p "${index_dir}/${sample_id}" 
bwa index -p "${sample_index}" "${assembly_file}" # index the contigs, saved under that prefix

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

### Contig coverage

Contig coverage was calculated from the final BAM files.

```bash
jgi_summarize_bam_contig_depths \
    --outputDepth "${depths_dir}/${sample_id}_depth.txt" \
    "${final_bam_dir}/${sample_id}.bam"
```

### Binning with MetaBAT2

Contigs were binned with MetaBAT2 (v2.17).

```bash
metabat2 -t "${threads}" \
    -i "${assembly_file}" \
    -a "${depths_dir}/${sample_id}_depth.txt" \
    -o "${metabat_dir}/${sample_id}/${sample_id}_bin"
```

### Binning with CONCOCT

Contigs were cut into 10 kb fragments, coverage was calculated per fragment, and fragments were clustered with CONCOCT (v1.1.0). Clustering was then merged back to the original contigs.

```bash
sample_dir="${concoct_dir}/${sample_id}"
mkdir -p "${sample_dir}/fasta_bins"

cut_up_fasta.py "${assembly_file}" -c 10000 -o 0 --merge_last \
    -b "${sample_dir}/${sample_id}_contigs_10k.bed" \
    > "${sample_dir}/${sample_id}_contigs_10k.fa"

concoct_coverage_table.py "${sample_dir}/${sample_id}_contigs_10k.bed" \
    "${final_bam_dir}/${sample_id}.bam" \
    > "${sample_dir}/${sample_id}_coverage.tsv"

concoct \
    --composition_file "${sample_dir}/${sample_id}_contigs_10k.fa" \
    --coverage_file "${sample_dir}/${sample_id}_coverage.tsv" \
    -b "${sample_dir}/" \
    -t "${threads}"

merge_cutup_clustering.py "${sample_dir}/clustering_gt1000.csv" \
    > "${sample_dir}/clustering_merged.csv"

extract_fasta_bins.py "${assembly_file}" "${sample_dir}/clustering_merged.csv" \
    --output_path "${sample_dir}/fasta_bins"
```

### Binning with MaxBin2

Contigs were binned with MaxBin2 (v2.2.7) using the 40 universal marker gene set (Bacteria and Archaea)

```bash
run_MaxBin.pl \
    -contig "${assembly_file}" \
    -abund "${depths_dir}/${sample_id}_depth.txt" \
    -thread "${threads}" \
    -min_contig_length 1500 \
    -markerset 40 \
    -out "${maxbin_dir}/${sample_id}_bin"
```

Bin FASTA files were then organized into one directory per sample.

### Bin refinement

Bins were refined with the MetaWRAP (v1.4) `bin_refinement` module (≥90% completion, ≤5% contamination).

```bash
metawrap bin_refinement \
    -o "Refined_bins/${sample_id}" \
    -t "${threads}" \
    -A "${METABAT2_BINS}/${sample_id}/" \
    -B "${MAXBIN2_BINS}/${sample_id}/" \
    -C "${CONCOCT_BINS}/${sample_id}/fasta_bins" \
    -c 90 \
    -x 5
```

### Taxonomic classification of MAGs

Refined bins were classified with GTDB-Tk (v2.7.2, release 232). The batch file was tab-separated, with the absolute path to each refined bin in the first column and the bin ID in the second.

```bash
export GTDBTK_DATA_PATH="${db_dir}/GTDB_TK/release232"

gtdbtk classify_wf \
    --batchfile "${GTDB_bins_batchfile}" \
    --out_dir "${GTDB_232_classifications_dir}" \
    --cpus "${threads}"
```

### Phylogenetic tree

MAGs classified as *Nitrosopumilus* were re-run through GTDB-Tk `classify_wf` with `--place_species`, together with NCBI reference genomes, including some of the most abundant genomes identified in the read-based analyses. The batch file was tab-separated, with the absolute path to each bin/genome FASTA file in the first column and the bin/genome ID in the second. The resulting ar53 alignment was used to infer a maximum likelihood tree with IQ-TREE (v2.3.6), using ModelFinder Plus, 1,000 ultrafast bootstrap replicates and 1,000 SH-aLRT replicates. The tree was midpoint rooted and annotated in TreeViewer (v2.2.0).

```bash
gtdbtk classify_wf \
    --batchfile "${batchfile_Nitrosopumilus_and_reference}" \
    --out_dir "${Nitrosopumilus_MAGs_and_reference_classified}" \
    --place_species \
    --cpus "${threads}"

gunzip "${Nitrosopumilus_MAGs_and_reference_classified}/align/gtdbtk.ar53.user_msa.fasta.gz"
mkdir -p results_GTDB_232_MFP

iqtree2 \
    -s "${Nitrosopumilus_MAGs_and_reference_classified}/align/gtdbtk.ar53.user_msa.fasta" \
    -m MFP -bb 1000 -alrt 1000 \
    -nt "${threads}" \
    -pre results_GTDB_232_MFP/Nitrosopumilus_GTDB232_marker_genes
```

### Genome annotation

MAGs were annotated with Bakta (v1.12.0, database 2025-02-24). 

```bash
bakta --db "${bakta_DB}" \
    --prefix "${bin_id}" \
    --genus "${genusID}" \
    --threads "${threads}" \
    --output "annotations/${bin_id}" \
    "${bin_fasta_path}"
```

### Functional annotation

Predicted proteins (`bin_id.faa`) were annotated with eggNOG-mapper (eggNOG v5.0.2 database) using DIAMOND, with the taxonomic scope set to Archaea (2157). A presence/absence matrix was then built across MAGs.

```bash
taxa="Nitrosopumilus"

emapper.py \
    -i "${protein_file_MAGs}" \
    -o "${sample_id}_${taxa}" \
    --itype proteins \
    --cpu "${threads}" \
    -m diamond \
    --evalue 1e-5 \
    --target_orthologs all \
    --data_dir "${DB_dir}" \
    --output_dir "${output_dir}" \
    --tax_scope 2157

python make_presence_abscence_matrix.py \
    "${output_dir}" \
    eggnog_annotations_bin_matrix.csv
```
