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


