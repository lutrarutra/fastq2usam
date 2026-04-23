# fastq2usam

- Convert Fastqs to unaligned sam file-format.
- It features a highly flexible, safe **Compound Expression Engine** that allows you to extract, slice, reverse-complement, and concatenate reads and barcodes on the fly without ever writing an intermediate file.
- Extract sub-sequences to any sam/bam-tags

**`fastq2usam` can only output sam-format. You must install `samtools` to 'pipe' the output of `fastq2usam` into a bam-file through `samtools`.**

## Install
- Download compiled binary from: https://github.com/lutrarutra/fastq2usam/releases

## Build
```sh
git clone https://github.com/lutrarutra/fastq2usam
cd fastq2usam
cargo build --release
```

## Usage:
```sh
Convert single or paired FASTQ files to Unaligned BAM/SAM formats using compound slicing

Usage: fastq2usam [OPTIONS] <--r1 <R1>|--r2 <R2>|--i1 <I1>|--i2 <I2>>

Options:
  -1, --r1 <R1>              Path to the R1 fastq-file (optional)
  -2, --r2 <R2>              Path to the R2 fastq-file (optional)
      --i1 <I1>              Path to the I1 fastq-file (optional)
      --i2 <I2>              Path to the I2 fastq-file (optional)
  -s, --sample <SAMPLE>      [default: Sample]
      --seq <SEQ>            Compound expression defining how to construct the SEQ field (e.g. "R1[0:100]+I1+R2[50:100][rev]"). Will automatically construct a corresponding QUAL expression. Additional [rc] or [rev] modifiers can be used to reverse-complement or reverse the extracted sequence for tag values, respectively
  -t, --tag <TAG>            Custom tags to add to each read, defined as "XX:expr" where XX is the 2-letter tag name and expr is a compound expression (e.g. "MI:r2[:10]") defining how to construct the tag value. Additional [rc] or [rev] modifiers can be used to reverse-complement or reverse the extracted sequence for tag values, respectively
  -o, --output <OUTPUT>      [default: -]
      --threads <THREADS>    Number of worker threads (Defaults to all available CPU cores)
      --progress <PROGRESS>  Output progress and speed metrics to stderr [default: true] [possible values: true, false]
  -h, --help                 Print help
  -V, --version              Print version
  ```

## Examples:
- Read 1 contains a 16bp Cell Barcode and a 10bp UMI. Read 2 contains the biological cDNA.
```sh
fastq2ubam \
    -1 data_R1.fastq.gz \
    -2 data_R2.fastq.gz \
    --sample "MySample" \
    --seq "r2" \
    --tag "CB:r1[0:16]" \
    --tag "MI:r2[[16:26]" \
    | samtools view -@ 2 -b > unaligned.bam
```
- Extract the cDNA from R1. Create a Cell Barcode (CB) by concatenating Read 2, Index 1 (reverse complemented), and the first 8 bases of Index 2.
```sh
fastq2ubam \
    -1 data_R1.fastq.gz \
    -2 data_R2.fastq.gz \
    --i1 data_I1.fastq.gz \
    --i2 data_I2.fastq.gz \
    --seq "r1" \
    --tag "CB:r2+i1[rc]+i2[0:8]" \
    | samtools view -@ 2 -b > output.bam
```
