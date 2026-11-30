# Input and output

| Step | Input | Output |
|---|---|---|
| `construct` | reference FASTA (`-r`), population VCF (`-v`) | graph index (`--save-graph`, default `graph.bin`) |
| `genotype` | graph index (`--load-graph`, default `graph.bin`), sample file (`-s`) | `<SAMPLE>.varigraph.vcf.gz`, one per sample |

FASTA, VCF and read files can be plain text, gzip or BGZF (`bgzip`).

## Reference FASTA

- Use the reference genome that the population VCF is based on.
- Each sequence must be shorter than 2^31 bp (about 2.1 Gb).

## Population VCF

The population VCF holds the variants to genotype and the genotypes of the panel samples.

- **At least one sample.** The VCF needs 10 or more columns.
- **Sequence-resolved alleles.** REF and ALT must be sequences; symbolic alleles such as `<DEL>` are not supported.
- **GT in FORMAT**, with one kind of separator per genotype. `|` and `/` are treated the same: each sample's first allele at every site forms one haplotype, its second allele another, and so on.
  Missing alleles (`.`) are read as `0`.
- **Same chromosome names as the FASTA.** Otherwise `construct` stops with an error.
- **Sorted** by chromosome and position (e.g. `bcftools sort`). Out-of-order records within a chromosome are skipped with a warning.
- **One record per position.** Further records at the same position are skipped with a warning.
- **Genotypes have `--vcf-ploidy` alleles.** Extra alleles are dropped and absent ones are filled with `0`, with a warning.
- **At most 65,534 haplotypes** (samples × `--vcf-ploidy`).

If a REF allele differs from the FASTA, `construct` prints a warning and uses the FASTA sequence in the graph; the output VCF keeps the original REF.

## Sample file

```text
sample1  sample1_R1.fq.gz  sample1_R2.fq.gz
sample2  sample2.fq.gz
```

- One sample per line: the sample name, then one or more read files, separated by spaces or tabs.
- Read files are FASTQ or FASTA. Each must exist and be non-empty.
- Relative paths start from the directory where you run `genotype`.
- Use a different name for each sample; the name becomes the output file name.
- Empty lines are skipped.

## Graph index

- `construct` writes it and `genotype` reads it.
- Give `genotype` a regular file; it cannot read the index from a pipe.
- To change `-k` or `--vcf-ploidy`, rebuild the index.

## Output VCF

`genotype` writes `<SAMPLE>.varigraph.vcf.gz` for each sample to the current directory and overwrites existing files.

```bash
zcat sample1.varigraph.vcf.gz | grep -v '^##' | head
```

- The file is BGZF-compressed: `zcat` and `bcftools` read it, and `tabix` can index it.
- **Only sites with a non-reference genotype are written.**
  A panel site that is not in the output was called homozygous reference, could not be genotyped, or was skipped by `construct`.
- Records are sorted by chromosome name (`chr10` before `chr2`), then position.
- Columns 1-8 are copied from the population VCF, except FILTER, which is `PASS`.
- The header is the population VCF header with its `##FORMAT` lines replaced by the fields below.
- With `--min-support X`, a written site with GQ below X stays in the output with a missing GT, one `.` per allele (`./.`, or `./././.` for a tetraploid).

| FORMAT field | Meaning |
|---|---|
| GT | Genotype, unphased (alleles separated by `/`) |
| GQ | Genotype quality: phred-scaled 1 - GPP |
| GPP | Posterior probability of the genotype |
| NAK | Number of k-mers of each allele, in GT order |
| CAK | Mean read coverage of those k-mers, in GT order |
| UK | Number of unique k-mers at the site, capped at 255 |

## Log

Progress, warnings and errors go to standard error; add `2> run.log` to keep them.

- `[M::...]` lines report steps and progress.
- `[W::...]` lines are warnings; the run continues.
- `[E::...]` lines are errors; the run stops.
- The last line of a successful run reports the run time, CPU time and peak memory (`Peak RSS`).
