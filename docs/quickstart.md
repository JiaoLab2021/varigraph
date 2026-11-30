# Quick start

## Test run

The repository includes a small test set that runs in about a second.
If you installed with conda, first get the test files with `git clone https://github.com/JiaoLab2021/varigraph.git`.

```bash
cd /path/to/varigraph/test
varigraph construct -r test.fa -v test.vcf.gz
varigraph genotype -s samples.cfg
```

`construct` writes the graph index `graph.bin`.
`genotype` reads it and writes `test1.varigraph.vcf.gz` and `test2.varigraph.vcf.gz`.

## Choose ploidy

Decide this before you build the index.

**Population VCF.** If its genotypes have more than two alleles (e.g. `0/0/1/1`), add `--vcf-ploidy` with that number to `construct`.

**Samples.** Add these options to `genotype`:

| Samples | Options |
|---|---|
| Diploid | none (default) |
| Homozygous diploid, e.g. inbred lines | `-g hom` |
| Autopolyploid, e.g. tetraploid potato, alfalfa or blueberry | `--sample-ploidy N` (N = ploidy, e.g. 4) |
| Allopolyploid, e.g. *Brassica napus* (AACC) or hexaploid wheat (AABBDD) | `--sample-ploidy 2` |

These options apply to every sample in the file; run samples of different ploidy separately.

## Your own data

1. Create `samples.cfg` with one line per sample: the sample name, then its read files, separated by spaces or tabs.

   ```text
   sample1  /data/sample1_R1.fq.gz  /data/sample1_R2.fq.gz
   sample2  /data/sample2_R1.fq.gz  /data/sample2_R2.fq.gz
   ```

2. Build the graph index from the reference genome and the population VCF (add `--vcf-ploidy` if needed).
   Do this once; the index can be reused for all samples.

   ```bash
   varigraph construct -r ref.fa -v panel.vcf.gz --save-graph graph.bin -t 32
   ```

3. Genotype the samples (add the sample options from [Choose ploidy](#choose-ploidy)).

   ```bash
   varigraph genotype --load-graph graph.bin -s samples.cfg --use-depth -t 32
   ```

Each sample gets `<SAMPLE>.varigraph.vcf.gz` in the current directory.

- `-t` sets the number of threads (default 10).
- We recommend `--use-depth` at any ploidy.
- File requirements and the output format are described in [Input and output](input-output.md).

## Use a GPU

Run the same commands with `varigraph-gpu` and choose the device with `--gpu`:

```bash
varigraph-gpu construct -r ref.fa -v panel.vcf.gz --save-graph graph.bin --gpu 0
varigraph-gpu genotype --load-graph graph.bin -s samples.cfg --use-depth --gpu 0
```

Smaller `--buffer` values use less GPU memory (default 100 MB).
