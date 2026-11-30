# Parameters

```text
varigraph construct -r FILE -v FILE [options]
varigraph genotype --load-graph FILE -s FILE [options]
```

`varigraph construct -h` and `varigraph genotype -h` print the same options in the terminal.
An invalid value prints `Parameter error: ...` with the help and exits with status 1.

## construct

### Input/output

| Option | Default | Description |
|---|---|---|
| `-r, --reference FILE` | required | Reference genome FASTA. |
| `-v, --vcf FILE` | required | Population VCF. |
| `--save-graph FILE` | `graph.bin` | Output graph index. |

### Ploidy

| Option | Default | Description |
|---|---|---|
| `--vcf-ploidy INT` | 2 | Ploidy of the genotypes in the VCF, 2-8. |

### Indexing

| Option | Default | Description |
|---|---|---|
| `-k, --kmer INT` | 27 | k-mer size, at most 28. Values below 5 use 5. |
| `--fast` | off | Build faster, with a possible loss of genotyping accuracy. |
| `--use-unique-kmers` | off | Use only unique k-mers for indexing. |

## genotype

### Input/output

| Option | Default | Description |
|---|---|---|
| `--load-graph FILE` | `graph.bin` | Graph index made by `construct`. |
| `-s, --sample FILE` | required | Sample file (see [Sample file](input-output.md#sample-file)). |

### Sample

| Option | Default | Description |
|---|---|---|
| `-g, --genotype STR` | `het` | `het` allows heterozygous and homozygous genotypes; `hom` allows only homozygous genotypes. Applies to diploid samples. |
| `--sample-ploidy INT` | 2 | Sample ploidy, 2-8. See [Choose ploidy](quickstart.md#choose-ploidy). |

### Genotyping

| Option | Default | Description |
|---|---|---|
| `-n, --number INT` | 15 | Number of haplotypes used for genotyping, at least 1. Values below 10 print a warning. |
| `--granularity FLOAT` | 1 | Chromosome length processed per thread, in Mb; at least 1 bp. Values below 0.001 (1,000 bp) print a warning. |
| `-m, --mode STR` | `rec` | Transition probability: `rec` (recombination rate) or `fre` (haplotype frequency). |
| `--min-support FLOAT` | 0 | Minimum genotype quality (GQ); lower genotypes are written as missing (see [Output VCF](input-output.md#output-vcf)). |
| `--sv` | off | Genotype only structural variants: sites whose REF or ALT field is at least 50 characters long. |
| `--use-depth` | off | Use the sequencing depth as the depth of homozygous k-mers. Recommended. |

## GPU

Only in `varigraph-gpu`, for both commands.

| Option | Default | Description |
|---|---|---|
| `--gpu INT` | 0 | GPU device ID. |
| `--buffer INT` | 100 | GPU buffer size in MB, 1-2047. Smaller values use less GPU memory. |

## General options

For both commands.

| Option | Default | Description |
|---|---|---|
| `-t, --threads INT` | 10 | Number of compute threads. |
| `-D, --debug` | off | Print debug messages. Graph indexing and genotyping then run on one thread. |
| `-h, --help` | | Show the help of the command. |

Without a command, `varigraph -h` (`--help`) lists the commands, `varigraph -H` (`--advanced`) also shows the author and contact,
and `varigraph --version` prints the version.
