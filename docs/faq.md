# FAQ

## Why is a variant from my VCF missing in the output?

- The output only lists sites with a non-reference genotype.
  A missing site was called homozygous reference or could not be genotyped.
- `construct` skips unsorted records and further records at the same position.
  Look for warnings (`[W::...]`) in its log.
- With `--sv`, only sites whose REF or ALT field is at least 50 characters long are genotyped.

## Why is a genotype `./.`?

Its genotype quality (GQ) is below `--min-support`. Missing genotypes have one `.` per allele, e.g. `./././.` for a tetraploid.

## What do these errors mean?

| Message (excerpt) | What to do |
|---|---|
| `external/htslib is missing` | Run `git submodule update --init --recursive`, then build again. |
| `Parameter error: ...` | Fix the named option; the help below the message lists valid values. |
| `Chromosome '...' not found in reference genome.` | Use the same chromosome names in the VCF and the FASTA. |
| `Number of columns in the VCF file is less than 10` | The VCF needs at least one sample column. |
| `Genotype (GT) information is missing in FORMAT` | Add GT to the VCF records. |
| `'...': No such file or directory.` | Check the named path: input files must exist, and the directory of `--save-graph` must exist. |
| `File '...' does not exist or is empty.` | Check the read paths in the sample file. Relative paths start from the current directory. |
| `The samples configuration file is missing sequencing file information` | Each line of the sample file needs a sample name and at least one read file. |
| `Truncated or invalid graph index` | Pass a `graph.bin` written by `construct`; rebuild it if the run was interrupted. |

## How do I report a problem?

Open an issue on [GitHub](https://github.com/JiaoLab2021/varigraph/issues) with the command and the full log (standard error).
