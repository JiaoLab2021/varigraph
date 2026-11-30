# varigraph

varigraph is a pangenome graph-based variant genotyper for diploid and polyploid genomes.

## How it works

1. `varigraph construct` builds a graph index (`graph.bin`) from the reference genome and a population VCF (known variants with the genotypes of panel samples). Run it once.
2. `varigraph genotype` genotypes each sample from its reads with this index and writes `<SAMPLE>.varigraph.vcf.gz`.

- **Known variants only.** varigraph genotypes the variants in your population VCF; it does not discover new ones.
- **Ploidy 2 to 8.** Autopolyploid and allopolyploid samples are both supported (see [Choose ploidy](quickstart.md#choose-ploidy)).
- **CPU or GPU.** `varigraph` runs on CPUs; `varigraph-gpu` uses an NVIDIA GPU.

## Start here

- [Installation](installation.md): install with conda or build from source.
- [Quick start](quickstart.md): run the test data, then your own data.
- [Input and output](input-output.md): what the input files must look like and what the output VCF contains.
- [Parameters](parameters.md): every option of `construct` and `genotype`.
- [FAQ](faq.md): missing variants and common errors.
- [Changelog](changelog.md): changes in each version.

## Citation

Du, ZZ., He, JB., et al. [Varigraph: An accurate and widely applicable pangenome graph-based variant genotyper for diploid and polyploid genomes](https://www.cell.com/molecular-plant/fulltext/S1674-2052(25)00267-9). *Molecular Plant* (2025).

## Support

Report problems on [GitHub Issues](https://github.com/JiaoLab2021/varigraph/issues).

```{toctree}
:hidden:

installation
quickstart
input-output
parameters
faq
changelog
```
