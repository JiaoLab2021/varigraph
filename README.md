# varigraph

[![GitHub last commit](https://img.shields.io/github/last-commit/JiaoLab2021/varigraph.svg?label=Last%20commit&logo=github&style=flat)](https://github.com/JiaoLab2021/varigraph/releases)
[![Build Status](https://github.com/JiaoLab2021/varigraph/actions/workflows/ci.yaml/badge.svg)](https://github.com/JiaoLab2021/varigraph/actions)

## Introduction
An accurate and widely applicable pangenome graph-based variant genotyper for diploid and polyploid genomes

## Requirements

Please note the following requirements before building and running the software:

* `Linux` operating system
* cmake version `3.12` or higher
* C++ compiler that supports `C++17` or higher, a C compiler, `make`, and the `zlib` library installed (we recommend using GCC version `"8.1.0"` or newer) for building `varigraph` and its bundled `htslib`

## Installation

### Install via conda

These commands install the CPU version after its first Bioconda release. Until then, the CPU package is available from the `duzezhen` channel.

```shell
conda create -n varigraph
conda activate varigraph
conda install -c bioconda varigraph
```

### Building on Linux

```shell
git clone --recursive https://github.com/JiaoLab2021/varigraph.git
cd varigraph
cmake ./
make -j 5
```

To complete subcommands, files and directories with <kbd>Tab</kbd> in Bash, add these lines to `~/.bashrc`, adjust the paths to your installation, then run `source ~/.bashrc`:

```bash
export PATH="/path/to/varigraph:$PATH"
_varigraph_completion_file="/path/to/varigraph/completion/varigraph.bash"
if [[ -f "$_varigraph_completion_file" ]]; then
    source "$_varigraph_completion_file"
fi
unset _varigraph_completion_file
```

## Usage

### Input Files

* Reference Genome
* VCF File of Population Variants
* Sample File:

```shell
# Sample File
sample1 sample1.r1.fq.gz sample1.r2.fq.gz
sample2 sample2.r1.fq.gz sample2.r2.fq.gz
...
sampleN sampleN.r1.fq.gz sampleN.r2.fq.gz
```

Please note that the Sample file must be formatted exactly as shown above, where each sample is listed with its corresponding read files.

### Running

For convenience, let's assume the following file names for the input:

* `refgenome.fa`
* `input.vcf.gz`
* `samples.cfg`

`varigraph` runs in two steps: the first step builds the genome graph, and the second step performs the genotyping. Here is the specific code:

**1. Building the Genome Graph:**

```shell
varigraph construct -r refgenome.fa -v input.vcf.gz --save-graph graph.bin
```

* Adjustment for Tetraploid Genome:
   * If your VCF file involves variants from a tetraploid genome, include the `--vcf-ploidy 4` parameter.

**2. Performing Genotyping:**

```shell
varigraph genotype --load-graph graph.bin -s samples.cfg --use-depth
```

* Adjustments for Genotyping:
   * Homozygous Samples: For homozygous samples, add `-g hom` to improve genotyping accuracy.
   * Use `--use-depth` for accurate genotyping regardless of ploidy.

## Note on Genotyping

* The software supports species with ploidy ranging from 2 to 8. Please set the `--sample-ploidy` parameter to the corresponding value for the species:

   * Autotetraploid: Set `--sample-ploidy 4` (such as Solanum tuberosum, Medicago sativa, and Vaccinium corymbosum)

* Autopolyploids (such as tetraploid potato): For these species, simply set --sample-ploidy to the corresponding ploidy level (e.g., 4 for tetraploid potato).
  
* Allopolyploids (such as Brassica napus (AACC) or hexaploid wheat (AABBDD)): For these species, simply set --sample-ploidy to 2.

* For accurate genotyping, make sure to choose the correct ploidy setting based on whether your species is a **autopolyploid** or **allopolyploid**.

## Note on GPU Acceleration

* GPU Version: varigraph also has a GPU-enabled version for faster computation if your server is equipped with GPUs.

* Usage:
   * Use `--gpu` to specify GPU usage. For example, `--gpu 0` uses GPU 0.
   * Adjust GPU memory usage with `--buffer` parameter. Smaller values consume less GPU memory.

## Documentation

The [varigraph documentation](https://varigraph.readthedocs.io) explains each command, the input and output files and all options.

## Citation

[varigraph_article]: https://www.cell.com/molecular-plant/fulltext/S1674-2052(25)00267-9

*  Du, ZZ., He, JB., et al. [Varigraph: An accurate and widely applicable pangenome graph-based variant genotyper for diploid and polyploid genomes.][varigraph_article] Molecular Plant (2025)

## License

MIT
