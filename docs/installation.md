# Installation

## Install with conda

These commands install the CPU version after its first Bioconda release. Until then, the CPU package is available from the `duzezhen` channel.

```bash
conda create -n varigraph
conda activate varigraph
conda install -c bioconda varigraph
```

## Build from source

You need Linux, CMake 3.12 or newer, GCC 8.1.0 or newer, make and zlib.

```bash
git clone --recursive https://github.com/JiaoLab2021/varigraph.git
cd varigraph
cmake ./
make -j 5
```

This creates the program `varigraph` inside the cloned `varigraph` directory.

If CMake stops with `external/htslib is missing`, the repository was cloned without `--recursive`.
Run `git submodule update --init --recursive` and build again.

### GPU version

If CMake finds CUDA, `make` also builds `varigraph-gpu`.
It has the same commands and options as `varigraph`, plus `--gpu` and `--buffer` (see [Parameters](parameters.md)).

## Add to PATH and enable Tab completion (source build)

Add these lines to `~/.bashrc`, replace `/path/to/varigraph` with your `varigraph` directory, then run `source ~/.bashrc`.
The completion script completes the commands and file names with Tab.

```bash
export PATH="/path/to/varigraph:$PATH"
_varigraph_completion_file="/path/to/varigraph/completion/varigraph.bash"
if [[ -f "$_varigraph_completion_file" ]]; then
    source "$_varigraph_completion_file"
fi
unset _varigraph_completion_file
```

## Check the installation

```bash
varigraph --version
```

Then try the [Quick start](quickstart.md).
