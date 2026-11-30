# Changelog

## v1.1-r4 (BGZF thread cap and documentation) (2026-11-29)

### Added

- User documentation for Read the Docs in `docs/` (Markdown, also readable on GitHub: installation, quick start, input and output, parameters, FAQ and changelog), linked from the README.

### Changed

- Decompress BGZF inputs and compress `<sample>.varigraph.vcf.gz` with `min(-t, 32)` threads instead of `-t`; more threads did not make reading faster in tests, and the written bytes do not depend on the thread count.
- Stop with `Cannot start N threads: <reason>.` when the system cannot start the `-t` compute threads, instead of the bare system message.

### Fixed

- Treat only VCF lines that start with `#` as header lines; records with `#` elsewhere, such as in ID or INFO, were skipped or read as header lines.
- Correct the GCC version in the README recommendation and the conda recipe from 7.3.0 to 8.1.0, as the code uses `<filesystem>`.

## v1.1-r3 (htslib input/output and CPU-independent genotyping) (2026-11-24)

### Added

- Build htslib from the `external/htslib` submodule as a static library (zlib only) and read FASTA, FASTQ, VCF and sample files through it; BGZF references, VCFs and reads are decompressed with `-t` threads.

### Changed

- Write `<sample>.varigraph.vcf.gz` in BGZF with `-t` compression threads; the writer does not change the decompressed content.
- Drop the bundled `kseq.h`, the zlib line reader and the output wrapper, now covered by htslib.
- Stop with an error on gzip input that htslib cannot read, such as a BGZF member followed by a plain gzip member or bytes after the last gzip member.

### Fixed

- Compute the exponentials, logarithms and integer powers of genotyping with long double `+`, `-`, `*` and `/` instead of glibc's x87-based `expl`, `logl`, `log10l` and `powl`, so GQ no longer differs between Intel and AMD CPUs; genotyping also takes about a quarter less CPU time.

## v1.1-r2 (overlapped index merging, parameter errors and logs) (2026-11-16)

### Added

- Genotyping and GPU read collection report progress.

### Changed

- Merge graph-index results in graph order while workers keep claiming nodes (on one extra thread when `-t` > 1), instead of after all nodes; CPU and GPU share this code.
- Show the haplotype selection of each window only with `--debug`, fold the loaded-graph summary into its step, and drop redundant success lines.
- Print log numbers with thousands separators except in the final resource line, and use the same command descriptions in all help pages.
- Build the host code of `varigraph-gpu` with `-O3`, as the CPU build.

### Fixed

- Report an invalid numeric option value as a parameter error followed by the command help.

## v1.1-r1 (CLI, logging and scheduling) (2026-11-11)

### Added

- Bash completion for commands, files and directories.

### Changed

- Simplify CPU/GPU command handling, help and program metadata.
- Unify logs, debug control and progress reporting.
- Improve CPU task scheduling and resource cleanup.

### Fixed

- Fix build compatibility, argument validation and input/output error handling.
