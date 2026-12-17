# TE index construction benchmarks

[Reproduction instructions](../README.md) · [Upstream baseline](https://github.com/mhammell-laboratory/TElocal/tree/1a168c299714fc55df7dd93359f553759b95c810) · [Implementation only](https://github.com/YunzheKang/TElocal/commit/c3461b32dffbe394873dc1afc4a2f1f2c8f475b1)

The tested module in [599c994](https://github.com/YunzheKang/TElocal/tree/599c9942fd8bc85775b966734f786161ed841abe) is byte-identical to the implementation-only commit. Both versions ran in fresh processes on the same 16 GiB Mac with CPython 3.9.6. The two values in each cell show upstream → modified. Build times exclude GTF generation, interpreter startup, serialization and hashing. RSS columns show cumulative process peaks through each stage.

| Input | Rows | Names | Build (s) | Build + save (s) | Build speedup | Build RSS (MiB) | RSS through save (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Synthetic | 10,000 | 10,000 | 0.495 → 0.156 | 0.507 → 0.168 | 3.17× | 26.100 → 26.730 | 36.460 → 36.860 |
| Synthetic | 50,000 | 50,000 | 10.807 → 0.958 | 10.876 → 1.043 | 11.28× | 69.975 → 71.165 | 120.150 → 118.885 |
| Synthetic | 100,000 | 100,000 | 80.900 → 2.478 | 81.104 → 2.667 | 32.64× | 109.470 → 128.960 | 212.630 → 217.760 |
| Synthetic | 100,000 | 100 | 2.320 → 2.273 | 2.491 → 2.434 | 1.02× | 107.550 → 107.030 | 202.090 → 199.420 |
| Synthetic | 500,000 | 100 | 12.019 → 13.372 | 12.886 → 14.564 | 0.90× | 503.910 → 440.110 | 897.170 → 839.470 |
| dm6 | 37,327 | 37,327 | 5.977 → 0.825 | 6.064 → 0.913 | 7.25× | 67.660 → 69.200 | 115.280 → 113.920 |


All paired protocol 2 index hashes matched. [Distinct names](paired.tsv) shows two trials in reversed order, summarized above by their mean. [Repeated names](repeated.tsv) and [dm6](dm6.tsv) are single runs. Some experiments overlapped, so timings and RSS can vary. The dm6 input uses real UCSC DNA, LINE, LTR and RC fragments with one ID per row. The first line gives the source checksum. Subsequent lines follow paired.tsv without the run column.

## Large synthetic run

[One modified build](scale.tsv) with 4,832,405 unique IDs took 159.92 s to build and 21.77 s to save. Peak RSS reached 4.53 GiB during construction and 5.41 GiB through serialization. Only the record count approximates a human annotation. The intervals were 300 bp long and spaced 600 bp apart. No upstream comparison or reload was performed at this scale.

## Compatibility

Six unit tests passed for each implementation and nine differential cases passed within each interpreter. The latter compare pickle bytes, sampled interval lookups and grouped counts. Results for [3.9.6](branch-comparison.tsv), [3.12.13](comparison-3.12.13.tsv) and [3.14.6](comparison-3.14.6.tsv) include timings from separate, smaller fixtures.

[CLI output](counts.txt) uses CPython 3.9.6 and pysam 0.24.1 with 26 synthetic single-end reads, including 10 multimappers. Both implementations produced byte-identical count tables within each mode. No paired-end or real sample BAM was tested.
