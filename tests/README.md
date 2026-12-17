# Index regression and performance checks

[View the benchmark results and raw measurements](results/README.md)

Run from the candidate checkout on macOS or Linux. Use the same Python interpreter
for both versions. Only the BAM check requires pysam. The scripts use temporary
files and do not need any private sequencing data.

Extract the unmodified comparison revision to an empty directory.

```sh
base=$(mktemp -d)
git archive 1a168c299714fc55df7dd93359f553759b95c810 | tar -x -C "$base"
PYTHONPATH="$base" python3 -B -m unittest discover -s tests -v
python3 -B -m unittest discover -s tests -v
python3 -B tests/compare_builds.py "$base" .
python3 -B tests/compare_counts.py "$base"
python3 -B tests/benchmark_index.py "$base" --rows 10000 50000 100000 --repeats 2
python3 -B tests/benchmark_index.py "$base" --rows 100000 500000 --keys 100
```

The first two commands after extraction check expected behavior on both versions.
The nine comparison cases check protocol 2 pickle bytes, sampled overlap queries
and grouped counts with different hash seeds. The CLI comparison generates
single-end alignments, including multimappers, and compares both uniq and multi
tables. Equality checks apply within each interpreter version.

Each benchmark launches fresh processes in alternating order. The GTF contains
300 bp intervals spaced 600 bp apart, with up to 200,000 rows per chromosome.
The optional key limit cycles transcript IDs while keeping all coordinates.
The script measures build and serialization separately. The two RSS columns
are cumulative process high-water marks through build and through serialization,
respectively. They include Python startup and cannot be subtracted to isolate
the memory used by the set. SHA-256 is computed after timing.

## Optional public annotation

```sh
curl -fL https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/rmsk.txt.gz -o "$base/dm6.gz"
python3 -B tests/compare_dm6.py "$base/dm6.gz" "$base"
```

The output includes the input checksum followed by the benchmark columns
without the run number. This test keeps UCSC DNA, LINE, LTR and RC fragments
and converts the zero-based start to a one-based GTF start. It does not merge
fragments or attempt to reconstruct biological insertions.

## Optional large run

The following candidate-only stress test needs several GiB of RAM and temporary
disk space. It does not establish equivalence at this scale.

```sh
python3 -B tests/benchmark_index.py "$base" --rows 4832405 --candidate-only
```

## Full GRCh38 check on Linux

[Report](results/README.md#human-grch38-repeatmasker-annotation) · [Measurements and input digest](results/grch38.json)

The [measurement script](measure_grch38.py) is the harness used for this specific input. It checks the source digest and expected annotation counts. The input and archived index are not bundled. To repeat the timing with the same input, use a fresh checkout of the benchmark revision. Place a symlink named `sorted-from-attempt.gtf` in the repository root pointing to the pre-sorted GTF with the recorded SHA-256. The builder stores that relative filename in the pickle.

From the repository root, run the first command in the builder environment and the second in a separate environment with TElocal installed. Both environments must see the same working directory.

```sh
PYTHONPATH="$PWD" python3 -B tests/measure_grch38.py build
python3 -I -B tests/measure_grch38.py reload
```

Use a fresh directory without an existing `candidate.locInd`, `build.json` or `reload.json`. The isolated reader uses its installed TElocal module. The script prints process measurements and checks counts on reload. For the historical comparison, we also checked the archived digest and ran `cmp` on the two full files. Byte equality can depend on the Python environment and input filename.
