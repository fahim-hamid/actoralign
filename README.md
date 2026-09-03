# ActorAlign

ActorAlign computes local pairwise DNA alignments.
It compares each query sequence with each target sequence.
It uses SIMD scoring kernels and actor-based worker threads.
It performs traceback and writes the selected alignment format.

## Build ActorAlign

Install these build requirements:

- CMake 3.24 or later
- A C++23 compiler
- Git
- zlib development files

CMake downloads CLI11, Highway, and HTSlib during the first configuration.
CMake also downloads CAF 1.1 if it cannot find a compatible CAF installation.
The first configuration requires network access.

Configure a release build:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
```

Build the executable:

```sh
cmake --build build --target actoralign --parallel
```

Show the command help:

```sh
./build/actoralign --help
```

The build does not install the executable.
Use `./build/actoralign`, or copy it to the required location.

## Prepare the input

Supply one query FASTA file and one target FASTA file.
Each file can contain one or more sequences.
ActorAlign compares every query sequence with every target sequence.

ActorAlign ignores whitespace in a sequence.
ActorAlign accepts lowercase and uppercase IUPAC DNA codes.

The accepted codes are:

```text
A C G T U R Y S W K M B D H V N
```

`U` has the same value as `T`.
Two IUPAC codes receive the match score when their possible bases overlap.
`N` receives the mismatch score for all comparisons.
The CIGAR uses `=` only for identical codes other than `N`.
The CIGAR uses `X` for other aligned code pairs.
An invalid base stops the command.

## Run ActorAlign

Run a basic alignment:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.paf
```

ActorAlign infers the output format from the file suffix.

Write PAF data to standard output:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output - \
  --output-format paf
```

Always set `--output-format` when `--output` is `-`.

Compare one FASTA file against itself:

```sh
./build/actoralign \
  --query sequences.fasta \
  --target sequences.fasta \
  --output alignments.paf
```

## Set the command options

ActorAlign uses command-line options.
It does not use an application configuration file.

| Option | Value | Default |
| --- | --- | --- |
| `--query` | Query FASTA path | Required |
| `--target` | Target FASTA path | Required |
| `-o`, `--output` | Output path or `-` | Required |
| `--output-format` | Output format | `auto` |
| `--threads` | Positive worker count | Detected processor count |
| `--max-batch-size` | `0` for automatic batching, or a positive pair count | `0` |
| `--kernel` | Scoring kernel | `automatic` |
| `--score-threshold` | Minimum traceback score | `0` |
| `--match` | Match score | `2` |
| `--mismatch` | Mismatch score | `-1` |
| `--gap` | Linear gap score | `-2` |
| `--gap-open` | Affine gap-open score | Not set |
| `--gap-extend` | Affine gap-extension score | Not set |
| `-h`, `--help` | Show command help | Not applicable |

The score values must fit in a signed 8-bit integer.
Gap scores must be zero or negative.

## Set the scoring scheme

Use `--gap` for a linear gap score:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.paf \
  --match 2 \
  --mismatch -1 \
  --gap -2
```

Use both affine gap options for an affine gap score:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.paf \
  --match 2 \
  --mismatch -2 \
  --gap-open -5 \
  --gap-extend -1
```

Do not combine `--gap` with an affine gap option.
Do not specify only one affine gap option.

Set a minimum score for traceback and output:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.paf \
  --score-threshold 50
```

The threshold is inclusive.
ActorAlign does not output a local alignment with a score of zero.

## Set the execution options

Set the number of compute workers:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.paf \
  --threads 16
```

Set the maximum number of pairs in one batch:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.paf \
  --max-batch-size 32
```

Use `0` to let ActorAlign select the batch size.
This is the default.

Use `automatic` for normal operation.
Use an explicit kernel for tests and controlled measurements.

The accepted kernel names are:

```text
automatic
interseq
striped
scan
antidiagonal
scalar
```

`automatic` selects the score width, batch size, and scoring kernel.
It uses Interseq for dense batches.
It uses antidiagonal scoring when SIMD lanes would be underused, the Interseq state is too large, or Interseq would not create enough parallel work.

ActorAlign writes completed query groups in input order.
Output can start before all query groups are complete.

## Select the output format

Set a format with `--output-format`, or use a recognized file suffix.

| Format value | Recognized suffixes |
| --- | --- |
| `sam` | `.sam` |
| `bam` | `.bam` |
| `cram` | `.cram` |
| `paf` | `.paf` |
| `psl` | `.psl` |
| `blast-pairwise` | `.blast.txt`, `.blastpair` |
| `blast-tabular` | `.blast6`, `.tsv` |
| `blast-xml` | `.blast.xml`, `.blastxml` |
| `blast-json` | `.blast.json`, `.blastjson` |
| `exonerate-cigar` | `.cigar` |
| `exonerate-vulgar` | `.vulgar` |
| `emboss-pair` | `.emboss`, `.pair` |

CRAM output requires an index next to the target FASTA file.
The index path must be the target path plus `.fai`.

Create the index with a compatible FASTA index tool:

```sh
samtools faidx targets.fasta
```

Specify CRAM output:

```sh
./build/actoralign \
  --query queries.fasta \
  --target targets.fasta \
  --output alignments.cram
```

Pairs below the score threshold do not appear in the output.
A traceback failure writes an error and skips the affected pair.
An input error or an output error stops the command.

## Configure and run the benchmarks

The benchmark system uses `benchmarks/benchmark.toml`.
This file does not configure the ActorAlign executable.

Use the separate benchmark instructions:

[Benchmark instructions](benchmarks/README.md)
