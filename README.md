# actoralign

`actoralign` performs pairwise DNA sequence alignment between every query and target sequence.


```sh
actoralign \
  --query queries.fa \
  --target targets.fa \
  --score-threshold 20 \
  --kernel automatic \
  --output alignments.bam
```

The output format is inferred from `.sam`, `.bam`, `.cram`, `.tsv`, `.blast6`, or `.blast7`.
It can instead be selected explicitly with
`--output-format auto|sam|bam|cram|blast6|blast7`. An explicit format is required when writing
to standard output with `--output -`.

Scoring defaults to `--match 2 --mismatch -1 --gap -2`. Use `--gap` for linear gaps, or replace it
with both `--gap-open` and `--gap-extend` for affine gaps. Gap scores must be non-positive.

SAM, BAM, and CRAM output use the target sequences as references. The best-scoring alignment for
each query is primary and other reported alignments are secondary. Mapping quality is unavailable
and is written as 255. Alignments are currently forward-strand only and output is unsorted. CRAM
uses the target FASTA as its external reference and requires that FASTA to have an accompanying
`.fai` index, which can be created with `samtools faidx targets.fa`.

Supported BLAST fields:
```text
qseqid sseqid pident length mismatch gapopen qstart qend sstart send score
```
