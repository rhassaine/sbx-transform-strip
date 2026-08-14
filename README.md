# yc-tag-transform

Nextflow pipeline to convert old-format SBX BAM/CRAM files (dash-delimited
YC tag, categorical QUAL scheme) to the new convention (plus-delimited YC
tag, Q5/Q22/Q39 QUAL scheme), across a cohort, in parallel both across
samples and across genomic regions within each sample.

> **Output is always CRAM version 3.0, pinned explicitly.** samtools >= 1.22
> defaults to writing CRAM 3.1, but Redux 2.0 (August 2026) does not support
> any CRAM version above 3.0. Both CRAM-writing steps
> (`TRANSFORM_REGION`, `TRANSFORM_UNMAPPED`) pass
> `--output-fmt-option version=3.0` to `samtools view -C` -- do not remove it.

## What it does

For each sample:

1. **`MAKE_WINDOWS`** -- derives genomic chunks from the sample's own
   `@SQ` header. Three-tier split:
   - contigs `> window_size` -> split into `contig:start-end` windows
   - contigs `> small_contig_threshold` (real chromosomes just under the
     window size, e.g. chr16-22) -> own dedicated chunk, unsplit
   - contigs `<= small_contig_threshold` (tiny ALT/HLA/decoy scaffolds) ->
     batched together
2. **`TRANSFORM_REGION`** / **`TRANSFORM_UNMAPPED`** -- per chunk: decode,
   apply the YC tag + QUAL transform, re-encode to a small CRAM.
   `TRANSFORM_REGION` runs the transform via GNU parallel
   (`--pipe -L 200000 --keep-order`) so `awk` uses the task's full cpu
   allocation. `cpus`/`memory` scale by chunk type.
3. **`MERGE_SAMPLE`** -- reassembles all chunks, in genome order, into
   one final indexed CRAM via `samtools cat`.

## Container

Every process uses `params.pipeline_container`
(`ghcr.io/rhassaine/samtools-parallel-gawk:1.22.1-20220722`) --
`samtools=1.22.1` + `parallel=20220722` + `gawk`, built via GitHub
Actions from `FROM mambaorg/micromamba`, pushed to GHCR on every change.
`USER root` is required in the Dockerfile -- Google Batch cannot mount
its work dir for a non-root container user.

`--will-cite` is required for non-interactive `parallel` use.

## Optional: dropping crash-pattern reads instead of transforming them

By default (`--strip_problematic_reads true`), the transform drops reads
matching the crash-pattern shape (nonzero head, genuinely empty duplex --
`YC:Z:9++`) instead of transforming and keeping them. Set
`--strip_problematic_reads false` to keep them instead. Checked using
the *original* pre-transform head value -- a head that was originally
`"0"` is a different, spec-valid case and unaffected by this flag.

Drop counts are computed as (lines in - lines out) in each chunk's
single-threaded outer script, not by a counter inside `awk` -- multiple
awk workers run concurrently per chunk via GNU parallel, so an in-awk
counter would race. Summed per sample in `MERGE_SAMPLE`, written to
`<sample_id>.dropped_reads_count.txt`.

## Two things not to "simplify" away

**POS restriction on split-window chunks.** `samtools view file
contig:start-end` returns any read that *overlaps* the interval, not
just reads that start inside it. Without the restriction, a read
spanning a window boundary gets transformed and written out twice.

**Chunk ordering at merge.** `samtools cat` doesn't re-sort -- input
order is output order. `main.nf` attaches a `chunk_index` and re-sorts
by it before merging, since parallel chunks can finish in any order.

## Why `ref` is a separate `path ref` input, not `val(ref)`

`val(ref)` (used in the companion `yc-tag-incidence-scan` pipeline)
never triggers staging at all -- fine when there's nothing to stage
(BAM, no reference), but it also means a real CRAM reference never gets
staged onto GCP Batch VMs either. This pipeline always needs a real
reference (always producing CRAM output), so `ref` is declared as its
own `path ref` input instead, with `[]` (not a nonexistent-file
placeholder) for the absent case.

`main.nf` joins channels by `sample_id` before splitting into positional
(main-tuple, ref) arguments for each process call -- deriving two
independently-timed channels and hoping their order lines up is a real
risk given parallel tasks finish in any order.

## Usage

```bash
nextflow run main.nf \
  --input samplesheet.csv \
  --window_size 100000000 \
  --small_contig_threshold 5000000 \
  --small_contig_batch 200 \
  --strip_problematic_reads true \
  --threads 2 \
  --outdir results
```

## Samplesheet format

```csv
sample_id,file_path,file_type,ref_path,index_path
sample01,/path/to/sample01.bam,bam,/path/to/ref_genome.fasta,
sample02,/path/to/sample02.cram,cram,/path/to/ref_genome.fasta,
```

`ref_path` is required for every sample, including BAM -- this pipeline
always produces CRAM output. `index_path` is optional (falls back to
`<file_path>.bai`/`.crai` if blank).

## Outputs

`--outdir` (default `results/`), per sample:
- `<sample_id>.transformed.cram` / `.crai`
- `<sample_id>.dropped_reads_count.txt` (`0` if
  `--strip_problematic_reads` is false)
