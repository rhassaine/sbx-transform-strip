# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A Nextflow (DSL2) pipeline that converts old-format SBX BAM/CRAM files (dash-delimited
`YC` tag, categorical QUAL scheme) to the new convention (plus-delimited `YC` tag,
Q5/Q22/Q39 QUAL scheme), across a cohort, parallelized both across samples and across
genomic regions within each sample.

## Commands

Run the pipeline:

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

There is no build, lint, or test suite in this repo — validate changes by running the
pipeline against a real or small test samplesheet (format: `sample_id,file_path,file_type,ref_path,index_path`,
see `samplesheet_template.csv`). `ref_path` is required for every row, even for BAM
input, because output is always CRAM. `index_path` is optional and falls back to
`<file_path>.bai`/`.crai`.

The container image (`Dockerfile`) is built and pushed to GHCR by
`.github/workflows/build-image.yml` only when `Dockerfile` itself changes on `main`
(or via manual `workflow_dispatch`) — editing `modules/*.nf` does not rebuild the image.

## Architecture

Per-sample pipeline, DSL2, four processes chained in `main.nf`:

1. **`MAKE_WINDOWS`** (`modules/make_windows.nf`) — reads the sample's own `@SQ` header
   and splits contigs into a three-tier chunk plan written to `<sample_id>.windows.txt`:
   - contig `> window_size` → split into `contig:start-end` windows
   - contig `> small_contig_threshold` but `<= window_size` (e.g. chr16-22) → own
     dedicated whole-contig chunk
   - contig `<= small_contig_threshold` (tiny ALT/HLA/decoy scaffolds) → batched
     together, `small_contig_batch` contigs per line
   One line of that file = one chunk = one `TRANSFORM_REGION` task; `main.nf` fans this
   out via `flatMap` with an attached `chunk_index`.

2. **`TRANSFORM_REGION`** (`modules/transform_region.nf`) — per chunk: `samtools view`
   decodes the region to SAM, an inline `awk` script rewrites the `YC` tag and remaps
   QUAL bytes (`~`→`H`, `3`→`7`, `!`→`&`), then `samtools view -C` re-encodes to CRAM.
   The awk transform runs under GNU `parallel --pipe -L 200000 --keep-order -j
   ${task.cpus}` so it uses the task's full CPU allocation; `cpus`/`memory` scale by
   chunk type (split-window chunks get the most: 8 cpus / 16 GB).

3. **`TRANSFORM_UNMAPPED`** (`modules/transform_unmapped.nf`) — same tag/QUAL
   transform, applied once per sample to unmapped reads (`samtools view -f 4`), run
   outside the windowing/chunk system.

4. **`MERGE_SAMPLE`** (`modules/merge_sample.nf`) — reassembles all region chunks (in
   genome order) plus the unmapped chunk into one indexed CRAM via `samtools cat`, and
   sums per-chunk dropped-read counts into `<sample_id>.dropped_reads_count.txt`.

Every process shares one container image, `params.pipeline_container`
(`ghcr.io/rhassaine/samtools-parallel-gawk:1.22.1-20220722`): `samtools=1.22.1` +
`parallel=20220722` (pinned — required for non-interactive `--will-cite` use) + `gawk`
+ `procps-ng` (needed by Nextflow's task metrics collection). `USER root` is required
in the Dockerfile because Google Batch cannot mount its work dir for a non-root
container user.

### Dropping crash-pattern reads (`--strip_problematic_reads`)

Default `true` (set in `nextflow.config`). When on, the transform awk script drops
reads matching the crash-pattern shape — nonzero head, genuinely empty duplex
(`YC:Z:9++`) — instead of transforming and keeping them, checked using the *original*
pre-transform head value (a head that was originally `"0"` is a different, spec-valid
case and unaffected). Drop counts are computed as `(lines in - lines out)` in each
chunk's single-threaded *outer* shell script, not by a counter inside `awk` — multiple
awk workers run concurrently per chunk via GNU parallel, so an in-awk counter would
race.

### Two invariants not to "simplify" away

- **POS restriction on split-window chunks** (`transform_region.nf`, the `wstart`/`wend`
  awk guard): `samtools view file contig:start-end` returns any read that *overlaps*
  the interval, not just reads that start inside it. Without the POS filter, a read
  spanning a window boundary gets transformed and written out twice across two chunks.
- **Chunk ordering at merge**: `samtools cat` does not re-sort — input order is output
  order. `main.nf` attaches a `chunk_index` at the `flatMap` step and re-sorts by it
  (`groupTuple` + `transpose().sort`) before `MERGE_SAMPLE`, since parallel chunks
  finish in arbitrary order.

### Why `ref` is a separate `path ref` input, not `val(ref)`

`val(ref)` never triggers file staging — fine when there's nothing to stage, but it
also means a real CRAM reference never gets staged onto GCP Batch VMs. This pipeline
always needs a real reference (it always produces CRAM output), so `ref` is declared as
its own `path ref` process input, using `[]` (not a nonexistent-file placeholder) for
the absent case. `main.nf` joins channels by `sample_id` before splitting into
positional `(main-tuple, ref)` arguments per process call, rather than deriving two
independently-timed channels and hoping their order lines up.
