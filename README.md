# yc-tag-transform

Nextflow pipeline to convert old-format SBX BAM/CRAM files (dash-delimited
YC tag, categorical QUAL scheme) to the new convention (plus-delimited YC
tag, Q5/Q22/Q39 QUAL scheme), across a cohort, in parallel both across
samples and across genomic regions within each sample.

## What it does

For each sample:

1. **`MAKE_WINDOWS`** -- derives genomic chunks from the sample's own
   `@SQ` header. Three-tier split:
   - contigs `> window_size` -> split into `contig:start-end` windows
   - contigs `> small_contig_threshold` (real chromosomes just under the
     window size, e.g. chr16-22) -> own dedicated chunk, unsplit
   - contigs `<= small_contig_threshold` (tiny ALT/HLA/decoy scaffolds --
     a reference can have thousands) -> batched together
2. **`TRANSFORM_REGION`** / **`TRANSFORM_UNMAPPED`** -- per chunk: decode,
   apply the YC tag + QUAL transform, re-encode to a small CRAM.
   `TRANSFORM_REGION` runs the transform via GNU parallel
   (`--pipe -L 200000 --keep-order`) so the otherwise-single-threaded
   `awk` transform actually uses the task's full cpu allocation, using a
   Wave-provisioned container (`conda 'samtools parallel gawk'`) rather
   than a manually pre-built image. `cpus`/`memory` scale by chunk type
   (large split-window chunks get more than small batched ones).
3. **`MERGE_SAMPLE`** -- reassembles all of a sample's chunks, in genome
   order, into one final indexed CRAM via `samtools cat`.

## Container: one image, all four processes

Every process uses the same `params.pipeline_container`
(`ghcr.io/rhassaine/samtools-parallel-gawk:1.22.1-20220722`) --
`samtools=1.22.1` + `parallel=20220722` + `gawk`, built from a
`Dockerfile` (`FROM mambaorg/micromamba`) via GitHub Actions, pushed to
GHCR on every change.

`parallel` is pinned to `20220722` deliberately: leaving it unversioned
resolves to conda-forge's latest build (parallel's version numbers are
release dates), which had a real regression breaking `--pipe` entirely,
for any command. Confirmed via a 20,000-record/100-block/8-worker test
diffed byte-for-byte against a serial baseline once pinned to a mature
release.

Not using Nextflow's Wave integration here -- it works for provisioning
this package combo, but with `wave.enabled=true` set pipeline-wide, every
*other* process (plain `container` directive) failed with
`container: 'null'`, even though the param itself resolved correctly via
`nextflow config` (matches nextflow-io/nextflow#3965). One permanent
image avoids the interaction entirely.

`--will-cite` is required for non-interactive `parallel` use.

## Optional: dropping crash-pattern reads instead of transforming them

By default (`--strip_problematic_reads true`), the transform drops reads
matching the crash-pattern shape (nonzero head, genuinely empty duplex --
`YC:Z:9++`) entirely, rather than transforming and keeping them. Set
`--strip_problematic_reads false` to transform and keep these reads
instead. The check happens in the same pass as the transform itself
(no separate decode/recompress cycle needed), using the *original*
pre-transform head value -- a head that was originally `"0"` is a
different, spec-valid case (not this pattern) and is never affected by
this flag.

Drop counts are computed as (lines in - lines out) around the transform
step in each chunk's own single-threaded outer script, not by a counter
inside the awk transform itself -- `TRANSFORM_REGION` runs multiple
*concurrent* awk workers per chunk via GNU parallel, so any counter
written from inside awk would race across those workers. Per-chunk counts
are summed per sample in `MERGE_SAMPLE` and written to
`<sample_id>.dropped_reads_count.txt` alongside the transformed CRAM.

## Two correctness details worth understanding before changing this

**Chunk-boundary POS restriction.** `samtools view file contig:start-end`
returns any read that *overlaps* that interval, not just reads that start
inside it. Without correction, a read spanning a window boundary would be
transformed and written out **twice**. `TRANSFORM_REGION` fixes this by
keeping only reads whose `POS` actually falls within that specific
window's declared range (a no-op, wide-bounds filter for non-split-window
chunks). Confirmed as a real, measurable effect during related work on
this project (a ~3,400-read discrepancy against `idxstats` ground truth,
and thousands of exact duplicate rows in a coordinates file, both traced
to this exact overlap behavior) -- not a hypothetical concern.

**Genome-order preservation at merge time.** `samtools cat` does not
re-sort -- whatever order you hand it files in is the order records end
up in the output. Since chunks run in parallel and can finish in any
order, `main.nf` attaches a `chunk_index` (position in `windows.txt`) to
each region as it fans out, and re-sorts by that index before merging,
with the transformed-unmapped chunk always appended last.

## Why `ref` is staged as its own process input, not bundled into the
## main tuple

Passing `ref` as `val(ref)` avoids Nextflow trying to stage a
placeholder for absent references, but it *also* silently prevents
Nextflow from staging a REAL reference file onto GCP Batch VMs for CRAM
samples -- samtools running inside a Batch task container can't be
assumed to reach an arbitrary `gs://` path on its own. `ref` is declared
as its own `path ref` process input wherever it's actually used, with an
empty list `[]` (not a nonexistent-file placeholder) passed for samples
with no reference -- though in practice this pipeline always needs a real
reference, since it always produces CRAM output regardless of input
format.

`main.nf` explicitly joins channels by `sample_id` before splitting into
positional (main-tuple, ref) arguments for each process call, rather than
deriving two independently-timed channels and hoping their emission order
happens to line up -- the latter is a real correctness risk given tasks
run in parallel and can finish in any order.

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

`ref_path` is required for every sample, including BAM input -- this
pipeline always produces CRAM output, and CRAM encoding needs a reference
regardless of what format the input was. `index_path` is optional (falls
back to deriving `<file_path>.bai`/`.crai` if left blank).

## Outputs

`--outdir` (default `results/`), per sample:
- `<sample_id>.transformed.cram`
- `<sample_id>.transformed.cram.crai`
- `<sample_id>.dropped_reads_count.txt` (always written, `0` if
  `--strip_problematic_reads` is set to false)

## Status

Every individual piece (transform logic, chunking, POS-boundary fix,
ref-staging pattern, GNU-parallel invocation, Wave container spec) has
been validated independently -- some via direct testing against real
data or real infrastructure, some via careful manual verification where
direct testing wasn't possible in the development environment (see git
history / prior discussion for specifics on which). This specific
assembled pipeline should still be smoke-tested on one small sample
before running at full cohort scale.
