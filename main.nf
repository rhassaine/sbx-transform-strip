#!/usr/bin/env nextflow

/*
 * YC tag / QUAL old->new format transform pipeline
 *
 * For each sample (old-format BAM/CRAM), splits the genome into intervals
 * (three-tier logic: large contigs split into windows, medium "real"
 * chromosomes get their own chunk, tiny ALT/HLA/decoy scaffolds get
 * batched), transforms each chunk (YC tag dash->plus convention, QUAL
 * byte remap: ~->H, 3->7, !->&), then concatenates all chunks back into
 * one indexed, genome-ordered CRAM per sample.
 *
 * If --strip_problematic_reads is set, reads matching the crash-pattern
 * shape (nonzero head, genuinely empty duplex -- YC:Z:390++) are dropped
 * entirely rather than transformed. Default is off, preserving plain
 * transform behavior unless explicitly requested. Drop counts are
 * summed across all chunks per sample and reported in
 * <sample_id>.dropped_reads_count.txt alongside the transformed CRAM.
 *
 * Split-window chunks are additionally restricted by POS to keep only
 * reads that actually START in that window (see TRANSFORM_REGION).
 *
 * ref is staged as its own `path ref` process input wherever needed, not
 * bundled into the main tuple (see README for why).
 *
 * TRANSFORM_REGION runs its per-record logic via GNU parallel
 * (--pipe -L 200000 --keep-order), pinned to parallel=20220722 (see
 * README for why this specific version is required).
 *
 * Params (defaults in nextflow.config):
 *   input, window_size, small_contig_threshold, small_contig_batch,
 *   strip_problematic_reads, threads, outdir, pipeline_container
 */

nextflow.enable.dsl=2

include { MAKE_WINDOWS       } from './modules/make_windows.nf'
include { TRANSFORM_REGION   } from './modules/transform_region.nf'
include { TRANSFORM_UNMAPPED } from './modules/transform_unmapped.nf'
include { MERGE_SAMPLE       } from './modules/merge_sample.nf'

workflow {

    if( !params.input )
        error "Provide --input path/to/input.csv"

    ch_samples = Channel
        .fromPath(params.input)
        .splitCsv(header: true)
        .map { row ->
            def ref = row.ref_path?.trim() ? file(row.ref_path, checkIfExists: false) : []
            def explicit_idx = row.index_path?.trim() ? file(row.index_path, checkIfExists: false) : null
            tuple(row.sample_id, file(row.file_path, checkIfExists: false), row.file_type.trim().toLowerCase(), ref, explicit_idx)
        }

    ch_samples_with_index = ch_samples.map { sample_id, f, type, ref, explicit_idx ->
        def idx = explicit_idx ?: (type == 'cram' ? file("${f}.crai", checkIfExists: false) : file("${f}.bai", checkIfExists: false))
        tuple(sample_id, f, idx, type, ref)
    }

    MAKE_WINDOWS(ch_samples_with_index.map { sample_id, f, idx, type, ref -> tuple(sample_id, f, idx, type) })

    ch_regions = MAKE_WINDOWS.out.windows
        .flatMap { sample_id, f, idx, type, windows_file ->
            def lines = windows_file.readLines()
            lines.withIndex().collect { region, i ->
                tuple(sample_id, f, idx, type, region, i)
            }
        }

    ch_ref_by_sample = ch_samples_with_index.map { sample_id, f, idx, type, ref -> tuple(sample_id, ref) }

    ch_regions_with_ref = ch_regions.combine(ch_ref_by_sample, by: 0)

    TRANSFORM_REGION(
        ch_regions_with_ref.map { sample_id, f, idx, type, region, i, ref -> tuple(sample_id, f, idx, type, region, i) },
        ch_regions_with_ref.map { sample_id, f, idx, type, region, i, ref -> ref }
    )

    TRANSFORM_UNMAPPED(
        ch_samples_with_index.map { sample_id, f, idx, type, ref -> tuple(sample_id, f, idx, type) },
        ch_samples_with_index.map { sample_id, f, idx, type, ref -> ref }
    )

    ch_sorted_chunks = TRANSFORM_REGION.out.chunks
        .groupTuple()
        .map { sample_id, indices, crams ->
            def pairs = [indices, crams].transpose().sort { it[0] }
            tuple(sample_id, pairs.collect { it[1] })
        }

    // dropped-count files don't need genome ordering (just summed per
    // sample), but DO need to stay correctly keyed to their own sample --
    // group by sample_id (groupTuple), not a global .collect() across
    // every sample, which would incorrectly pool everyone's counts
    // together and hand the same pooled total to every sample's merge
    ch_dropped_counts_per_sample = TRANSFORM_REGION.out.dropped_counts
        .mix(TRANSFORM_UNMAPPED.out.dropped_counts)
        .groupTuple()

    ch_merge_input = ch_sorted_chunks
        .join(TRANSFORM_UNMAPPED.out.unmapped_cram)
        .join(ch_dropped_counts_per_sample)

    MERGE_SAMPLE(
        ch_merge_input.map { sample_id, region_crams, unmapped_cram, dropped_files -> tuple(sample_id, region_crams, unmapped_cram) },
        ch_merge_input.map { sample_id, region_crams, unmapped_cram, dropped_files -> dropped_files }
    )
}
