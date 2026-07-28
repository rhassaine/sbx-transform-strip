process MERGE_SAMPLE {
    tag "$sample_id"
    publishDir params.outdir, mode: 'copy'
    container params.samtools_container
    cpus params.threads
    memory '4 GB'

    input:
    tuple val(sample_id), path(region_crams), path(unmapped_cram)
    path(dropped_count_files)

    output:
    tuple val(sample_id), path("${sample_id}.transformed.cram"), path("${sample_id}.transformed.cram.crai"), emit: merged
    path("${sample_id}.dropped_reads_count.txt")

    script:
    def cram_list = (region_crams.collect { it.name } + unmapped_cram.name).join('\n')
    """
    set -euo pipefail
    export LC_ALL=C

    cat > catlist.txt << 'CATLIST_EOF'
${cram_list}
CATLIST_EOF

    samtools cat -o ${sample_id}.transformed.cram -b catlist.txt
    samtools index -@ ${params.threads} ${sample_id}.transformed.cram

    total_dropped=0
    for f in ${dropped_count_files.join(' ')}; do
      count=\$(cat "\$f")
      total_dropped=\$((total_dropped + count))
    done
    echo "\$total_dropped" > ${sample_id}.dropped_reads_count.txt
    echo "Total problematic reads dropped for ${sample_id}: \$total_dropped"
    """
}
