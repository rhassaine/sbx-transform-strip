process TRANSFORM_UNMAPPED {
    tag "${sample_id}:unmapped"
    label 'yc_transform_chunk'
    container params.pipeline_container
    cpus 8
    memory '16 GB'

    input:
    tuple val(sample_id), path(bam_or_cram), path(index), val(file_type)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.unmapped.transformed.cram"), emit: unmapped_cram
    tuple val(sample_id), path("${sample_id}.unmapped.dropped_count.txt"), emit: dropped_counts

    script:
    def ref_flag = ref ? "-T ${ref}" : ''
    def strip_flag = params.strip_problematic_reads ? 1 : 0
    """
    set -euo pipefail
    export LC_ALL=C

    # Streams decode -> transform -> encode in one pipe, no full-size SAM
    # on scratch disk; pipefail fails the task on any stage's failure.
    # The transform awk here is ONE process (no parallel), so it can count
    # its own body reads in/out (END -> in.n / out.n) without racing.

    echo "\$(date '+%H:%M:%S') Decoding, transforming and re-encoding unmapped reads to CRAM ..."

    # QUAL remap fix: "\\\\&" (portable, only the universally-recognized
    # \\\\ escape) -- see transform_region.nf for full detail; confirmed
    # on the real production image that the single-backslash form
    # silently failed to remap '!' to '&'.
    # PINNED TO CRAM VERSION 3.0: samtools >= 1.22 DEFAULTS TO WRITING CRAM 3.1,
    # BUT REDUX 2.0 (AUGUST 2026) DOES NOT SUPPORT ANY CRAM VERSION ABOVE 3.0.
    # DO NOT DROP --output-fmt-option version=3.0.
    samtools view -h -@ ${task.cpus} -f 4 ${ref_flag} ${bam_or_cram} \\
      | awk -v strip=${strip_flag} 'BEGIN{OFS="\t"}
      /^@/ {print; next}
      {
        nin++
        if (\$11 != "*") {
          gsub(/~/, "H", \$11)
          gsub(/3/, "7", \$11)
          gsub(/!/, "\\\\&", \$11)
        }
        for (i=12; i<=NF; i++) {
          if (\$i ~ /^YC:Z:/) {
            split(substr(\$i,6), p, "-")
            n = 0
            for (k in p) n++
            head_orig = p[1]
            tail_orig = p[n]
            duplex = p[2]
            for (k=3; k<n; k++) duplex = duplex "-" p[k]

            if (strip == 1 && head_orig != "0" && duplex == "") next

            head = head_orig
            tail = tail_orig
            if (head == "0") head = ""
            if (tail == "0") tail = ""
            \$i = "YC:Z:" head "+" duplex "+" tail
          }
        }
        nout++
        print
      }
      END {print nin+0 > "in.n"; print nout+0 > "out.n"}' \\
      | samtools view -@ ${task.cpus} -C --output-fmt-option version=3.0 ${ref_flag} -o ${sample_id}.unmapped.transformed.cram -

    input_count=\$(cat in.n)
    output_count=\$(cat out.n)
    dropped=\$((input_count - output_count))
    echo "\$dropped" > ${sample_id}.unmapped.dropped_count.txt
    echo "Unmapped -- Input: \$input_count  Output: \$output_count  Dropped: \$dropped"
    """
}
