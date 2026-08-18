process TRANSFORM_REGION {
    tag "${sample_id}:chunk${chunk_index}"
    label 'yc_transform_chunk'
    container params.pipeline_container
    cpus {
        (region ==~ /^[^\s]+:[0-9]+-[0-9]+$/) ? 8 : (region.contains(' ') ? 2 : 4)
    }
    memory {
        (region ==~ /^[^\s]+:[0-9]+-[0-9]+$/) ? '16 GB' : (region.contains(' ') ? '4 GB' : '8 GB')
    }

    input:
    tuple val(sample_id), path(bam_or_cram), path(index), val(file_type), val(region), val(chunk_index)
    path ref

    output:
    tuple val(sample_id), val(chunk_index), path("${sample_id}.chunk${chunk_index}.transformed.cram"), emit: chunks
    tuple val(sample_id), path("${sample_id}.chunk${chunk_index}.dropped_count.txt"), emit: dropped_counts

    script:
    def ref_flag = ref ? "-T ${ref}" : ''
    def out_name = "${sample_id}.chunk${chunk_index}.transformed.cram"
    def is_split_window = (region ==~ /^[^\s]+:[0-9]+-[0-9]+$/)
    def wstart = is_split_window ? region.tokenize(':')[1].tokenize('-')[0] : '1'
    def wend   = is_split_window ? region.tokenize(':')[1].tokenize('-')[1] : '999999999999'
    def strip_flag = params.strip_problematic_reads ? 1 : 0
    """
    set -euo pipefail
    export LC_ALL=C

    # Crash-pattern reads (nonzero head, genuinely empty duplex -- the
    # YC:Z:390++ shape) are dropped by default, rather than transformed,
    # controlled by --strip_problematic_reads flag (default ON -- set to
    # false to transform and keep these reads instead).
    #
    # Drop count is computed as (input lines - output lines) in the
    # OUTER script, not tracked by an awk-internal counter -- parallel
    # runs multiple CONCURRENT awk worker processes per chunk, so any
    # counter written from inside awk itself would race across workers.
    # A single before/after line count in this single-threaded outer
    # script has no such race.
    #
    # QUAL remap fix: "\\\\&" (reaching awk as two literal backslashes +
    # ampersand) uses ONLY the universally-recognized \\\\ escape, so awk's
    # string-literal parser unambiguously produces "\\&" reaching gsub,
    # regardless of implementation. The previous single-backslash form
    # relied on undefined behavior for an UNRECOGNIZED escape sequence --
    # confirmed on the real production image to silently drop the
    # backslash, causing gsub to fall back to its "insert matched text"
    # meta-meaning for bare "&", making the '!' -> '&' substitution a
    # silent no-op. Verified fixed directly against the real container.
    cat > transform.awk << 'AWK_EOF'
BEGIN{OFS="\t"}
{
  if (\$4 < s || \$4 > e) next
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
  print
}
AWK_EOF

    cat > run_chunk.sh << WRAPPER_EOF
#!/bin/sh
exec awk -v s=${wstart} -v e=${wend} -v strip=${strip_flag} -f transform.awk
WRAPPER_EOF
    chmod +x run_chunk.sh

    echo "[1/4] \$(date '+%H:%M:%S') Extracting header ..."
    samtools view -H ${bam_or_cram} > header.sam

    echo "[2/4] \$(date '+%H:%M:%S') Decoding body ..."
    samtools view -@ ${task.cpus} ${ref_flag} ${bam_or_cram} ${region} > body_input.sam
    input_count=\$(wc -l < body_input.sam)

    echo "[3/4] \$(date '+%H:%M:%S') Transforming body (parallel -j ${task.cpus}) ..."
    parallel --will-cite --pipe --block-size 250M -L 200000 -j ${task.cpus} --keep-order sh run_chunk.sh < body_input.sam > body.sam
    output_count=\$(wc -l < body.sam)
    dropped=\$((input_count - output_count))
    echo "\$dropped" > ${sample_id}.chunk${chunk_index}.dropped_count.txt
    echo "[3/4] \$(date '+%H:%M:%S') Input: \$input_count  Output: \$output_count  Dropped: \$dropped"

    echo "[4/4] \$(date '+%H:%M:%S') Re-encoding to CRAM ..."
    # PINNED TO CRAM VERSION 3.0: samtools >= 1.22 DEFAULTS TO WRITING CRAM 3.1,
    # BUT REDUX 2.0 (AUGUST 2026) DOES NOT SUPPORT ANY CRAM VERSION ABOVE 3.0.
    # DO NOT DROP --output-fmt-option version=3.0.
    cat header.sam body.sam | samtools view -@ ${task.cpus} -C --output-fmt-option version=3.0 ${ref_flag} -o ${out_name} -
    """
}
