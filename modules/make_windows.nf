process MAKE_WINDOWS {
    tag "$sample_id"
    container params.pipeline_container
    cpus 1
    memory '2 GB'

    input:
    tuple val(sample_id), path(bam_or_cram), path(index), val(file_type)

    output:
    tuple val(sample_id), path(bam_or_cram), path(index), val(file_type), path("${sample_id}.windows.txt"), emit: windows

    script:
    def window_size = params.window_size
    """
    set -euo pipefail

    samtools view -H ${bam_or_cram} | awk '
      /^@SQ/ {
        sn=""; ln=""
        for (i=1;i<=NF;i++) {
          if (\$i ~ /^SN:/) sn = substr(\$i,4)
          if (\$i ~ /^LN:/) ln = substr(\$i,4)
        }
        if (sn!="" && ln!="") print sn, ln
      }
    ' > contigs.tsv

    awk -v win=${window_size} -v small_thresh=${params.small_contig_threshold} -v batch=${params.small_contig_batch} '
      {
        contig=\$1; len=\$2
        if (len > win) {
          for (start=1; start<=len; start+=win) {
            end = start+win-1
            if (end>len) end=len
            print contig":"start"-"end
          }
        } else if (len > small_thresh) {
          print contig
        } else {
          buf = buf (buf=="" ? "" : " ") contig
          count++
          if (count>=batch) { print buf; buf=""; count=0 }
        }
      }
      END {
        if (buf!="") print buf
      }
    ' contigs.tsv > ${sample_id}.windows.txt
    """
}
