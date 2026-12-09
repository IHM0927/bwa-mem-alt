version 1.0

# =============================================================================
# illumina_bwamem_align_count.wdl
#
# General-purpose Illumina short-read alignment workflow using BWA-MEM.
# Optionally performs Picard duplicate marking and featureCounts quantification.
#
# Suitable for: RNA-Seq, DNA-Seq, WGS, amplicon, ChIP-Seq, or any paired-end
# Illumina short-read data requiring alignment to a reference genome.
#
# Minimal usage (alignment only):
#   Provide: read1_trimmed, read2_trimmed, sample_ids, reference_fasta, reference_alt
#   All other inputs have sensible defaults or are optional.
#
# Full RNA-Seq usage:
#   Additionally provide: reference_annotation
#   Set: strandness, feature_type, attribute_type, annotation_format
#
# Author: aa2084 (MGH)
# =============================================================================

workflow illumina_bwamem_align_count {

  meta {
    description: "General-purpose Illumina short-read alignment with BWA-MEM, optional Picard duplicate marking, and optional featureCounts quantification. Suitable for RNA-Seq, DNA-Seq, WGS, amplicon, and ChIP-Seq."
  }

  input {

    # -------------------------------------------------------------------------
    # Required: per-sample inputs (scatter)
    # Map to Terra data table columns e.g. this.read1_trimmed
    # -------------------------------------------------------------------------
    Array[File]   read1_trimmed
    Array[File]   read2_trimmed
    Array[String] sample_ids

    # -------------------------------------------------------------------------
    # Required: reference genome
    # -------------------------------------------------------------------------
    File   reference_fasta
    File   reference_alt

    # -------------------------------------------------------------------------
    # Optional: annotation file for featureCounts quantification
    # If not provided, featureCounts is skipped and only BAMs are produced.
    # -------------------------------------------------------------------------
    File?  reference_annotation

    # -------------------------------------------------------------------------
    # Alignment parameters
    # -------------------------------------------------------------------------
    Int     mapq_min              = 20       # Min MAPQ to retain. 0=no filter, 20=default, 30=strict
    Boolean mark_secondary        = true     # BWA -M: mark split hits as secondary (Picard compat)
    String  samtools_filter_flags = "0x904"  # samtools view -F: excludes unmapped/secondary/supplementary
                                             # Set to "0" to disable all filtering
    String  bwa_extra_args        = ""       # Passthrough for any additional BWA-MEM flags
    Boolean count_input_reads     = false    # Count R1/R2 reads before alignment (slow for WGS)

    # -------------------------------------------------------------------------
    # Duplicate handling
    # skip_markdup=true: skip MarkDuplicates entirely (e.g. amplicon data)
    # remove_duplicates=true: remove rather than mark (not recommended for RNA-Seq)
    # -------------------------------------------------------------------------
    Boolean skip_markdup          = false
    Boolean remove_duplicates     = false

    # -------------------------------------------------------------------------
    # featureCounts parameters (only used if reference_annotation is provided)
    # -------------------------------------------------------------------------
    String  strandness            = "2"        # 0=unstranded, 1=sense, 2=antisense (reverse-stranded)
    String  feature_type          = "CDS"      # CDS for bacteria, exon for eukaryotes
    String  attribute_type        = "locus_tag" # locus_tag (bacteria GFF), gene_id (eukaryote GTF)
    String  annotation_format     = "GFF"      # GFF or GTF
    Boolean paired_end_counting   = true       # -p: paired-end counting mode
    Boolean require_both_mates    = true       # -B: both mates must map (only if paired_end_counting)
    Boolean count_chimeric        = false      # if false, discard chimeric pairs (-C flag)
    Boolean ignore_duplicates     = true       # --ignoreDup: ignore Picard-flagged duplicates
    Boolean fraction_counting     = false      # --fraction: fractional counting for multi-mappers
    Int     min_overlap           = 1          # --minOverlap: min bases overlapping a feature
    String  output_prefix         = "counts"   # prefix for count matrix output filename

    # -------------------------------------------------------------------------
    # Compute resources (independently overridable per task)
    # *_preemptible: number of preemptible attempts before falling back to a
    #                non-preemptible VM. 0 = always non-preemptible.
    #                Long-running tasks (WGS alignment, MarkDuplicates) are
    #                safer at 0, since a preemption discards hours of work.
    # *_max_retries: automatic retries after a NON-preemption failure (same
    #                settings). Deterministic failures (e.g. disk full) fail
    #                identically every time, so 0 avoids paying for repeats.
    #                Use 1 if you want protection against transient errors.
    # *_disk_gb:     leave blank to size the disk from the input files
    #                automatically; set a number to force a fixed size.
    # -------------------------------------------------------------------------
    Int    index_cpu              = 2
    Int    index_mem_gb           = 8
    Int    index_disk_gb          = 50
    Int    index_preemptible      = 1
    Int    index_max_retries      = 1

    Int    align_cpu              = 16
    Int    align_mem_gb           = 32
    Int?   align_disk_gb                    # blank = auto: FASTQ size x align_disk_multiplier + 50
    Float  align_disk_multiplier  = 4.0
    Int    align_preemptible      = 0
    Int    align_max_retries      = 0

    Int    markdup_cpu            = 4
    Int    markdup_mem_gb         = 16
    Int?   markdup_disk_gb                  # blank = auto: BAM size x markdup_disk_multiplier + 30
    Float  markdup_disk_multiplier = 2.5
    Int    markdup_preemptible    = 0
    Int    markdup_max_retries    = 0

    Int    count_cpu              = 16
    Int    count_mem_gb           = 32
    Int    count_disk_gb          = 200
    Int    count_preemptible      = 0
    Int    count_max_retries      = 0

    # -------------------------------------------------------------------------
    # Docker images (overridable for version pinning or air-gapped environments)
    # -------------------------------------------------------------------------
    String bwa_docker             = "staphb/bwa:0.7.19"
    String picard_docker          = "staphb/picard:3.1.0"
    String subread_docker         = "biocontainers/subread:2.0.3--h9f5acd7_0"
  }

  # ---------------------------------------------------------------------------
  # Task 1: Build BWA index (once per workflow run)
  # ---------------------------------------------------------------------------
  call bwa_index {
    input:
      reference_fasta = reference_fasta,
      cpu             = index_cpu,
      memory          = index_mem_gb,
      disk_size       = index_disk_gb,
      docker          = bwa_docker,
      preemptible     = index_preemptible,
      max_retries     = index_max_retries
  }

  # ---------------------------------------------------------------------------
  # Tasks 2-3: Align + optionally mark duplicates (scattered per sample)
  # ---------------------------------------------------------------------------
  scatter (i in range(length(sample_ids))) {

    call bwa_mem {
      input:
        read1                 = read1_trimmed[i],
        read2                 = read2_trimmed[i],
        samplename            = sample_ids[i],
        reference_fasta       = reference_fasta,
        reference_alt         = reference_alt,
        index_amb             = bwa_index.index_amb,
        index_ann             = bwa_index.index_ann,
        index_bwt             = bwa_index.index_bwt,
        index_pac             = bwa_index.index_pac,
        index_sa              = bwa_index.index_sa,
        mapq_min              = mapq_min,
        mark_secondary        = mark_secondary,
        samtools_filter_flags = samtools_filter_flags,
        extra_args            = bwa_extra_args,
        count_input_reads     = count_input_reads,
        cpu                   = align_cpu,
        memory                = align_mem_gb,
        disk_size             = align_disk_gb,
        disk_multiplier       = align_disk_multiplier,
        docker                = bwa_docker,
        preemptible           = align_preemptible,
        max_retries           = align_max_retries
    }

    # Run MarkDuplicates only if skip_markdup=false (default)
    if (!skip_markdup) {
      call mark_duplicates {
        input:
          input_bam         = bwa_mem.bam,
          input_bai         = bwa_mem.bai,
          samplename        = sample_ids[i],
          remove_duplicates = remove_duplicates,
          cpu               = markdup_cpu,
          memory            = markdup_mem_gb,
          disk_size         = markdup_disk_gb,
          disk_multiplier   = markdup_disk_multiplier,
          docker            = picard_docker,
          preemptible       = markdup_preemptible,
          max_retries       = markdup_max_retries
      }
    }
  }

  # ---------------------------------------------------------------------------
  # Task 4: featureCounts — only runs if reference_annotation is provided
  # Uses markdup BAMs if available, otherwise falls back to aligned BAMs
  # ---------------------------------------------------------------------------
  if (defined(reference_annotation)) {

    # Select BAMs: prefer markdup output, fall back to aligned BAMs
    Array[File] bams_for_counting = if (!skip_markdup)
      then select_all(mark_duplicates.markdup_bam)
      else bwa_mem.bam

    call featurecounts {
      input:
        input_bams           = bams_for_counting,
        reference_annotation = select_first([reference_annotation]),
        strandness           = strandness,
        feature_type         = feature_type,
        attribute_type       = attribute_type,
        annotation_format    = annotation_format,
        paired_end           = paired_end_counting,
        require_both_mates   = require_both_mates,
        count_chimeric       = count_chimeric,
        ignore_duplicates    = ignore_duplicates,
        fraction_counting    = fraction_counting,
        min_overlap          = min_overlap,
        output_prefix        = output_prefix,
        cpu                  = count_cpu,
        memory               = count_mem_gb,
        disk_size            = count_disk_gb,
        docker               = subread_docker,
        preemptible          = count_preemptible,
        max_retries          = count_max_retries
    }
  }

  # ---------------------------------------------------------------------------
  # Workflow outputs
  # ---------------------------------------------------------------------------
  output {
    # Per-sample: always produced
    Array[File]   aligned_bams           = bwa_mem.bam
    Array[File]   aligned_bais           = bwa_mem.bai
    Array[File]   flagstats              = bwa_mem.flagstat
    Array[String] bwa_versions           = bwa_mem.bwa_version
    Array[String] samtools_versions      = bwa_mem.samtools_version

    # Per-sample: only if skip_markdup=false
    Array[File?]  markdup_bams           = mark_duplicates.markdup_bam
    Array[File?]  markdup_bais           = mark_duplicates.markdup_bai
    Array[File?]  dup_metrics            = mark_duplicates.metrics_file

    # Workflow-level: only if reference_annotation provided
    File?         count_matrix           = featurecounts.count_matrix
    File?         featurecounts_summary  = featurecounts.summary
  }
}


# =============================================================================
# TASK: bwa_index
# Builds BWA index from reference FASTA. Runs once per workflow execution.
# =============================================================================
task bwa_index {
  input {
    File   reference_fasta
    Int    cpu         = 2
    Int    memory      = 8
    Int    disk_size   = 50
    String docker      = "staphb/bwa:0.7.19"
    Int    preemptible = 1
    Int    max_retries = 1
  }

  command <<<
    set -euo pipefail
    date | tee DATE
    echo "BWA $(bwa 2>&1 | grep Version)" | tee BWA_VERSION

    cp ~{reference_fasta} reference.fasta
    bwa index reference.fasta
  >>>

  output {
    File   index_amb   = "reference.fasta.amb"
    File   index_ann   = "reference.fasta.ann"
    File   index_bwt   = "reference.fasta.bwt"
    File   index_pac   = "reference.fasta.pac"
    File   index_sa    = "reference.fasta.sa"
    String bwa_version = read_string("BWA_VERSION")
  }

  runtime {
    docker:      docker
    memory:      memory + " GB"
    cpu:         cpu
    disks:       "local-disk " + disk_size + " SSD"
    disk:        disk_size + " GB"
    preemptible: preemptible
    maxRetries:  max_retries
  }
}


# =============================================================================
# TASK: bwa_mem
# Aligns paired-end FASTQs, filters, and sorts output BAM.
# =============================================================================
task bwa_mem {
  input {
    File    read1
    File    read2
    String  samplename
    File    reference_fasta
    File    reference_alt
    File    index_amb
    File    index_ann
    File    index_bwt
    File    index_pac
    File    index_sa
    Int     mapq_min              = 20
    Boolean mark_secondary        = true
    String  samtools_filter_flags = "0x904"
    String  extra_args            = ""
    Boolean count_input_reads     = false
    Int     cpu                   = 16
    Int     memory                = 32
    Int?    disk_size
    Float   disk_multiplier       = 4.0
    String  docker                = "staphb/bwa:0.7.19"
    Int     preemptible           = 0
    Int     max_retries           = 0
  }

  # Peak disk = FASTQs + sort temp files + final BAM (+ reference/index).
  # Auto size: FASTQ x multiplier + reference/index + 50 GB margin.
  Float fastq_gb  = size(read1, "GB") + size(read2, "GB")
  Float ref_gb    = size(reference_fasta, "GB") + size(index_bwt, "GB") + size(index_sa, "GB") + size(index_pac, "GB")
  Int   auto_disk = ceil(fastq_gb * disk_multiplier + ref_gb * 2) + 50
  Int   disk_gb   = select_first([disk_size, auto_disk])

  command <<<
    set -euo pipefail
    date | tee DATE
    echo "BWA $(bwa 2>&1 | grep Version)" | tee BWA_VERSION
    echo "Disk: ~{disk_gb} GB (FASTQ ~{fastq_gb} GB)" >&2
    samtools --version | head -n1 | tee SAMTOOLS_VERSION

    # Localize reference and all index files together
    cp ~{reference_fasta} reference.fasta
    cp ~{index_amb} reference.fasta.amb
    cp ~{index_ann} reference.fasta.ann
    cp ~{index_bwt} reference.fasta.bwt
    cp ~{index_pac} reference.fasta.pac
    cp ~{index_sa}  reference.fasta.sa

    cp "~{reference_alt}" reference.fasta.alt
    # Load the same on-disk index with no reads before processing the sample.
    bwa mem -v 3 reference.fasta /dev/null > /dev/null 2> alt_check.log
    cat alt_check.log >&2
    if ! grep -Eq 'read [1-9][0-9]* ALT contigs' alt_check.log; then
      echo "BWA detected no ALT contigs. Check the reference FASTA and ALT file pair." >&2
      exit 1
    fi

    # Optional input read count QC (off by default: decompresses both FASTQs
    # in full before alignment, which adds substantial time for WGS)
    if [ "~{count_input_reads}" == "true" ]; then
      if [[ "~{read1}" == *".gz" ]]; then
        cat_cmd="zcat"
      else
        cat_cmd="cat"
      fi
      echo "R1 input reads: $("${cat_cmd}" "~{read1}" | awk 'NR%4==1' | wc -l)"
      echo "R2 input reads: $("${cat_cmd}" "~{read2}" | awk 'NR%4==1' | wc -l)"
    fi

    # Build optional flag arrays — bash arrays safely handle empty/absent flags
    # without the word-splitting risk of unquoted shell variables (SC2086)
    bwa_optional_flags=()
    if [ "~{mark_secondary}" == "true" ]; then
      bwa_optional_flags+=("-M")
    fi

    # extra_args passthrough — split on whitespace into array elements
    extra_args_array=()
    if [ -n "~{extra_args}" ]; then
      read -r -a extra_args_array <<< "~{extra_args}"
    fi

    for arg in "${extra_args_array[@]}"; do
      if [[ "$arg" == "-j" ]]; then
        echo "Remove -j from bwa_extra_args to keep ALT-aware mapping enabled." >&2
        exit 1
      fi
    done

    samtools_filter_flags=()
    if [ "~{samtools_filter_flags}" != "0" ]; then
      samtools_filter_flags+=("-F" "~{samtools_filter_flags}")
    fi

    # Align -> filter -> sort in a single pipe.
    # Filtering before sorting means only one BAM (the filtered one) is ever
    # written to disk, roughly halving peak disk usage compared with writing
    # an unfiltered sorted BAM first. Output is identical.
    bwa mem \
      -t ~{cpu} \
      "${bwa_optional_flags[@]+"${bwa_optional_flags[@]}"}" \
      -R "@RG\tID:~{samplename}\tSM:~{samplename}\tPL:ILLUMINA\tLB:~{samplename}\tPU:~{samplename}" \
      "${extra_args_array[@]+"${extra_args_array[@]}"}" \
      reference.fasta \
      "~{read1}" \
      "~{read2}" | \
    samtools view \
      -@ 4 \
      "${samtools_filter_flags[@]+"${samtools_filter_flags[@]}"}" \
      -q ~{mapq_min} \
      -u - | \
    samtools sort \
      -@ ~{cpu} \
      -T ./sort_tmp \
      -o ~{samplename}.sorted.filtered.bam -

    samtools index ~{samplename}.sorted.filtered.bam
    samtools flagstat ~{samplename}.sorted.filtered.bam | tee ~{samplename}.flagstat.txt
  >>>

  output {
    File   bam              = "~{samplename}.sorted.filtered.bam"
    File   bai              = "~{samplename}.sorted.filtered.bam.bai"
    File   flagstat         = "~{samplename}.flagstat.txt"
    String bwa_version      = read_string("BWA_VERSION")
    String samtools_version = read_string("SAMTOOLS_VERSION")
  }

  runtime {
    docker:      docker
    memory:      memory + " GB"
    cpu:         cpu
    disks:       "local-disk " + disk_gb + " SSD"
    disk:        disk_gb + " GB"
    preemptible: preemptible
    maxRetries:  max_retries
  }
}


# =============================================================================
# TASK: mark_duplicates
# Marks (or optionally removes) PCR/optical duplicates using Picard.
# =============================================================================
task mark_duplicates {
  input {
    File    input_bam
    File    input_bai
    String  samplename
    Boolean remove_duplicates = false
    Int     cpu               = 4
    Int     memory            = 16
    Int?    disk_size
    Float   disk_multiplier   = 2.5
    String  docker            = "staphb/picard:3.1.0"
    Int     preemptible       = 0
    Int     max_retries       = 0
  }

  # Peak disk = input BAM + output BAM (+ index/metrics)
  Int auto_disk = ceil(size(input_bam, "GB") * disk_multiplier) + 30
  Int disk_gb   = select_first([disk_size, auto_disk])

  command <<<
    set -euo pipefail
    date | tee DATE
    echo "Disk: ~{disk_gb} GB" >&2
    picard MarkDuplicates --version 2>&1 | tee PICARD_VERSION || true

    picard MarkDuplicates \
      I=~{input_bam} \
      O=~{samplename}.markdup.bam \
      M=~{samplename}.dup_metrics.txt \
      REMOVE_DUPLICATES=~{remove_duplicates} \
      ASSUME_SORT_ORDER=coordinate \
      CREATE_INDEX=true \
      VALIDATION_STRINGENCY=LENIENT

    # Normalize index filename to .bam.bai convention
    if [ -f "~{samplename}.markdup.bai" ]; then
      mv ~{samplename}.markdup.bai ~{samplename}.markdup.bam.bai
    fi
  >>>

  output {
    File   markdup_bam  = "~{samplename}.markdup.bam"
    File   markdup_bai  = "~{samplename}.markdup.bam.bai"
    File   metrics_file = "~{samplename}.dup_metrics.txt"
  }

  runtime {
    docker:      docker
    memory:      memory + " GB"
    cpu:         cpu
    disks:       "local-disk " + disk_gb + " SSD"
    disk:        disk_gb + " GB"
    preemptible: preemptible
    maxRetries:  max_retries
  }
}


# =============================================================================
# TASK: featurecounts
# Counts reads per genomic feature across all samples simultaneously.
# Produces a single merged count matrix (features x samples).
# Only called when reference_annotation is provided.
# =============================================================================
task featurecounts {
  input {
    Array[File] input_bams
    File        reference_annotation
    String      strandness          = "2"
    String      feature_type        = "CDS"
    String      attribute_type      = "locus_tag"
    String      annotation_format   = "GFF"
    Boolean     paired_end          = true
    Boolean     require_both_mates  = true
    Boolean     count_chimeric      = false
    Boolean     ignore_duplicates   = true
    Boolean     fraction_counting   = false
    Int         min_overlap         = 1
    String      output_prefix       = "counts"
    Int         cpu                 = 16
    Int         memory              = 32
    Int         disk_size           = 200
    String      docker              = "biocontainers/subread:2.0.3--h9f5acd7_0"
    Int         preemptible         = 0
    Int         max_retries         = 0
  }

  command <<<
    set -euo pipefail
    date | tee DATE
    featureCounts -v 2>&1 | grep -i "featurecounts" | tee FEATURECOUNTS_VERSION || true

    # Build optional flag arrays to avoid SC2086 word-splitting issues
    fc_flags=()
    if [ "~{paired_end}" == "true" ]; then fc_flags+=("-p"); fi
    if [ "~{paired_end}" == "true" ] && [ "~{require_both_mates}" == "true" ]; then fc_flags+=("-B"); fi
    if [ "~{count_chimeric}" == "false" ]; then fc_flags+=("-C"); fi
    if [ "~{ignore_duplicates}" == "true" ]; then fc_flags+=("--ignoreDup"); fi
    if [ "~{fraction_counting}" == "true" ]; then fc_flags+=("--fraction"); fi

    featureCounts \
      -T ~{cpu} \
      "${fc_flags[@]+"${fc_flags[@]}"}" \
      -s ~{strandness} \
      -t ~{feature_type} \
      -g ~{attribute_type} \
      -F ~{annotation_format} \
      --minOverlap ~{min_overlap} \
      -a ~{reference_annotation} \
      -o ~{output_prefix}_matrix.txt \
      ~{sep=" " input_bams}
  >>>

  output {
    File count_matrix = "~{output_prefix}_matrix.txt"
    File summary      = "~{output_prefix}_matrix.txt.summary"
  }

  runtime {
    docker:      docker
    memory:      memory + " GB"
    cpu:         cpu
    disks:       "local-disk " + disk_size + " SSD"
    disk:        disk_size + " GB"
    preemptible: preemptible
    maxRetries:  max_retries
  }
}
