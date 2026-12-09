version 1.0

task baldur {

  input {
    String sample_id
    File input_bam
    File input_bam_index
    File mt_ref
    File mt_ref_index
    ## defaults
    Int deletion_size_limit
    Float indel_threshold
    Float snv_hard_threshold
    Float snv_soft_threshold
    Int homopolymer_limit
    Int mapq_threshold
    Int base_qual_threshold
    Int max_indel_base_qual
  }

  Int threads = 2
  Int mem_gb = 8
  Int disk_size = ceil(size(input_bam, "GB") * 4 + 10)

  command <<<
    set -euo pipefail

    baldur -l debug \
    --output-deletions \
    --small-deletion-limit ~{deletion_size_limit} \
    --large-deletion-limit ~{deletion_size_limit} \
    --indel-thresholds ~{indel_threshold} ~{indel_threshold} \
    --snv-thresholds ~{snv_hard_threshold} ~{snv_soft_threshold}  \
    --homopolymer-limit ~{homopolymer_limit} \
    -q~{mapq_threshold} -Q~{base_qual_threshold} -I~{max_indel_base_qual} \
    -T ~{mt_ref} \
    -n ~{sample_id} \
    -o ~{sample_id}.baldur \
    ~{input_bam} 

  >>>

  output {
    File baldur_vcf = "~{sample_id}.baldur.vcf.gz"
    File? baldur_dels = "~{sample_id}.baldur_del.txt"

  }

  runtime {
    cpu: threads
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_size + " SSD"
    preemptible: 1
    maxRetries: 1
    docker: "czakarian/mitoscope-baldur:1.0"
  }

}

task normalize_vcf {

  input {
    String sample_id
    File baldur_vcf
    Float snv_soft_threshold
  }

  Int threads = 1
  Int mem_gb = 2

  command <<<
    set -euo pipefail

    bcftools norm --no-version --multiallelics -both ~{baldur_vcf} \
    | bcftools norm --no-version --atomize --atom-overlaps . \
    | bcftools annotate -x INFO/DP,INFO/INDEL \
    | bcftools view --no-version -i "FMT/HPL>=~{snv_soft_threshold}" -f PASS -Oz -o ~{sample_id}.baldur.norm.vcf.gz 

    bcftools index --tbi ~{sample_id}.baldur.norm.vcf.gz  

  >>>

  output {
    File baldur_norm_vcf = "~{sample_id}.baldur.norm.vcf.gz"
    File baldur_norm_vcf_index = "~{sample_id}.baldur.norm.vcf.gz.tbi"

  }

  runtime {
    cpu: threads
    memory: mem_gb + " GB"
    preemptible: 1
    maxRetries: 1
    docker: "quay.io/biocontainers/bcftools:1.21--h3a4d415_1"
  }

}


task run_vep {

    input {
        String sample_id
        File baldur_norm_vcf
        File baldur_norm_vcf_index
        File mt_ref
        File vep_cache_dir_tar
        File vep_plugin_dir_tar
        File gnomad_vcf
        File gnomad_vcf_index
    }

    Int threads = 1
    Int mem_gb = 2

    command <<<
        set -euo pipefail

        mkdir "vep_dir"
        tar -xvf ~{vep_cache_dir_tar} -C "vep_dir" 
        tar -xvf ~{vep_plugin_dir_tar} -C "vep_dir" 

        vep --input_file ~{baldur_norm_vcf} \
        --safe \
        --cache \
        --dir_cache "vep_dir/vep" \
        --offline \
        --fork ~{threads} \
        --fasta ~{mt_ref} \
        --vcf \
        --compress_output bgzip \
        --output_file ~{sample_id}.vep.vcf.gz \
        --hgvs \
        --protein \
        --symbol \
        --biotype \
        --no_stats \
        --allow_non_variant \
        --distance 0 \
        --dir_plugins "vep_dir/vep_plugins"  \
        --plugin gnomADMt,file=~{gnomad_vcf},fields=AN:AC_hom:AC_het:AF_hom:AF_het:max_hl
            

        tabix -p vcf ~{sample_id}.vep.vcf.gz

    >>>

    output {
        File vep_vcf = "~{sample_id}.vep.vcf.gz"
        File vep_vcf_index = "~{sample_id}.vep.vcf.gz.tbi"
    }

    runtime {
        cpu: threads
        memory: mem_gb + " GB"
        preemptible: 1
        maxRetries: 1
        docker: "quay.io/biocontainers/ensembl-vep:115--pl5321h2a3209d_0"
    }
}

task add_mitomap_to_vcf {
    input {
        String sample_id
        File input_vcf
        File input_vcf_index
        File mitomap_anno_file
        File mitomap_anno_file_index
    }

    Int threads = 2
    Int mem_gb = 2

    command <<<

      echo '##INFO=<ID=MITOMAP_Disease,Number=A,Type=String,Description="MITOMAP associated diseases.">
      ##INFO=<ID=MITOMAP_Disease_Status,Number=A,Type=String,Description="MITOMAP disease status.">
      ##INFO=<ID=MITOMAP_GenBank_AC,Number=A,Type=Float,Description="MITOMAP GenBank sample count.">
      ##INFO=<ID=MITOMAP_GenBank_AF,Number=A,Type=Float,Description="MITOMAP GenBank population allele frequency.">' > header.txt
      
      bcftools annotate --no-version ~{input_vcf} \
          -c CHROM,POS,REF,ALT,INFO/MITOMAP_Disease,INFO/MITOMAP_Disease_Status,INFO/MITOMAP_GenBank_AC,INFO/MITOMAP_GenBank_AF \
          --annotations ~{mitomap_anno_file} \
          --header-lines header.txt \
          --threads ~{threads} \
          --output-type z \
          --write-index=tbi \
          --output ~{sample_id}.mt.baldur.mitomap.vcf.gz 
    >>>

    output {
        File out_vcf = "~{sample_id}.mt.baldur.mitomap.vcf.gz"
        File out_vcf_index = "~{sample_id}.mt.baldur.mitomap.vcf.gz.tbi"
    }

    runtime {
        cpu: threads
        memory: mem_gb + " GB"
        preemptible: 1
        maxRetries: 1
        docker: "quay.io/biocontainers/bcftools:1.21--h3a4d415_1"
    }
}

task add_helix_to_vcf {
    input {
        String sample_id
        File input_vcf
        File input_vcf_index
        File helix_anno_file
        File helix_anno_file_index
    }

    Int threads = 2
    Int mem_gb = 2

    command <<<

      echo '##INFO=<ID=Helix_Counts_Hom,Number=A,Type=String,Description="HelixMTdb homoplasmic population sample count.">
      ##INFO=<ID=Helix_AF_Hom,Number=A,Type=String,Description="HelixMTdb homoplasmic population allele frequency.">
      ##INFO=<ID=Helix_Counts_Het,Number=A,Type=String,Description="HelixMTdb heteroplasmic population sample count.">
      ##INFO=<ID=Helix_AF_Het,Number=A,Type=String,Description="HelixMTdb heteroplasmic population allele frequency.">
      ##INFO=<ID=Helix_max_ARF,Number=A,Type=String,Description="HelixMTdb maximum heteroplasmy fraction across heteroplasmic samples.">
      ##INFO=<ID=Helix_mean_ARF,Number=A,Type=String,Description="HelixMTdb average heteroplasmy fraction across heteroplasmic samples.">' > header.txt
      
      bcftools annotate --no-version ~{input_vcf} \
          -c CHROM,POS,REF,ALT,INFO/Helix_Counts_Hom,INFO/Helix_AF_Hom,INFO/Helix_Counts_Het,INFO/Helix_AF_Het,INFO/Helix_max_ARF,INFO/Helix_mean_ARF \
          --annotations ~{helix_anno_file} \
          --header-lines header.txt \
          --threads ~{threads} \
          --output-type z \
          --write-index=tbi \
          --output ~{sample_id}.mt.baldur.annotated.vcf.gz 
    >>>

    output {
        File out_vcf = "~{sample_id}.mt.baldur.annotated.vcf.gz"
        File out_vcf_index = "~{sample_id}.mt.baldur.annotated.vcf.gz.tbi"
    }

    runtime {
        cpu: threads
        memory: mem_gb + " GB"
        preemptible: 1
        maxRetries: 1
        docker: "quay.io/biocontainers/bcftools:1.21--h3a4d415_1"
    }
}


task plot_heteroplasmy {

    input {
      File py_script
      String sample_id
      File anno_vcf
      File anno_vcf_index
    }

    Int threads = 1
    Int mem_gb = 2

    command <<<
      set -euo pipefail

      # set up temp cache directory for matplotlib
      export MPLCONFIGDIR=/tmp/mplconfig
      mkdir -p $MPLCONFIGDIR

      python3 ~{py_script} \
      --input ~{anno_vcf} \
      --output_prefix ~{sample_id}

    >>>

    output {
      File heteroplasmy_plot = "~{sample_id}.heteroplasmy.png"
    }

    runtime {
      cpu: threads
      memory: mem_gb + " GB"
      preemptible: 1
      maxRetries: 1
      docker: "czakarian/mitoscope-python:1.0"
    }

}

task sniffles {

  input {
    String sample_id
    File input_bam
    File input_bam_index
    File mt_ref
    File mt_ref_index
    ## defaults
    Int min_sv_support
  }

  Int threads = 2
  Int mem_gb = 4
  Int disk_size = ceil(size(input_bam, "GB") * 4 + 10)

  command <<<
    set -euo pipefail

    sniffles --qc-output-all --all-contigs \
    --minsvlen 5 \
    --minsupport ~{min_sv_support} \
    --threads ~{threads} \
    --ref ~{mt_ref} \
    --input ~{input_bam} \
    --snf ~{sample_id}.sniffles.snf \
    --vcf ~{sample_id}.sniffles.vcf

  >>>

  output {
    File sniffles_vcf = "~{sample_id}.sniffles.vcf"
    File sniffles_snf = "~{sample_id}.sniffles.snf"
  }

  runtime {
    cpu: threads
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_size + " SSD"
    preemptible: 1
    maxRetries: 1
    docker: "quay.io/biocontainers/sniffles:2.8.0--pyhdfd78af_1"
  }

}

task filter_sniffles {

  input {
    String sample_id
    File sniffles_vcf
    ## defaults
    Int min_sv_support

  }

  Int threads = 1
  Int mem_gb = 2

  command <<<
    set -euo pipefail

    bcftools filter -i "SUPPORT>=~{min_sv_support} && (SVLEN>=50 || SVLEN<=-50)" ~{sniffles_vcf} > ~{sample_id}.sniffles.svlen50.vcf
    bcftools filter -i "SUPPORT>=~{min_sv_support} && ((SVLEN>=5 && SVLEN<50) || (SVLEN<=-5 && SVLEN>-50))" ~{sniffles_vcf} > ~{sample_id}.sniffles.svlen5.vcf

  >>>

  output {
    File sniffles_svlen5_vcf = "~{sample_id}.sniffles.svlen5.vcf"
    File sniffles_svlen50_vcf = "~{sample_id}.sniffles.svlen50.vcf"
  }

  runtime {
    cpu: threads
    memory: mem_gb + " GB"
    preemptible: 1
    maxRetries: 1
    docker: "quay.io/biocontainers/bcftools:1.21--h3a4d415_1"
  }

}


task mutserve {

  input {
    String sample_id
    File input_bam
    File input_bam_index
    File mt_ref
    File mt_ref_index
  }

  Int threads = 2
  Int mem_gb = 8
  Int disk_size = ceil(size(input_bam, "GB") * 4 + 10)

  command <<<
    set -euo pipefail

    mutserve call ~{input_bam} \
    --output ~{sample_id}.mutserve.vcf.gz \
    --reference ~{mt_ref} \
    --contig-name MT \
    --threads ~{threads} --no-ansi \
    --alignQ 0 --mapQ 20 --baseQ 20 --level 0.005
  >>>

  output {
    File vcf = "~{sample_id}.mutserve.vcf.gz"
  }

  runtime {
    cpu: threads
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_size + " SSD"
    preemptible: 1
    maxRetries: 1
    docker: "quay.io/biocontainers/mutserve:2.0.3--hdfd78af_0"
  }

}


task read_variant_matrix {

  input {
    File py_script
    String sample_id
    File input_bam
    File input_bam_index
    File baldur_norm_vcf
    File baldur_norm_vcf_index
    File mt_ref
    File mt_ref_index
  }

  Int threads = 1
  Int mem_gb = 8
  Int disk_size = ceil(size(input_bam, "GB") * 4 + 10)

  command <<<
    set -euo pipefail

    # set up temp cache directory for matplotlib
    export MPLCONFIGDIR=/tmp/mplconfig
    mkdir -p $MPLCONFIGDIR

    python3 ~{py_script} \
    --bam ~{input_bam} \
    --vcf ~{baldur_norm_vcf} \
    --output ~{sample_id} \
    --ref ~{mt_ref}
  >>>

  output {
    File snv_indel_csv = "~{sample_id}.snv_indel.csv"
    File del_csv = "~{sample_id}.deletions.csv"
  }

  runtime {
    cpu: threads
    memory: mem_gb + " GB"
    disks: "local-disk " + disk_size + " SSD"
    preemptible: 1
    maxRetries: 1
    docker: "czakarian/mitoscope-python:1.0"
  }

}