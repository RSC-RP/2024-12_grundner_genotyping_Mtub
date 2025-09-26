process BCFTOOLS_MPILEUP_JOINT {
    container 'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0'
    //publishDir "$params.outdir", mode: 'copy', overwrite: true
    tag "$meta.id"

    input:
    path(bams)
    path(bais)
    path(bamlist)
    path(fasta)
    path(fai)
    val(meta) // lists regions

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    tuple val(meta), path("*.tbi"), emit: tbi

    script:
    outvcf = "${params.cohort_name}_${meta.order}.vcf.gz"
    meta['vcf'] = outvcf

    """
    bcftools mpileup \
    --fasta-ref $fasta \
    --bam-list $bamlist \
    --regions $meta.region \
    -O u \
    --threads $task.cpus |
    bcftools call \
    -mv -Oz \
    --ploidy 1 \
    -o $outvcf

    bcftools index \
    --tbi \
    --threads $task.cpus \
    $outvcf
    """
}