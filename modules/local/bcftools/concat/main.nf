process BCFTOOLS_CONCAT {
    container 'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0'

    input:
    tuple val(meta), path(vcfs), path(tbis)

    output:
    tuple val(meta), path(outvcf),          emit: vcf
    tuple val(meta), path("${outvcf}.tbi"), emit: tbi

    script:
    outvcf = "${meta.id}.vcf.gz"
    """
    bcftools concat \
    --allow-overlaps --remove-duplicates \
    --output $outvcf \
    --output-type z \
    --threads $task.cpus \
    $meta.vcfstring

    bcftools index \
    --tbi \
    --threads $task.cpus \
    $outvcf
    """
}
