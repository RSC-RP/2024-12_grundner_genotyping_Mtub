include { MINIMAP2_INDEX } from './modules/nf-core/minimap2/index/main'
include { MINIMAP2_ALIGN } from './modules/nf-core/minimap2/align/main'
include { BCFTOOLS_MPILEUP_JOINT } from './modules/local/bcftools/mpileup_joint/main'
include { SRATOOLS_FASTERQDUMP } from './modules/local/sratools/fasterqdump/main'
include { BWA_MEM } from './modules/nf-core/bwa/mem/main'
include { SAMTOOLS_INDEX } from './modules/nf-core/samtools/index/main'
include { BCFTOOLS_CONCAT as BCFTOOLS_CONCAT1 } from './modules/local/bcftools/concat/main'
include { BCFTOOLS_CONCAT as BCFTOOLS_CONCAT2 } from './modules/local/bcftools/concat/main'

Channel.fromPath("${params.fasta_folder}/*.fa.gz")
    .map{ [[id: "CRyPTIC_${it.simpleName}"], it]}
    .set{ velvet_ch }

Channel.fromFilePairs("${params.fastq_folder}/*RR*_{1,2,3}.fastq.gz")
    .map{ [[id:it[0]], it[1]]}
    .set{ fastqs_original }

//Channel.fromPath(file(params.tbp_sheet, checkIfExists: true))
//    .splitCsv( header: true )
//    .map{ row -> [id: "TBportal_${row.specimen_identifier}", specimen_id: row.specimen_id, sra: row.sra_id]}
//    .filter{ it.sra.startsWith("SRR") }
//    .set{ tbportal_ids }

// Get completed TBportal BAMs from results folder after intial runs and
// difficulty downloading the last few.
Channel.fromPath("results/bwa/TBportal_*.bam")
    .map{ [[id: it.simpleName], it]}
    .set{ tbportal_bams }
//Channel.fromPath("results/bwa/TBportal_*.bam.bai")
//    .map{ [[id: it.simpleName], it]}
//    .set{ tbportal_bais }
//tbportal_bams.join(tbportal_bais, remainder: false)
//    .set{ tbportal_bam_bai }

Channel.fromPath(file(params.fasta, checkIfExists: true))
    .map{ [[id: it.simpleName], it] }
    .collect()
    .set{ fasta }
Channel.fromPath(file("${params.fasta}.fai", checkIfExists: true))
    .collect()
    .set{ fai }
Channel.fromPath(file("${params.fasta - ~/\.fa(sta)?$/}.dict"), checkIfExists: true)
    .collect()
    .set{ dict }
Channel.fromPath(params.bwa_fld)
    .map{ [[id:params.bwa_ind], it]}
    .collect()
    .set{ bwa_index }

// Channel to contain the region strings for bcftools, as well as numbers to help order them for concatenation.
def groupsize = 20
Channel.fromPath(file(params.region_file, checkIfExists: true))
    .splitCsv( sep: '\t' )
    .map{ row -> [id: row[1], order: row[0].toInteger() ] }
    .map{ row -> [id: row.id, order: row.order, order2: row.order.intdiv(groupsize), region: row.id] }
    .set{ regions }

//regions
//    .map{ meta -> 
//          [meta.order2, [meta.id, meta.order], [meta.region]] }
//    .groupTuple(size: groupsize, remainder: true)
//    .view()

// Align CRyPTIC genome assemblies and get BAMs
workflow CRYPTIC {
    take:
        velvet_ch
        fasta
    main:
        MINIMAP2_INDEX(fasta)
        MINIMAP2_ALIGN(velvet_ch, MINIMAP2_INDEX.out.index, true, 'bai', true, true)
        MINIMAP2_ALIGN.out.bam
            .join(MINIMAP2_ALIGN.out.index)
            .set{ bam_bai_minimap }
    emit:
        bam_bai_minimap
}

workflow ORIG3K {
    take:
        fastq_ch
        bwa_index
        fasta
    main:
        BWA_MEM(fastq_ch, bwa_index, fasta, true)
        SAMTOOLS_INDEX(BWA_MEM.out.bam)
        BWA_MEM.out.bam
            .join(SAMTOOLS_INDEX.out.bai)
            .set{ bam_bai }
    emit:
        bam_bai
}

workflow TBPORTAL {
    take:
        meta_ch
        bwa_index
        fasta
    main:
        Channel.fromPath(file(params.ncbi_user_settings, checkIfExists: true))
            .collect()
            .set{ ncbi_user_settings }
        SRATOOLS_FASTERQDUMP(meta_ch, ncbi_user_settings)
        BWA_MEM(SRATOOLS_FASTERQDUMP.out.reads, bwa_index, fasta, true)
        SAMTOOLS_INDEX(BWA_MEM.out.bam)
        BWA_MEM.out.bam
            .join(SAMTOOLS_INDEX.out.bai)
            .set{ bam_bai }
    emit:
        bam_bai
}

workflow justorig {
    ORIG3K(fastqs_original, bwa_index, fasta)
}

workflow {
    CRYPTIC(velvet_ch, fasta)
    ORIG3K(fastqs_original, bwa_index, fasta)
    //TBPORTAL(tbportal_ids, bwa_index, fasta)
    //Remake indices since it seems one may be corrupted
    SAMTOOLS_INDEX(tbportal_bams)
    tbportal_bams
        .join(SAMTOOLS_INDEX.out.bai)
        .set{ tbportal_bam_bai }
    CRYPTIC.out
        .concat(ORIG3K.out, tbportal_bam_bai)
        .set{ bam_bai_all }
    bam_bai_all
        .map{ it[1].name }
        .collectFile(name: 'bamlist.txt', newLine: true)
        .collect()
        .set{ bamlist }
    bam_bai_all
        .map{ it[1] }
        .collect()
        .set{ bams_all }
    bam_bai_all
        .map{ it[2] }
        .collect()
        .set{ bais_all }
    //bam_bai_all.view()
    //bams_all.view()

    BCFTOOLS_MPILEUP_JOINT(bams_all, bais_all, bamlist, fasta.map{ it[1] }, fai, regions)
    BCFTOOLS_MPILEUP_JOINT.out.vcf
        .join( BCFTOOLS_MPILEUP_JOINT.out.tbi )
        .set{ vcf_by_region }
    // Group the VCFs into sets of 20 and do the first round of concatenation
    vcf_by_region
        .map{ meta, vcf, tbi -> 
              [meta.order2, [meta.order, meta.vcf], vcf, tbi] }
        .groupTuple(size: groupsize, remainder: true)
        .map{ order2, ordlists, vcfs, tbis -> 
             [[order2: order2, id: "${params.cohort_name}_bulk${order2}",
               vcfstring: ordlists.sort{ it[0] }.collect{ it[1] }.join(' ')],
              vcfs, tbis]}
        .set{ vcfs_bulked }
    BCFTOOLS_CONCAT1(vcfs_bulked)
    // Group the concatenated VCFs and concatenate again
    BCFTOOLS_CONCAT1.out.vcf
        .join(BCFTOOLS_CONCAT1.out.tbi)
        .map{ meta, vcf, tbi -> [0, [meta.order2, meta.id], vcf, tbi]}
        .groupTuple()
        .map{ ordernull, ordlists, vcfs, tbis ->
             [[id: params.cohort_name, vcfstring: ordlists.sort{ it[0] }.collect{ "${it[1]}.vcf.gz" }.join(' ')],
              vcfs, tbis]}
        .set{ vcfs_concat1 }
    //vcfs_concat1.view()
    BCFTOOLS_CONCAT2(vcfs_concat1)
}
