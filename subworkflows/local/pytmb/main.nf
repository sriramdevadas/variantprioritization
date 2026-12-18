/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ENSEMBLVEP_VEP } from '../../../modules/nf-core/ensemblvep/vep'
include { TMB_PYTMB      } from '../../../modules/nf-core/tmb/pytmb'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PYTMB {
    take:
    vcf_files
    vep_cache
    genome
    vep_species
    vep_cache_version
    bed
    target_size_mb

    main:
    def mutect2_config = file("${projectDir}/assets/pytmb/mutect2.yml", checkIfExists: true)
    def vep_config = file("${projectDir}/assets/pytmb/vep.yml", checkIfExists: true)

    // The target size comes from the BED file or, without one, from target_size_mb
    def bed_file = bed ? file(bed, checkIfExists: true) : []
    def target_size_bp = bed ? [] : ((target_size_mb as BigDecimal) * 1000000) as Long

    // The caller config is for Mutect2 only, so name the samples that are left out
    vcf_files
        .map { meta, _vcf, _tbi -> ["${meta.patient}.${meta.sample}".toString(), meta.tool] }
        .groupTuple()
        .filter { _sample, tools -> !tools.contains('mutect2') }
        .subscribe { sample, _tools -> log.warn("No Mutect2 calls for ${sample}, so pyTMB skips it.") }

    mutect2_vcf = vcf_files
        .filter { meta, _vcf, _tbi -> meta.tool == 'mutect2' }
        .map { meta, vcf, _tbi -> [meta, vcf, []] }

    // pyTMB reads the consequences from a VEP annotated VCF
    ENSEMBLVEP_VEP(
        mutect2_vcf,
        genome,
        vep_species,
        vep_cache_version,
        vep_cache.map { cache -> [[id: 'vep_cache'], cache] },
        [[], []],
        [],
        [[], []],
    )

    TMB_PYTMB(
        ENSEMBLVEP_VEP.out.vcf.map { meta, vcf -> [meta, vcf, bed_file, target_size_bp, mutect2_config, vep_config] }
    )

    emit:
    tmb_log    = TMB_PYTMB.out.tmb_log
    export_vcf = TMB_PYTMB.out.export_vcf
}
