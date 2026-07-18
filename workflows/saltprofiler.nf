/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-validation'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_saltprofiler'

//
// SUBWORKFLOW: Local
//
include { SALTGENES } from '../subworkflows/local/saltgenes'

//
// MODULE: nf-core
//
include { GUNZIP as GUNZIP_ASSEMBLIES } from '../modules/nf-core/gunzip'

//
// MODULE: Local
//
include { QUAST               } from '../modules/local/quast'
include { BAKTA_BAKTA         } from '../modules/local/bakta/bakta/main'
include { BAKTA_BAKTADBDOWNLOAD } from '../modules/local/bakta/baktadbdownload/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SALTPROFILER {

    take:
    ch_raw_short_reads  // channel: [ meta, [ reads ] ]  – used for BWA-mem2 mapping in SALTGENES
    ch_input_assemblies // channel: [ meta, assembly ]
    ch_input_genes      // channel: [ genes.csv ]

    main:

    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    /*
    ================================================================================
                                Prepare reads channel
    ================================================================================
    */

    // Strip run key from meta so samples from multiple lanes are treated as one
    ch_short_reads = ch_raw_short_reads
        .map { meta, reads ->
            def meta_new = meta - meta.subMap('run')
            [ meta_new, reads ]
        }

    /*
    ================================================================================
                                Prepare assemblies
    ================================================================================
    */

    ch_assemblies_split = ch_input_assemblies
        .branch { meta, assembly ->
            gzipped: assembly.getExtension() == "gz"
            ungzip: true
        }

    GUNZIP_ASSEMBLIES ( ch_assemblies_split.gzipped )
    ch_versions = ch_versions.mix(GUNZIP_ASSEMBLIES.out.versions)

    ch_assemblies = ch_assemblies_split.ungzip.mix(GUNZIP_ASSEMBLIES.out.gunzip)

    /*
    ================================================================================
                                Assembly QC
    ================================================================================
    */

    if (!params.skip_quast) {
        QUAST ( ch_assemblies )
        ch_versions      = ch_versions.mix(QUAST.out.versions.first())
        ch_multiqc_files = ch_multiqc_files.mix(QUAST.out.report.collect().ifEmpty([]))
    }

    /*
    ================================================================================
                                Genome annotation (Bakta)
    ================================================================================
    */

    ch_bakta_db = params.bakta_db ? Channel.value(file(params.bakta_db)) : []
    if (!params.bakta_db) {
        BAKTA_BAKTADBDOWNLOAD()
        ch_bakta_db = BAKTA_BAKTADBDOWNLOAD.out.db
        ch_versions = ch_versions.mix(BAKTA_BAKTADBDOWNLOAD.out.versions)
    }

    BAKTA_BAKTA (
        ch_assemblies,
        ch_bakta_db,
        [],
        []
    )
    ch_versions      = ch_versions.mix(BAKTA_BAKTA.out.versions.first())
    ch_multiqc_files = ch_multiqc_files.mix(BAKTA_BAKTA.out.txt.collect{it[1]}.ifEmpty([]))

    /*
    ================================================================================
                                Salt tolerance gene profiling
    ================================================================================
    */

    if (!params.skip_saltgenes) {
        ch_bakta_output = BAKTA_BAKTA.out.gff.combine(BAKTA_BAKTA.out.fna, by: 0)
        SALTGENES (
            ch_input_genes,
            ch_bakta_output,
            ch_short_reads,
            Channel.empty()   // no pre-computed taxonomy
        )
        ch_versions = ch_versions.mix(SALTGENES.out.versions.first())
    }

    /*
    ================================================================================
                                MultiQC
    ================================================================================
    */

    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_pipeline_software_mqc_versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    ch_multiqc_config        = Channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        Channel.fromPath(params.multiqc_config, checkIfExists: true) :
        Channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        Channel.fromPath("${workflow.projectDir}/docs/images/mag_logo_mascot_light.png", checkIfExists: true)

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))

    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description = Channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList()
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/