/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { PREPARE_GENOME         } from '../subworkflows/local/prepare_genome/main'
include { CUTADAPT               } from '../modules/nf-core/cutadapt/main'
include { BWA_MEM                } from '../modules/nf-core/bwa/mem/main'
include { PAIRTOOLS_PAIRE        } from '../subworkflows/local/pairtools_paire/main'
include { ATAC_PEAK              } from '../subworkflows/local/atac_peak/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_hicar_pipeline'

//nf-core and local subworkflows
include { BAM_STAT        } from '../subworkflows/local/bam_stat'

//MODULE: Installed directly from nf-core/modules
include { SAMTOOLS_MERGE              } from '../modules/nf-core/samtools/merge/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow HICAR {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    //
    // MODULE: Run FastQC
    //
    if(!params.skip_fastqc){
        FASTQC(ch_samplesheet)
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ meta, file -> file })
    }
    //ch_samplesheet.view()

    //
    // SUBWORKFLOW: Prepare genome
    //
    PREPARE_GENOME(
        params.genome,
        params.fasta,
        params.gtf,
        params.gff,
        params.bwa_index,
        params.read_length,
        params.macs_gsize,
        params.ucscname,
        params.blacklist,
        params.mappability,
        params.enzyme
    )

    //
    // MODULE: trimming
    //
    if(!params.skip_cutadapt){
        CUTADAPT(
            ch_samplesheet
        )
        ch_multiqc_files = ch_multiqc_files.mix(CUTADAPT.out.log.collect{it[1]}.ifEmpty([]))
        reads4mapping = CUTADAPT.out.reads
    }else{
        reads4mapping = ch_samplesheet
    }

    //
    // MODULE: mapping
    //
    BWA_MEM(
        reads4mapping,
        PREPARE_GENOME.out.bwa_index,
        PREPARE_GENOME.out.fasta,
        false
    )

    //
    // Pool the technique replicates
    //
    BWA_MEM.out.bam
                .map{
                    meta, bam ->
                        meta.techniquereplicate = null
                        def new_meta = meta.clone()
                        new_meta.id = meta.id + "_REP" + meta.replicate
                        [new_meta.id, meta, bam]
                }
                .groupTuple(by: [0]) //merge technique replicates to one list
                .map{ group_id, metas, bams ->
                    def new_meta = metas[0].clone() //remove duplicate meta data
                    new_meta.uniq_id = new_meta.id + "_REP" + new_meta.replicate
                    [new_meta, bams, []]
                }
                .set{ mapped_bam }

    //.first() converts fa_fai to a value channel so it can be reused
    SAMTOOLS_MERGE(mapped_bam, PREPARE_GENOME.out.fa_fai.map { meta, fasta, fai -> [meta, fasta, fai, []] }.first(), "") 

    BAM_STAT(SAMTOOLS_MERGE.out.bam, PREPARE_GENOME.out.fa_fai.first(), PREPARE_GENOME.out.digest_genome)
    
    
    // SUBWORKFLOW: mapped reads -> valid pairs
    // NOTE: switch BWA_MEM.out.bam to SAMTOOLS_MERGE.out.bam once the samtools/bam_stat PR is merged
    //
    def ch_chromsizes = PREPARE_GENOME.out.chrom_sizes.map { meta, sizes -> sizes }.first()
    PAIRTOOLS_PAIRE(
        BWA_MEM.out.bam,
        ch_chromsizes,
        PREPARE_GENOME.out.digest_genome.first()
    )
    ch_multiqc_files = ch_multiqc_files.mix(PAIRTOOLS_PAIRE.out.stat.map { meta, stat -> stat })

    //
    // SUBWORKFLOW: call ATAC peaks from the R2 ends
    //
    ATAC_PEAK(
        PAIRTOOLS_PAIRE.out.validpair,
        ch_chromsizes,
        PREPARE_GENOME.out.gsize,
        PREPARE_GENOME.out.gtf.map { meta, gtf -> gtf }.first(),
        params.method,
        params.anchor_peaks
    )
    ch_multiqc_files = ch_multiqc_files.mix(ATAC_PEAK.out.stats)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'hicar_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'hicar'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
