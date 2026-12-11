/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { CAT_FASTQ               } from '../modules/nf-core/cat/fastq/main'
include { CHOPPER                 } from '../modules/nf-core/chopper/main'
include { MULTIQC                 } from '../modules/nf-core/multiqc'
include { NANOPLOT                } from '../modules/nf-core/nanoplot/main'
include { paramsSummaryMap        } from 'plugin/nf-schema'
include { paramsSummaryMultiqc    } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML  } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText  } from '../subworkflows/local/utils_nfcore_abotyper_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { ABOTYPERCORE_READTYPER  } from '../modules/local/abotypercore/readtyper/main'
include { PREPARE_REFERENCE       } from '../modules/local/prepare_reference/main'
include { MINIMAP2_ALIGN_READS    } from '../subworkflows/local/minimap2_align_reads'
include { PREDICTABOPHENOTYPE     } from '../subworkflows/local/predictabophenotype'
include { VARIANTS_QUANTIFICATION } from '../subworkflows/local/variants_quantification'
include { VARIANTS_QC             } from '../subworkflows/local/variants_qc'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ABOTYPER {
    take:
    ch_samplesheet       // channel: samplesheet read in from --input
    abo_reference_fasta  // channel: fasta from params.abo_reference_fasta
    clair3_model         // map: url (download), path (channel of a local model folder) or packaged (model name)
    abo_panel            // channel: path from params.abo_panel, or [] for the panel bundled with abotyper-core
    clair3_region_bed    // channel: path from params.abo_clair3_region_bed, or [] for none

    main:

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    //
    // MODULE: PREPARE_REFERENCE - strip Windows line endings from the FASTA and the Clair3 region BED, and
    // index the cleaned FASTA, so the .fai always matches the bytes the aligner and Clair3 read
    //
    PREPARE_REFERENCE(abo_reference_fasta, clair3_region_bed)
    PREPARE_REFERENCE.out.report
        .splitCsv(sep: '	')
        .filter { _name, n_cr -> (n_cr as long) > 0 }
        .subscribe { name, n_cr ->
            log.warn("${name} had Windows line endings (${n_cr} CR characters); they were removed before use. Use LF line endings (for example dos2unix) to silence this warning.")
        }
    ch_ref_fasta = PREPARE_REFERENCE.out.fasta
    ch_ref_fai = PREPARE_REFERENCE.out.fai
    ch_region_bed = params.abo_clair3_region_bed ? PREPARE_REFERENCE.out.bed.collect() : channel.value([])

    //
    // MODULE: CAT_FASTQ
    //
    // Samples with several FASTQ rows are merged into one file (meta.single_end is set when the
    // samplesheet is read, so cat/fastq concatenates them as single-end reads).
    ch_fastq = ch_samplesheet
        .branch { meta, fastqs ->
            single: fastqs.size() == 1
                return [meta, fastqs[0]]
            multiple: true
                return [meta, fastqs]
        }

    CAT_FASTQ(ch_fastq.multiple)

    ch_reads = CAT_FASTQ.out.reads.mix(ch_fastq.single)

    //
    // MODULE: NANOPLOT
    //
    NANOPLOT (
        ch_reads
    )
    ch_multiqc_files = ch_multiqc_files.mix(NANOPLOT.out.txt.map { _meta, txt -> txt })

    //
    // MODULE: CHOPPER (--filter_reads): drop short and low-quality reads before alignment
    //
    if (params.filter_reads) {
        CHOPPER(ch_reads, [])
        ch_reads = CHOPPER.out.fastq
    }

    //
    // SUBWORKFLOW: MINIMAP2_ALIGN_READS
    //
    MINIMAP2_ALIGN_READS(
        ch_reads,
        ch_ref_fasta,
        ch_ref_fai,
    )
    ch_multiqc_files = ch_multiqc_files.mix(
        MINIMAP2_ALIGN_READS.out.stats.map { _meta, stats -> stats },
        MINIMAP2_ALIGN_READS.out.flagstat.map { _meta, flagstat -> flagstat },
    )

    ch_bam_bai = MINIMAP2_ALIGN_READS.out.bam.join(MINIMAP2_ALIGN_READS.out.bai)

    //
    // MODULE: ABOTYPERCORE_READTYPER - typing A, the primary call: every sample, from its reads
    //
    ABOTYPERCORE_READTYPER(
        ch_bam_bai,
        MINIMAP2_ALIGN_READS.out.fasta.first(),
    )

    //
    // Typing B, the per-position caller (Clair3 + BAM pileup), for the samples --clair3_mode selects:
    // always = every sample, review = samples the read-level typer did not PASS (REVIEW or NOCALL), off = none
    //
    if (params.clair3_mode == 'off') {
        ch_position_input = channel.empty()
    } else if (params.clair3_mode == 'review') {
        ch_position_input = ch_bam_bai
            .join(ABOTYPERCORE_READTYPER.out.tsv)
            .filter { _meta, _bam, _bai, tsv -> readTypingStatus(tsv) != 'PASS' }
            .map { meta, bam, bai, _tsv -> [meta, bam, bai] }
    } else {
        ch_position_input = ch_bam_bai
    }

    //
    // SUBWORKFLOW: VARIANTS_QUANTIFICATION
    //
    VARIANTS_QUANTIFICATION(
        ch_position_input.map { meta, bam, _bai -> [meta, bam] },
        ch_position_input.map { meta, _bam, bai -> [meta, bai] },
        MINIMAP2_ALIGN_READS.out.fasta,
        MINIMAP2_ALIGN_READS.out.fai,
        clair3_model,
        abo_panel,
        ch_region_bed,
    )

    //
    // Clair3 failing for every sample usually means a configuration error (for example a bad
    // --clair3_model_path): CLAIR3 failures are ignored per sample, so without this check every sample
    // would be typed from the pileup alone (REVIEW) in a run that reports success
    //
    // Only the samples --clair3_mode sent to the per-position caller count (none with --clair3_mode off).
    ch_position_input
        .filter { meta, _bam, _bai -> meta.control != 'negative' }
        .count()
        .combine(VARIANTS_QUANTIFICATION.out.clair3_vcf.count())
        .subscribe { n_samples, n_vcf ->
            if (n_samples > 0 && n_vcf == 0) {
                error("Clair3 produced no VCF for any of the ${n_samples} samples sent to it (--clair3_mode), so none could use Clair3 evidence. Check the CLAIR3 task logs and the Clair3 model settings (--clair3_model, --clair3_model_path, --clair3_model_url).")
            }
            // A few failures can be odd libraries; failures in many samples usually share one cause
            // (for example a reference with Windows line endings, which crashes Clair3 at random)
            def n_failed = n_samples - n_vcf
            if (n_failed > 0 && n_failed >= 0.1 * n_samples) {
                log.warn("Clair3 produced no VCF for ${n_failed} of ${n_samples} samples; these were typed from the BAM pileup alone and sent to REVIEW. Failures in this many samples usually have one cause: check the CLAIR3 task logs.")
            }
        }

    //
    // SUBWORKFLOW: VARIANTS_QC
    //
    VARIANTS_QC(
        VARIANTS_QUANTIFICATION.out.clair3_vcf,
        VARIANTS_QUANTIFICATION.out.clair3_tbi,
        MINIMAP2_ALIGN_READS.out.fasta,
        VARIANTS_QUANTIFICATION.out.panel_bed,
    )

    //
    // SUBWORKFLOW: PREDICTABOPHENOTYPE
    //

    PREDICTABOPHENOTYPE(
        VARIANTS_QUANTIFICATION.out.metrics,
        MINIMAP2_ALIGN_READS.out.coverage,
        VARIANTS_QUANTIFICATION.out.haplotypes,
        VARIANTS_QUANTIFICATION.out.evidence_status,
        VARIANTS_QUANTIFICATION.out.concordance,
        MINIMAP2_ALIGN_READS.out.stats,
        MINIMAP2_ALIGN_READS.out.flagstat,
        ABOTYPERCORE_READTYPER.out.tsv,
        ABOTYPERCORE_READTYPER.out.haplotypes,
        abo_panel,
    )

    // Per-sample evidence summary (Clair3 + BAM pileup) and read-level typing as MultiQC tables
    ch_multiqc_files = ch_multiqc_files.mix(
        PREDICTABOPHENOTYPE.out.evidence_summary,
        PREDICTABOPHENOTYPE.out.readtyping_mqc,
    )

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

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'abotyper_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    //
    // MODULE: MULTIQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)

    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))

    def ch_multiqc_custom_methods_description = params.multiqc_methods_description
        ? file(params.multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'abotyper'],
                files,
                params.multiqc_config
                    ? file(params.multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Status of a read-level call (PASS, REVIEW or NOCALL) from its one-row ReadTyping.tsv; NOCALL if unreadable
def readTypingStatus(tsv) {
    def lines = tsv.readLines()
    if (lines.size() < 2) {
        return 'NOCALL'
    }
    def header = lines[0].split('	') as List
    def values = lines[1].split('	', -1) as List
    def i = header.indexOf('status')
    return (i >= 0 && i < values.size()) ? values[i] : 'NOCALL'
}
