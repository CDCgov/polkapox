//
// Check input samplesheet and get read channels
//

include { SAMPLESHEET_CHECK } from '../../../modules/local/samplesheet_check/main'
include { FQ_LINT           } from '../../../modules/nf-core/fq/lint/main'

workflow INPUT_CHECK {
    take:
    //file samplesheet from samplesheet_to_check
    samplesheet // file: /path/to/samplesheet.csv

    main:
    SAMPLESHEET_CHECK ( samplesheet )
        .csv
        .splitCsv ( header:true, sep:',' )
        .map { create_fastq_channel(it) }
        .set { reads }

    FQ_LINT(reads)

    // skip samples below the minimum read count (includes empty samples); only reads from passing samples are passed downstream
    passing_lint = FQ_LINT.out.lint.filter { meta, lintReport ->
        fqLintMeetsMinReads(meta, lintReport)
    }

    validated_reads = reads
        .join(passing_lint)
        .map { meta, fastq, lint -> [meta, fastq] }

    emit:
    reads = validated_reads                   // channel: [ val(meta), [ reads ] ]
    lint = FQ_LINT.out.lint                   // channel: [ val(meta), lint_report ]
}

// Function to get list of [ meta, [ fastq_1, fastq_2 ] ]
def create_fastq_channel(LinkedHashMap row) {
    // create meta map
    def meta = [:]
    meta.id         = row.sample
    meta.single_end = row.single_end.toBoolean()

    // add path(s) of the fastq file(s) to the meta map
    def fastq_meta = []
    if (!file(row.fastq_1).exists()) {
        exit 1, "ERROR: Please check input samplesheet -> Read 1 FastQ file does not exist!\n${row.fastq_1}"
    }
    if (meta.single_end) {
        fastq_meta = [ meta, [ file(row.fastq_1) ] ]
    } else {
        if (!file(row.fastq_2).exists()) {
            exit 1, "ERROR: Please check input samplesheet -> Read 2 FastQ file does not exist!\n${row.fastq_2}"
        }
        fastq_meta = [ meta, [ file(row.fastq_1), file(row.fastq_2) ] ]
    }
    return fastq_meta
}

/**
 * Checks whether an fq lint report meets the minimum read count
 *
 * The count is the number of records in each FASTQ file (read pairs for paired-end data).
 * Errors if the report does not contain a recognizable count line.
 * Logs a warning and returns false if the count is below params.min_reads, which also
 * covers empty FASTQs, so the sample is skipped downstream.
 *
 * @param meta       Sample metadata map, expected to include an `id` field
 * @param lintReport Path to the fq lint report file
 * @return           true if the sample meets the minimum read count, false otherwise
 */
def fqLintMeetsMinReads(meta, lintReport) {
    // fq writes colored log lines; strip ANSI codes so the regex can match
    def logText = lintReport.text.replaceAll(/\u001B\[[0-9;]*m/, '')

    // fq logs "read N * 2 records" (pass 1, paired only) and "read N records" (pass 2); keep the latter
    def counts = (logText =~ /(?m)read\s+(\d+)\s+records\s*$/).collect { it[1] as long }

    if (counts.isEmpty()) {
        error("Could not find a record count in the fq lint report for sample '${meta.id}': ${lintReport}")
    }

    def records = counts.last()
    if (records == 0 || records < params.min_reads) {
        log.warn("Skipping sample '${meta.id}': fq lint found ${records} records, below the minimum of ${params.min_reads}. FastQ file(s): ${lintReport}")
        return false
    }

    return true
}
