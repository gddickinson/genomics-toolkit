#!/usr/bin/env nextflow
// Germline variant pipeline with Nextflow (DSL2): simulate -> QC -> trim -> map -> call -> filter -> annotate.
// Each process runs one genokit command in its own work directory; channels carry the files between them.
//
//   nextflow run pipelines/main.nf                               # simulated data, results in pipeline_out/nf
//   nextflow run pipelines/main.nf --data /path/to/my_data       # folder with reference.fa, genes.gff3, reads.fastq
//   nextflow run pipelines/main.nf -with-docker genokit:0.1.0    # run every process inside the container
//
// The same DAG runs without Nextflow: python scripts/run_pipeline.py

nextflow.enable.dsl = 2

params.data   = null                 // null = simulate the demo data first
params.outdir = 'pipeline_out/nf'
params.python = 'python'
params.quality_cutoff = 20
params.min_qual = 20

process SIMULATE {
    publishDir "${params.outdir}/data", mode: 'copy'
    output:
    tuple path('reference.fa'), path('genes.gff3'), path('reads.fastq'), path('truth.vcf')
    script:
    """
    ${params.python} -m genokit simulate .
    """
}

process QC {
    publishDir "${params.outdir}/qc", mode: 'copy'
    input:
    path reads
    output:
    path 'qc/*'
    script:
    """
    ${params.python} -m genokit run fastq_qc ${reads} -o qc
    """
}

process TRIM {
    publishDir "${params.outdir}/trim", mode: 'copy'
    input:
    path reads
    output:
    path 'trim/trimmed.fastq'
    script:
    """
    ${params.python} -m genokit run fastq_trim ${reads} -p quality_cutoff=${params.quality_cutoff} -o trim
    """
}

process MAP {
    publishDir "${params.outdir}/map", mode: 'copy'
    input:
    path ref
    path reads
    output:
    path 'map/aligned.sam'
    script:
    """
    ${params.python} -m genokit run read_mapper ${ref} ${reads} -o map
    """
}

process COVERAGE {
    publishDir "${params.outdir}/coverage", mode: 'copy'
    input:
    path sam
    output:
    path 'coverage/*'
    script:
    """
    ${params.python} -m genokit run coverage_stats ${sam} -o coverage
    """
}

process CALL {
    publishDir "${params.outdir}/call", mode: 'copy'
    input:
    path ref
    path sam
    output:
    path 'call/calls.vcf'
    script:
    """
    ${params.python} -m genokit run germline_caller ${ref} ${sam} -p min_qual=${params.min_qual} -o call
    """
}

process FILTER {
    publishDir "${params.outdir}/filter", mode: 'copy'
    input:
    path vcf
    output:
    path 'filter/filtered.vcf'
    script:
    """
    ${params.python} -m genokit run vcf_filter ${vcf} -o filter
    """
}

process ANNOTATE {
    publishDir "${params.outdir}/annotate", mode: 'copy'
    input:
    path ref
    path gff
    path vcf
    output:
    path 'annotate/annotated.vcf'
    script:
    """
    ${params.python} -m genokit run variant_annotate ${ref} ${gff} ${vcf} -o annotate
    """
}

workflow {
    if (params.data) {
        ref   = Channel.value(file("${params.data}/reference.fa", checkIfExists: true))
        gff   = Channel.value(file("${params.data}/genes.gff3", checkIfExists: true))
        reads = Channel.value(file("${params.data}/reads.fastq", checkIfExists: true))
    } else {
        sim   = SIMULATE()
        ref   = sim.map { it[0] }
        gff   = sim.map { it[1] }
        reads = sim.map { it[2] }
    }
    QC(reads)
    trimmed = TRIM(reads)
    sam = MAP(ref, trimmed)
    COVERAGE(sam)
    calls = CALL(ref, sam)
    filtered = FILTER(calls)
    ANNOTATE(ref, gff, filtered)
}
