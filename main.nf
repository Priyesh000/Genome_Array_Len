nextflow.enable.dsl = 2

def shell_quote(value) {
    "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process VALIDATE_BUILD {
    tag 'GRCh38'
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'source.txt'
    path 'clinvar.data'
    path 'validate_build.py'
    val clinvar_suffix

    output:
    path 'build_validation.json', emit: evidence

    script:
    """
    ln -s clinvar.data 'clinvar${clinvar_suffix}'
    python3 validate_build.py --input source.txt --clinvar 'clinvar${clinvar_suffix}' \\
        --output build_validation.json
    """
}

process CONVERT_GENOTYPES {
    tag 'GRCh38'
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'source.txt'
    path 'reference.fa'
    path 'reference.fa.fai'
    path 'convert_to_vcf.py'
    path 'build_validation.json'
    val sample_id

    output:
    path 'genotypes.grch38.vcf', emit: vcf
    path 'conversion_qc.json'

    script:
    """
    python3 convert_to_vcf.py \\
        --input source.txt --reference reference.fa --build GRCh38 \\
        --output genotypes.grch38.vcf --qc conversion_qc.json --sample-id ${shell_quote(sample_id)}
    """
}

process ANNOTATE_CLINVAR {
    tag 'GRCh38'
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'genotypes.grch38.vcf'
    path 'clinvar.data'
    path 'annotate_clinvar.py'
    val clinvar_suffix
    val clinvar_release

    output:
    path 'annotated.vcf'
    path 'clinvar_matches.tsv'
    path 'clinvar_gene_summary.tsv'
    path 'clinvar_summary.json'
    path 'clinvar_report.md'

    script:
    def release_option = clinvar_release ? "--clinvar-release ${shell_quote(clinvar_release)}" : ''
    """
    ln -s clinvar.data 'clinvar${clinvar_suffix}'
    python3 annotate_clinvar.py --vcf genotypes.grch38.vcf \\
        --clinvar 'clinvar${clinvar_suffix}' --out-dir . --assembly GRCh38 ${release_option}
    """
}

process RECORD_PROVENANCE {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'source.txt'
    path 'reference.fa'
    path 'reference.fa.fai'
    path 'clinvar.data'
    path 'convert_to_vcf.py'
    path 'annotate_clinvar.py'
    path 'main.nf'
    path 'nextflow.config'
    path 'validate_build.py'
    path 'record_provenance.py'
    val nextflow_version
    val sample_id
    val clinvar_release
    val reference_name
    val clinvar_name

    output:
    path 'provenance.json'

    script:
    """
    python3 record_provenance.py ${shell_quote(nextflow_version)} ${shell_quote(sample_id)} ${shell_quote(clinvar_release)} \\
        ${shell_quote(reference_name)} ${shell_quote(clinvar_name)}
    """
}

workflow {
    if (!params.input || !params.reference || !params.clinvar) {
        error 'Required arguments: --input EXPORT.txt --reference GRCh38.fa --clinvar CLINVAR.vcf.gz'
    }

    def sample_id = params.sample_id.toString()
    def clinvar_release = (params.clinvar_release ?: '').toString()
    def source = file(params.input, checkIfExists: true, glob: false)
    def reference = file(params.reference, checkIfExists: true, glob: false)
    def reference_index = file("${reference}.fai", checkIfExists: true, glob: false)
    def clinvar = file(params.clinvar, checkIfExists: true, glob: false)
    def reference_name = reference.getFileName().toString()
    def clinvar_name = clinvar.getFileName().toString()
    if (reference_name.endsWith('.gz') || reference_name.endsWith('.bgz')) {
        error '--reference requires an uncompressed GRCh38 FASTA with an adjacent .fai index'
    }
    if (!(clinvar_name.endsWith('.vcf') || clinvar_name.endsWith('.vcf.gz'))) {
        error '--clinvar requires a GRCh38 .vcf or .vcf.gz file'
    }
    def clinvar_suffix = clinvar_name.endsWith('.gz') ? '.vcf.gz' : '.vcf'
    def converter = file("${projectDir}/scripts/convert_to_vcf.py", checkIfExists: true)
    def annotator = file("${projectDir}/scripts/annotate_clinvar.py", checkIfExists: true)
    def validator = file("${projectDir}/scripts/validate_build.py", checkIfExists: true)
    def provenance = file("${projectDir}/scripts/record_provenance.py", checkIfExists: true)

    VALIDATE_BUILD(source, clinvar, validator, clinvar_suffix)
    CONVERT_GENOTYPES(source, reference, reference_index, converter, VALIDATE_BUILD.out.evidence, sample_id)
    ANNOTATE_CLINVAR(CONVERT_GENOTYPES.out.vcf, clinvar, annotator, clinvar_suffix, clinvar_release)
    RECORD_PROVENANCE(source, reference, reference_index, clinvar, converter, annotator,
        file("${projectDir}/main.nf"), file("${projectDir}/nextflow.config"), validator, provenance,
        nextflow.version.toString(), sample_id, clinvar_release, reference_name, clinvar_name)
}
