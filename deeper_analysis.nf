nextflow.enable.dsl = 2

process SCREEN_COMPOUND_HETS {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'clinvar_matches.tsv'
    path 'genotypes.grch38.vcf'
    path 'analyze_compound_hets.py'

    output:
    path 'compound_het_candidates.tsv', emit: candidates
    path 'compound_het_summary.json', emit: summary

    script:
    '''
    python3 analyze_compound_hets.py --clinvar-matches clinvar_matches.tsv \\
        --genotype-vcf genotypes.grch38.vcf --output compound_het_candidates.tsv \\
        --summary compound_het_summary.json
    '''
}

process RANK_NEURODEVELOPMENT {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'clinvar_matches.tsv'
    path 'neurodevelopment_gene_evidence.json'
    path 'rank_neurodevelopment.py'

    output:
    path 'neurodevelopment_ranked_variants.tsv', emit: variants
    path 'neurodevelopment_ranking_summary.json', emit: summary

    script:
    '''
    python3 rank_neurodevelopment.py --matches clinvar_matches.tsv \\
        --evidence neurodevelopment_gene_evidence.json --outdir .
    '''
}

process TERTIARY_REVIEW {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'clinvar_matches.acmg_sf.tsv'
    path 'rare_call_qc_sites.tsv'
    path 'rare_call_qc.json'
    path 'assay_coverage.tsv'
    path 'compound_het_candidates.tsv'
    path 'roh_segments.tsv'
    path 'tertiary_review.py'

    output:
    tuple path('ranked_variants.tsv'), path('ranked_genes.tsv'),
          path('tertiary_review.json'), path('tertiary_review.md')

    script:
    '''
    python3 tertiary_review.py
    '''
}

process RARE_CALL_QC {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'genotypes.txt'
    path 'gnomad_sites.tsv.gz'
    path 'clinvar_matches.tsv'
    path 'rare_call_qc.py'
    val sex
    path 'sex_check.json'

    output:
    path 'rare_call_qc.json', emit: summary
    path 'rare_call_qc_sites.tsv', emit: sites
    path 'rare_call_qc.md', emit: report

    script:
    """
    python3 rare_call_qc.py --genotypes genotypes.txt --gnomad gnomad_sites.tsv.gz \\
        --matches clinvar_matches.tsv --sex ${sex} --outdir .
    """
}

process SEX_CHECK {
    tag "$role"
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    tuple val(role), path('genotypes.txt'), val(expected)
    path 'sex_check.py'
    val mode

    output:
    tuple val(role), path("${prefix}.json"), emit: checks
    path "${prefix}.md", emit: reports

    script:
    prefix = role == 'child' ? 'sex_check' : "sex_check_${role}"
    """
    python3 sex_check.py --genotypes genotypes.txt --expected-sex '${expected}' --mode '${mode}' --role ${role} --prefix ${prefix} --outdir .
    """
}

process ROH_UPD {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'genotypes.txt'
    path 'cytoband.txt.gz'
    path 'imprinted.tsv'
    path 'clinvar_matches.tsv'
    path 'roh_upd.py'
    path 'sex_check.json'
    val window_snp
    val window_het
    val window_missing
    val window_threshold
    val min_snp
    val min_kb
    val max_gap_kb
    val max_kb_per_snp

    output:
    tuple path('roh_segments.tsv'), path('roh_upd.json'), path('roh_upd.md')

    script:
    """
    python3 roh_upd.py --genotypes genotypes.txt --cytoband cytoband.txt.gz --imprinted imprinted.tsv \\
        --matches clinvar_matches.tsv --window-snp '${window_snp}' --window-het '${window_het}' \\
        --window-missing '${window_missing}' --window-threshold '${window_threshold}' --min-snp '${min_snp}' \\
        --min-kb '${min_kb}' --max-gap-kb '${max_gap_kb}' --max-kb-per-snp '${max_kb_per_snp}' --outdir .
    """
}

process ACMG_SF_TAG {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'clinvar_matches.tsv'
    path 'acmg.tsv'
    path 'acmg_sf_tag.py'
    val sex

    output:
    tuple path('clinvar_matches.acmg_sf.tsv'), path('acmg_sf_summary.json'), path('acmg_sf_summary.md')

    script:
    """
    python3 acmg_sf_tag.py --matches clinvar_matches.tsv --acmg acmg.tsv --sex '${sex}' --outdir .
    """
}

process ASSAY_COVERAGE {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'clinvar.vcf.gz'
    path 'genotypes.txt'
    path 'clinvar_matches.tsv'
    path 'acmg.tsv'
    path 'neurodevelopment_gene_evidence.json'
    path 'assay_coverage_context.md'
    path 'assay_coverage.py'

    output:
    tuple path('assay_coverage.tsv'), path('assay_coverage.json'), path('assay_coverage.md')

    script:
    '''
    python3 assay_coverage.py --clinvar clinvar.vcf.gz --genotypes genotypes.txt --matches clinvar_matches.tsv \\
        --acmg acmg.tsv --evidence neurodevelopment_gene_evidence.json --context-file assay_coverage_context.md --outdir .
    '''
}

process CLINVAR_DELTA {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'previous_clinvar_matches.tsv'
    path 'clinvar_matches.tsv'
    path previous, stageAs: 'previous_summary.json'
    path current, stageAs: 'current_summary.json'
    path 'clinvar_delta.py'

    output:
    tuple path('clinvar_delta.tsv'), path('clinvar_delta.json'), path('clinvar_delta.md')

    script:
    def oldArg = previous ? '--previous-summary previous_summary.json' : ''
    def newArg = current ? '--current-summary current_summary.json' : ''
    """
    python3 clinvar_delta.py --previous previous_clinvar_matches.tsv --current clinvar_matches.tsv ${oldArg} ${newArg} --outdir .
    """
}

process VALIDATE_PARENT_BUILD {
    tag "$role"
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    tuple val(role), path('genotypes.txt')
    path 'clinvar.vcf.gz'
    path 'validate_build.py'

    output:
    tuple val(role), path("build_validation_${role}.json")

    script:
    """
    python3 validate_build.py --input genotypes.txt --clinvar clinvar.vcf.gz --output build_validation_${role}.json
    """
}

process CONVERT_FULL {
    tag "$role"
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: '*.full_qc.json'

    input:
    tuple val(role), path('genotypes.txt')
    path 'reference.fa'
    path 'reference.fa.fai'
    path 'convert_to_vcf.py'

    output:
    tuple val(role), path("${role}.full.vcf"), emit: vcfs
    path "${role}.full_qc.json", emit: qc

    script:
    """
    python3 convert_to_vcf.py --input genotypes.txt --reference reference.fa --include-ref --build GRCh38 \\
        --sample-id ${role} --output ${role}.full.vcf --qc ${role}.full_qc.json
    """
}

process IMPUTE_REGIONS {
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: 'imputation_summary.*'

    input:
    path 'child.full.vcf'
    path 'imputation'
    path 'beagle.jar'
    path 'impute_regions.py'
    val min_gp
    val min_af

    output:
    path 'pharmcat_input.vcf', emit: vcf
    tuple path('imputation_summary.json'), path('imputation_summary.md'), emit: summaries

    script:
    """
    sandbox-exec -p '(version 1)(allow default)(deny network*)' python3 impute_regions.py \\
        --target child.full.vcf --panel-dir imputation --beagle beagle.jar --min-gp '${min_gp}' --min-af '${min_af}' --outdir .
    """
}

process PHARMCAT {
    tag "$label"
    publishDir params.outdir, mode: 'copy', overwrite: true
    stageInMode 'copy'

    input:
    tuple val(label), path('input.vcf')
    path 'pharmcat_report.py'
    val install_dir
    val env_dir

    output:
    tuple path("pharmcat_${label}_summary.tsv"), path("pharmcat_${label}_summary.json"),
          path("pharmcat_${label}_summary.md"), path("pharmcat/${label}.report.html")

    script:
    """
    E='${env_dir}/bin'
    sandbox-exec -p '(version 1)(allow default)(deny network*)' env PATH="\$E:\$PATH" \\
        BCFTOOLS_PATH="\$E/bcftools" BGZIP_PATH="\$E/bgzip" "\$E/python3" \\
        '${install_dir}/pharmcat_pipeline' input.vcf -o pharmcat -bf ${label} \\
        -reporterJson -reporterHtml -reporterCallsOnlyTsv
    base=pharmcat/${label}
    args=(--label ${label})
    if [[ -f \$base.match_warnings.txt ]]; then args+=(--warnings "\$base.match_warnings.txt"); fi
    input=input.vcf
    if [[ ! -f \$input ]]; then input=input.vcf.bgz; fi
    python3 pharmcat_report.py --report-tsv "\$base.report.tsv" --match-json "\$base.match.json" \\
        --missing-vcf "\$base.missing_pgx_var.vcf" --input-vcf "\$input" "\${args[@]}" --outdir .
    """
}

process TRIO_ANALYSIS {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'child.full.vcf'
    path parents
    path 'clinvar_matches.tsv'
    path 'compound_het_candidates.tsv'
    path 'trio_analysis.py'
    val child_sex
    val max_error_rate

    output:
    tuple path('trio_plp_homozygous.tsv'), path('trio_compound_het_phase.tsv'), path('trio_upd_by_chromosome.tsv'),
          path('trio_qc.json'), path('trio_qc.md')

    script:
    """
    args=()
    for role in mother father; do
        if [[ -f \$role.full.vcf ]]; then args+=("--\$role-vcf" "\$role.full.vcf"); fi
    done
    python3 trio_analysis.py --child-vcf child.full.vcf "\${args[@]}" --child-sex '${child_sex}' \\
        --matches clinvar_matches.tsv --compound-hets compound_het_candidates.tsv --max-error-rate '${max_error_rate}' --outdir .
    """
}

// Give each logical input a stable manifest key even when several sources share a basename.
process NAME_PROVENANCE_INPUT {
    tag "$name"

    input:
    tuple val(name), path('source')

    output:
    path "${name}"

    script:
    """
    ln -s source '${name}'
    """
}

process RECORD_DEEPER_PROVENANCE {
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    path 'inputs/*'
    path 'workflow/*'
    path 'outputs/*'
    val nextflow_version
    val delta
    val family
    val pharmcat
    val impute

    output:
    path 'deeper_provenance.json'

    script:
    """
    python3 - '${nextflow_version}' '${delta}' '${family}' '${pharmcat}' '${impute}' <<'PY'
    import hashlib
    import json
    import platform
    import subprocess
    import sys
    from pathlib import Path

    manifest = {}
    for folder, key in [('inputs', 'inputs'), ('workflow', 'workflow_files'), ('outputs', 'outputs')]:
        manifest[key] = {}
        for path in sorted(Path(folder).iterdir()):
            digest = hashlib.sha256()
            with path.open('rb') as source:
                for chunk in iter(lambda: source.read(1024 * 1024), b''):
                    digest.update(chunk)
            name = path.name
            if folder == 'outputs' and name in ('genotyped.report.html', 'imputed.report.html'):
                name = 'pharmcat/' + name
            manifest[key][name] = dict(sha256=digest.hexdigest(), size_bytes=path.stat().st_size)
    manifest["optional_steps"] = dict(clinvar_delta=sys.argv[2] == 'true', trio=sys.argv[3] or None)
    if sys.argv[4] == 'true':
        manifest["optional_steps"].update(pharmcat=True, impute=sys.argv[5] == 'true')
    java = subprocess.run(["java", "-version"], capture_output=True, text=True, check=True)
    manifest["runtime"] = {"nextflow": sys.argv[1], "python": platform.python_version(),
                           "java": (java.stderr or java.stdout).strip()}
    Path("deeper_provenance.json").write_text(json.dumps(manifest, indent=2) + chr(10), encoding="utf-8")
    PY
    """
}

workflow {
    if (!params.input) error 'Provide --input with the same array export used in main.nf'
    if (!(params.sex in ['male','female','unknown']) || !(params.sex_check in ['fail','warn']))
        error 'Invalid --sex or --sex_check'
    if ((params.mother || params.father) && params.sex == 'unknown')
        error 'Family analysis requires --sex male or --sex female'
    params.keySet().findAll { it.startsWith('roh_') || it in ['trio_max_error_rate','impute_min_gp','impute_min_af'] }.each { key ->
        if (!(params[key].toString() ==~ /[0-9]+([.][0-9]+)?/)) error "Invalid numeric option: $key"
    }
    if (params.impute && !params.pharmcat) error '--impute true requires --pharmcat true'
    def source = { p -> file(p, checkIfExists: true, glob: false) }
    def scripts = [:]
    def scriptFile = { name -> scripts[name] = source("${projectDir}/scripts/${name}") }
    def inputs = [:]
    def register = { name, p -> inputs[name] = source(p) }
    def installDir = file(params.pharmcat_dir).toAbsolutePath()
    def envDir = file(params.pharmcat_env).toAbsolutePath()
    if (params.pharmcat) {
        if ([installDir, envDir].any { it.toString().contains("'") }) error 'Unsupported quote in tool path'
        if (!installDir.resolve('SETUP.json').toFile().isFile())
            error "Missing ${installDir}/SETUP.json. Run python3 scripts/setup_pharmcat.py first."
        register('SETUP.json', installDir.resolve('SETUP.json'))
        register('pharmcat.jar', installDir.resolve('pharmcat.jar'))
        scriptFile('setup_pharmcat.py')
    }
    def matches = register('clinvar_matches.tsv', params.matches)
    def vcf = register('genotypes.grch38.vcf', params.vcf)
    def evidence = register('neurodevelopment_gene_evidence.json', params.evidence)
    def genotypes = register('genotypes.txt', params.input)
    def gnomad = register('gnomad_sites.tsv.gz', params.gnomad)
    def cytoband = register('cytoband.txt.gz', params.cytoband)
    def imprinted = register('imprinted.tsv', params.imprinted)
    def acmg = register('acmg.tsv', params.acmg_sf)
    def clinvar = register('clinvar.vcf.gz', params.clinvar)

    def family = params.mother && params.father ? 'trio' : params.mother ? 'duo_mother' : params.father ? 'duo_father' : ''
    def samples = [tuple('child', genotypes, params.sex)]
    for (role in ['mother', 'father']) {
        if (params[role]) {
            samples << tuple(role, register("${role}_genotypes.txt", params[role]), role == 'mother' ? 'female' : 'male')
        }
    }
    def allSamples = Channel.fromList(samples)
    SEX_CHECK(allSamples, scriptFile('sex_check.py'), params.sex_check)
    def childCheck = SEX_CHECK.out.checks.filter { role, json -> role == 'child' }.map { role, json -> json }

    SCREEN_COMPOUND_HETS(matches, vcf, scriptFile('analyze_compound_hets.py'))
    RANK_NEURODEVELOPMENT(matches, evidence, scriptFile('rank_neurodevelopment.py'))
    RARE_CALL_QC(genotypes, gnomad, matches, scriptFile('rare_call_qc.py'), params.sex, childCheck)
    ROH_UPD(genotypes, cytoband, imprinted, matches, scriptFile('roh_upd.py'), childCheck,
        params.roh_window_snp, params.roh_window_het, params.roh_window_missing, params.roh_window_threshold,
        params.roh_min_snp, params.roh_min_kb, params.roh_max_gap_kb, params.roh_max_kb_per_snp)
    ACMG_SF_TAG(matches, acmg, scriptFile('acmg_sf_tag.py'), params.sex)
    ASSAY_COVERAGE(clinvar, genotypes, matches, acmg, evidence, scriptFile('assay_coverage_context.md'),
        scriptFile('assay_coverage.py'))

    TERTIARY_REVIEW(ACMG_SF_TAG.out.map { tsv, json, md -> tsv },
        RARE_CALL_QC.out.sites, RARE_CALL_QC.out.summary,
        ASSAY_COVERAGE.out.map { tsv, json, md -> tsv }, SCREEN_COMPOUND_HETS.out.candidates,
        ROH_UPD.out.map { tsv, json, md -> tsv }, scriptFile('tertiary_review.py'))

    def outputs = SEX_CHECK.out.checks.map { role, json -> json }.mix(SEX_CHECK.out.reports,
        SCREEN_COMPOUND_HETS.out.candidates, SCREEN_COMPOUND_HETS.out.summary,
        RANK_NEURODEVELOPMENT.out.variants, RANK_NEURODEVELOPMENT.out.summary,
        RARE_CALL_QC.out.summary, RARE_CALL_QC.out.sites, RARE_CALL_QC.out.report,
        ROH_UPD.out, ACMG_SF_TAG.out, ASSAY_COVERAGE.out, TERTIARY_REVIEW.out)
    if (params.previous_matches) {
        def old = register('previous_clinvar_matches.tsv', params.previous_matches)
        def prevSummary = params.previous_summary ? register('previous_summary.json', params.previous_summary) : []
        def curSummary = params.current_summary ? register('current_summary.json', params.current_summary) : []
        CLINVAR_DELTA(old, matches, prevSummary, curSummary, scriptFile('clinvar_delta.py'))
        outputs = outputs.mix(CLINVAR_DELTA.out)
    }
    if (family || params.pharmcat) {
        def reference = register('reference.fa', params.genome_reference)
        def index = register('reference.fa.fai', "${params.genome_reference}.fai")
        def exports = allSamples.map { role, raw, expected -> tuple(role, raw) }
        def checked = exports.join(SEX_CHECK.out.checks)
        def ready = checked.filter { role, raw, sex -> role == 'child' }.map { role, raw, sex -> tuple(role, raw) }
        if (family) {
            VALIDATE_PARENT_BUILD(exports.filter { role, raw -> role != 'child' }, clinvar, scriptFile('validate_build.py'))
            def parents = checked.join(VALIDATE_PARENT_BUILD.out).map { role, raw, sex, build -> tuple(role, raw) }
            ready = ready.mix(parents)
            outputs = outputs.mix(VALIDATE_PARENT_BUILD.out.map { role, json -> json })
        }
        CONVERT_FULL(ready, reference, index, scriptFile('convert_to_vcf.py'))
        def vcfs = CONVERT_FULL.out.vcfs
        def childVcf = vcfs.filter { role, path -> role == 'child' }.map { role, path -> path }
        outputs = outputs.mix(CONVERT_FULL.out.qc)
        if (family) {
            def parents = vcfs.filter { role, path -> role != 'child' }.map { role, path -> path }.collect(sort: true)
            TRIO_ANALYSIS(childVcf, parents, matches, SCREEN_COMPOUND_HETS.out.candidates,
                scriptFile('trio_analysis.py'), params.sex, params.trio_max_error_rate)
            outputs = outputs.mix(TRIO_ANALYSIS.out)
        }
        if (params.pharmcat) {
            def pgxInputs = childVcf.map { path -> tuple('genotyped', path) }
            if (params.impute) {
                def panel = source(params.imputation_dir)
                register('panel_manifest.json', panel.resolve('panel_manifest.json'))
                def beagle = source(params.beagle_jar)
                register('beagle.jar', beagle)
                scriptFile('fetch_imputation_panel.py')
                IMPUTE_REGIONS(childVcf, panel, beagle, scriptFile('impute_regions.py'), params.impute_min_gp, params.impute_min_af)
                pgxInputs = pgxInputs.mix(IMPUTE_REGIONS.out.vcf.map { path -> tuple('imputed', path) })
                outputs = outputs.mix(IMPUTE_REGIONS.out.summaries)
            }
            PHARMCAT(pgxInputs, scriptFile('pharmcat_report.py'), installDir.toString(), envDir.toString())
            outputs = outputs.mix(PHARMCAT.out)
        }
    }
    def namedInputs = Channel.fromList(inputs.collect { name, path -> tuple(name, path) })
        .branch {
            canonical: it[0] == it[1].name
            rename: true
        }
    NAME_PROVENANCE_INPUT(namedInputs.rename)
    def inputFiles = namedInputs.canonical.map { name, path -> path }.mix(NAME_PROVENANCE_INPUT.out)
    // SCREEN_COMPOUND_HETS imports this helper alongside its staged script.
    scriptFile('annotate_clinvar.py')
    def workflowFiles = Channel.of(source("${projectDir}/deeper_analysis.nf"), source("${projectDir}/deeper_nextflow.config"))
        .mix(Channel.fromList(scripts.values() as List))
    RECORD_DEEPER_PROVENANCE(inputFiles.collect(sort: true), workflowFiles.collect(sort: true),
        outputs.flatten().collect(sort: true), nextflow.version.toString(), (params.previous_matches as boolean), family,
        (params.pharmcat as boolean), (params.impute as boolean))
}
