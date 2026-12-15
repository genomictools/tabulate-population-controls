process FILTER {
    tag "${cohort}:${key}:${category}"

    label 'simple'
	label 'bcftools'

    publishDir("${params.output_dir}/filtered/", mode: 'copy')

    input:
    tuple val(cohort), val(key),
          path(file), path(index),
          val(n_variants),
          val(category)

    output:
    tuple val(cohort), val(key), val(category),
          path("${cohort}.${key}.${category}.vcf.gz"),
          path("${cohort}.${key}.${category}.vcf.gz.tbi"),
          env(n_variants)
        
    script:
    // The VEP field is parsed once; every filter below uses the extracted columns.
    // Exclusions are evaluated together, as in icr_variants.sh, followed by one category inclusion.
    def vep_freq   = params.freq_tag == "VEP"
    def use_cadd   = category in ["High", "Damaging"]
    def rescue     = params.remove_benign || params.remove_lc || use_cadd
    def not_path   = "(CLIN_SIG = '.' || CLIN_SIG !~ 'pathogenic')"

    def cols = []
    def excl = []
    def incl = []

    // Population frequency
    if (vep_freq) {
        cols << "${params.AF_COL}:Float" << "${params.MAX_AF_COL}:Float"
        excl << "${params.AF_COL} > ${params.AF} || ${params.MAX_AF_COL} > ${params.AF}"
    }

    // Reliability: benign and LC are removed unless pathogenic
    def unreliable = []
    if (params.remove_benign) { unreliable << "CLIN_SIG ~ 'benign'" }
    if (params.remove_lc)     { unreliable << "LoF = 'LC'" }
    if (unreliable)           { excl << "((${unreliable.join(' || ')}) && ${not_path})" }
    if (params.remove_vus)    { excl << "CLIN_SIG ~ 'conflicting'" }

    if (rescue || params.remove_vus || category in ["Pathogenic", "Damaging"]) { cols << "CLIN_SIG" }
    if (params.remove_lc)                                                      { cols << "LoF" }

    // Category filters
    if (category == "Rare") {
        // No additional filters for Rare category
    } else if (category == "Pathogenic") {
        incl << "CLIN_SIG ~ 'pathogenic' || CLIN_SIG ~ 'likely_pathogenic'"
    } else if (category == "High") {
        cols << "IMPACT"
        incl << "IMPACT='HIGH'"
    } else if (category == "Damaging") {
        cols << "IMPACT"
        incl << "IMPACT='HIGH' || IMPACT='MODERATE' || CLIN_SIG ~ 'pathogenic'"
    } else if (category == "PTV") {
        cols << "Consequence"
        incl << "Consequence~'stop_gained' || Consequence~'frameshift_variant' || Consequence~'splice_acceptor_variant'"
    } else if (category == "Stop") {
        cols << "Consequence"
        incl << "Consequence~'stop_gained'"
    } else if (category == "Splicing") {
        cols << "SpliceAI_pred_DS_AG:Float" << "SpliceAI_pred_DS_AL:Float" << "SpliceAI_pred_DS_DG:Float" << "SpliceAI_pred_DS_DL:Float"
        incl << "SpliceAI_pred_DS_AG > ${params.DS} || SpliceAI_pred_DS_AL > ${params.DS} || SpliceAI_pred_DS_DG > ${params.DS} || SpliceAI_pred_DS_DL > ${params.DS}"
    } else {
        exit "Category: ${category} is not recognized"
    }

    // Low CADD is removed unless pathogenic
    if (use_cadd) {
        cols << "CADD_PHRED:Float"
        excl << "(CADD_PHRED < ${params.CADD} && ${not_path})"
    }

    def has_cols = cols ? true : false
    def has_excl = excl ? true : false
    def has_incl = incl ? true : false
    def cols_str = cols.unique().join(',')
    def excl_str = excl.join(' || ')
    def incl_str = incl.join(' || ')

    """
    #!/bin/bash
    # Apply the filters using bcftools
    bcftools view -f PASS -e 'INFO/lcr=1 || INFO/segdup=1 || INFO/fail_interval_qc=1' -Ou ${file} | \
    if   [ ${params.AC} -gt 0 ];            then bcftools view -i "${params.AC_COL} >= ${params.AC}" -Ou; else cat; fi | \
    bcftools norm -m -any -Ou | \
    bcftools view -e 'ALT="*"' -Ou | \
    if   [ "${params.freq_tag}" != "VEP" ]; then bcftools filter -e "${params.AF_COL} > ${params.AF}" -Ou; else cat; fi | \
    if   [ "${params.fix_vep_header}" = "true" ]; then bcftools view -Ov | sed 's/ID=${params.vep_tag},Number=A/ID=${params.vep_tag},Number=./; s/~/,/g' | bcftools view -Ou; else cat; fi | \
    if   [ "$has_cols" = "true" ];          then bcftools +split-vep -a "${params.vep_tag}" -s worst -c "$cols_str" -Ou; else cat; fi | \
    if   [ "$has_excl" = "true" ];          then bcftools view -e "$excl_str" -Ou; else cat; fi | \
    if   [ "$has_incl" = "true" ];          then bcftools view -i "$incl_str" -Ou; else cat; fi | \
    bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Ou | \
    bcftools view --threads ${task.cpus} -Oz -o ${cohort}.${key}.${category}.vcf.gz

    # Index the VCF
    tabix ${cohort}.${key}.${category}.vcf.gz
    
    # Count the number of samples and variants
    n_variants=\$(bcftools index -n ${cohort}.${key}.${category}.vcf.gz)
    """
}
