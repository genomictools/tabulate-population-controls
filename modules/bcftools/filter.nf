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
    def cat_clean  = category.toString().trim()
    def is_syn     = (cat_clean == "Synonymous")
    def vep_freq   = params.freq_tag == "VEP"
    def use_cadd   = cat_clean in ["High", "Damaging"]
    def rescue     = !is_syn && (params.remove_benign || params.remove_lc || use_cadd)
    def is_path    = "(CLIN_SIG ~ 'pathogenic' && CLIN_SIG !~ 'conflicting')"
    def not_path   = "(CLIN_SIG = '.' || CLIN_SIG !~ 'pathogenic' || CLIN_SIG ~ 'conflicting')"

    def cols = []
    def excl = []
    def incl = []

    // Population frequency (applied to ALL categories including Synonymous)
    if (vep_freq) {
        cols << "${params.AF_COL}:Float" << "${params.MAX_AF_COL}:Float"
        excl << "${params.AF_COL} > ${params.AF} || ${params.MAX_AF_COL} > ${params.AF}"
    }

    // Reliability: benign and LC are removed unless pathogenic (skipped for Synonymous)
    if (!is_syn) {
        def unreliable = []
        if (params.remove_benign) { unreliable << "CLIN_SIG ~ 'benign'" }
        if (params.remove_lc)     { unreliable << "LoF = 'LC'" }
        if (unreliable)           { excl << "((${unreliable.join(' || ')}) && ${not_path})" }
        if (params.remove_vus)    { excl << "CLIN_SIG ~ 'conflicting'" }
    }

    if (rescue || (!is_syn && params.remove_vus) || cat_clean in ["Pathogenic", "Damaging"]) { cols << "CLIN_SIG" }
    if (!is_syn && params.remove_lc)                                                       { cols << "LoF" }

    // Category filters
    if (cat_clean == "Rare") {
        // No additional filters for Rare category
    } else if (cat_clean == "Synonymous") {
        cols << "Consequence"
        incl << "Consequence ~ 'synonymous_variant'"
    } else if (cat_clean == "Pathogenic") {
        incl << "${is_path}"
    } else if (cat_clean == "High") {
        cols << "IMPACT"
        incl << "IMPACT='HIGH'"
    } else if (cat_clean == "Damaging") {
        cols << "IMPACT"
        incl << "IMPACT='HIGH' || IMPACT='MODERATE' || ${is_path}"
    } else if (cat_clean == "PTV") {
        cols << "Consequence"
        incl << "Consequence~'stop_gained' || Consequence~'frameshift_variant' || Consequence~'splice_acceptor_variant'"
    } else if (cat_clean == "Stop") {
        cols << "Consequence"
        incl << "Consequence~'stop_gained'"
    } else if (cat_clean == "Splicing") {
        cols << "SpliceAI_pred_DS_AG:Float" << "SpliceAI_pred_DS_AL:Float" << "SpliceAI_pred_DS_DG:Float" << "SpliceAI_pred_DS_DL:Float"
        incl << "SpliceAI_pred_DS_AG > ${params.DS} || SpliceAI_pred_DS_AL > ${params.DS} || SpliceAI_pred_DS_DG > ${params.DS} || SpliceAI_pred_DS_DL > ${params.DS}"
    } else {
        exit "Category: ${cat_clean} is not recognized"
    }

    // Low CADD is removed unless pathogenic (skipped for Synonymous)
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
    
    def site_excl = []
    if (params.lcr)    { site_excl << "INFO/lcr=1" }
    if (params.segdup) { site_excl << "INFO/segdup=1" }
    def site_excl_cmd = site_excl ? "-e \"${site_excl.join(' || ')}\"" : ""

    """
    #!/bin/bash
    # Apply the filters using bcftools
    bcftools view -f PASS ${site_excl_cmd} -Ou ${file} | \
    bcftools norm -m -any -Ou | \
    bcftools view -e 'ALT="*"' -Ou | \
    if   [ ${params.AN} -gt 0 ];            then bcftools view -i "${params.AN_COL} >= ${params.AN}" -Ou; else cat; fi | \
    if   [ ${params.AC} -gt 0 ];            then bcftools view -i "${params.AC_COL} >= ${params.AC}" -Ou; else cat; fi | \
    if   [ "${params.freq_tag}" != "VEP" ]; then bcftools filter -e "${params.AF_COL} > ${params.AF} || ${params.MAX_AF_COL} > ${params.AF}" -Ou; else cat; fi | \
    if   [ "${params.fix_vep_header}" = "true" ]; then bcftools view -Ov | sed 's/ID=${params.vep_tag},Number=A/ID=${params.vep_tag},Number=./; s/~/,/g' | bcftools view -Ou; else cat; fi | \
    if   [ "$has_cols" = "true" ];          then bcftools +split-vep -a "${params.vep_tag}" -s worst -c "$cols_str" -Ou; else cat; fi | \
    if   [ "$has_excl" = "true" ];          then bcftools view -e "$excl_str" -Ou; else cat; fi | \
    if   [ "$has_incl" = "true" ];          then bcftools view -i "$incl_str" -Ou; else cat; fi | \
    bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Ou | \
    bcftools view --threads ${task.cpus} -Oz -o ${cohort}.${key}.${category}.vcf.gz

    # Index the VCF
    tabix ${cohort}.${key}.${category}.vcf.gz
    
    # Count the number of variants
    n_variants=\$(bcftools index -n ${cohort}.${key}.${category}.vcf.gz)
    """
}
