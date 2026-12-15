process SUMMARIZE {
    tag "${cohort}:${key}:${category}"

    label 'simple'
    label 'rocker'

    publishDir("${params.output_dir}/genes", mode: 'copy')

    input:
    tuple val(cohort), val(key), val(category), path(file), val(n_variants)

    output:
    tuple val(cohort), val(key), val(category),
          path("${cohort}.${key}.${category}.gene.tsv"),
          env(n_variants)

    script:
    """
    #!/bin/bash
    echo -e "gene\tnvar\tac\tan\taf\tnhom" > ${cohort}.${key}.${category}.gene.tsv
    awk 'FNR > 1' ${file} | \
    sort -u | \
    awk '
    {
        gene = \$1
        if (gene == ".") next
        variant_key = gene SUBSEP \$2

        if (!(variant_key in seen)) {
            seen[variant_key] = 1
            nvar[gene]++
        }

        ac[gene] += \$3
        an[gene] += \$4
        if (\$5 != "." && \$5 != "") af[gene] += \$5
        nhom[gene] += \$6
    }
    END {
        for (gene in nvar) {
            printf "%s\t%d\t%d\t%d\t%f\t%d\\n", gene, nvar[gene], ac[gene], an[gene], af[gene], nhom[gene]
        }
    }
    ' \
    >> ${cohort}.${key}.${category}.gene.tsv

    # Count the number of samples and variants
    n_variants=\$(wc -l < ${cohort}.${key}.${category}.gene.tsv)
    """
}
