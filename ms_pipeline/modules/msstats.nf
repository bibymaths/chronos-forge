process MSSTATS_FORMAT {
    container 'rocker/tidyverse:4.3'

    input:
    path evidence
    path protein_groups
    path annotation
    path phospho, optional: true

    output:
    path "msstats_input.rds", emit: rds

    script:
    def phospho_arg = phospho ? "\"${phospho}\"" : ''
    """
    Rscript "${projectDir}/bin/msstats_format.R" \
        "${evidence}" "${protein_groups}" "${annotation}" \
        ${phospho_arg} "msstats_input.rds"
    """
}

process MSSTATS_COMPARE {
    container 'rocker/tidyverse:4.3'
    publishDir "${params.outdir}/ms", mode: 'copy'

    input:
    path rds
    path contrasts

    output:
    path "fold_changes.csv", emit: fold_changes

    script:
    """
    Rscript "${projectDir}/bin/msstats_compare.R" \
        "${rds}" "${contrasts}" "fold_changes.csv"
    """
}
