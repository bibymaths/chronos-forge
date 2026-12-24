// KNOWN BROKEN (2026-12-24): rocker/tidyverse:4.3 does not install MSstats or
// MSstatsConvert, which bin/msstats_format.R and bin/msstats_compare.R load.
// A real (non-stub) run of these processes fails. See docs/checked.md.
process MSSTATS_FORMAT {
    container 'rocker/tidyverse:4.3'

    input:
    path evidence
    path protein_groups
    path annotation
    path phospho

    output:
    path "msstats_input.rds", emit: rds

    script:
    def phospho_arg = phospho ? "\"${phospho[0]}\"" : '""'
    """
    Rscript "${projectDir}/bin/msstats_format.R" \
        "${evidence}" "${protein_groups}" "${annotation}" \
        ${phospho_arg} "msstats_input.rds"
    """
    stub:
    """
    echo 'STUB_ONLY_NOT_A_VALID_RDS' > msstats_input.rds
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

    stub:
    """
    cat > fold_changes.csv <<'EOF'
ProteinName,Label,logFC,adj.pvalue,issue
TEST_PROTEIN_1,T60_vs_T0,1.0,0.01,
TEST_PROTEIN_2,T60_vs_T0,-0.4,0.20,
EOF
    """
}
