/*
 * MSSTATS_PTM — site-level phosphorylation group comparison via MSstatsPTM.
 *
 * SCIENTIFIC STATUS: NOT VALIDATED. This is a gated scaffold
 * (--phospho_route msstatsptm). The R script targets the MSstatsPTM 2.14.0
 * reference manual while the pinned container ships 2.12.0; argument
 * compatibility between the two is unverified and the script has never been
 * executed against real data.
 *
 * Outputs are site-level (Protein column holds site keys such as
 * Q04206_S536) and are published under ${params.outdir}/phospho, separate
 * from the protein-level MSstats fold_changes.csv. The unadjusted (PTM.Model)
 * and protein-adjusted (ADJUSTED.Model) estimates are distinct estimands and
 * are written to separate files; they must never be merged.
 *
 * global_files: either an empty list (no global profiling run) or exactly
 * three files in order [evidence, proteinGroups, annotation] of the
 * unmodified global-profiling run. The adjusted output exists only when they
 * are given (and the model returns rows).
 */
process MSSTATS_PTM {
    container 'quay.io/biocontainers/bioconductor-msstatsptm:2.12.0--r45ha27e39d_0'
    publishDir "${params.outdir}/phospho", mode: 'copy'

    input:
    path evidence
    path fasta
    path annotation
    path contrasts
    path global_files, stageAs: 'global/*'

    output:
    path "phospho_site_unadjusted.csv", emit: unadjusted
    path "phospho_site_adjusted.csv",   emit: adjusted, optional: true

    script:
    // main.nf guarantees 0 or 3 files; the R script re-checks the arg count.
    def globals = global_files instanceof List ? global_files : [global_files]
    def global_args = globals.collect { f -> "\"${f}\"" }.join(' ')
    """
    Rscript "${projectDir}/bin/msstatsptm_compare.R" \\
        "${evidence}" "${annotation}" "${fasta}" "${contrasts}" "." \\
        ${global_args}
    """

    stub:
    // SYNTHETIC STUB ONLY: fixed placeholder numbers that exercise the
    // orchestration/file contract. They are not MSstatsPTM output and carry
    // no biological meaning. Headers mirror PTM.Model / ADJUSTED.Model as
    // documented in the MSstatsPTM 2.14.0 manual.
    def globals = global_files instanceof List ? global_files : [global_files]
    def write_adjusted = globals.size() == 3 ? 'true' : 'false'
    """
    cat > phospho_site_unadjusted.csv <<'EOF'
Protein,Label,log2FC,SE,Tvalue,DF,pvalue,adj.pvalue,issue,MissingPercentage,ImputationPercentage
Q04206_S536,T60_vs_T0,1.2,0.3,4.0,6,0.007,0.02,,0,0
Q04206_S468,T60_vs_T0,-0.5,0.4,-1.25,6,0.26,0.39,,0,0
P25963_S32_S36,T60_vs_T0,2.1,0.35,6.0,6,0.001,0.003,,0,0
EOF

    if [ '${write_adjusted}' = 'true' ]; then
        cat > phospho_site_adjusted.csv <<'EOF'
Protein,Label,log2FC,SE,Tvalue,DF,pvalue,adj.pvalue,GlobalProtein,Adjusted
Q04206_S536,T60_vs_T0,0.9,0.4,2.25,6,0.065,0.1,Q04206,TRUE
Q04206_S468,T60_vs_T0,-0.8,0.5,-1.6,6,0.16,0.16,Q04206,TRUE
P25963_S32_S36,T60_vs_T0,2.4,0.45,5.33,6,0.002,0.006,P25963,TRUE
EOF
    fi
    """
}
