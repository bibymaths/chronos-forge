#!/usr/bin/env nextflow

/*
 * ═══════════════════════════════════════════════════════════
 * CHRONOS-FORGE — Mass Spectrometry Pipeline (Phase 2)
 * ProteoWizard → MaxQuant → MSstats
 * ═══════════════════════════════════════════════════════════
 */

nextflow.enable.dsl = 2

// ── Module includes ─────────────────────────────────────────

include { INTEGRITY_CHECK                    } from './modules/integrity'
include { INTEGRITY_CHECK as INTEGRITY_MQ    } from './modules/integrity'
include { MSCONVERT                          } from './modules/msconvert'
include { MAXQUANT                           } from './modules/maxquant'
include { MSSTATS_FORMAT; MSSTATS_COMPARE    } from './modules/msstats'
include { MZQC_CHECK                         } from './modules/mzqc_check'

// ── Main workflow ───────────────────────────────────────────

workflow {
    // Channel of raw files from the input directory
    raw_ch = Channel.fromPath(params.raw_dir + "/*.raw")

    // Step 1: Convert raw → mzML
    mzml_ch = MSCONVERT(raw_ch)

    // Step 2: Integrity check after conversion
    INTEGRITY_CHECK(
        mzml_ch.map { f -> tuple("post_msconvert", f, "SKIP") }
    )

    // Step 3: QC metrics on mzML files
    MZQC_CHECK(mzml_ch)

    // Step 4: Collect all mzML files and run MaxQuant
    mzml_all = mzml_ch.collect()
    MAXQUANT(mzml_all, params.fasta, params.mqpar)

    // Step 5: Integrity check after MaxQuant
    INTEGRITY_MQ(
        MAXQUANT.out.evidence.map { f -> tuple("post_maxquant", f, "SKIP") }
    )

    // Step 6: Format for MSstats
    // Use a placeholder path when phospho output is absent
    phospho_ch = MAXQUANT.out.phospho.ifEmpty(file("NO_PHOSPHO"))
    MSSTATS_FORMAT(
        MAXQUANT.out.evidence,
        MAXQUANT.out.protein_groups,
        params.annotation,
        phospho_ch
    )

    // Step 7: Run MSstats group comparison → fold_changes.csv
    // Output is published via publishDir in the MSSTATS_COMPARE process
    MSSTATS_COMPARE(
        MSSTATS_FORMAT.out.rds,
        params.contrasts
    )
}
