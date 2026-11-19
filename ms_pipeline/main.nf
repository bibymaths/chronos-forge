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
    // Validate required input parameters before doing any work
    if ( !params.raw_dir )   { error "Missing required parameter: --raw_dir"   }
    if ( !params.fasta )     { error "Missing required parameter: --fasta"     }
    if ( !params.annotation ){ error "Missing required parameter: --annotation"}
    if ( !params.contrasts ) { error "Missing required parameter: --contrasts" }

    // Channel of raw files from the input directory; fail fast when none exist
    raw_ch = Channel
        .fromPath("${params.raw_dir}/*.raw", checkIfExists: true)
        .ifEmpty { error "No .raw files found in directory: ${params.raw_dir}" }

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
    // phospho is an optional MaxQuant output; pass the channel directly —
    // MSSTATS_FORMAT declares it optional: true and handles absence in script.
    MSSTATS_FORMAT(
        MAXQUANT.out.evidence,
        MAXQUANT.out.protein_groups,
        params.annotation,
        MAXQUANT.out.phospho.toList()
    )

    // Step 7: Run MSstats group comparison → fold_changes.csv
    // Output is published via publishDir in the MSSTATS_COMPARE process
    MSSTATS_COMPARE(
        MSSTATS_FORMAT.out.rds,
        params.contrasts
    )
}
