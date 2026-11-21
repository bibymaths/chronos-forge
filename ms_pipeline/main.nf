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
include { MSSTATS_PTM                        } from './modules/msstatsptm'

// ── Main workflow ───────────────────────────────────────────

workflow {
    // Validate required input parameters before doing any work
    if ( !params.raw_dir )   { error "Missing required parameter: --raw_dir"   }
    if ( !params.fasta )     { error "Missing required parameter: --fasta"     }
    if ( !params.annotation ){ error "Missing required parameter: --annotation"}
    if ( !params.contrasts ) { error "Missing required parameter: --contrasts" }

    // Site-level phosphorylation route. 'none' (default) runs nothing new.
    // 'msstatsptm' is a gated, NOT-validated scaffold (see modules/msstatsptm.nf);
    // its output is site-level and never mixed with protein-level fold changes.
    def phospho_routes = ['none', 'msstatsptm']
    if ( !(params.phospho_route in phospho_routes) ) {
        error "Invalid --phospho_route '${params.phospho_route}': expected one of ${phospho_routes.join(', ')}"
    }
    def ptm_globals = [
        params.ptm_global_evidence,
        params.ptm_global_protein_groups,
        params.ptm_global_annotation,
    ]
    def n_globals = ptm_globals.count { v -> v }
    if ( params.phospho_route == 'msstatsptm' && !(n_globals in [0, 3]) ) {
        error "MSstatsPTM global profiling needs all three of --ptm_global_evidence, " +
              "--ptm_global_protein_groups, --ptm_global_annotation (or none); got ${n_globals}"
    }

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

    // Step 6: Format for MSstats (protein-level only)
    // phospho is an optional MaxQuant output. msstats_format.R keeps the
    // argument for signature compatibility but ignores it: Phospho (STY)Sites
    // is not site-level group-comparison evidence. Site-level analysis is the
    // separate, gated --phospho_route msstatsptm (Step 8).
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

    // Step 8 (optional, gated): site-level MSstatsPTM route → ${outdir}/phospho.
    // The protein-level path above is unchanged regardless of this route.
    if ( params.phospho_route == 'msstatsptm' ) {
        def globals = n_globals == 3
            ? Channel.value(ptm_globals.collect { p -> file(p, checkIfExists: true) })
            : Channel.value([])
        MSSTATS_PTM(
            MAXQUANT.out.evidence,
            params.fasta,
            params.annotation,
            params.contrasts,
            globals
        )
    }
}
