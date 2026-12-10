/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RAXTAX_PREFILTER - optional fast prefilter ahead of alignment and the expensive
    EPA-ng-based SATIVA subworkflow, using raxtax (https://github.com/noahares/raxtax)
    to self-classify the reference set and catch severely mislabeled sequences early.

    Runs on unaligned sequences: raxtax classifies plain sequences and never needs an
    alignment, so running this before ENSURE_ALIGNED lets flagged sequences skip
    alignment entirely, not just placement.

    Workflow:
      1. Rewrite headers to raxtax's format (also strips any
         gap characters, a no-op on unaligned input)         (RAXTAXFORMAT)
      2. Self-classify (database == query)                   (RAXTAX)
      3. Keep the best hit per query, flag disagreements
         at params.raxtax_filter_rank                         (RAXTAXFILTER)

    Sequences must already be normalised to FASTA by the caller (workflows/taxmarker.nf).

    Sequences RAXTAXFILTER flags never reach alignment or EPA-ng placement: they're
    reported directly in the final mislabels output (see workflows/taxmarker.nf), tagged
    method=raxtax to distinguish them from SATIVAEPANG_MISREPORT's (method=sativa) rows.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { RAXTAXFORMAT  } from '../../../modules/local/raxtaxformat/main'
include { RAXTAX        } from '../../../modules/local/raxtax/main'
include { RAXTAXFILTER  } from '../../../modules/local/raxtaxfilter/main'

workflow RAXTAX_PREFILTER {

    take:
    ch_input // channel: [ val(meta), path(taxonomy), path(sequences) ]; taxonomy is seq_name<TAB>rank1;rank2;..., sequences unaligned FASTA, already normalised by the caller

    main:
    // Rewrite headers to raxtax's `>id;tax=<lineage>;` form.
    RAXTAXFORMAT(ch_input.map { meta, tax, seq -> [ meta, seq, tax ] })
    def ch_raxtax_fasta = RAXTAXFORMAT.out.fasta

    // Self-classification: database and query are the same file. --skip-exact-matches
    // (set via conf/modules.config) drops each query's own trivial self-hit, so the
    // classification reflects genuine similarity to the *other* reference sequences.
    RAXTAX(ch_raxtax_fasta, ch_raxtax_fasta.map { _meta, fasta -> fasta })

    RAXTAXFILTER(
        RAXTAX.out.out.join(ch_input)
    )

    emit:
    kept      = RAXTAXFILTER.out.taxonomy.join(RAXTAXFILTER.out.alignment) // channel: [ val(meta), path(taxonomy), path(sequences) ], sequences NOT flagged by raxtax
    mislabels = RAXTAXFILTER.out.mislabels                                 // channel: [ val(meta), path(tsv) ], raxtax-flagged sequences, method=raxtax
}
