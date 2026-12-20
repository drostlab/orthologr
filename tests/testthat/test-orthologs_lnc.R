query_lnc   <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
subject_lnc <- system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr")

mmseqs_available <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

mock_orthologs <- function(env) {
        function(...) {
                env$captured <- list(...)
                tibble::tibble(query_id = "a", subject_id = "b")
        }
}

test_that("orthologs_lnc() errors on an unsupported aligner", {
        expect_error(
                orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc, aligner = "diamond"),
                "'mmseqs' or 'blast'"
        )
})

test_that("orthologs_lnc() errors on an unsupported ortho_detection method", {
        expect_error(
                orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc, ortho_detection = "DIAMOND_RBH"),
                "orthology detection method"
        )
})

test_that("orthologs_lnc() errors for several subject files", {
        expect_error(
                orthologs_lnc(query_file = query_lnc, subject_file = c(subject_lnc, subject_lnc)),
                "only defined for pairwise comparisons"
        )
        expect_error(
                orthologs_lnc(query_file = query_lnc, subject_file = c(subject_lnc, subject_lnc),
                              ortho_detection = "BH", aligner = "blast"),
                "only defined for pairwise comparisons"
        )
})

test_that("orthologs_lnc() errors for protein seq_type", {
        expect_error(
                orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc, seq_type = "protein"),
                "'dna' or 'cds'"
        )
})

test_that("orthologs_lnc() uses MMseqs2 on the nucleotide level by default", {
        env <- new.env()
        testthat::local_mocked_bindings(orthologs = mock_orthologs(env))
        res <- suppressMessages(orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc))
        expect_s3_class(res, "tbl_df")
        expect_equal(env$captured$ortho_detection, "MMSEQS_RBH")
        expect_equal(env$captured$search_type, "nucleotide")
        expect_equal(env$captured$seq_type, "dna")
        expect_equal(env$captured$query_file, query_lnc)
        expect_equal(env$captured$subject_files, subject_lnc)
})

test_that("orthologs_lnc() maps ortho_detection = 'BH' to MMSEQS_BH and forwards options", {
        env <- new.env()
        testthat::local_mocked_bindings(orthologs = mock_orthologs(env))
        suppressMessages(orthologs_lnc(
                query_file = query_lnc, subject_file = subject_lnc,
                ortho_detection = "BH", sensitivity_mode = "sensitive",
                eval = "1E-3", mmseqs_params = "--min-seq-id 0.5"
        ))
        expect_equal(env$captured$ortho_detection, "MMSEQS_BH")
        expect_equal(env$captured$sensitivity_mode, "sensitive")
        expect_equal(env$captured$eval, "1E-3")
        expect_equal(env$captured$mmseqs_params, "--min-seq-id 0.5")
})

test_that("orthologs() rejects protein sequences for nucleotide searches", {
        expect_error(
                orthologs(query_file = query_lnc, subject_files = subject_lnc,
                          seq_type = "protein", ortho_detection = "MMSEQS_BH",
                          search_type = "nucleotide"),
                "requires nucleotide sequences"
        )
})

test_that("orthologs_lnc() with aligner = 'blast' requires metablastr", {
        skip_if(requireNamespace("metablastr", quietly = TRUE), "metablastr is installed")
        expect_error(
                orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc, aligner = "blast"),
                "metablastr"
        )
})

test_that("orthologs_lnc() MMseqs2 RBH returns unique reciprocal pairs", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        res <- suppressMessages(orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc))
        expect_gt(nrow(res), 0L)
        expect_true(all(c("query_id", "subject_id", "perc_identity", "alig_length", "qcovhsp") %in% names(res)))
        expect_equal(nrow(res), dplyr::n_distinct(res$query_id))
        expect_equal(nrow(res), dplyr::n_distinct(res$subject_id))
})

test_that("orthologs_lnc() MMseqs2 BH returns one hit per query and RBH is a subset", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        bh  <- suppressMessages(orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc, ortho_detection = "BH"))
        rbh <- suppressMessages(orthologs_lnc(query_file = query_lnc, subject_file = subject_lnc, ortho_detection = "RBH"))
        expect_equal(nrow(bh), dplyr::n_distinct(bh$query_id))
        expect_lte(nrow(rbh), nrow(bh))
        expect_true(all(paste(rbh$query_id, rbh$subject_id) %in% paste(bh$query_id, bh$subject_id)))
})
