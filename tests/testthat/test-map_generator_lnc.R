query_lnc    <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
subjects_dir <- withr::local_tempdir(.local_envir = teardown_env())
invisible(file.copy(system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr"), subjects_dir))

mmseqs_available <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

test_that("map_generator_lnc() errors for a missing query file", {
        expect_error(
                map_generator_lnc(query_file = "does_not_exist.fasta", subjects_folder = subjects_dir,
                                  output_folder = withr::local_tempdir()),
                "valid path"
        )
})

test_that("map_generator_lnc() errors for an invalid logical_connective", {
        expect_error(
                map_generator_lnc(query_file = query_lnc, subjects_folder = subjects_dir,
                                  output_folder = withr::local_tempdir(), logical_connective = "XOR"),
                "logical_connective"
        )
})

test_that("map_generator_lnc() errors for an empty subjects folder", {
        expect_error(
                map_generator_lnc(query_file = query_lnc, subjects_folder = withr::local_tempdir(),
                                  output_folder = withr::local_tempdir()),
                "seems to be empty"
        )
})

test_that("map_generator_lnc() uses MMseqs2 by default and forwards the aligner", {
        env <- new.env()
        env$calls <- list()
        testthat::local_mocked_bindings(
                orthologs_lnc = function(...) {
                        env$calls[[length(env$calls) + 1]] <- list(...)
                        tibble::tibble(query_id = "q1", subject_id = "s1", perc_identity = 90,
                                       alig_length = 100L, qcovhsp = 80)
                }
        )
        out <- withr::local_tempdir()
        res <- suppressMessages(map_generator_lnc(query_file = query_lnc, subjects_folder = subjects_dir,
                                                  output_folder = out, progress_bar = FALSE))
        expect_equal(env$calls[[1]]$aligner, "mmseqs")
        expect_equal(env$calls[[1]]$ortho_detection, "RBH")
        expect_equal(nrow(res), 1L)

        out2 <- withr::local_tempdir()
        suppressMessages(map_generator_lnc(query_file = query_lnc, subjects_folder = subjects_dir,
                                           output_folder = out2, progress_bar = FALSE, aligner = "blast"))
        expect_equal(env$calls[[2]]$aligner, "blast")
})

test_that("map_generator_lnc() applies the coverage and identity filters", {
        testthat::local_mocked_bindings(
                orthologs_lnc = function(...) {
                        tibble::tibble(query_id = c("q1", "q2", "q3"), subject_id = c("s1", "s2", "s3"),
                                       perc_identity = c(90, 20, 90), alig_length = c(100L, 100L, 100L),
                                       qcovhsp = c(80, 80, 10))
                }
        )
        res <- suppressMessages(map_generator_lnc(
                query_file = query_lnc, subjects_folder = subjects_dir, output_folder = withr::local_tempdir(),
                progress_bar = FALSE, min_qry_coverage_hsp = 30, min_qry_perc_identity = 30
        ))
        expect_equal(res$query_id, "q1")
        expect_true("species" %in% names(res))
})

test_that("map_generator_lnc() creates a map with the MMseqs2 default", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        out <- withr::local_tempdir()
        res <- suppressMessages(map_generator_lnc(
                query_file = query_lnc, subjects_folder = subjects_dir, output_folder = out,
                progress_bar = FALSE
        ))
        expect_gt(nrow(res), 0L)
        expect_true(all(c("species", "query_id", "subject_id", "perc_identity", "alig_length", "qcovhsp") %in% names(res)))
        expect_equal(nrow(res), dplyr::n_distinct(res$query_id))
        expect_true(all(res$qcovhsp >= 30 & res$perc_identity >= 30))
        expect_length(list.files(out), 1L)
})
