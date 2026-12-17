cds_file     <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
subject_cds  <- system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr")
protein_file <- system.file("seqs/ortho_thal_aa.fasta",  package = "orthologr")
subject_prot <- system.file("seqs/ortho_lyra_aa.fasta",  package = "orthologr")

expected_cols <- c(
        "query_id", "subject_id", "perc_identity", "num_ident_matches",
        "alig_length", "mismatches", "gap_openings", "n_gaps", "pos_match",
        "ppos", "q_start", "q_end", "q_len", "qcov", "qcovhsp",
        "s_start", "s_end", "s_len", "evalue", "bit_score", "score_raw"
)

mmseqs_available  <- isTRUE(tryCatch(is_installed_mmseqs(),  error = function(e) FALSE))
diamond_available <- isTRUE(tryCatch(is_installed_diamond(), error = function(e) FALSE))

test_that("mmseqs_best() errors on an invalid sensitivity_mode", {
        expect_error(
                mmseqs_best(query_file = cds_file, subject_file = subject_cds, sensitivity_mode = "ultra-sensitive"),
                regexp = "valid sensitivity_mode"
        )
})

test_that("mmseqs_best() errors on an invalid search_type", {
        expect_error(
                mmseqs_best(query_file = cds_file, subject_file = subject_cds, search_type = "x"),
                regexp = "'protein' or 'nucleotide'"
        )
})

test_that("mmseqs_best() returns a tibble with the diamond() columns", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_best(query_file = cds_file, subject_file = subject_cds))
        expect_true(tibble::is_tibble(result))
        expect_equal(sort(names(result)), sort(expected_cols))
})

test_that("mmseqs_best() returns exactly one hit per query", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_best(query_file = cds_file, subject_file = subject_cds))
        expect_gt(nrow(result), 0L)
        expect_equal(nrow(result), dplyr::n_distinct(result[["query_id"]]))
})

test_that("mmseqs_best() keeps the hit with the lowest e-value of each query", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        all_hits <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        best     <- suppressMessages(mmseqs_best(query_file = cds_file, subject_file = subject_cds))
        min_evalue <- tapply(all_hits$evalue, all_hits$query_id, min)
        expect_equal(unname(best$evalue), as.numeric(min_evalue[best$query_id]))
})

test_that("mmseqs_best() works with protein input", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_best(query_file = protein_file, subject_file = subject_prot, seq_type = "protein")
        )
        expect_gt(nrow(result), 0L)
        expect_equal(nrow(result), dplyr::n_distinct(result[["query_id"]]))
})

test_that("mmseqs_best() works with a nucleotide search", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_best(query_file = cds_file, subject_file = subject_cds, search_type = "nucleotide")
        )
        expect_gt(nrow(result), 0L)
        expect_equal(nrow(result), dplyr::n_distinct(result[["query_id"]]))
})

test_that("mmseqs_best() explains the sensitivity mode", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs_best(query_file = cds_file, subject_file = subject_cds),
                "sensitivity mode: 'fast' \\(-s 4\\.0\\)"
        )
})

test_that("mmseqs_best() agrees with diamond_best() on the best hit of (almost) every query", {
        skip_if_not(mmseqs_available,  "MMseqs2 is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        m <- suppressMessages(mmseqs_best(query_file = cds_file, subject_file = subject_cds))
        d <- suppressMessages(diamond_best(query_file = cds_file, subject_file = subject_cds))
        shared <- intersect(m$query_id, d$query_id)
        agree  <- mean(m$subject_id[match(shared, m$query_id)] == d$subject_id[match(shared, d$query_id)])
        expect_gte(agree, 0.8)
})
