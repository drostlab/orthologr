cds_file     <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
subject_cds  <- system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr")
protein_file <- system.file("seqs/ortho_thal_aa.fasta",  package = "orthologr")
subject_prot <- system.file("seqs/ortho_lyra_aa.fasta",  package = "orthologr")

mmseqs_available  <- isTRUE(tryCatch(is_installed_mmseqs(),  error = function(e) FALSE))
diamond_available <- isTRUE(tryCatch(is_installed_diamond(), error = function(e) FALSE))

pair_ids <- function(tbl) paste(tbl$query_id, tbl$subject_id)

test_that("mmseqs_rec() errors on an invalid sensitivity_mode", {
        expect_error(
                mmseqs_rec(query_file = cds_file, subject_file = subject_cds, sensitivity_mode = "ultra-sensitive"),
                regexp = "valid sensitivity_mode"
        )
})

test_that("mmseqs_rec() errors on an invalid search_type", {
        expect_error(
                mmseqs_rec(query_file = cds_file, subject_file = subject_cds, search_type = "x"),
                regexp = "'protein' or 'nucleotide'"
        )
})

test_that("mmseqs_rec() returns a tibble", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_rec(query_file = cds_file, subject_file = subject_cds))
        expect_true(tibble::is_tibble(result))
        expect_gt(nrow(result), 0L)
})

test_that("mmseqs_rec() returns unique query and subject IDs (one-to-one)", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_rec(query_file = cds_file, subject_file = subject_cds))
        expect_equal(anyDuplicated(result$query_id), 0L)
        expect_equal(anyDuplicated(result$subject_id), 0L)
})

test_that("mmseqs_rec() is a subset of mmseqs_best()", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        best <- suppressMessages(mmseqs_best(query_file = cds_file, subject_file = subject_cds))
        rec  <- suppressMessages(mmseqs_rec(query_file = cds_file, subject_file = subject_cds))
        expect_true(all(pair_ids(rec) %in% pair_ids(best)))
        expect_lte(nrow(rec), nrow(best))
})

test_that("mmseqs_rec() is symmetric: swapping query and subject gives the swapped pairs", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        ab <- suppressMessages(mmseqs_rec(query_file = cds_file, subject_file = subject_cds))
        ba <- suppressMessages(mmseqs_rec(query_file = subject_cds, subject_file = cds_file))
        expect_setequal(paste(ab$query_id, ab$subject_id), paste(ba$subject_id, ba$query_id))
})

test_that("mmseqs_rec() works with protein input", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_rec(query_file = protein_file, subject_file = subject_prot, seq_type = "protein")
        )
        expect_gt(nrow(result), 0L)
})

test_that("mmseqs_rec() works with a nucleotide search", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_rec(query_file = cds_file, subject_file = subject_cds, search_type = "nucleotide")
        )
        expect_gt(nrow(result), 0L)
        expect_equal(anyDuplicated(result$query_id), 0L)
})

test_that("mmseqs_rec() finds the same orthologs as diamond_rec() on the example data", {
        skip_if_not(mmseqs_available,  "MMseqs2 is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        m <- suppressMessages(mmseqs_rec(query_file = cds_file, subject_file = subject_cds))
        d <- suppressMessages(diamond_rec(query_file = cds_file, subject_file = subject_cds))
        overlap <- length(intersect(pair_ids(m), pair_ids(d))) / length(union(pair_ids(m), pair_ids(d)))
        expect_gte(overlap, 0.8)
})
