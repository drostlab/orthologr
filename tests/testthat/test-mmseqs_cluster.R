protein_file <- system.file("seqs/ortho_thal_aa.fasta", package = "orthologr")
subject_prot <- system.file("seqs/ortho_lyra_aa.fasta", package = "orthologr")
cds_file     <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")

mmseqs_available <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

fasta_ids <- function(file) names(seqinr::read.fasta(file, seqtype = "AA", as.string = TRUE))

# --- Input validation (no MMseqs2 needed) --------------------------------------

test_that("mmseqs_cluster() errors on missing input files", {
        expect_error(mmseqs_cluster(input_file = "does_not_exist.fasta"), regexp = "were not found")
        expect_error(mmseqs_cluster(input_file = c(protein_file, "does_not_exist.fasta")), regexp = "were not found")
})

test_that("mmseqs_cluster() errors on an invalid algorithm", {
        expect_error(mmseqs_cluster(input_file = protein_file, algorithm = "deepclust"), regexp = "should be one of")
})

test_that("mmseqs_cluster() validates cov_mode", {
        expect_error(mmseqs_cluster(input_file = protein_file, cov_mode = 6),  regexp = "valid cov_mode")
        expect_error(mmseqs_cluster(input_file = protein_file, cov_mode = -1), regexp = "valid cov_mode")
        expect_error(mmseqs_cluster(input_file = protein_file, cov_mode = c(0, 1)), regexp = "valid cov_mode")
})

test_that("mmseqs_cluster() validates coverage", {
        expect_error(mmseqs_cluster(input_file = protein_file, coverage = 1.5), regexp = "'coverage'")
        expect_error(mmseqs_cluster(input_file = protein_file, coverage = -0.1), regexp = "'coverage'")
        expect_error(mmseqs_cluster(input_file = protein_file, coverage = "high"), regexp = "'coverage'")
})

test_that("mmseqs_cluster() validates min_seq_id (a fraction, not a percentage)", {
        expect_error(mmseqs_cluster(input_file = protein_file, min_seq_id = 50), regexp = "'min_seq_id'")
        expect_error(mmseqs_cluster(input_file = protein_file, min_seq_id = -1), regexp = "'min_seq_id'")
})

test_that("mmseqs_cluster() validates cluster_mode", {
        expect_error(mmseqs_cluster(input_file = protein_file, cluster_mode = 4), regexp = "valid cluster_mode")
})

test_that("mmseqs_cluster() validates sensitivity_mode", {
        expect_error(mmseqs_cluster(input_file = protein_file, sensitivity_mode = "ultra-sensitive"),
                     regexp = "valid sensitivity_mode")
})

test_that("mmseqs_cluster() validates search_type and seq_type", {
        expect_error(mmseqs_cluster(input_file = protein_file, search_type = "x"), regexp = "'protein' or 'nucleotide'")
        expect_error(mmseqs_cluster(input_file = protein_file, seq_type = "protein", search_type = "nucleotide"),
                     regexp = "requires nucleotide sequences")
})

test_that("mmseqs_cluster() defaults to bidirectional coverage and the same -s as diamond", {
        defaults <- formals(mmseqs_cluster)
        expect_equal(eval(defaults$cov_mode), 0)
        expect_equal(eval(defaults$coverage), 0.8)
        expect_equal(eval(defaults$algorithm)[1], "cluster")
        expect_equal(eval(defaults$sensitivity_mode), "fast")
        expect_null(eval(defaults$min_seq_id))
})

# --- Output structure (needs MMseqs2) ---------------------------------------------

test_that("mmseqs_cluster() returns a tibble with the deepclust() columns", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_cluster(input_file = protein_file))
        expect_true(tibble::is_tibble(result))
        expect_equal(names(result), c("representative_id", "member_id"))
        expect_type(result$representative_id, "character")
        expect_type(result$member_id, "character")
})

test_that("mmseqs_cluster() assigns every input sequence to exactly one cluster", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_cluster(input_file = protein_file))
        expect_setequal(result$member_id, fasta_ids(protein_file))
        expect_equal(anyDuplicated(result$member_id), 0L)
})

test_that("mmseqs_cluster() representatives are members of their own cluster", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_cluster(input_file = c(protein_file, subject_prot), min_seq_id = 0.5))
        reps <- unique(result$representative_id)
        expect_true(all(reps %in% result$member_id[result$representative_id == result$member_id]))
})

test_that("mmseqs_cluster() clusters several files together", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_cluster(input_file = c(protein_file, subject_prot), min_seq_id = 0.5))
        expect_setequal(result$member_id, c(fasta_ids(protein_file), fasta_ids(subject_prot)))
        # orthologs of the two proteomes share clusters, so there are fewer clusters than sequences
        expect_lt(dplyr::n_distinct(result$representative_id), nrow(result))
})

test_that("mmseqs_cluster() merges input files and warns about duplicated IDs", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_warning(
                suppressMessages(mmseqs_cluster(input_file = c(protein_file, protein_file))),
                "Duplicate sequence IDs"
        )
})

test_that("mmseqs_cluster() min_seq_id controls the number of clusters", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        files  <- c(protein_file, subject_prot)
        strict <- suppressMessages(mmseqs_cluster(input_file = files, min_seq_id = 1))
        loose  <- suppressMessages(mmseqs_cluster(input_file = files, min_seq_id = 0.5))
        expect_gt(dplyr::n_distinct(strict$representative_id), dplyr::n_distinct(loose$representative_id))
        # at 100% identity only (near-)identical sequences are merged
        expect_gte(dplyr::n_distinct(strict$representative_id), 38)
})

# --- Coverage criteria -----------------------------------------------------------

test_that("mmseqs_cluster() reports the bidirectional coverage default", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs_cluster(input_file = protein_file),
                "--cov-mode 0 \\(bidirectional.*-c 0\\.8"
        )
})

test_that("mmseqs_cluster() reports other coverage modes without the bidirectional note", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        msgs <- testthat::capture_messages(
                mmseqs_cluster(input_file = protein_file, cov_mode = 1, coverage = 0.5)
        )
        expect_true(any(grepl("--cov-mode 1, -c 0.5", msgs, fixed = TRUE)))
        expect_false(any(grepl("bidirectional", msgs)))
})

test_that("mmseqs_cluster() coverage thresholds change the clustering", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        files <- c(protein_file, subject_prot)
        none  <- suppressMessages(mmseqs_cluster(input_file = files, min_seq_id = 0.3, coverage = 0))
        high  <- suppressMessages(mmseqs_cluster(input_file = files, min_seq_id = 0.3, coverage = 1))
        expect_lte(dplyr::n_distinct(none$representative_id), dplyr::n_distinct(high$representative_id))
})

# --- Algorithms -----------------------------------------------------------------------

test_that("mmseqs_cluster() explains the sensitivity mode of the cascaded clustering", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs_cluster(input_file = protein_file),
                "sensitivity mode: 'fast' \\(-s 4\\.0\\)"
        )
})

test_that("mmseqs_cluster() runs linclust", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_cluster(input_file = protein_file, algorithm = "linclust"))
        expect_equal(names(result), c("representative_id", "member_id"))
        expect_setequal(result$member_id, fasta_ids(protein_file))
})

test_that("mmseqs_cluster() says that -s does not apply to linclust", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs_cluster(input_file = protein_file, algorithm = "linclust"),
                "does not apply to linear-time clustering"
        )
})

test_that("mmseqs_cluster() linclust accepts several files", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_cluster(input_file = c(protein_file, subject_prot), algorithm = "linclust", min_seq_id = 0.9)
        )
        expect_setequal(result$member_id, c(fasta_ids(protein_file), fasta_ids(subject_prot)))
})

test_that("mmseqs_cluster() cluster_mode 2 (greedy by length, CD-HIT like) works", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_cluster(input_file = c(protein_file, subject_prot), min_seq_id = 0.5, cluster_mode = 2)
        )
        expect_setequal(result$member_id, c(fasta_ids(protein_file), fasta_ids(subject_prot)))
})

# --- Sequence types ----------------------------------------------------------------------

test_that("mmseqs_cluster() translates CDS before clustering", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs_cluster(input_file = cds_file, seq_type = "cds"))
        expect_equal(nrow(result), 20)
        expect_setequal(result$member_id, fasta_ids(protein_file))
})

test_that("mmseqs_cluster() clusters nucleotide sequences with search_type = 'nucleotide'", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_cluster(input_file = cds_file, seq_type = "cds", search_type = "nucleotide")
        )
        expect_equal(names(result), c("representative_id", "member_id"))
        expect_equal(nrow(result), 20)
})

test_that("mmseqs_cluster() clusters nucleotide sequences of several files with linclust", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_cluster(
                        input_file  = c(cds_file, system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr")),
                        seq_type    = "cds",
                        search_type = "nucleotide",
                        algorithm   = "linclust",
                        min_seq_id  = 0.7
                )
        )
        expect_equal(nrow(result), 40)
})

# --- Options ------------------------------------------------------------------------------

test_that("mmseqs_cluster() accepts eval, a numeric sensitivity_mode and mmseqs_params", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs_cluster(input_file = protein_file, eval = 1e-3, sensitivity_mode = 5.7,
                               mmseqs_params = "--cluster-reassign 1")
        )
        expect_equal(nrow(result), 20)
})

test_that("mmseqs_cluster() errors if MMseqs2 rejects the parameters", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_error(
                suppressMessages(mmseqs_cluster(input_file = protein_file, mmseqs_params = "--this-is-not-a-parameter")),
                regexp = "non-zero status"
        )
})

test_that("mmseqs_cluster() stores the TSV with save.output", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        out_dir <- tempfile("mmseqs_cluster_out_")
        dir.create(out_dir)
        on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
        result <- suppressMessages(mmseqs_cluster(input_file = protein_file, save.output = out_dir))
        saved <- list.files(out_dir, pattern = "_cluster\\.tsv$", full.names = TRUE)
        expect_length(saved, 1)
        expect_equal(length(readLines(saved)), nrow(result))
})

test_that("mmseqs_cluster() reads gzip-compressed input", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        gz_file <- tempfile(fileext = ".fasta.gz")
        con <- gzfile(gz_file, "w")
        writeLines(readLines(protein_file), con)
        close(con)
        on.exit(unlink(gz_file), add = TRUE)
        result <- suppressMessages(mmseqs_cluster(input_file = gz_file))
        expect_equal(nrow(result), 20)
})
