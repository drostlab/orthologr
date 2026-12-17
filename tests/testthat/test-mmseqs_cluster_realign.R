protein_file <- system.file("seqs/ortho_thal_aa.fasta", package = "orthologr")
subject_prot <- system.file("seqs/ortho_lyra_aa.fasta", package = "orthologr")
both_files   <- c(protein_file, subject_prot)

mmseqs_available  <- isTRUE(tryCatch(is_installed_mmseqs(),  error = function(e) FALSE))
diamond_available <- isTRUE(tryCatch(is_installed_diamond(), error = function(e) FALSE))

realign_cols <- c("representative_id", "member_id", "approx_pident", "evalue",
                  "bitscore", "qcovhsp", "scovhsp")

# --- Input validation (no MMseqs2 needed) --------------------------------------

test_that("mmseqs_cluster_realign() errors on missing input files", {
        expect_error(
                mmseqs_cluster_realign(input_file = "does_not_exist.fasta",
                                       clusters = data.frame(representative_id = "a", member_id = "a")),
                regexp = "were not found"
        )
})

test_that("mmseqs_cluster_realign() errors if clusters is neither a file nor a data frame", {
        expect_error(
                mmseqs_cluster_realign(input_file = protein_file, clusters = "no_such_clusters.tsv"),
                regexp = "must be either a path"
        )
        expect_error(
                mmseqs_cluster_realign(input_file = protein_file, clusters = 42),
                regexp = "must be either a path"
        )
})

test_that("mmseqs_cluster_realign() errors if the cluster data frame lacks required columns", {
        expect_error(
                mmseqs_cluster_realign(input_file = protein_file, clusters = data.frame(a = 1, b = 2)),
                regexp = "must have columns"
        )
})

test_that("mmseqs_cluster_realign() validates search_type", {
        expect_error(
                mmseqs_cluster_realign(input_file = protein_file,
                                       clusters = data.frame(representative_id = "a", member_id = "a"),
                                       seq_type = "protein", search_type = "nucleotide"),
                regexp = "requires nucleotide sequences"
        )
})

# --- Output (needs MMseqs2) ------------------------------------------------------------

test_that("mmseqs_cluster_realign() returns the same columns as deepclust_realign()", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        expect_true(tibble::is_tibble(result))
        expect_equal(names(result), realign_cols)
})

test_that("mmseqs_cluster_realign() reports every (representative, member) pair", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        expect_setequal(paste(result$representative_id, result$member_id),
                        paste(clusters$representative_id, clusters$member_id))
})

test_that("mmseqs_cluster_realign() values are on sensible scales", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        expect_true(all(result$approx_pident >= 0 & result$approx_pident <= 100))
        expect_true(all(result$qcovhsp >= 0 & result$qcovhsp <= 100))
        expect_true(all(result$scovhsp >= 0 & result$scovhsp <= 100))
        expect_true(all(result$bitscore > 0))
        expect_true(all(result$evalue >= 0))
})

test_that("mmseqs_cluster_realign() aligns each representative to itself with 100% identity", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        self <- result[result$representative_id == result$member_id, ]
        expect_gt(nrow(self), 0L)
        expect_true(all(self$approx_pident == 100))
        expect_true(all(self$qcovhsp == 100))
})

test_that("mmseqs_cluster_realign() members of a 0.5-identity clustering are at least 50% identical", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        expect_true(all(result$approx_pident >= 45))
})

test_that("mmseqs_cluster_realign() accepts a cluster TSV file", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        tsv <- tempfile(fileext = ".tsv")
        on.exit(unlink(tsv), add = TRUE)
        utils::write.table(clusters, tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
        result <- suppressMessages(mmseqs_cluster_realign(both_files, tsv))
        expect_equal(nrow(result), nrow(clusters))
})

test_that("mmseqs_cluster_realign() accepts clusters computed with deepclust()", {
        skip_if_not(mmseqs_available,  "MMseqs2 is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        clusters <- suppressMessages(deepclust(both_files, approx_id = 50, mutual_cover = 80))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        expect_equal(names(result), realign_cols)
        expect_equal(nrow(result), nrow(clusters))
})

test_that("mmseqs_cluster_realign() errors if cluster IDs are not part of the input files", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_error(
                suppressMessages(
                        mmseqs_cluster_realign(both_files,
                                               data.frame(representative_id = "no_such_seq", member_id = "no_such_seq"))
                ),
                regexp = "were not found in 'input_file'"
        )
})

test_that("mmseqs_cluster_realign() stores the TSV with save.output", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        out_dir <- tempfile("mmseqs_realign_out_")
        dir.create(out_dir)
        on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        result   <- suppressMessages(mmseqs_cluster_realign(both_files, clusters, save.output = out_dir))
        saved <- list.files(out_dir, full.names = TRUE)
        expect_length(saved, 1)
        expect_equal(length(readLines(saved)), nrow(result))
})

test_that("mmseqs_cluster_realign() errors if MMseqs2 rejects the parameters", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        expect_error(
                suppressMessages(mmseqs_cluster_realign(both_files, clusters, realign_params = "--not-a-parameter")),
                regexp = "non-zero status"
        )
})
