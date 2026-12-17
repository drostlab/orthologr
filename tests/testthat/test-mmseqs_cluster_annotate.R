protein_file <- system.file("seqs/ortho_thal_aa.fasta", package = "orthologr")
subject_prot <- system.file("seqs/ortho_lyra_aa.fasta", package = "orthologr")
both_files   <- c(protein_file, subject_prot)

mmseqs_available <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

fasta_ids <- function(file) names(seqinr::read.fasta(file, seqtype = "AA", as.string = TRUE))

# a tiny cluster table that does not need MMseqs2: every sequence is its own cluster
singleton_clusters <- function() {
        ids <- c(fasta_ids(protein_file), fasta_ids(subject_prot))
        tibble::tibble(representative_id = ids, member_id = ids)
}

# --- Input validation and joins (no MMseqs2 needed) ----------------------------------

test_that("mmseqs_cluster_annotate() errors on missing input files", {
        expect_error(mmseqs_cluster_annotate(input_file = "does_not_exist.fasta"), regexp = "were not found")
        expect_error(
                mmseqs_cluster_annotate(input_file = list(a = "does_not_exist.fasta")),
                regexp = "were not found"
        )
})

test_that("mmseqs_cluster_annotate() errors on an invalid algorithm", {
        expect_error(mmseqs_cluster_annotate(input_file = protein_file, algorithm = "x"), regexp = "should be one of")
})

test_that("mmseqs_cluster_annotate() validates cluster_table columns", {
        expect_error(
                mmseqs_cluster_annotate(input_file = protein_file, cluster_table = data.frame(a = 1)),
                regexp = "'cluster_table' is missing required column"
        )
})

test_that("mmseqs_cluster_annotate() validates realign columns", {
        expect_error(
                mmseqs_cluster_annotate(input_file = protein_file,
                                        cluster_table = singleton_clusters(),
                                        realign = data.frame(representative_id = "a", member_id = "a")),
                regexp = "'realign' is missing required column"
        )
})

test_that("mmseqs_cluster_annotate() annotates a supplied cluster_table with the source file", {
        res <- suppressMessages(
                mmseqs_cluster_annotate(input_file = both_files, cluster_table = singleton_clusters())
        )
        expect_true(tibble::is_tibble(res))
        expect_equal(names(res), c("representative_id", "member_id", "file_name"))
        expect_equal(nrow(res), 40)
        expect_equal(sort(unique(res$file_name)), sort(basename(both_files)))
        expect_equal(sum(res$file_name == basename(protein_file)), 20)
})

test_that("mmseqs_cluster_annotate() uses the names of a named list as file_name labels", {
        res <- suppressMessages(
                mmseqs_cluster_annotate(
                        input_file    = list("thal" = protein_file, "lyra" = subject_prot),
                        cluster_table = singleton_clusters()
                )
        )
        expect_equal(sort(unique(res$file_name)), c("lyra", "thal"))
        expect_equal(sum(res$file_name == "thal"), 20)
})

test_that("mmseqs_cluster_annotate() does not call MMseqs2 when cluster_table is supplied", {
        old_path <- Sys.getenv("PATH")
        on.exit(Sys.setenv(PATH = old_path), add = TRUE)
        Sys.setenv(PATH = tempdir())
        expect_message(
                mmseqs_cluster_annotate(input_file = both_files, cluster_table = singleton_clusters()),
                "skipping the MMseqs2 clustering"
        )
})

test_that("mmseqs_cluster_annotate() joins the realign statistics", {
        clusters <- singleton_clusters()
        realign  <- tibble::tibble(
                representative_id = clusters$representative_id,
                member_id         = clusters$member_id,
                approx_pident     = 100, evalue = 0, bitscore = 500, qcovhsp = 100, scovhsp = 100
        )
        res <- suppressMessages(
                mmseqs_cluster_annotate(input_file = both_files, cluster_table = clusters, realign = realign)
        )
        expect_true(all(c("approx_pident", "evalue", "bitscore", "qcovhsp", "scovhsp") %in% names(res)))
        expect_true(all(res$approx_pident == 100))
        expect_equal(nrow(res), nrow(clusters))
})

test_that("mmseqs_cluster_annotate() warns about duplicate sequence IDs", {
        expect_warning(
                suppressMessages(
                        mmseqs_cluster_annotate(input_file = c(protein_file, protein_file),
                                                cluster_table = singleton_clusters()[1:20, ])
                ),
                "Duplicate sequence IDs"
        )
})

# --- End-to-end (needs MMseqs2) -----------------------------------------------------------

test_that("mmseqs_cluster_annotate() clusters and annotates in one call", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        res <- suppressMessages(mmseqs_cluster_annotate(input_file = both_files, min_seq_id = 0.5))
        expect_equal(names(res), c("representative_id", "member_id", "file_name"))
        expect_equal(nrow(res), 40)
        expect_false(anyNA(res$file_name))
})

test_that("mmseqs_cluster_annotate() works with linclust", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        res <- suppressMessages(
                mmseqs_cluster_annotate(input_file = both_files, algorithm = "linclust", min_seq_id = 0.9)
        )
        expect_equal(nrow(res), 40)
})

test_that("mmseqs_cluster_annotate() combines mmseqs_cluster() and mmseqs_cluster_realign()", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        clusters <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        stats    <- suppressMessages(mmseqs_cluster_realign(both_files, clusters))
        res <- suppressMessages(
                mmseqs_cluster_annotate(both_files, cluster_table = clusters, realign = stats)
        )
        expect_equal(nrow(res), nrow(clusters))
        expect_false(anyNA(res$approx_pident))
        expect_false(anyNA(res$file_name))
})

test_that("mmseqs_cluster_annotate() gives the same clusters as mmseqs_cluster()", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        direct    <- suppressMessages(mmseqs_cluster(both_files, min_seq_id = 0.5))
        annotated <- suppressMessages(mmseqs_cluster_annotate(both_files, min_seq_id = 0.5))
        expect_setequal(paste(direct$representative_id, direct$member_id),
                        paste(annotated$representative_id, annotated$member_id))
})
