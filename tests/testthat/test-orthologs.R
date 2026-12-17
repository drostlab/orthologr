query_cds   <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
subject_cds <- system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr")
query_aa    <- system.file("seqs/ortho_thal_aa.fasta",  package = "orthologr")
subject_aa  <- system.file("seqs/ortho_lyra_aa.fasta",  package = "orthologr")

diamond_available <- isTRUE(tryCatch(is_installed_diamond(), error = function(e) FALSE))
blast_available   <- isTRUE(tryCatch(is_installed_blast(),   error = function(e) FALSE))

pair_ids <- function(tbl) paste(tbl$query_id, tbl$subject_id)

test_that("orthologs() errors on an unsupported ortho_detection method ...", {
        expect_error(
                orthologs(query_file = query_cds, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "INVALID"),
                "Unsupported orthology detection method"
        )
})

test_that("orthologs() errors for pairwise-only methods with several subject files ...", {
        for (method in c("DIAMOND_RBH", "DIAMOND_BH", "BH", "RBH")) {
                expect_error(
                        orthologs(query_file = query_aa,
                                  subject_files = c(subject_aa, subject_aa),
                                  ortho_detection = method),
                        "only defined for pairwise comparisons"
                )
        }
})

test_that("orthologs() Orthofinder2 placeholder returns NULL invisibly ...", {
        expect_message(
                res <- orthologs(query_file = query_aa, subject_files = subject_aa,
                                 ortho_detection = "Orthofinder2"),
                "under development"
        )
        expect_null(res)
})

test_that("orthologs() DIAMOND_RBH returns unique query/subject pairs ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        res <- suppressMessages(
                orthologs(query_file = query_cds, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "DIAMOND_RBH")
        )
        expect_true(all(c("query_id", "subject_id") %in% names(res)))
        expect_gt(nrow(res), 0L)
        expect_equal(anyDuplicated(pair_ids(res)), 0L)
})

test_that("orthologs() cds and protein input give the same DIAMOND orthologs ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        from_cds <- suppressMessages(
                orthologs(query_file = query_cds, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "DIAMOND_RBH")
        )
        from_aa <- suppressMessages(
                orthologs(query_file = query_aa, subject_files = subject_aa,
                          seq_type = "protein", ortho_detection = "DIAMOND_RBH")
        )
        expect_setequal(pair_ids(from_cds), pair_ids(from_aa))
})

test_that("orthologs() DIAMOND_BH returns one hit per query ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        res <- suppressMessages(
                orthologs(query_file = query_cds, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "DIAMOND_BH")
        )
        expect_gt(nrow(res), 0L)
        expect_equal(nrow(res), length(unique(res$query_id)))
})

test_that("orthologs() BLAST BH and RBH run and agree with DIAMOND on the example data ...", {
        skip_if_not(blast_available,   "BLAST is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        for (method in c("BH", "RBH")) {
                blast_res <- suppressMessages(
                        orthologs(query_file = query_cds, subject_files = subject_cds,
                                  seq_type = "cds", ortho_detection = method)
                )
                diamond_res <- suppressMessages(
                        orthologs(query_file = query_cds, subject_files = subject_cds,
                                  seq_type = "cds",
                                  ortho_detection = paste0("DIAMOND_", method))
                )
                expect_gt(nrow(blast_res), 0L)
                expect_setequal(pair_ids(blast_res), pair_ids(diamond_res))
        }
})

test_that("orthologs() BLAST accepts max.target.seqs ...", {
        skip_if_not(blast_available, "BLAST is not installed or not on PATH")
        res <- suppressMessages(
                orthologs(query_file = query_cds, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "BH",
                          max.target.seqs = 5)
        )
        expect_gt(nrow(res), 0L)
})

test_that("orthologs() honours delete_corrupt_cds for the query file ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        # append one nucleotide to the first query CDS so its length is not a multiple of 3
        lines <- readLines(query_cds)
        first_header <- grep("^>", lines)[1]
        first_id <- sub("^>", "", strsplit(lines[first_header], " ")[[1]][1])
        lines[first_header + 1] <- paste0(lines[first_header + 1], "A")
        corrupt_query <- tempfile(fileext = ".fasta")
        writeLines(lines, corrupt_query)
        # read.cds() reports corrupted CDS in a file written to the working directory
        old_wd <- setwd(tempdir())
        on.exit(setwd(old_wd), add = TRUE)

        kept <- suppressMessages(
                orthologs(query_file = corrupt_query, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "DIAMOND_RBH",
                          delete_corrupt_cds = FALSE)
        )
        dropped <- suppressMessages(
                orthologs(query_file = corrupt_query, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "DIAMOND_RBH",
                          delete_corrupt_cds = TRUE)
        )
        expect_true(first_id %in% kept$query_id)
        expect_false(first_id %in% dropped$query_id)
})
