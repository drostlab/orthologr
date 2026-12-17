
query_cds    <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
subject_cds  <- system.file("seqs/ortho_lyra_cds.fasta", package = "orthologr")

diamond_available <- isTRUE(tryCatch(is_installed_diamond(), error = function(e) FALSE))
mmseqs_available  <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

test_that("dNdS() errors on invalid ortho_detection ...", {
        expect_error(
                dNdS(
                        query_file      = query_cds,
                        subject_file    = subject_cds,
                        ortho_detection = "INVALID"
                )
        )
})

test_that("dNdS() errors on invalid aa_aln_type ...", {
        expect_error(
                dNdS(
                        query_file   = query_cds,
                        subject_file = subject_cds,
                        aa_aln_type  = "INVALID"
                )
        )
})

test_that("dNdS() errors on invalid codon_aln_tool ...", {
        expect_error(
                dNdS(
                        query_file     = query_cds,
                        subject_file   = subject_cds,
                        codon_aln_tool = "INVALID"
                )
        )
})

test_that("dNdS() errors on invalid dnds_est.method ...", {
        expect_error(
                dNdS(
                        query_file      = query_cds,
                        subject_file    = subject_cds,
                        dnds_est.method = "INVALID"
                )
        )
})

test_that("dNdS() returns a data frame with RBH and Comeron ...\n
          and is non-empty with RBH and Comeron ...\n
          and has required columns with RBH and Comeron ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        result <- dNdS(
                query_file      = query_cds,
                subject_file    = subject_cds,
                ortho_detection = "RBH",
                aa_aln_type     = "pairwise",
                aa_aln_tool     = "NW",
                codon_aln_tool  = "pal2nal",
                dnds_est.method = "Comeron",
                comp_cores      = 1,
                quiet           = TRUE,
                print_citation  = FALSE
        )
        expect_true(is.data.frame(result))
        expect_gt(nrow(result), 0L)
        expect_true(all(c("query_id", "subject_id", "dN", "dS", "dNdS") %in% colnames(result)))
})

test_that("dNdS() dNdS column is numeric with RBH and Comeron ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        result <- dNdS(
                query_file      = query_cds,
                subject_file    = subject_cds,
                ortho_detection = "RBH",
                aa_aln_type     = "pairwise",
                aa_aln_tool     = "NW",
                codon_aln_tool  = "pal2nal",
                dnds_est.method = "Comeron",
                comp_cores      = 1,
                quiet           = TRUE,
                print_citation  = FALSE
        )
        expect_true(is.numeric(result[["dNdS"]]))
})

test_that("dNdS() returns valid results with BH method ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        result <- dNdS(
                query_file      = query_cds,
                subject_file    = subject_cds,
                ortho_detection = "BH",
                aa_aln_type     = "pairwise",
                aa_aln_tool     = "NW",
                codon_aln_tool  = "pal2nal",
                dnds_est.method = "Comeron",
                comp_cores      = 1,
                quiet           = TRUE,
                print_citation  = FALSE
        )
        expect_true(is.data.frame(result))
        expect_gt(nrow(result), 0L)
})

test_that("dNdS() works with Li estimation method ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        result <- dNdS(
                query_file      = query_cds,
                subject_file    = subject_cds,
                ortho_detection = "RBH",
                aa_aln_type     = "pairwise",
                aa_aln_tool     = "NW",
                codon_aln_tool  = "pal2nal",
                dnds_est.method = "Li",
                comp_cores      = 1,
                quiet           = TRUE,
                print_citation  = FALSE
        )
        expect_true(is.data.frame(result))
        expect_gt(nrow(result), 0L)
})

blast_available <- isTRUE(tryCatch(is_installed_blast(), error = function(e) FALSE))

test_that("dNdS() errors on orthology detection methods it does not support ...", {
        for (method in c("PO", "DELTA", "DIAMOND_RBH")) {
                expect_error(
                        dNdS(query_file = query_cds, subject_file = subject_cds,
                             ortho_detection = method),
                        "'BH' or 'RBH'"
                )
        }
})

test_that("dNdS() errors on an unsupported aligner ...", {
        expect_error(
                dNdS(query_file = query_cds, subject_file = subject_cds, aligner = "INVALID"),
                "'diamond', 'mmseqs' or 'blast'"
        )
})

test_that("dNdS() rejects an unsupported orthology method before creating any files ...", {
        old_wd <- setwd(tempdir())
        on.exit(setwd(old_wd), add = TRUE)
        expect_error(
                dNdS(query_file = query_cds, subject_file = subject_cds,
                     ortho_detection = "PO", store_locally = TRUE)
        )
        expect_false(file.exists("orthologr_alignment_files"))
})

test_that("dNdS() with DIAMOND matches the orthologs() hit table ...", {
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        hits <- suppressMessages(
                orthologs(query_file = query_cds, subject_files = subject_cds,
                          seq_type = "cds", ortho_detection = "DIAMOND_RBH")
        )
        result <- suppressMessages(
                dNdS(query_file = query_cds, subject_file = subject_cds,
                     aligner = "diamond", ortho_detection = "RBH", print_citation = FALSE)
        )
        expect_true(all(result$query_id %in% hits$query_id))
        expect_true(all(c("query_id", "subject_id", "dN", "dS", "dNdS") %in% names(result)))
})

test_that("dNdS() works with BLAST and RBH / BH ...", {
        skip_if_not(blast_available, "BLAST is not installed or not on PATH")
        for (method in c("RBH", "BH")) {
                result <- suppressMessages(
                        dNdS(query_file = query_cds, subject_file = subject_cds,
                             aligner = "blast", ortho_detection = method,
                             print_citation = FALSE)
                )
                expect_true(is.data.frame(result))
                expect_gt(nrow(result), 0L)
                expect_true(all(c("query_id", "subject_id", "dN", "dS", "dNdS") %in% names(result)))
        }
})

test_that("dNdS() accepts aligner = 'mmseqs' and reports the same orthologs as DIAMOND", {
        skip_if_not(mmseqs_available,  "MMseqs2 is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        res_mmseqs <- suppressMessages(
                dNdS(query_file = query_cds, subject_file = subject_cds, ortho_detection = "RBH",
                     aligner = "mmseqs", comp_cores = 1, quiet = TRUE, clean_folders = TRUE)
        )
        res_diamond <- suppressMessages(
                dNdS(query_file = query_cds, subject_file = subject_cds, ortho_detection = "RBH",
                     aligner = "diamond", comp_cores = 1, quiet = TRUE, clean_folders = TRUE)
        )
        expect_true(is.data.frame(res_mmseqs))
        expect_gt(nrow(res_mmseqs), 0L)
        expect_setequal(paste(res_mmseqs$query_id, res_mmseqs$subject_id),
                        paste(res_diamond$query_id, res_diamond$subject_id))
})

test_that("dNdS() with aligner = 'mmseqs' supports the BH method and explains the sensitivity", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                res <- dNdS(query_file = query_cds, subject_file = subject_cds, ortho_detection = "BH",
                            aligner = "mmseqs", comp_cores = 1, quiet = TRUE, clean_folders = TRUE),
                "sensitivity mode"
        )
        expect_gt(nrow(res), 0L)
})
