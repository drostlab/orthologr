cds_file     <- system.file("seqs/ortho_thal_cds.fasta", package = "orthologr")
protein_file <- system.file("seqs/ortho_thal_aa.fasta",  package = "orthologr")

mmseqs_available <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

count_fasta_entries <- function(file) sum(grepl("^>", readLines(file)))

# --- Input validation (no MMseqs2 needed) -------------------------------------

test_that("set_mmseqs() errors on a missing file", {
        expect_error(set_mmseqs(file = "does_not_exist.fasta"), regexp = "seems not to exist")
})

test_that("set_mmseqs() errors on an invalid seq_type", {
        expect_error(set_mmseqs(file = cds_file, seq_type = "rna"), regexp = "'cds', 'protein', or 'dna'")
})

test_that("set_mmseqs() errors on an invalid search_type", {
        expect_error(set_mmseqs(file = cds_file, search_type = "blastx"), regexp = "'protein' or 'nucleotide'")
})

test_that("set_mmseqs() errors when protein sequences are used for a nucleotide search", {
        expect_error(set_mmseqs(file = protein_file, seq_type = "protein", search_type = "nucleotide"),
                     regexp = "requires nucleotide sequences")
})

test_that("set_mmseqs() errors when genomic DNA is used for a protein search", {
        expect_error(set_mmseqs(file = cds_file, seq_type = "dna", search_type = "protein"),
                     regexp = "only be searched with search_type = 'nucleotide'")
})

# --- Output structure (no MMseqs2 needed when makedb = FALSE) -----------------

test_that("set_mmseqs() returns a list of three elements", {
        res <- set_mmseqs(file = cds_file, seq_type = "cds")
        expect_type(res, "list")
        expect_length(res, 3)
        expect_true(data.table::is.data.table(res[[1]]))
        expect_identical(res[[2]], "")
        expect_true(file.exists(res[[3]]))
})

test_that("set_mmseqs() translates CDS to protein and writes a FASTA file", {
        res <- set_mmseqs(file = cds_file, seq_type = "cds")
        expect_true(all(c("geneids", "aa") %in% names(res[[1]])))
        expect_equal(nrow(res[[1]]), 20)
        expect_equal(count_fasta_entries(res[[3]]), nrow(res[[1]]))
        # the written file holds protein sequences: no stop codon-free nucleotide-only alphabet
        written <- seqinr::read.fasta(res[[3]], seqtype = "AA", as.string = TRUE)
        expect_equal(names(written), res[[1]]$geneids)
})

test_that("set_mmseqs() keeps protein sequences untouched", {
        res <- set_mmseqs(file = protein_file, seq_type = "protein")
        expect_true("aa" %in% names(res[[1]]))
        expect_equal(nrow(res[[1]]), 20)
        expect_equal(count_fasta_entries(res[[3]]), 20)
})

test_that("set_mmseqs() keeps nucleotide sequences for a nucleotide search", {
        res <- set_mmseqs(file = cds_file, seq_type = "cds", search_type = "nucleotide")
        expect_true("seqs" %in% names(res[[1]]))
        expect_false("aa" %in% names(res[[1]]))
        written <- seqinr::read.fasta(res[[3]], seqtype = "DNA", as.string = TRUE, forceDNAtolower = FALSE)
        expect_equal(toupper(unname(unlist(written))), toupper(res[[1]]$seqs))
})

test_that("set_mmseqs() writes protein and nucleotide FASTA files to different files", {
        prot <- set_mmseqs(file = cds_file, seq_type = "cds", search_type = "protein")
        nucl <- set_mmseqs(file = cds_file, seq_type = "cds", search_type = "nucleotide")
        expect_false(identical(prot[[3]], nucl[[3]]))
})

test_that("set_mmseqs() handles corrupt CDS according to delete_corrupt_cds", {
        lines <- readLines(cds_file)
        first_header <- grep("^>", lines)[1]
        lines[first_header + 1] <- paste0(lines[first_header + 1], "A")
        corrupt_file <- tempfile(fileext = ".fasta")
        writeLines(lines, corrupt_file)
        # read.cds() reports corrupted CDS in a file written to the working directory
        old_wd <- setwd(tempdir())
        on.exit(setwd(old_wd), add = TRUE)

        removed <- suppressMessages(set_mmseqs(file = corrupt_file, seq_type = "cds", delete_corrupt_cds = TRUE))
        kept    <- suppressMessages(set_mmseqs(file = corrupt_file, seq_type = "cds", delete_corrupt_cds = FALSE))
        expect_equal(nrow(removed[[1]]), 19)
        expect_equal(nrow(kept[[1]]), 20)
})

# --- Database creation (needs MMseqs2) ----------------------------------------

test_that("set_mmseqs(makedb = TRUE) creates an MMseqs2 database", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        res <- set_mmseqs(file = cds_file, seq_type = "cds", makedb = TRUE)
        expect_true(nzchar(res[[2]]))
        expect_true(file.exists(res[[2]]))
        expect_true(file.exists(paste0(res[[2]], ".lookup")))
        expect_equal(length(readLines(paste0(res[[2]], ".lookup"))), 20)
})

test_that("set_mmseqs(makedb = TRUE) creates a nucleotide database for a nucleotide search", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        res <- set_mmseqs(file = cds_file, seq_type = "cds", search_type = "nucleotide", makedb = TRUE)
        expect_true(file.exists(paste0(res[[2]], ".dbtype")))
})
