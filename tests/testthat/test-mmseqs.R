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

# --- Sensitivity modes (no MMseqs2 needed) -------------------------------------

test_that("mmseqs_sensitivity() maps the named modes to -s values", {
        expect_equal(orthologr:::mmseqs_sensitivity("faster",    quiet = TRUE), 1.0)
        expect_equal(orthologr:::mmseqs_sensitivity("fast",      quiet = TRUE), 4.0)
        expect_equal(orthologr:::mmseqs_sensitivity("default",   quiet = TRUE), 5.7)
        expect_equal(orthologr:::mmseqs_sensitivity("sensitive", quiet = TRUE), 7.5)
})

test_that("mmseqs_sensitivity() uses the same default as diamond ('fast' -> -s 4)", {
        expect_equal(eval(formals(mmseqs)$sensitivity_mode), "fast")
        expect_equal(eval(formals(diamond)$sensitivity_mode), "fast")
        expect_equal(orthologr:::mmseqs_sensitivity(eval(formals(mmseqs)$sensitivity_mode), quiet = TRUE), 4.0)
})

test_that("mmseqs_sensitivity() accepts numbers between 1 and 9", {
        expect_equal(orthologr:::mmseqs_sensitivity(7.5, quiet = TRUE), 7.5)
        expect_equal(orthologr:::mmseqs_sensitivity("6.3", quiet = TRUE), 6.3)
        expect_equal(orthologr:::mmseqs_sensitivity(1, quiet = TRUE), 1)
        expect_equal(orthologr:::mmseqs_sensitivity(9, quiet = TRUE), 9)
})

test_that("mmseqs_sensitivity() errors on invalid modes", {
        expect_error(orthologr:::mmseqs_sensitivity("ultra-sensitive"), regexp = "valid sensitivity_mode")
        expect_error(orthologr:::mmseqs_sensitivity("very-sensitive"),  regexp = "valid sensitivity_mode")
        expect_error(orthologr:::mmseqs_sensitivity(0.5),               regexp = "valid sensitivity_mode")
        expect_error(orthologr:::mmseqs_sensitivity(10),                regexp = "valid sensitivity_mode")
        expect_error(orthologr:::mmseqs_sensitivity(NA),                regexp = "valid sensitivity_mode")
        expect_error(orthologr:::mmseqs_sensitivity(c("fast", "faster")), regexp = "valid sensitivity_mode")
})

test_that("mmseqs_sensitivity() explains the chosen mode in a message", {
        expect_message(orthologr:::mmseqs_sensitivity("fast"), "sensitivity mode: 'fast' \\(-s 4\\.0\\)")
        expect_message(orthologr:::mmseqs_sensitivity("sensitive"), "-s 7\\.5")
        expect_message(orthologr:::mmseqs_sensitivity(6), "custom \\(-s 6\\.0\\)")
        expect_silent(orthologr:::mmseqs_sensitivity("fast", quiet = TRUE))
})

# --- Input validation (no MMseqs2 needed) ---------------------------------------

test_that("mmseqs() errors on an invalid sensitivity_mode before running anything", {
        expect_error(
                mmseqs(query_file = cds_file, subject_file = subject_cds, sensitivity_mode = "ultra-sensitive"),
                regexp = "valid sensitivity_mode"
        )
})

test_that("mmseqs() errors on an invalid search_type", {
        expect_error(
                mmseqs(query_file = cds_file, subject_file = subject_cds, search_type = "blastx"),
                regexp = "'protein' or 'nucleotide'"
        )
})

test_that("mmseqs() errors on an invalid seq_type", {
        expect_error(
                mmseqs(query_file = cds_file, subject_file = subject_cds, seq_type = "rna"),
                regexp = "'cds', 'protein', or 'dna'"
        )
})

test_that("mmseqs() errors when protein input is combined with a nucleotide search", {
        expect_error(
                mmseqs(query_file = protein_file, subject_file = subject_prot,
                       seq_type = "protein", search_type = "nucleotide"),
                regexp = "requires nucleotide sequences"
        )
})

test_that("mmseqs() errors when MMseqs2 cannot be found", {
        old_path <- Sys.getenv("PATH")
        old_cache <- Sys.getenv("R_USER_CACHE_DIR", unset = NA)
        on.exit({
                Sys.setenv(PATH = old_path)
                if (is.na(old_cache)) Sys.unsetenv("R_USER_CACHE_DIR") else Sys.setenv(R_USER_CACHE_DIR = old_cache)
        }, add = TRUE)
        Sys.setenv(PATH = tempdir(), R_USER_CACHE_DIR = tempfile("empty_cache_"))
        expect_error(
                mmseqs(query_file = cds_file, subject_file = subject_cds),
                regexp = "MMseqs2 installed locally"
        )
})

# --- Hit table conversion (no MMseqs2 needed) -----------------------------------

test_that("mmseqs_read_hit_table() converts an MMseqs2 table into the diamond() hit table", {
        m8 <- tempfile(fileext = ".m8")
        on.exit(unlink(m8), add = TRUE)
        # query,target,pident,nident,alnlen,mismatch,gapopen,ppos,qstart,qend,qlen,qcov,tstart,tend,tlen,evalue,bits,raw
        writeLines(c(
                "q1\t123\t74.100\t347\t468\t79\t9\t0.871\t1\t429\t430\t0.998\t1\t465\t466\t1.200E-210\t643\t1618",
                "q2\ts2\t91.000\t223\t245\t22\t0\t0.939\t1\t245\t246\t0.996\t1\t245\t246\t2.301E-141\t433\t1086"
        ), m8)
        res <- orthologr:::mmseqs_read_hit_table(m8)
        expect_true(tibble::is_tibble(res))
        expect_equal(names(res), expected_cols)
        expect_equal(nrow(res), 2)
        # identifiers stay character even if they look numeric
        expect_type(res$subject_id, "character")
        expect_equal(res$subject_id, c("123", "s2"))
        # percentages like diamond(): identity 0-100, ppos and coverage converted from fractions
        expect_equal(res$perc_identity, c(74.1, 91.0))
        expect_equal(res$ppos, c(87.1, 93.9))
        expect_equal(res$qcov, c(99.8, 99.6))
        expect_equal(res$qcovhsp, res$qcov)
        expect_equal(res$pos_match, as.integer(round(c(0.871 * 468, 0.939 * 245))))
        # n_gaps = alig_length - num_ident_matches - mismatches (MMseqs2 has no 'gaps' column)
        expect_equal(res$n_gaps, c(468L - 347L - 79L, 0L))
        expect_type(res$n_gaps, "integer")
        expect_equal(res$bit_score, c(643, 433))
        expect_equal(res$score_raw, c(1618, 1086))
})

test_that("mmseqs_read_hit_table() returns an empty table with all columns if there is no hit", {
        m8 <- tempfile(fileext = ".m8")
        file.create(m8)
        on.exit(unlink(m8), add = TRUE)
        expect_message(res <- orthologr:::mmseqs_read_hit_table(m8), "did not report any hit")
        expect_equal(nrow(res), 0)
        expect_equal(names(res), expected_cols)
})

# --- Output structure (needs MMseqs2) --------------------------------------------

test_that("mmseqs() returns a tibble with the diamond() columns for CDS input", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        expect_true(tibble::is_tibble(result))
        expect_equal(names(result), expected_cols)
        expect_gt(nrow(result), 0L)
})

test_that("mmseqs() works with protein input", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs(query_file = protein_file, subject_file = subject_prot, seq_type = "protein")
        )
        expect_equal(names(result), expected_cols)
        expect_gt(nrow(result), 0L)
})

test_that("mmseqs() gives the same hits for CDS input and the corresponding protein input", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        from_cds <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        from_aa  <- suppressMessages(
                mmseqs(query_file = protein_file, subject_file = subject_prot, seq_type = "protein")
        )
        expect_setequal(paste(from_cds$query_id, from_cds$subject_id),
                        paste(from_aa$query_id,  from_aa$subject_id))
})

test_that("mmseqs() hit table values are on the same scales as diamond()", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        expect_true(all(result$perc_identity > 0 & result$perc_identity <= 100))
        expect_true(all(result$ppos > 0 & result$ppos <= 100))
        expect_true(all(result$qcov > 0 & result$qcov <= 100))
        expect_true(all(result$evalue <= 1e-5))
        expect_true(all(result$q_start >= 1 & result$q_end <= result$q_len))
        expect_true(all(result$s_start >= 1 & result$s_end <= result$s_len))
})

test_that("mmseqs() IDs are strings that match the FASTA headers", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        query_ids   <- names(seqinr::read.fasta(cds_file, seqtype = "DNA", as.string = TRUE))
        subject_ids <- names(seqinr::read.fasta(subject_cds, seqtype = "DNA", as.string = TRUE))
        expect_true(all(result$query_id %in% query_ids))
        expect_true(all(result$subject_id %in% subject_ids))
})

test_that("mmseqs() finds (almost) the same query/subject pairs as diamond()", {
        skip_if_not(mmseqs_available,  "MMseqs2 is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        m <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        d <- suppressMessages(diamond(query_file = cds_file, subject_file = subject_cds))
        overlap <- length(intersect(paste(m$query_id, m$subject_id), paste(d$query_id, d$subject_id))) /
                length(union(paste(m$query_id, m$subject_id), paste(d$query_id, d$subject_id)))
        expect_gte(overlap, 0.8)
})

# --- Sensitivity message during the run ---------------------------------------------

test_that("mmseqs() explains the default sensitivity mode (-s 4) during the run", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs(query_file = cds_file, subject_file = subject_cds),
                "sensitivity mode: 'fast' \\(-s 4\\.0\\)"
        )
})

test_that("mmseqs() explains a non-default sensitivity mode during the run", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs(query_file = cds_file, subject_file = subject_cds, sensitivity_mode = "sensitive"),
                "-s 7\\.5"
        )
})

test_that("mmseqs() reports the MMseqs2 version", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_message(
                mmseqs(query_file = cds_file, subject_file = subject_cds),
                "Running MMseqs2 version"
        )
})

# --- Options ------------------------------------------------------------------------

test_that("mmseqs() accepts a numeric sensitivity_mode", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, sensitivity_mode = 6.5)
        )
        expect_gt(nrow(result), 0L)
})

test_that("mmseqs() passes additional parameters through mmseqs_params", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        ok <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, mmseqs_params = "--comp-bias-corr 0")
        )
        expect_gt(nrow(ok), 0L)
        # an unknown parameter makes MMseqs2 fail, which must surface as an error
        expect_error(
                suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds,
                                        mmseqs_params = "--this-is-not-a-parameter")),
                regexp = "non-zero status"
        )
})

test_that("mmseqs() honours the e-value cutoff", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        strict <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, eval = "1E-200")
        )
        relaxed <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, eval = "1E-5")
        )
        expect_true(all(strict$evalue <= 1e-200))
        expect_lte(nrow(strict), nrow(relaxed))
})

test_that("mmseqs() honours max.target.seqs", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        one <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, max.target.seqs = 1)
        )
        expect_true(all(table(one$query_id) == 1))
})

test_that("mmseqs() stores the output table with save.output", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        out_dir <- tempfile("mmseqs_out_")
        dir.create(out_dir)
        on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
        result <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, save.output = out_dir)
        )
        saved <- list.files(out_dir, full.names = TRUE)
        expect_length(saved, 1)
        expect_equal(length(readLines(saved)), nrow(result))
})

test_that("mmseqs() removes the internal folder with clean_folders = TRUE", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds, clean_folders = TRUE))
        expect_false(file.exists(file.path(tempdir(), "_mmseqs_db")))
})

test_that("mmseqs() can be used with the explicit path of the executable", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        mmseqs_dir <- dirname(Sys.which("mmseqs"))
        skip_if(nchar(mmseqs_dir) == 0, "Could not resolve the mmseqs directory")
        result <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, path = mmseqs_dir)
        )
        expect_gt(nrow(result), 0L)
})

test_that("mmseqs() returns an empty tibble when nothing is found", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        # an impossible e-value threshold: no hit can pass
        result <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, eval = "1E-3000")
        )
        expect_true(tibble::is_tibble(result))
        expect_equal(names(result), expected_cols)
})

# --- Nucleotide mode ------------------------------------------------------------------

test_that("mmseqs() runs a nucleotide search with search_type = 'nucleotide'", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds, search_type = "nucleotide")
        )
        expect_true(tibble::is_tibble(result))
        expect_equal(names(result), expected_cols)
        expect_gt(nrow(result), 0L)
        # nucleotide alignments are measured in bases: longer than the protein alignments
        protein <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        expect_gt(median(result$alig_length), median(protein$alig_length))
})

test_that("mmseqs() nucleotide search also accepts seq_type = 'dna'", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        result <- suppressMessages(
                mmseqs(query_file = cds_file, subject_file = subject_cds,
                       seq_type = "dna", search_type = "nucleotide")
        )
        expect_gt(nrow(result), 0L)
})

test_that("MMseqs2 n_gaps equals the DIAMOND gaps column for identical alignments", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        skip_if_not(diamond_available, "DIAMOND2 is not installed or not on PATH")
        mm  <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds))
        dia <- suppressMessages(diamond(query_file = cds_file, subject_file = subject_cds, seq_type = "cds"))
        expect_false(anyNA(mm$n_gaps))
        expect_true(all(mm$n_gaps >= mm$gap_openings))
        expect_equal(mm$n_gaps, mm$alig_length - mm$num_ident_matches - mm$mismatches)
        key <- c("query_id", "subject_id", "q_start", "q_end", "s_start", "s_end", "alig_length")
        shared <- merge(dia, mm, by = key, suffixes = c(".dia", ".mm"))
        skip_if(nrow(shared) == 0L, "no identical alignments found by both tools")
        expect_equal(shared$n_gaps.mm, shared$n_gaps.dia)
})

test_that("MMseqs2 n_gaps is consistent for nucleotide searches", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        mm <- suppressMessages(mmseqs(query_file = cds_file, subject_file = subject_cds, search_type = "nucleotide"))
        expect_gt(nrow(mm), 0L)
        expect_false(anyNA(mm$n_gaps))
        expect_true(all(mm$n_gaps >= 0L))
        expect_true(all(mm$n_gaps >= mm$gap_openings))
        expect_equal(mm$num_ident_matches + mm$mismatches + mm$n_gaps, mm$alig_length)
})
