# Internal helpers shared by the mmseqs*() functions.

# folder (inside the session temp directory) where all MMseqs2 input, database and
# result files are stored
mmseqs_workdir <- function() {
        dir <- file.path(tempdir(), "_mmseqs_db")
        if (!file.exists(dir))
                dir.create(dir, recursive = TRUE)
        dir
}


# names that can be used for 'sensitivity_mode' and the MMseqs2 '-s' value they stand for
mmseqs_sensitivity_levels <- c(
        "faster"    = 1.0,
        "fast"      = 4.0,
        "default"   = 5.7,
        "sensitive" = 7.5
)


# translate 'sensitivity_mode' into the numeric value of the MMseqs2 '-s' parameter and
# explain the chosen mode to the user. 'sensitivity_mode' is either one of
# names(mmseqs_sensitivity_levels) or a single number between 1 and 9.
mmseqs_sensitivity <- function(sensitivity_mode, quiet = FALSE) {

        valid_msg <- paste0(
                "Please choose a valid sensitivity_mode for MMseqs2: one of ",
                paste0("'", names(mmseqs_sensitivity_levels), "'", collapse = ", "),
                ", or a number between 1 and 9 (the value passed to '-s')."
        )

        if (length(sensitivity_mode) != 1 || is.na(sensitivity_mode))
                stop(valid_msg, call. = FALSE)

        if (is.character(sensitivity_mode) && sensitivity_mode %in% names(mmseqs_sensitivity_levels)) {
                s    <- unname(mmseqs_sensitivity_levels[sensitivity_mode])
                what <- paste0("'", sensitivity_mode, "'")
        } else {
                s <- suppressWarnings(as.numeric(sensitivity_mode))
                if (is.na(s) || s < 1 || s > 9)
                        stop(valid_msg, call. = FALSE)
                what <- "custom"
        }

        if (!quiet)
                message(
                        "MMseqs2 sensitivity mode: ", what, " (-s ", format(s, nsmall = 1), "). ",
                        "-s 1.0 = fastest, -s 4.0 = fast, -s 5.7 = MMseqs2 default, -s 7.5 = sensitive; ",
                        "higher values detect more remote homologs but run slower."
                )

        s
}


# print the version of the MMseqs2 that is going to be used
mmseqs_version_message <- function(path = NULL) {

        if (!is.null(path))
                path_prefix(path)

        version <- tryCatch(
                suppressWarnings(system("mmseqs version", intern = TRUE, ignore.stderr = TRUE))[1],
                error = function(e) NA_character_
        )
        message("Running MMseqs2 version ", version, " ...")
        if (.Platform$OS.type == "windows")
                message("Note: MMseqs2 can run on Windows, but the Windows build is a preview and is not recommended;",
                        " WSL2 with the Linux build is faster and more stable.")
        invisible(version)
}


# validate the 'search_type' argument shared by mmseqs(), mmseqs_best(), ...
mmseqs_check_search_type <- function(search_type, seq_type) {

        if (length(search_type) != 1 || !is.element(search_type, c("protein", "nucleotide")))
                stop("Please choose either: 'protein' or 'nucleotide' as search_type.", call. = FALSE)

        if (!is.element(seq_type, c("cds", "protein", "dna")))
                stop("Please choose either: 'cds', 'protein', or 'dna' as seq_type.", call. = FALSE)

        if (search_type == "nucleotide" && seq_type == "protein")
                stop("search_type = 'nucleotide' requires nucleotide sequences. ",
                     "Please use seq_type = 'cds' or seq_type = 'dna' (or search_type = 'protein').",
                     call. = FALSE)

        if (search_type == "protein" && seq_type == "dna")
                stop("seq_type = 'dna' can only be searched with search_type = 'nucleotide' ",
                     "(CDS prediction for genomic DNA is not implemented).", call. = FALSE)

        invisible(TRUE)
}


# 'mm:ss' style run-time message used by all mmseqs*() functions
mmseqs_elapsed_message <- function(what, t_start) {
        elapsed <- proc.time()["elapsed"] - t_start
        message(
                what, " completed in ",
                if (elapsed >= 60) paste0(round(elapsed / 60, 2), " min.") else paste0(round(elapsed, 2), " sec.")
        )
}


# the 21 columns of the hit table (same names as diamond(), so filter_best_hits(),
# orthologs(), dNdS() work unchanged) and the MMseqs2 --format-output columns they are built from
mmseqs_hit_table_names <- c(
        "query_id", "subject_id", "perc_identity", "num_ident_matches",
        "alig_length", "mismatches", "gap_openings", "n_gaps", "pos_match",
        "ppos", "q_start", "q_end", "q_len", "qcov", "qcovhsp",
        "s_start", "s_end", "s_len", "evalue", "bit_score", "score_raw"
)

mmseqs_format_output <- paste0(
        "query,target,pident,nident,alnlen,mismatch,gapopen,ppos,",
        "qstart,qend,qlen,qcov,tstart,tend,tlen,evalue,bits,raw"
)


# run an MMseqs2 command and return its exit status. With quiet = TRUE stdout and
# stderr are captured (MMseqs2 workflows print progress to stdout even with '-v 1')
# and only shown if the command fails. Redirection is done through the Windows
# command interpreter (shell()) on Windows, see run_system_quiet().
mmseqs_system <- function(command, quiet = TRUE) {

        if (!quiet)
                return(system(command))

        out_file <- tempfile("mmseqs_stdout_", fileext = ".txt")
        err_file <- tempfile("mmseqs_stderr_", fileext = ".txt")
        on.exit(unlink(c(out_file, err_file)), add = TRUE)

        redirected <- paste0(command, " > ", shQuote(out_file), " 2> ", shQuote(err_file))

        status <- if (.Platform$OS.type == "windows") {
                suppressWarnings(shell(redirected, mustWork = FALSE))
        } else {
                system(redirected)
        }

        # The official Windows release wraps the binary in 'mmseqs.bat', which always exits with
        # status 0. Recover failures from the captured MMseqs2 output instead.
        if (.Platform$OS.type == "windows" && identical(status, 0L)) {
                log <- c(
                        if (file.exists(out_file)) readLines(out_file, warn = FALSE),
                        if (file.exists(err_file)) readLines(err_file, warn = FALSE)
                )
                if (any(grepl("^Error:|^Unrecognized parameter|Segmentation fault", log)))
                        status <- 1L
        }

        if (!identical(status, 0L)) {
                log <- c(
                        if (file.exists(out_file)) readLines(out_file, warn = FALSE),
                        if (file.exists(err_file)) readLines(err_file, warn = FALSE)
                )
                if (length(log) > 0)
                        message(paste(log, collapse = "\n"))
        }

        status
}
