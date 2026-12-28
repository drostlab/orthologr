#' @title Perform an MMseqs2 search
#' @description This function performs an MMseqs2 (\code{mmseqs easy-search}) search of a given
#' set of sequences against a given database. It is the MMseqs2 counterpart of
#' \code{\link{diamond}} and returns a hit table with the same columns.
#' @param query_file a character string specifying the path to the sequence file of interest (query organism).
#' @param subject_file a character string specifying the path to the sequence file of interest (subject organism).
#' @param seq_type a character string specifying the sequence type stored in the input file.
#' Options are: "cds", "protein", or "dna". In case of "cds" (and \code{search_type = "protein"}),
#' sequences are translated to protein sequences. Default is \code{seq_type} = "cds".
#' @param format a character string specifying the file format of the sequence file, e.g. \code{format} = \code{"fasta"}.
#' Default is \code{format} = \code{"fasta"}.
#' @param search_type a character string specifying how sequences are compared.
#' \itemize{
#'   \item \code{search_type = "protein"} (default): amino acid sequences are searched against each other
#'   (CDS are translated first).
#'   \item \code{search_type = "nucleotide"}: nucleotide sequences are searched directly with
#'   \code{mmseqs easy-search --search-type 3}; requires \code{seq_type = "cds"} or \code{"dna"}.
#' }
#' Other MMseqs2 modes (e.g. translated searches) can be enabled through \code{mmseqs_params}.
#' @param sensitivity_mode specify the level of alignment sensitivity (the MMseqs2 \code{-s} parameter).
#' The higher the sensitivity level, the more remote homologs can be found, but at the cost of reduced computational speed.
#' \itemize{
#'   \item \code{"faster"}: \code{-s 1.0}, fastest, least sensitive.
#'   \item \code{"fast"}: \code{-s 4.0} (default); the same default that \code{\link{diamond}} uses in \code{orthologr}.
#'   \item \code{"default"}: \code{-s 5.7}, the default of MMseqs2 itself.
#'   \item \code{"sensitive"}: \code{-s 7.5}.
#'   \item or a number between 1 and 9 that is passed directly to \code{-s}.
#' }
#' The chosen mode is explained in a message during the run.
#' @param eval a numeric value specifying the E-Value cutoff for MMseqs2 hit detection (\code{-e}).
#' @param max.target.seqs a numeric value specifying the maximum number of results per query sequence that
#' pass the prefilter (\code{--max-seqs}). Default is \code{10000}.
#' @param delete_corrupt_cds a logical value indicating whether sequences with corrupt base triplets should be removed from the input \code{file}. This is the case when the length of coding sequences cannot be divided by 3 and thus the coding sequence contains at least one corrupt base triplet.
#' @param path a character string specifying the path to the MMseqs2 program (in case you don't use the default path).
#' If \code{NULL} and \code{mmseqs} is not on the system \code{PATH}, the copy installed by
#' \code{\link{mmseqs_install}} is used.
#' @param comp_cores a numeric value specifying the number of cores that shall be
#' used to run MMseqs2 searches.
#' @param mmseqs_params a character string listing additional parameters that shall be passed to
#' \code{mmseqs easy-search}, e.g. \code{"--comp-bias-corr 0"}. Default is \code{NULL}.
#' @param clean_folders a boolean value specifying whether all internal folders storing the output of used programs
#' shall be removed. Default is \code{clean_folders} = \code{FALSE}.
#' @param save.output a path to the location were the MMseqs2 output shall be stored. E.g. \code{save.output} = \code{getwd()}
#' to store it in the current working directory, or \code{save.output} = \code{file.path(put,your,path,here)}.
#' @param quiet a logical value indicating whether MMseqs2 should be run with reduced output
#' (\code{-v 1}). Default is \code{quiet} = \code{TRUE}.
#' @details This function provides a fast communication between R and MMseqs2. It is mainly used as internal function
#' by \code{\link{mmseqs_best}} and \code{\link{mmseqs_rec}} but can also be used to perform simple MMseqs2 computations.
#' Sequences are checked and (for \code{search_type = "protein"}) translated by \code{\link{set_mmseqs}},
#' the subject sequences are turned into an MMseqs2 database, and \code{mmseqs easy-search} is run.
#'
#' MMseqs2 does not report all columns that DIAMOND does. To keep the output compatible with
#' \code{\link{diamond}}, \code{pos_match} is derived from \code{ppos} and the alignment length,
#' and \code{qcovhsp} equals \code{qcov} (percentages, 0-100). MMseqs2 has no output column for the total
#' number of gap positions (DIAMOND: \code{gaps}), therefore \code{n_gaps} is derived as
#' \code{alig_length - num_ident_matches - mismatches}: every alignment column is an identical position,
#' a mismatch or a gap position. This is the number of gapped columns (not the number of gaps,
#' see \code{gap_openings}), and matches the DIAMOND \code{gaps} column.
#' @author Jaruwatana Sodai Lotharukpong
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' https://github.com/soedinglab/MMseqs2/wiki
#' @examples \dontrun{
#' # performing an MMseqs2 search (CDS are translated, -s 4)
#' mmseqs(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'        subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'))
#'
#' # using amino acid sequences as input file
#' mmseqs(query_file   = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'        subject_file = system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr'),
#'        seq_type     = "protein")
#'
#' # a more sensitive search
#' mmseqs(query_file       = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'        subject_file     = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'        sensitivity_mode = "sensitive")
#'
#' # nucleotide search of the coding sequences (no translation)
#' mmseqs(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'        subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'        search_type  = "nucleotide")
#'
#' # save the MMseqs2 output table in your current working directory
#' mmseqs(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'        subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'        save.output  = getwd())
#' }
#' @return A tibble storing the MMseqs2 hit table. The columns are the same as in the hit table
#' returned by \code{\link{diamond}}: \code{query_id}, \code{subject_id}, \code{perc_identity},
#' \code{num_ident_matches}, \code{alig_length}, \code{mismatches}, \code{gap_openings}, \code{n_gaps},
#' \code{pos_match}, \code{ppos}, \code{q_start}, \code{q_end}, \code{q_len}, \code{qcov}, \code{qcovhsp},
#' \code{s_start}, \code{s_end}, \code{s_len}, \code{evalue}, \code{bit_score}, \code{score_raw}.
#' @seealso \code{\link{mmseqs_best}}, \code{\link{mmseqs_rec}}, \code{\link{mmseqs_cluster}},
#' \code{\link{set_mmseqs}}, \code{\link{mmseqs_install}}, \code{\link{diamond}}
#' @export
mmseqs <- function(query_file,
                   subject_file,
                   seq_type           = "cds",
                   format             = "fasta",
                   search_type        = "protein",
                   sensitivity_mode   = "fast",
                   eval               = "1E-5",
                   max.target.seqs    = 10000,
                   delete_corrupt_cds = TRUE,
                   path               = NULL,
                   comp_cores         = 1,
                   mmseqs_params      = NULL,
                   clean_folders      = FALSE,
                   save.output        = NULL,
                   quiet              = TRUE) {

        mmseqs_check_search_type(search_type, seq_type)
        s <- mmseqs_sensitivity_value(sensitivity_mode)

        path <- mmseqs_resolve_path(path)
        if (!is.null(path))
                path <- normalizePath(path, mustWork = FALSE)

        is_installed_mmseqs(mmseqs_exec_path = path)

        mmseqs_version_message(path)
        mmseqs_sensitivity(sensitivity_mode)

        # determine the number of cores on a multicore machine
        cores <- parallel::detectCores()
        if (comp_cores > cores)
                stop("You chose more cores than are available on your machine.",
                     call. = FALSE)

        # prepare the query (FASTA file) and the subject (MMseqs2 database)
        message("creating a mmseqs database")
        query_set <- set_mmseqs(
                file               = query_file,
                seq_type           = seq_type,
                search_type        = search_type,
                format             = format,
                delete_corrupt_cds = delete_corrupt_cds,
                path               = path,
                comp_cores         = comp_cores,
                quiet              = quiet
        )

        subject_set <- set_mmseqs(
                file               = subject_file,
                seq_type           = seq_type,
                search_type        = search_type,
                format             = format,
                makedb             = TRUE,
                delete_corrupt_cds = delete_corrupt_cds,
                path               = path,
                comp_cores         = comp_cores,
                quiet              = quiet
        )

        query_fasta <- query_set[[3]]
        database    <- subject_set[[2]]

        workdir <- mmseqs_workdir()
        output  <- file.path(workdir, paste0("mmseqsresult_", search_type, "_", basename(query_file), ".m8"))
        tmp_dir <- file.path(workdir, basename(tempfile("tmp_")))
        on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

        mmseqs_run <- paste0(
                "mmseqs easy-search ",
                shQuote(query_fasta), " ",
                shQuote(database), " ",
                shQuote(output), " ",
                shQuote(tmp_dir),
                " -s ", s,
                " -e ", as.numeric(eval),
                " --max-seqs ", max.target.seqs,
                " --threads ", comp_cores,
                " -v ", if (quiet) 1 else 3,
                " --format-output ", mmseqs_format_output
        )

        if (search_type == "nucleotide")
                mmseqs_run <- paste0(mmseqs_run, " --search-type 3")

        if (!is.null(mmseqs_params))
                mmseqs_run <- paste0(mmseqs_run, " ", mmseqs_params)

        if (!is.null(path))
                path_prefix(path)

        message("Starting MMseqs2 search ...")
        t_start <- proc.time()["elapsed"]
        status  <- mmseqs_system(mmseqs_run, quiet = quiet)
        mmseqs_elapsed_message("MMseqs2 search", t_start)

        if (!identical(status, 0L)) {
                stop(
                        "mmseqs easy-search exited with non-zero status: ", status,
                        "\nPlease check the path to the MMseqs2 executable and the input file.",
                        call. = FALSE
                )
        }

        hit_table <- tryCatch(
                mmseqs_read_hit_table(output),
                error = function(e) {
                        stop(
                                "File ",
                                output,
                                " could not be read correctly.",
                                " Please check the correct path to ",
                                output,
                                " or whether MMseqs2 did write the resulting hit table correctly.",
                                "\n",
                                "Error:",
                                e
                        )
                }
        )

        # save the MMseqs2 output file to path save.output
        if (!is.null(save.output))
                file.copy(output, save.output)

        if (clean_folders)
                clean_all_folders(workdir)

        return(hit_table)
}


# internal: numeric '-s' value without printing the sensitivity message
mmseqs_sensitivity_value <- function(sensitivity_mode) {
        mmseqs_sensitivity(sensitivity_mode, quiet = TRUE)
}


# internal: read an MMseqs2 --format-output table (see mmseqs_format_output) and
# convert it to the hit table of diamond()
mmseqs_read_hit_table <- function(file) {

        empty <- tibble::tibble(
                query_id = character(), subject_id = character(),
                perc_identity = double(), num_ident_matches = integer(),
                alig_length = integer(), mismatches = integer(),
                gap_openings = integer(), n_gaps = integer(),
                pos_match = integer(), ppos = double(),
                q_start = integer(), q_end = integer(), q_len = integer(),
                qcov = double(), qcovhsp = double(),
                s_start = integer(), s_end = integer(), s_len = integer(),
                evalue = double(), bit_score = double(), score_raw = double()
        )

        if (!file.exists(file) || file.size(file) == 0) {
                message("MMseqs2 did not report any hit.")
                return(empty)
        }

        raw <- data.table::fread(
                input      = file,
                sep        = "\t",
                header     = FALSE,
                colClasses = list(character = 1:2)
        )

        data.table::setnames(
                raw,
                new = c("query_id", "subject_id", "perc_identity", "num_ident_matches",
                        "alig_length", "mismatches", "gap_openings", "ppos_fraction",
                        "q_start", "q_end", "q_len", "qcov_fraction",
                        "s_start", "s_end", "s_len", "evalue", "bit_score", "score_raw")
        )

        hit_table <- data.table::data.table(
                query_id          = raw$query_id,
                subject_id        = raw$subject_id,
                perc_identity     = as.double(raw$perc_identity),
                num_ident_matches = as.integer(raw$num_ident_matches),
                alig_length       = as.integer(raw$alig_length),
                mismatches        = as.integer(raw$mismatches),
                gap_openings      = as.integer(raw$gap_openings),
                n_gaps            = as.integer(raw$alig_length - raw$num_ident_matches - raw$mismatches),
                pos_match         = as.integer(round(raw$ppos_fraction * raw$alig_length)),
                ppos              = as.double(raw$ppos_fraction) * 100,
                q_start           = as.integer(raw$q_start),
                q_end             = as.integer(raw$q_end),
                q_len             = as.integer(raw$q_len),
                qcov              = as.double(raw$qcov_fraction) * 100,
                qcovhsp           = as.double(raw$qcov_fraction) * 100,
                s_start           = as.integer(raw$s_start),
                s_end             = as.integer(raw$s_end),
                s_len             = as.integer(raw$s_len),
                evalue            = as.double(raw$evalue),
                bit_score         = as.double(raw$bit_score),
                score_raw         = as.double(raw$score_raw)
        )

        data.table::setkeyv(hit_table, c("query_id", "subject_id"))

        tibble::as_tibble(hit_table)
}
