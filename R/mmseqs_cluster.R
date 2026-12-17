#' @title Cluster sequences using MMseqs2 (\code{easy-cluster} or \code{easy-linclust})
#' @description This function clusters a set of protein (or CDS / nucleotide) sequences using
#' MMseqs2. It prepares the sequences via \code{\link{set_mmseqs}}, runs either
#' \code{mmseqs easy-cluster} (cascaded clustering, default) or \code{mmseqs easy-linclust}
#' (linear-time clustering for very large data sets), and returns a two-column tibble mapping each
#' representative sequence to its cluster members. It is the MMseqs2 counterpart of \code{\link{deepclust}}.
#' @param input_file a character string, or a character vector of file paths,
#' specifying the input sequence file(s). When multiple paths are provided the
#' sequences are merged into a single temporary FASTA before clustering, allowing
#' proteomes from different organisms to be clustered together.
#' @param seq_type a character string specifying the sequence type stored in the
#' input file(s). Options are: \code{"cds"}, \code{"protein"}, or \code{"dna"}.
#' In case of \code{"cds"} (and \code{search_type = "protein"}), sequences are translated
#' to protein sequences before clustering. Default is \code{seq_type = "protein"}.
#' @param format a character string specifying the file format of the sequence file.
#' Default is \code{format = "fasta"}.
#' @param search_type a character string, either \code{"protein"} (default) to cluster amino acid sequences
#' or \code{"nucleotide"} to cluster nucleotide sequences directly (requires \code{seq_type = "cds"} or
#' \code{"dna"}; no translation).
#' @param algorithm a character string: \code{"cluster"} (default; \code{mmseqs easy-cluster}, cascaded clustering) or
#' \code{"linclust"} (\code{mmseqs easy-linclust}; runtime scales linearly with the input size and is recommended for huge
#' data sets, but is less sensitive).
#' @param cov_mode an integer specifying how coverage is calculated (\code{--cov-mode}). The default
#' \code{cov_mode = 0} is \emph{bidirectional} coverage: the alignment must cover at least \code{coverage}
#' of both the query and the target sequence. Other values: 1 = coverage of the target, 2 = coverage of the query,
#' 3 = target length has to be at least \code{coverage} of the query length, 4 = query length has to be at least
#' \code{coverage} of the target length, 5 = the shorter sequence has to be at least \code{coverage} of the length of the other.
#' @param coverage a numeric value between 0 and 1 specifying the minimum fraction of aligned residues
#' (\code{-c}, see \code{cov_mode}). Default is \code{coverage = 0.8}.
#' @param min_seq_id a numeric value between 0 and 1 specifying the minimum sequence identity of a cluster member
#' and its representative (\code{--min-seq-id}). Default is \code{NULL} (MMseqs2 default of 0.0 applies).
#' @param eval a numeric value specifying the maximum E-value (\code{-e}). Default is \code{NULL}
#' (MMseqs2 default of 0.001 applies).
#' @param sensitivity_mode specify the level of sensitivity for the cascaded clustering (the MMseqs2 \code{-s} parameter):
#' \code{"faster"} (\code{-s 1}), \code{"fast"} (\code{-s 4}, default, also the MMseqs2 clustering default),
#' \code{"default"} (\code{-s 5.7}), \code{"sensitive"} (\code{-s 7.5}), or a number between 1 and 9. Not used by
#' \code{algorithm = "linclust"}. The mode is explained in a message during the run.
#' @param cluster_mode an integer specifying the clustering algorithm (\code{--cluster-mode}): 0 = greedy set cover (default),
#' 1 = connected component (BLASTclust), 2 and 3 = greedy clustering by sequence length (CD-HIT).
#' Note that the MMseqs2 release tested (20-ae60e) rejects \code{cluster_mode = 1} in \code{easy-cluster}
#' ("Shuffle database cannot be combined with --createdb-mode 1"); in that case an error is raised.
#' @param delete_corrupt_cds a logical value indicating whether sequences with
#' corrupt base triplets should be removed from the input file. Only relevant when
#' \code{seq_type = "cds"}. Default is \code{delete_corrupt_cds = TRUE}.
#' @param path a character string specifying the path to the MMseqs2 executable
#' (in case it is not on the system \code{PATH}).
#' @param comp_cores a numeric value specifying the number of CPU threads to use.
#' Passed to \code{--threads}. Default is \code{comp_cores = 1}.
#' @param mmseqs_params a character string of additional parameters to append to the
#' \code{mmseqs easy-cluster} / \code{mmseqs easy-linclust} call. Default is \code{NULL}.
#' MMseqs2 >= 19 uses Linclust2 for protein sequences by default (nucleotide sequences use Linclust1);
#' choose the old algorithm with \code{mmseqs_params = "--linclust-version 1"} or pick the most
#' profile-consistent representative with \code{mmseqs_params = "--switch-consensus-rep 1"}.
#' @param save.output a character string specifying the path where the output TSV
#' file should be saved. E.g. \code{save.output = getwd()} to save in the current
#' working directory. Default is \code{NULL} (file is only written to a temporary
#' directory).
#' @param quiet a logical value indicating whether MMseqs2 should run with reduced output
#' (\code{-v 1}). Default is \code{quiet = TRUE}.
#' @details
#' The output is a two-column table where the first column contains the representative (centroid)
#' sequence accession and the second column contains the cluster member accession.
#' A sequence that is its own representative appears with itself in both columns.
#'
#' When multiple files are supplied via \code{input_file}, they are first merged
#' into a single temporary FASTA file before clustering. This allows
#' cross-species or multi-proteome clustering in a single run.
#'
#' The default settings (\code{cov_mode = 0}, \code{coverage = 0.8}) require that the alignment covers at least 80\%
#' of \emph{both} sequences (bidirectional coverage), which avoids clustering a short fragment with a long multi-domain protein.
#'
#' Note that \code{min_seq_id} is a fraction (0-1) in MMseqs2, whereas \code{approx_id} in \code{\link{deepclust}} is a percentage.
#' @author Jaruwatana Sodai Lotharukpong
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' Steinegger, M. and Soeding, J. (2018) "Clustering huge protein sequence sets in linear time." Nature Communications, 9, 2542.
#'
#' https://github.com/soedinglab/MMseqs2/wiki#clustering-criteria
#' @examples \dontrun{
#' # Cluster a single proteome with bidirectional coverage (default)
#' mmseqs_cluster(
#'   input_file = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr')
#' )
#'
#' # Cluster two proteomes together at 50% identity
#' mmseqs_cluster(
#'   input_file = c(
#'     system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'     system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr')
#'   ),
#'   min_seq_id = 0.5
#' )
#'
#' # Linear-time clustering
#' mmseqs_cluster(
#'   input_file = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'   algorithm  = "linclust"
#' )
#'
#' # Cluster CDS sequences on the nucleotide level (no translation)
#' mmseqs_cluster(
#'   input_file  = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'   seq_type    = "cds",
#'   search_type = "nucleotide"
#' )
#'
#' # Save the cluster TSV to the current working directory
#' mmseqs_cluster(
#'   input_file  = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'   save.output = getwd()
#' )
#' }
#' @return A \code{\link[tibble]{tibble}} with two columns:
#' \itemize{
#'   \item \code{representative_id} — accession of the cluster representative sequence.
#'   \item \code{member_id} — accession of the cluster member sequence.
#' }
#' @seealso \code{\link{mmseqs}}, \code{\link{set_mmseqs}}, \code{\link{mmseqs_cluster_realign}},
#' \code{\link{mmseqs_cluster_annotate}}, \code{\link{deepclust}}
#' @export
mmseqs_cluster <- function(
        input_file,
        seq_type           = "protein",
        format             = "fasta",
        search_type        = "protein",
        algorithm          = c("cluster", "linclust"),
        cov_mode           = 0,
        coverage           = 0.8,
        min_seq_id         = NULL,
        eval               = NULL,
        sensitivity_mode   = "fast",
        cluster_mode       = 0,
        delete_corrupt_cds = TRUE,
        path               = NULL,
        comp_cores         = 1,
        mmseqs_params      = NULL,
        save.output        = NULL,
        quiet              = TRUE) {

        algorithm <- match.arg(algorithm)

        # validate that all supplied files exist before doing any work
        missing_files <- input_file[!file.exists(input_file)]
        if (length(missing_files) > 0)
                stop(
                        "The following input file(s) were not found:\n",
                        paste(missing_files, collapse = "\n"),
                        call. = FALSE
                )

        mmseqs_check_search_type(search_type, seq_type)

        if (length(cov_mode) != 1 || !is.element(cov_mode, 0:5))
                stop("Please choose a valid cov_mode: an integer between 0 and 5.", call. = FALSE)

        if (!is.numeric(coverage) || length(coverage) != 1 || coverage < 0 || coverage > 1)
                stop("'coverage' must be a number between 0 and 1.", call. = FALSE)

        if (!is.null(min_seq_id) &&
            (!is.numeric(min_seq_id) || length(min_seq_id) != 1 || min_seq_id < 0 || min_seq_id > 1))
                stop("'min_seq_id' must be a number between 0 and 1 (a fraction, not a percentage).", call. = FALSE)

        if (length(cluster_mode) != 1 || !is.element(cluster_mode, 0:3))
                stop("Please choose a valid cluster_mode: an integer between 0 and 3.", call. = FALSE)

        s <- mmseqs_sensitivity_value(sensitivity_mode)

        path <- mmseqs_resolve_path(path)
        if (!is.null(path))
                path <- normalizePath(path, mustWork = FALSE)

        is_installed_mmseqs(mmseqs_exec_path = path)

        mmseqs_version_message(path)

        if (algorithm == "cluster") {
                mmseqs_sensitivity(sensitivity_mode)
        } else {
                message("MMseqs2 linclust is used: the sensitivity mode (-s) does not apply to linear-time clustering.")
        }

        message(
                "Clustering coverage: --cov-mode ", cov_mode,
                if (cov_mode == 0) " (bidirectional: the alignment must cover the query and the target)" else "",
                ", -c ", coverage, "."
        )

        # determine the number of cores on a multicore machine
        cores <- parallel::detectCores()
        if (comp_cores > cores)
                stop("You chose more cores than are available on your machine.",
                     call. = FALSE)

        workdir <- mmseqs_workdir()

        # merge multiple input files into a single temporary FASTA before clustering
        if (length(input_file) > 1) {
                input_file <- mmseqs_merge_fasta(input_file, seq_type = seq_type,
                                                 filename = paste0("mmseqs_merged_", length(input_file), "_files.fasta"))
        }

        # derive an output prefix from the (possibly merged) input file
        filename <- basename(input_file)
        prefix   <- file.path(workdir, paste0("mmseqs_", algorithm, "_", filename))
        output   <- paste0(prefix, "_cluster.tsv")
        tmp_dir  <- file.path(workdir, basename(tempfile("tmp_")))
        on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

        message("Preparing sequences for MMseqs2 clustering ...")
        input_set <- set_mmseqs(
                file               = input_file,
                seq_type           = seq_type,
                search_type        = search_type,
                format             = format,
                delete_corrupt_cds = delete_corrupt_cds,
                path               = path,
                comp_cores         = comp_cores,
                quiet              = quiet
        )

        cluster_run <- paste0(
                "mmseqs ", if (algorithm == "cluster") "easy-cluster " else "easy-linclust ",
                shQuote(input_set[[3]]), " ",
                shQuote(prefix), " ",
                shQuote(tmp_dir),
                " --cov-mode ", cov_mode,
                " -c ", coverage,
                " --cluster-mode ", cluster_mode,
                " --threads ", comp_cores,
                " -v ", if (quiet) 1 else 3
        )

        if (algorithm == "cluster")
                cluster_run <- paste0(cluster_run, " -s ", s)

        if (!is.null(min_seq_id))
                cluster_run <- paste0(cluster_run, " --min-seq-id ", min_seq_id)

        if (!is.null(eval))
                cluster_run <- paste0(cluster_run, " -e ", as.numeric(eval))

        if (search_type == "nucleotide")
                cluster_run <- paste0(cluster_run, " --dbtype 2")

        if (!is.null(mmseqs_params))
                cluster_run <- paste0(cluster_run, " ", mmseqs_params)

        if (!is.null(path))
                path_prefix(path)

        step_name  <- if (algorithm == "cluster") "easy-cluster" else "easy-linclust"
        is_windows <- .Platform$OS.type == "windows"
        message("Running mmseqs ", step_name, " ...")
        t_start <- proc.time()["elapsed"]

        # The Windows MMseqs2 build crashes in the final 'result2flat' step of the easy-* workflows
        # (segmentation fault), so the cluster TSV is never written. Use the equivalent explicit
        # workflow there: createdb -> cluster/linclust -> createtsv.
        if (is_windows) {
                unlink(tmp_dir, recursive = TRUE, force = TRUE)
                dir.create(tmp_dir, recursive = TRUE)

                db_base  <- paste0(prefix, "_db")
                clu_base <- paste0(prefix, "_clu")
                on.exit(unlink(Sys.glob(paste0(c(db_base, clu_base), "*"))), add = TRUE)

                cluster_step <- sub(" --dbtype 2", "", cluster_run, fixed = TRUE)
                cluster_step <- paste0(
                        "mmseqs ", algorithm, " ", shQuote(db_base), " ", shQuote(clu_base), " ", shQuote(tmp_dir),
                        substring(cluster_step, regexpr(" --cov-mode", cluster_step, fixed = TRUE))
                )

                steps <- c(
                        paste0("mmseqs createdb ", shQuote(input_set[[3]]), " ", shQuote(db_base),
                               if (search_type == "nucleotide") " --dbtype 2" else "",
                               " -v ", if (quiet) 1 else 3),
                        cluster_step,
                        paste0("mmseqs createtsv ", shQuote(db_base), " ", shQuote(db_base), " ",
                               shQuote(clu_base), " ", shQuote(output),
                               " --threads ", comp_cores, " -v ", if (quiet) 1 else 3)
                )

                status <- 0L
                for (step in steps) {
                        status <- mmseqs_system(step, quiet = quiet)
                        if (!identical(status, 0L)) break
                }
        } else {
                status <- mmseqs_system(cluster_run, quiet = quiet)
        }
        mmseqs_elapsed_message(paste0("mmseqs ", step_name), t_start)

        if (!identical(status, 0L)) {
                stop(
                        "mmseqs ", if (algorithm == "cluster") "easy-cluster" else "easy-linclust",
                        " exited with non-zero status: ", status,
                        "\nPlease check the path to the MMseqs2 executable and the input file.",
                        call. = FALSE
                )
        }

        tryCatch({
                cluster_table <- data.table::fread(
                        file       = output,
                        sep        = "\t",
                        header     = FALSE,
                        col.names  = c("representative_id", "member_id"),
                        colClasses = "character"
                )

                if (!is.null(save.output)) {
                        file.copy(from = output, to = save.output)
                        message("Cluster TSV saved to: ", save.output)
                }

                return(tibble::as_tibble(cluster_table))
        }, error = function(e) {
                stop(
                        "The MMseqs2 cluster output file '", output, "' could not be read correctly.",
                        " Please verify that MMseqs2 produced output.",
                        "\n",
                        "Error: ", e,
                        call. = FALSE
                )
        })
}


# internal: merge several sequence files into one FASTA file inside the MMseqs2 working
# directory (used by mmseqs_cluster() and mmseqs_cluster_realign()); returns its path
mmseqs_merge_fasta <- function(input_file, seq_type, filename) {

        n_files       <- length(input_file)
        seqtype_fasta <- if (seq_type == "protein") "AA" else "DNA"

        message("Merging ", n_files, " input files ...")

        all_seqs  <- list()
        all_names <- character(0)

        for (f in input_file) {
                seqs <- seqinr::read.fasta(
                        file            = f,
                        seqtype         = seqtype_fasta,
                        as.string       = TRUE,
                        forceDNAtolower = FALSE
                )
                all_seqs  <- c(all_seqs,  seqs)
                all_names <- c(all_names, names(seqs))
        }

        merged_file <- file.path(mmseqs_workdir(), filename)

        seqinr::write.fasta(
                sequences = all_seqs,
                names     = all_names,
                file.out  = merged_file,
                nbchar    = 80
        )

        message("Merged ", length(all_names), " sequences into: ", filename)

        dup_ids <- all_names[duplicated(all_names)]
        if (length(dup_ids) > 0) {
                warning(
                        "Duplicate sequence IDs found across input files. ",
                        "MMseqs2 may produce unexpected results.\n",
                        "Affected IDs include: ",
                        paste(head(unique(dup_ids)), collapse = ", "),
                        call. = FALSE
                )
        }

        merged_file
}
