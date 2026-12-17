#' @title Cluster sequences with MMseqs2 and annotate cluster members with their source file
#' @description Runs \code{\link{mmseqs_cluster}} across one or more sequence files,
#' then annotates each cluster member with the source file it originated from.
#' The result is a long-format tibble linking every
#' \code{(representative_id, member_id)} pair to its source \code{file_name},
#' making it straightforward to compare cluster membership across multiple
#' proteomes or organisms. Optionally, per-pair alignment statistics from
#' \code{\link{mmseqs_cluster_realign}} can be incorporated without re-running the clustering.
#' It is the MMseqs2 counterpart of \code{\link{deepclust_annotate}}.
#' @param input_file a character string, a character vector of file paths, or a
#' \emph{named list} mapping custom labels to file paths. When a named list is
#' supplied (e.g. \code{list("thal" = "/path/to/thal.fasta", "lyra" =
#' "/path/to/lyra.fasta")}), the list \emph{names} are used as the
#' \code{file_name} column in the output instead of the base names of the files.
#' Files are passed to \code{\link{mmseqs_cluster}} for clustering, and are also scanned
#' individually to build a sequence-ID-to-file mapping (the "sequence library").
#' @param seq_type a character string specifying the sequence type stored in the
#' input file(s). Options are: \code{"cds"}, \code{"protein"}, or \code{"dna"}.
#' Default is \code{seq_type = "protein"}.
#' @param format a character string specifying the file format of the sequence
#' file. Default is \code{format = "fasta"}.
#' @param search_type,algorithm,cov_mode,coverage,min_seq_id,eval,sensitivity_mode,cluster_mode,mmseqs_params
#' clustering parameters passed to \code{\link{mmseqs_cluster}} (see there for details). Defaults
#' are \code{search_type = "protein"}, \code{algorithm = "cluster"}, \code{cov_mode = 0} (bidirectional coverage),
#' \code{coverage = 0.8}, \code{min_seq_id = NULL}, \code{eval = NULL}, \code{sensitivity_mode = "fast"},
#' \code{cluster_mode = 0} and \code{mmseqs_params = NULL}.
#' @param delete_corrupt_cds a logical value indicating whether sequences with
#' corrupt base triplets should be removed from the input file. Only relevant
#' when \code{seq_type = "cds"}. Default is \code{delete_corrupt_cds = TRUE}.
#' @param path a character string specifying the path to the MMseqs2 executable
#' (in case it is not on the system \code{PATH}).
#' @param comp_cores a numeric value specifying the number of CPU threads to use.
#' Default is \code{comp_cores = 1}.
#' @param quiet a logical value indicating whether MMseqs2 should run with reduced output. Default is \code{quiet = TRUE}.
#' @param cluster_table an optional \code{tibble} (or \code{data.frame}) with
#' columns \code{representative_id} and \code{member_id}, as returned by a
#' previous call to \code{\link{mmseqs_cluster}}, \code{\link{deepclust}} or this function.
#' When supplied, the clustering is \emph{not} re-run; the provided
#' table is used directly as the clustering result. Default is \code{cluster_table = NULL}.
#' @param realign an optional \code{tibble} returned by
#' \code{\link{mmseqs_cluster_realign}} (or \code{\link{deepclust_realign}}). When supplied, the alignment statistics
#' (\code{approx_pident}, \code{evalue}, \code{bitscore}, \code{qcovhsp},
#' \code{scovhsp}) are left-joined onto the cluster profile by
#' \code{(representative_id, member_id)}. Default is \code{realign = NULL}.
#' @details
#' The function performs up to four steps:
#' \enumerate{
#'   \item \strong{Build sequence library.} Each input file is read with
#'     \code{seqinr::read.fasta} to extract the sequence IDs (FASTA header
#'     names, i.e. the \code{member_id} values that MMseqs2 will produce).
#'     These are collected into a two-column tibble of \code{member_id} and
#'     \code{file_name}.
#'   \item \strong{Run the clustering} (skipped when \code{cluster_table} is
#'     supplied). \code{\link{mmseqs_cluster}} is called with all supplied
#'     \code{input_file} paths and the specified clustering parameters.
#'   \item \strong{Join.} The sequence library is left-joined onto the cluster
#'     output on \code{member_id}, annotating every cluster member with its
#'     source file.
#'   \item \strong{Join realign} (only when \code{realign} is supplied).
#'     The alignment statistics are left-joined onto the profile by
#'     \code{(representative_id, member_id)}.
#' }
#' The resulting long-format tibble can be pivoted to a wide presence/absence
#' matrix (one row per cluster, one column per organism/file) using
#' \code{tidyr::pivot_wider}.
#' @author Jaruwatana Sodai Lotharukpong
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' https://github.com/soedinglab/MMseqs2/wiki
#' @examples \dontrun{
#' # Profile two proteomes with default settings
#' profile <- mmseqs_cluster_annotate(
#'   input_file = c(
#'     system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'     system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr')
#'   )
#' )
#'
#' # Use a named list to control the file_name column labels
#' profile <- mmseqs_cluster_annotate(
#'   input_file = list(
#'     "thal" = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'     "lyra" = system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr')
#'   ),
#'   min_seq_id = 0.5
#' )
#'
#' # Enrich an existing clustering with alignment statistics, without re-running the clustering
#' input_files <- c(
#'   system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'   system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr')
#' )
#' clusters <- mmseqs_cluster(input_files, min_seq_id = 0.5)
#' stats    <- mmseqs_cluster_realign(input_files, clusters)
#' mmseqs_cluster_annotate(input_files, cluster_table = clusters, realign = stats)
#' }
#' @return A \code{\link[tibble]{tibble}} with the columns \code{representative_id}, \code{member_id} and
#' \code{file_name} (plus \code{approx_pident}, \code{evalue}, \code{bitscore}, \code{qcovhsp} and \code{scovhsp}
#' if \code{realign} is supplied).
#' @seealso \code{\link{mmseqs_cluster}}, \code{\link{mmseqs_cluster_realign}}, \code{\link{deepclust_annotate}}
#' @export
mmseqs_cluster_annotate <- function(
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
                quiet              = TRUE,
                cluster_table      = NULL,
                realign            = NULL) {

        algorithm <- match.arg(algorithm)

        # Normalise input_file: accept a character vector or a named list.
        # When a named list is supplied, the names become the file_name labels.
        if (is.list(input_file)) {
                file_paths  <- unlist(input_file, use.names = FALSE)
                file_labels <- if (!is.null(names(input_file)))
                        names(input_file)
                else
                        basename(file_paths)
        } else {
                file_paths  <- input_file
                file_labels <- basename(input_file)
        }

        # validate that all supplied files exist before doing any work
        missing_files <- file_paths[!file.exists(file_paths)]
        if (length(missing_files) > 0)
                stop(
                        "The following input file(s) were not found:\n",
                        paste(missing_files, collapse = "\n"),
                        call. = FALSE
                )

        # validate realign columns if provided
        if (!is.null(realign)) {
                required_realign_cols <- c("representative_id", "member_id",
                                           "approx_pident", "evalue",
                                           "bitscore", "qcovhsp", "scovhsp")
                missing_cols <- setdiff(required_realign_cols, names(realign))
                if (length(missing_cols) > 0)
                        stop(
                                "'realign' is missing required column(s): ",
                                paste(missing_cols, collapse = ", "),
                                ". Supply the direct return value of mmseqs_cluster_realign().",
                                call. = FALSE
                        )
        }

        # validate cluster_table columns if provided
        if (!is.null(cluster_table)) {
                required_cluster_cols <- c("representative_id", "member_id")
                missing_cols <- setdiff(required_cluster_cols, names(cluster_table))
                if (length(missing_cols) > 0)
                        stop(
                                "'cluster_table' is missing required column(s): ",
                                paste(missing_cols, collapse = ", "),
                                ". Supply the direct return value of mmseqs_cluster() or mmseqs_cluster_annotate().",
                                call. = FALSE
                        )
        }

        # 1. build sequence ID library
        # Map each sequence ID to its source label (list name or basename).
        seqtype_fasta <- if (seq_type == "protein") "AA" else "DNA"

        message("Building sequence ID library from ", length(file_paths), " file(s) ...")
        t_lib_start <- proc.time()["elapsed"]

        seq_library <- do.call(rbind, lapply(seq_along(file_paths), function(i) {
                seqs <- seqinr::read.fasta(
                        file            = file_paths[i],
                        seqtype         = seqtype_fasta,
                        as.string       = TRUE,
                        forceDNAtolower = FALSE
                )
                tibble::tibble(
                        member_id = names(seqs),
                        file_name = file_labels[i]
                )
        }))

        mmseqs_elapsed_message("Sequence ID library", t_lib_start)

        dup_ids <- seq_library$member_id[duplicated(seq_library$member_id)]
        if (length(dup_ids) > 0) {
                warning(
                        "Duplicate sequence IDs found across input files. ",
                        "The left_join on member_id may produce ambiguous results.\n",
                        "Affected IDs include: ",
                        paste(head(unique(dup_ids)), collapse = ", "),
                        call. = FALSE
                )
        }

        # 2. obtain cluster result — either from a pre-computed table or by
        #    running mmseqs_cluster()
        if (!is.null(cluster_table)) {
                message("Using supplied cluster_table; skipping the MMseqs2 clustering.")
                cluster_result <- tibble::as_tibble(cluster_table)
        } else {
                cluster_result <- mmseqs_cluster(
                        input_file         = file_paths,
                        seq_type           = seq_type,
                        format             = format,
                        search_type        = search_type,
                        algorithm          = algorithm,
                        cov_mode           = cov_mode,
                        coverage           = coverage,
                        min_seq_id         = min_seq_id,
                        eval               = eval,
                        sensitivity_mode   = sensitivity_mode,
                        cluster_mode       = cluster_mode,
                        delete_corrupt_cds = delete_corrupt_cds,
                        path               = path,
                        comp_cores         = comp_cores,
                        mmseqs_params      = mmseqs_params,
                        quiet              = quiet
                )
        }

        # 3. join member_id with the sequence library
        message("Joining sequence library onto cluster result ...")
        t_join_start <- proc.time()["elapsed"]
        profile      <- dplyr::left_join(cluster_result, seq_library, by = "member_id")
        mmseqs_elapsed_message("Left join", t_join_start)

        # 4. optionally join alignment statistics from mmseqs_cluster_realign
        if (!is.null(realign)) {
                message("Joining alignment statistics ...")
                t_realign_join_start <- proc.time()["elapsed"]
                realign_cols <- c("representative_id", "member_id",
                                  "approx_pident", "evalue",
                                  "bitscore", "qcovhsp", "scovhsp")
                profile <- dplyr::left_join(
                        profile,
                        realign[, realign_cols],
                        by = c("representative_id", "member_id")
                )
                mmseqs_elapsed_message("Realign join", t_realign_join_start)
        }

        return(profile)
}
