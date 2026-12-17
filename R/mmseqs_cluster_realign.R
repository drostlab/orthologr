#' @title Realign cluster members to their representatives using MMseqs2
#' @description Runs \code{mmseqs align} on an existing set of \code{\link{mmseqs_cluster}}
#' (or \code{\link{deepclust}}) clusters to obtain per-pair alignment statistics
#' (identity, e-value, bit score, and query/subject coverages) for
#' every \code{(representative, member)} pair inside each cluster. The result
#' can be passed directly to \code{\link{mmseqs_cluster_annotate}} (or \code{\link{deepclust_annotate}})
#' via the \code{realign} argument to enrich a cluster profile without re-running the clustering.
#' It is the MMseqs2 counterpart of \code{\link{deepclust_realign}}.
#' @param input_file a character string, or a character vector of file paths,
#' specifying the input sequence file(s) that were used for the original
#' clustering. When multiple paths are provided they are merged
#' into a single temporary FASTA before the MMseqs2 database is built.
#' @param clusters either
#' \itemize{
#'   \item a \code{character} string — path to a tab-separated
#'     cluster file whose first column is the representative accession and second column is
#'     the member accession, or
#'   \item a \code{data.frame} / \code{tibble} with columns
#'     \code{representative_id} and \code{member_id} (i.e. the direct return
#'     value of \code{\link{mmseqs_cluster}} or \code{\link{mmseqs_cluster_annotate}}).
#' }
#' @param seq_type a character string specifying the sequence type stored in the
#' input file(s). Options are: \code{"cds"}, \code{"protein"}, or \code{"dna"}.
#' In case of \code{"cds"} (and \code{search_type = "protein"}), sequences are translated to protein sequences
#' before building the database. Default is \code{seq_type = "protein"}.
#' @param format a character string specifying the file format of the sequence file.
#' Default is \code{format = "fasta"}.
#' @param search_type a character string, either \code{"protein"} (default) or \code{"nucleotide"}
#' (see \code{\link{mmseqs}}). Use the same value as for the clustering.
#' @param eval a numeric value specifying the maximum E-value of the realignments (\code{-e}). The default
#' \code{eval = 1000} is deliberately permissive so that statistics are reported for (almost) every cluster pair.
#' @param delete_corrupt_cds a logical value indicating whether sequences with
#' corrupt base triplets should be removed from the input file. Only relevant when
#' \code{seq_type = "cds"}. Default is \code{delete_corrupt_cds = TRUE}.
#' @param path a character string specifying the path to the MMseqs2 executable
#' (in case it is not on the system \code{PATH}).
#' @param comp_cores a numeric value specifying the number of CPU threads to use.
#' Default is \code{comp_cores = 1}.
#' @param realign_params a character string of additional parameters to append to the
#' \code{mmseqs align} call. Default is \code{NULL}.
#' @param save.output a character string specifying the path where the output TSV
#' file should be saved. Default is \code{NULL}.
#' @param quiet a logical value indicating whether MMseqs2 should run with reduced output. Default is \code{quiet = TRUE}.
#' @details
#' The cluster table is converted into an MMseqs2 cluster database (\code{mmseqs tsv2db}) and every member
#' is aligned against its representative (\code{mmseqs align}), followed by \code{mmseqs convertalis}.
#' The returned columns have the same names as the output of \code{\link{deepclust_realign}}.
#' @author Jaruwatana Sodai Lotharukpong
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' https://github.com/soedinglab/MMseqs2/wiki
#' @examples \dontrun{
#' proteomes <- c(
#'   system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'   system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr')
#' )
#'
#' clusters <- mmseqs_cluster(proteomes, min_seq_id = 0.5)
#'
#' mmseqs_cluster_realign(input_file = proteomes, clusters = clusters)
#' }
#' @return A \code{\link[tibble]{tibble}} with seven columns:
#' \code{representative_id}, \code{member_id}, \code{approx_pident} (sequence identity, 0-100), \code{evalue},
#' \code{bitscore}, \code{qcovhsp} (coverage of the representative, 0-100) and \code{scovhsp}
#' (coverage of the member, 0-100).
#' @seealso \code{\link{mmseqs_cluster}}, \code{\link{mmseqs_cluster_annotate}}, \code{\link{deepclust_realign}}
#' @export
mmseqs_cluster_realign <- function(
        input_file,
        clusters,
        seq_type           = "protein",
        format             = "fasta",
        search_type        = "protein",
        eval               = 1000,
        delete_corrupt_cds = TRUE,
        path               = NULL,
        comp_cores         = 1,
        realign_params     = NULL,
        save.output        = NULL,
        quiet              = TRUE) {

        # validate that all supplied sequence files exist before doing any work
        missing_files <- input_file[!file.exists(input_file)]
        if (length(missing_files) > 0)
                stop(
                        "The following input file(s) were not found:\n",
                        paste(missing_files, collapse = "\n"),
                        call. = FALSE
                )

        mmseqs_check_search_type(search_type, seq_type)

        # resolve the clusters argument to a table of (representative_id, member_id)
        required_cols <- c("representative_id", "member_id")

        if (is.character(clusters) && length(clusters) == 1 && file.exists(clusters)) {
                cluster_table <- data.table::fread(
                        file       = clusters,
                        sep        = "\t",
                        header     = FALSE,
                        col.names  = required_cols,
                        select     = 1:2,
                        colClasses = "character"
                )
        } else if (is.data.frame(clusters)) {
                if (!all(required_cols %in% names(clusters)))
                        stop(
                                "When 'clusters' is a data frame it must have columns: ",
                                paste(required_cols, collapse = ", "),
                                call. = FALSE
                        )
                cluster_table <- data.table::as.data.table(clusters[, required_cols])
                cluster_table[ , (required_cols) := lapply(.SD, as.character), .SDcols = required_cols]
        } else {
                stop(
                        "'clusters' must be either a path to a cluster TSV file or a ",
                        "data frame with columns 'representative_id' and 'member_id'.",
                        call. = FALSE
                )
        }

        path <- mmseqs_resolve_path(path)
        if (!is.null(path))
                path <- normalizePath(path, mustWork = FALSE)

        is_installed_mmseqs(mmseqs_exec_path = path)
        mmseqs_version_message(path)

        # determine the number of cores on a multicore machine
        cores <- parallel::detectCores()
        if (comp_cores > cores)
                stop("You chose more cores than are available on your machine.",
                     call. = FALSE)

        # merge multiple input files into a single temporary FASTA before
        # building the database (mirrors mmseqs_cluster() behaviour)
        if (length(input_file) > 1) {
                input_file <- mmseqs_merge_fasta(input_file, seq_type = seq_type,
                                                 filename = paste0("mmseqs_merged_", length(input_file), "_files.fasta"))
        }

        message("Building MMseqs2 database for realign ...")
        db_result <- set_mmseqs(
                file               = input_file,
                seq_type           = seq_type,
                search_type        = search_type,
                format             = format,
                makedb             = TRUE,
                delete_corrupt_cds = delete_corrupt_cds,
                path               = path,
                comp_cores         = comp_cores,
                quiet              = quiet
        )
        database <- db_result[[2]]

        # MMseqs2 cluster databases refer to sequences by their internal keys:
        # translate the accessions with the lookup file written by 'createdb'
        lookup <- data.table::fread(
                file       = paste0(database, ".lookup"),
                sep        = "\t",
                header     = FALSE,
                select     = 1:2,
                col.names  = c("key", "accession"),
                colClasses = list(character = 1:2)
        )

        rep_key    <- lookup$key[match(cluster_table$representative_id, lookup$accession)]
        member_key <- lookup$key[match(cluster_table$member_id, lookup$accession)]

        unknown <- is.na(rep_key) | is.na(member_key)
        if (any(unknown))
                stop(
                        "Some sequence IDs of 'clusters' were not found in 'input_file'. ",
                        "Please make sure that the same sequences (and seq_type) are used as for the clustering.\n",
                        "Examples: ",
                        paste(head(unique(c(cluster_table$representative_id[is.na(rep_key)],
                                            cluster_table$member_id[is.na(member_key)])), 5), collapse = ", "),
                        call. = FALSE
                )

        workdir  <- mmseqs_workdir()
        filename <- basename(input_file)
        stem     <- file.path(workdir, paste0("mmseqs_realign_", filename))
        keys_tsv <- paste0(stem, "_keys.tsv")
        clu_db   <- paste0(stem, "_clu")
        aln_db   <- paste0(stem, "_aln")
        output   <- paste0(stem, ".tsv")

        data.table::fwrite(
                data.table::data.table(rep_key, member_key),
                file = keys_tsv, sep = "\t", col.names = FALSE
        )

        verbosity <- paste0(" -v ", if (quiet) 1 else 3)

        if (!is.null(path))
                path_prefix(path)

        run_step <- function(command, what) {
                status <- mmseqs_system(command, quiet = quiet)
                if (!identical(status, 0L))
                        stop(
                                "mmseqs ", what, " exited with non-zero status: ", status,
                                "\nPlease check the path to the MMseqs2 executable, the input_file, and clusters.",
                                call. = FALSE
                        )
        }

        message("Running mmseqs align ...")
        t_start <- proc.time()["elapsed"]

        run_step(paste0("mmseqs tsv2db ", shQuote(keys_tsv), " ", shQuote(clu_db),
                        " --output-dbtype 6", verbosity), "tsv2db")

        align_run <- paste0("mmseqs align ", shQuote(database), " ", shQuote(database), " ",
                            shQuote(clu_db), " ", shQuote(aln_db),
                            " -e ", as.numeric(eval), " --threads ", comp_cores, verbosity)
        if (!is.null(realign_params))
                align_run <- paste0(align_run, " ", realign_params)
        run_step(align_run, "align")

        run_step(paste0("mmseqs convertalis ", shQuote(database), " ", shQuote(database), " ",
                        shQuote(aln_db), " ", shQuote(output),
                        " --format-output query,target,pident,evalue,bits,qcov,tcov",
                        " --threads ", comp_cores, verbosity), "convertalis")

        mmseqs_elapsed_message("mmseqs align", t_start)

        tryCatch({
                raw <- data.table::fread(
                        input      = output,
                        sep        = "\t",
                        header     = FALSE,
                        colClasses = list(character = 1:2)
                )

                recluster_table <- data.table::data.table(
                        representative_id = raw$V1,
                        member_id         = raw$V2,
                        approx_pident     = as.double(raw$V3),
                        evalue            = as.double(raw$V4),
                        bitscore          = as.double(raw$V5),
                        qcovhsp           = as.double(raw$V6) * 100,
                        scovhsp           = as.double(raw$V7) * 100
                )

                if (!is.null(save.output)) {
                        file.copy(from = output, to = save.output)
                        message("Recluster TSV saved to: ", save.output)
                }

                return(tibble::as_tibble(recluster_table))
        }, error = function(e) {
                stop(
                        "The mmseqs_cluster_realign output file '", output,
                        "' could not be read correctly.",
                        " Please verify that mmseqs align produced output.",
                        "\n",
                        "Error: ", e,
                        call. = FALSE
                )
        })
}
