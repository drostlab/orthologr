#' @title Prepare sequence files and (optionally) an MMseqs2 database
#' @description This function reads a sequence file, checks the sequences, translates
#' CDS to protein sequences (if \code{search_type = "protein"}), writes the sequences as a
#' FASTA file into the internal MMseqs2 folder, and optionally creates an MMseqs2 database
#' using \code{mmseqs createdb}. It is the MMseqs2 counterpart of \code{\link{set_diamond}}.
#' @param file a character string specifying the path to the sequence file of interest.
#' @param seq_type a character string specifying the sequence type stored in the input file.
#' Options are: "cds", "protein", or "dna". In case of "cds" and \code{search_type = "protein"},
#' sequences are translated to protein sequences. Default is \code{seq_type} = "cds".
#' @param search_type a character string specifying whether MMseqs2 shall work on
#' amino acid sequences (\code{"protein"}, default) or directly on nucleotide sequences
#' (\code{"nucleotide"}). With \code{"nucleotide"} no translation is performed and
#' \code{seq_type} must be "cds" or "dna".
#' @param format a character string specifying the file format of the sequence file, e.g. "fasta".
#' @param makedb a logical value indicating whether an MMseqs2 database shall be created
#' with \code{mmseqs createdb}. Default is \code{makedb} = FALSE.
#' @param delete_corrupt_cds a logical value indicating whether sequences with corrupt base
#' triplets should be removed from the input \code{file}. Default is \code{TRUE}.
#' @param path a character string specifying the path to the MMseqs2 program
#' (in case you don't use the default path).
#' @param comp_cores a numeric value specifying the number of cores. \code{mmseqs createdb} is
#' single-threaded, so this argument is only kept for consistency with \code{\link{set_diamond}}.
#' @param quiet a logical value indicating whether MMseqs2 should be run quietly
#' (\code{-v 1}). Default is \code{quiet} = TRUE.
#' @param ... additional arguments passed to \code{\link{read.cds}}, \code{\link{read.proteome}}
#' or \code{\link{read.genome}}.
#' @details The FASTA file (and the database, if requested) is stored in the folder
#' \code{file.path(tempdir(), "_mmseqs_db")}.
#' @return A list of three elements: (1) a data.table storing the (checked) sequences
#' (columns \code{geneids} and \code{aa} for \code{search_type = "protein"}, or
#' \code{geneids} and \code{seqs} for \code{search_type = "nucleotide"}), (2) the full path of the
#' MMseqs2 database (\code{""} if \code{makedb = FALSE}), and (3) the full path of the FASTA file
#' that was written.
#' @author Jaruwatana Sodai Lotharukpong
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence
#' searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#' @examples \dontrun{
#' # translate the CDS file and write it as a protein FASTA file
#' set_mmseqs(file = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'            seq_type = "cds")
#'
#' # additionally create an MMseqs2 database
#' set_mmseqs(file = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'            seq_type = "cds", makedb = TRUE)
#'
#' # keep the nucleotide sequences (nucleotide search)
#' set_mmseqs(file = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'            seq_type = "cds", search_type = "nucleotide")
#' }
#' @seealso \code{\link{mmseqs}}, \code{\link{mmseqs_best}}, \code{\link{mmseqs_rec}},
#' \code{\link{set_diamond}}
#' @export
set_mmseqs <- function(file,
                       seq_type           = "cds",
                       search_type        = "protein",
                       format             = "fasta",
                       makedb             = FALSE,
                       delete_corrupt_cds = TRUE,
                       path               = NULL,
                       comp_cores         = 1,
                       quiet              = TRUE,
                       ...) {

        path <- mmseqs_resolve_path(path)
        if (!is.null(path))
                path <- normalizePath(path, mustWork = FALSE)

        if (!file.exists(file))
                stop("The file '", file, "' seems not to exist. Please provide a valid file path.", call. = FALSE)

        mmseqs_check_search_type(search_type, seq_type)

        # due to the discussion of no visible binding for global variable for
        # data.table objects see:
        # http://stackoverflow.com/questions/8096313/no-visible-binding-for-global-variable-note-in-r-cmd-check?lq=1
        seqs <- aa <- geneids <- NULL

        if (seq_type %in% c("cds", "dna")) {

                if (seq_type == "cds") {
                        dt <- data.table::copy(read.cds(file = file, format = format,
                                                        delete_corrupt_cds = delete_corrupt_cds, ...))
                } else {
                        dt <- data.table::copy(read.genome(file = file, format = format, ...))
                }

                if (!data.table::is.data.table(dt))
                        stop("Your sequence file was not correctly transformed into a data.table object.")

                # omit empty sequences
                dt <- dt[ , .SD[sapply(seqs, function(x) { return(!(is.na(x) || x == "")) })]]

                if (seq_type == "cds" && delete_corrupt_cds) {
                        # omit sequences that are not multiples of 3
                        dt <- dt[ , .SD[sapply(seqs, function(x) { return(nchar(x) %% 3 == 0) })]]
                }

                # omit sequences consisting of others than ACGT
                dt <- dt[ , .SD[sapply(seqs, is.dnaSequence)]]

                if (search_type == "protein") {
                        # translate cds to protein sequences
                        tryCatch({
                                dt[ , aa := transl(seqs), by = geneids]
                        }, error = function(e) {
                                stop("The input coding sequences could not be translated properly to amino acid sequences.",
                                     "\n", " Please check whether ", file, " stores valid coding sequences.")
                        })
                }
        }

        if (seq_type == "protein") {
                dt <- data.table::copy(read.proteome(file = file, format = format, ...))
                data.table::setnames(dt, old = "seqs", new = "aa")
        }

        if (nrow(dt) == 0)
                stop("No valid sequences were left after checking the sequences in '", file, "'.", call. = FALSE)

        # write the sequences as FASTA file
        workdir  <- mmseqs_workdir()
        filename <- basename(file)
        fasta    <- file.path(workdir, paste0("mmseqs_", search_type, "_", filename, ".fasta"))

        residues <- if (search_type == "protein") dt[ , aa] else dt[ , seqs]

        seqinr::write.fasta(
                sequences = as.list(residues),
                names     = dt[ , geneids],
                nbchar    = 80,
                open      = "w",
                file.out  = fasta
        )

        dbname <- ""

        if (makedb) {

                dbname <- file.path(workdir, paste0("mmseqsdb_", search_type, "_", filename))

                createdb_run <- paste0(
                        "mmseqs createdb ", shQuote(fasta), " ", shQuote(dbname),
                        " --dbtype ", if (search_type == "protein") 1 else 2,
                        " -v ", if (quiet) 1 else 3
                )

                if (!is.null(path))
                        path_prefix(path)

                ## running mmseqs createdb
                status <- mmseqs_system(createdb_run, quiet = quiet)

                if (!identical(status, 0L)) {
                        stop(
                                "mmseqs createdb exited with non-zero status: ", status,
                                "\nPlease check the arguments of the function and: ", fasta,
                                call. = FALSE
                        )
                }
        }

        return(list(stats::na.omit(dt), dbname, fasta))
}
