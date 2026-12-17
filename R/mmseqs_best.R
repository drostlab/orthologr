#' @title Perform an MMseqs2 best hit search
#' @description This function performs an MMseqs2 search (best hit) of a given set of sequences against a
#' given database. For each query sequence only the best hit (lowest E-value; ties are broken by the longest alignment)
#' is returned. It is the MMseqs2 counterpart of \code{\link{diamond_best}}.
#' @param query_file a character string specifying the path to the sequence file of interest (query organism).
#' @param subject_file a character string specifying the path to the sequence file of interest (subject organism).
#' @param seq_type a character string specifying the sequence type stored in the input file.
#' Options are: "cds", "protein", or "dna". In case of "cds" (and \code{search_type = "protein"}),
#' sequences are translated to protein sequences. Default is \code{seq_type} = "cds".
#' @param format a character string specifying the file format of the sequence file, e.g. \code{format} = \code{"fasta"}.
#' Default is \code{format} = \code{"fasta"}.
#' @param search_type a character string specifying whether amino acid sequences (\code{"protein"}, default)
#' or nucleotide sequences (\code{"nucleotide"}, \code{mmseqs easy-search --search-type 3}) are compared.
#' See \code{\link{mmseqs}}.
#' @param sensitivity_mode specify the level of alignment sensitivity (the MMseqs2 \code{-s} parameter):
#' \code{"faster"} (\code{-s 1}), \code{"fast"} (\code{-s 4}, default), \code{"default"} (\code{-s 5.7}, MMseqs2 default),
#' \code{"sensitive"} (\code{-s 7.5}), or a number between 1 and 9. The mode is explained in a message during the run.
#' @param eval a numeric value specifying the E-Value cutoff for MMseqs2 hit detection.
#' @param max.target.seqs a numeric value specifying the maximum number of results per query sequence that
#' pass the MMseqs2 prefilter (\code{--max-seqs}). Default is \code{10000}.
#' @param delete_corrupt_cds a logical value indicating whether sequences with corrupt base triplets should be removed from the input \code{file}. This is the case when the length of coding sequences cannot be divided by 3 and thus the coding sequence contains at least one corrupt base triplet.
#' @param path a character string specifying the path to the MMseqs2 program (in case you don't use the default path).
#' If \code{NULL} and \code{mmseqs} is not on the system \code{PATH}, the copy installed by \code{\link{mmseqs_install}} is used.
#' @param comp_cores a numeric value specifying the number of cores to be used for multicore MMseqs2 computations.
#' @param mmseqs_params a character string listing additional parameters that shall be passed to \code{mmseqs easy-search}. Default is \code{NULL}.
#' @param clean_folders a boolean value specifying whether all internal folders storing the output of used programs
#' shall be removed. Default is \code{clean_folders} = \code{FALSE}.
#' @param save.output a path to the location were the MMseqs2 output shall be stored. E.g. \code{save.output} = \code{getwd()}
#' to store it in the current working directory, or \code{save.output} = \code{file.path(put,your,path,here)}.
#' @param quiet a logical value indicating whether MMseqs2 should be run with reduced output (\code{-v 1}). Default is \code{quiet} = \code{TRUE}.
#' @author Jaruwatana Sodai Lotharukpong
#' @details Given a set of query sequences, an MMseqs2 search is performed with \code{\link{mmseqs}} and the best hit of
#' every query is selected with the same rule that is used by \code{\link{diamond_best}} and \code{\link{blast_best}}.
#' The output therefore has the same format as the output of these functions.
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' https://github.com/soedinglab/MMseqs2/wiki
#' @examples \dontrun{
#'
#' # performing gene orthology inference using the best hit (BH) method
#' mmseqs_best(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'             subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'))
#'
#' # starting with protein sequences
#' mmseqs_best(query_file   = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'             subject_file = system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr'),
#'             seq_type     = "protein")
#'
#' # using a more sensitive MMseqs2 search
#' mmseqs_best(query_file       = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'             subject_file     = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'             sensitivity_mode = "sensitive")
#' }
#' @return A tibble storing the best hit of each query sequence (same columns as \code{\link{mmseqs}}).
#' @seealso \code{\link{mmseqs}}, \code{\link{mmseqs_rec}}, \code{\link{diamond_best}}, \code{\link{blast_best}}
#' @export
mmseqs_best <- function(query_file,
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
                        quiet              = TRUE){

        # performing an MMseqs2 search from query against subject: mmseqs(query,subject)
        hit_tbl <- mmseqs(query_file         = query_file,
                          subject_file       = subject_file,
                          seq_type           = seq_type,
                          format             = format,
                          search_type        = search_type,
                          sensitivity_mode   = sensitivity_mode,
                          eval               = eval,
                          max.target.seqs    = max.target.seqs,
                          delete_corrupt_cds = delete_corrupt_cds,
                          path               = path,
                          comp_cores         = comp_cores,
                          mmseqs_params      = mmseqs_params,
                          clean_folders      = clean_folders,
                          save.output        = save.output,
                          quiet              = quiet)

        query_id <- '.' <- NULL
        hit_tbl <- dplyr::do(dplyr::group_by(hit_tbl, query_id), filter_best_hits(.))

        return(hit_tbl)
}
