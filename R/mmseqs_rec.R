#' @title Perform an MMseqs2 reciprocal best hit (RBH) search
#' @description This function performs an MMseqs2 search (reciprocal best hit) of a given set of sequences against
#' another set of sequences and vice versa. It is the MMseqs2 counterpart of \code{\link{diamond_rec}}.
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
#' @details Given a set of sequences A and a different set of sequences B,
#' first a best hit MMseqs2 search is performed from A to B: mmseqs_best(A,B) and afterwards
#' a best hit MMseqs2 search is performed from B to A: mmseqs_best(B,A). Only sequences
#' that were found to be best hits in both directions are retained and returned.
#'
#' This function can be used to perform orthology inference using the MMseqs2 reciprocal best hit methodology.
#' The output has the same format as the output of \code{\link{diamond_rec}} and \code{\link{blast_rec}}.
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' https://github.com/soedinglab/MMseqs2/wiki
#' @examples \dontrun{
#'
#' # performing gene orthology inference using the reciprocal best hit (RBH) method
#' mmseqs_rec(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'            subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'))
#'
#' # starting with protein sequences
#' mmseqs_rec(query_file   = system.file('seqs/ortho_thal_aa.fasta', package = 'orthologr'),
#'            subject_file = system.file('seqs/ortho_lyra_aa.fasta', package = 'orthologr'),
#'            seq_type     = "protein")
#'
#' # nucleotide search
#' mmseqs_rec(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'            subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'            search_type  = "nucleotide")
#' }
#' @return A tibble storing the reciprocal best hits (same columns as \code{\link{mmseqs}}).
#' @seealso \code{\link{mmseqs}}, \code{\link{mmseqs_best}}, \code{\link{diamond_rec}}, \code{\link{blast_rec}}
#' @export
mmseqs_rec <- function(query_file,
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

        orthoA <- mmseqs_best(query_file         = query_file,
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

        # now the reverse search
        orthoB <- mmseqs_best(query_file         = subject_file,
                              subject_file       = query_file,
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

        # rename the colnames for the reverse search
        colnames(orthoB)[1:2] <- c("subject_id", "query_id")

        tryCatch({
                return(dplyr::semi_join(
                        orthoA,
                        orthoB,
                        by = c("query_id", "subject_id")
                ))
        }, error = function(e) {
                stop(
                        "The MMseqs2 tables resulting from ",
                        query_file,
                        " and ",
                        subject_file,
                        " could not be joined properly to select only the reciprocal best hits."
                )
        })
}
