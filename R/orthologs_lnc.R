#' @title Orthology Inference of lncRNAs
#' @description This function performs pairwise orthology inference of long non-coding RNAs (lncRNAs)
#' or any other non-protein-coding nucleotide sequences. Sequences are compared on the nucleotide level
#' (no translation to amino acid sequences). By default MMseqs2 is used (see \code{\link{mmseqs_install}}),
#' via \code{\link{orthologs}} with \code{search_type = "nucleotide"}. The legacy BLASTN interface
#' (using \code{metablastr}) is still available with \code{aligner = "blast"}.
#' @param query_file a character string specifying the path to the sequence file of interest (query organism).
#' @param subject_file a character string specifying the path to the sequence file of interest (subject organism).
#' @param task nucleotide search task option. Only used when \code{aligner = "blast"}. Options are:
#' \itemize{
#' \item \code{task = "blastn"} : Standard nucleotide-nucleotide comparisons (default) - Traditional BLASTN requiring an exact match of 11.
#' \item \code{task = "blastn-short"} : Optimized nucleotide-nucleotide comparisons for query sequences shorter than 50 nucleotides.
#' \item \code{task = "dc-megablast"} : Discontiguous megablast used to find somewhat distant sequences.
#' \item \code{task = "megablast"} : Traditional megablast used to find very similar (e.g., intraspecies or closely related species) sequences.
#' \item \code{task = "rmblastn"}
#' }
#' @param eval a numeric value specifying the E-Value cutoff for hit detection.
#' @param ortho_detection a character string specifying the orthology inference method that shall be performed
#' to detect orthologous genes. Options are:
#' \itemize{
#' \item \code{ortho_detection = "RBH"} (reciprocal best hit) (Default)
#' \item \code{ortho_detection = "BH"} (best hit)
#' }
#' The method is carried out by the chosen \code{aligner}.
#' @param max.target.seqs a numeric value specifying the number of aligned sequences to keep. In case of BLAST, please be aware that max.target.seqs selects best hits based on the database entry and not by the best e-value.
#' See details here: https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/bty833/5106166 .
#' @param output.path currently unused; BLAST output tables are stored in \code{tempdir()}.
#' @param comp_cores a numeric value specifying the number of cores to be used for multicore computations.
#' @param path a character string specifying the path to the corresponding aligner executable
#' (MMseqs2 or BLAST). Default is \code{NULL} (installed MMseqs2 / system \code{PATH}).
#' @param aligner a character string specifying the aligner: \code{"mmseqs"} (MMseqs2, default) or
#' \code{"blast"} (BLASTN via \code{metablastr}, legacy).
#' @param sensitivity_mode a character string or number specifying the MMseqs2 sensitivity
#' (see \code{\link{mmseqs}}). Only used when \code{aligner = "mmseqs"}. Default is \code{"fast"}.
#' @param seq_type a character string specifying the type of the input sequences. Either \code{"dna"}
#' (default; plain nucleotide sequences, e.g. lncRNA transcripts) or \code{"cds"}. Only used when \code{aligner = "mmseqs"}.
#' @param mmseqs_params a character string specifying additional parameters passed to MMseqs2.
#' Only used when \code{aligner = "mmseqs"}. Default is \code{NULL}.
#' @param clean_folders a logical value specifying whether the MMseqs2 working folders shall be removed
#' after the search. Only used when \code{aligner = "mmseqs"}. Default is \code{FALSE}.
#' @details
#' This function is a thin wrapper around \code{\link{orthologs}} (MMseqs2) that is tailored towards
#' non-protein-coding sequences: the search is always performed on the nucleotide level
#' (\code{search_type = "nucleotide"}).
#'
#' Both aligners return a hit table with (at least) the columns \code{query_id}, \code{subject_id},
#' \code{perc_identity}, \code{alig_length} and \code{qcovhsp}, which are used by \code{\link{map_generator_lnc}}.
#'
#' @author Hajk-Georg Drost and Jaruwatana Sodai Lotharukpong
#' @return A tibble storing the best (reciprocal) hits: query_ids in the first column, subject_ids in the second column,
#' followed by the alignment statistics.
#' @references
#'
#' Steinegger M and Soeding J (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature Biotechnology 35(11), 1026-1028. doi:10.1038/nbt.3988
#'
#' BLAST: https://blast.ncbi.nlm.nih.gov/blastcgihelp.shtml
#'
#' @examples \dontrun{
#'
#' ### MMseqs2 Reciprocal Best Hit on nucleotide level (default)
#' orthologs_lnc(query_file   = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'               subject_file = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'))
#'
#' ### MMseqs2 Best Hit
#' orthologs_lnc(query_file      = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'               subject_file    = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'               ortho_detection = "BH")
#'
#' ### legacy: BLASTN Reciprocal Best Hit (requires metablastr)
#' orthologs_lnc(query_file      = system.file('seqs/ortho_thal_cds.fasta', package = 'orthologr'),
#'               subject_file    = system.file('seqs/ortho_lyra_cds.fasta', package = 'orthologr'),
#'               aligner         = "blast",
#'               ortho_detection = "RBH",
#'               comp_cores      = 2)
#' }
#' @seealso \code{\link{orthologs}}, \code{\link{mmseqs_rec}}, \code{\link{mmseqs_best}}, \code{\link{map_generator_lnc}}
#' @export

orthologs_lnc <- function(query_file,
                      subject_file,
                      task              = "blastn",
                      eval              = "1E-5",
                      ortho_detection   = "RBH",
                      max.target.seqs   = 10000,
                      output.path       = getwd(),
                      comp_cores        = 1,
                      path              = NULL,
                      aligner           = "mmseqs",
                      sensitivity_mode  = "fast",
                      seq_type          = "dna",
                      mmseqs_params     = NULL,
                      clean_folders     = FALSE) {

        if (length(aligner) != 1 || !is.element(aligner, c("mmseqs", "blast")))
                stop("Please choose an aligner that is supported by this function: 'mmseqs' or 'blast'.", call. = FALSE)

        if (length(ortho_detection) != 1 || !is.element(ortho_detection, c("BH", "RBH")))
                stop("Please choose a orthology detection method that is supported by this function.", call. = FALSE)

        if (length(subject_file) > 1)
                stop("The best hit and best reciprocal hit methods are only defined for pairwise comparisons.", call. = FALSE)

        if (!is.element(seq_type, c("dna", "cds")))
                stop("Please choose either: 'dna' or 'cds' as seq_type (lncRNA orthology inference is performed on nucleotide sequences).",
                     call. = FALSE)

        if (!is.null(path))
                path <- normalizePath(path, mustWork = FALSE)

        message("Starting orthology inference of lncRNAs between query species: ", basename(query_file),
                " and subject species: ", basename(subject_file), " (aligner: ", aligner, ")")

        if (aligner == "mmseqs") {

                ortho_tbl <- orthologs(
                        query_file       = query_file,
                        subject_files    = subject_file,
                        seq_type         = seq_type,
                        eval             = eval,
                        ortho_detection  = paste0("MMSEQS_", ortho_detection),
                        sensitivity_mode = sensitivity_mode,
                        max.target.seqs  = max.target.seqs,
                        path             = path,
                        comp_cores       = comp_cores,
                        clean_folders    = clean_folders,
                        mmseqs_params    = mmseqs_params,
                        search_type      = "nucleotide"
                )

                message("Orthology inference finished successfully.")
                return(ortho_tbl)
        }

        # legacy BLASTN interface
        if (!requireNamespace("metablastr", quietly = TRUE))
                stop("Package 'metablastr' is required for lncRNA orthology inference with aligner = 'blast' but is not installed. ",
                     "Install it with: remotes::install_github('drostlab/metablastr'), or use aligner = 'mmseqs'.", call. = FALSE)

        blast_fun <- if (ortho_detection == "BH") metablastr::blast_best_hit else metablastr::blast_best_reciprocal_hit

        ortho_tbl <- blast_fun(
                query           = query_file,
                subject         = subject_file,
                search_type     = "nucleotide_to_nucleotide",
                cores           = comp_cores,
                task            = task,
                evalue          = eval,
                output.path     = tempdir(),
                max.target.seqs = max.target.seqs,
                blast.path      = path
        )

        message("Orthology inference finished successfully. BLAST output tables were stored in at tempdir() -> ", tempdir(), " .")
        return(ortho_tbl)
}
