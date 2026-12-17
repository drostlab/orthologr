#' @title Install the pre-compiled MMseqs2 binary
#' @description Downloads the pre-compiled MMseqs2 binary that matches your operating
#' system (and, on Linux, your CPU) into the R user cache directory of \code{orthologr}.
#' Afterwards all \code{mmseqs*()} functions find the binary automatically when
#' \code{path = NULL} and \code{mmseqs} is not on the system \code{PATH}.
#' @param version a character string specifying the MMseqs2 release. \code{"latest"}
#' (default) downloads the latest static build from \url{https://mmseqs.com/latest}.
#' Any other value is interpreted as a release tag of
#' \url{https://github.com/soedinglab/MMseqs2/releases}, e.g. \code{"18-8cc5c"}.
#' @param force a logical value indicating whether an existing installation shall be
#' replaced. Default is \code{force = FALSE}.
#' @param quiet a logical value indicating whether messages and the download progress
#' shall be suppressed. Default is \code{quiet = FALSE}.
#' @details
#' The following builds are downloaded:
#' \itemize{
#'   \item macOS (Intel and Apple Silicon): \code{mmseqs-osx-universal.tar.gz}
#'   \item Linux x86_64: \code{mmseqs-linux-avx2.tar.gz}, \code{mmseqs-linux-sse41.tar.gz}
#'   or \code{mmseqs-linux-sse2.tar.gz}, chosen from the CPU flags in \code{/proc/cpuinfo}
#'   \item Linux arm64: \code{mmseqs-linux-arm64.tar.gz}
#'   \item Windows: \code{mmseqs-win64.zip} (the bundled \code{mmseqs.bat} wrapper is used)
#' }
#' For other platforms (or if you prefer a package manager) install MMseqs2 via
#' \code{conda install -c conda-forge -c bioconda mmseqs2} or \code{brew install mmseqs2}.
#' \code{mmseqs_path()} reports which MMseqs2 installation is used.
#' @return \code{mmseqs_install()} invisibly returns the directory containing the
#' \code{mmseqs} executable. \code{mmseqs_path()} returns \code{NULL} if \code{mmseqs} is
#' found on the system \code{PATH}, otherwise the directory of the installation made by
#' \code{mmseqs_install()} (and an error if neither exists).
#' @author Jaruwatana Sodai Lotharukpong
#' @references
#' Steinegger, M. and Soeding, J. (2017) "MMseqs2 enables sensitive protein sequence
#' searching for the analysis of massive data sets." Nature Biotechnology, 35(11), 1026-1028.
#'
#' https://github.com/soedinglab/MMseqs2
#' @examples \dontrun{
#' # download the latest MMseqs2 release into the orthologr cache
#' mmseqs_install()
#'
#' # which MMseqs2 will be used?
#' mmseqs_path()
#'
#' # a specific release
#' mmseqs_install(version = "18-8cc5c", force = TRUE)
#' }
#' @seealso \code{\link{mmseqs}}, \code{\link{mmseqs_best}}, \code{\link{mmseqs_rec}},
#' \code{\link{mmseqs_cluster}}, \code{\link{diamond_install}}
#' @export
mmseqs_install <- function(version = "latest", force = FALSE, quiet = FALSE) {

        sysname <- Sys.info()[["sysname"]]
        machine <- Sys.info()[["machine"]]

        asset <- mmseqs_asset(sysname, machine)

        if (is.na(asset))
                stop("No pre-compiled MMseqs2 binary is available for ", sysname, " (", machine, "). ",
                     "Please install it via conda: 'conda install -c conda-forge -c bioconda mmseqs2'.",
                     call. = FALSE)

        exe_name <- mmseqs_exe_name()
        bin_dir  <- mmseqs_bin_dir()
        exe      <- file.path(bin_dir, exe_name)

        if (file.exists(exe) && !force) {
                if (!quiet) message("MMseqs2 is already installed in ", bin_dir, " (use force = TRUE to reinstall).")
                return(invisible(bin_dir))
        }

        if (identical(version, "latest")) {
                url <- paste0("https://mmseqs.com/latest/", asset)
        } else {
                url <- paste0("https://github.com/soedinglab/MMseqs2/releases/download/", version, "/", asset)
        }

        dest <- mmseqs_cache_dir()
        if (force && dir.exists(file.path(dest, "mmseqs")))
                unlink(file.path(dest, "mmseqs"), recursive = TRUE, force = TRUE)
        dir.create(dest, recursive = TRUE, showWarnings = FALSE)

        archive <- file.path(tempdir(), asset)
        on.exit(unlink(archive), add = TRUE)

        if (!quiet) message("Downloading ", url, " ...")

        old_timeout <- options(timeout = max(600, getOption("timeout")))
        on.exit(options(old_timeout), add = TRUE)

        tryCatch(
                utils::download.file(url, archive, mode = "wb", quiet = quiet),
                error = function(e)
                        stop("Could not download MMseqs2 from ", url, ": ", conditionMessage(e), call. = FALSE),
                warning = function(w)
                        stop("Could not download MMseqs2 from ", url, ": ", conditionMessage(w), call. = FALSE)
        )

        if (grepl("\\.zip$", asset)) {
                utils::unzip(archive, exdir = dest)
        } else {
                utils::untar(archive, exdir = dest)
        }

        if (!file.exists(exe))
                stop("The downloaded archive did not contain '", file.path("mmseqs", basename(bin_dir), exe_name), "'.",
                     call. = FALSE)

        Sys.chmod(exe, mode = "0755")

        # verify that the binary runs
        out <- tryCatch(
                suppressWarnings(system2(exe, "version", stdout = TRUE, stderr = TRUE)),
                error = function(e) NULL
        )

        if (is.null(out) || length(out) == 0 || !is.null(attr(out, "status")))
                stop("MMseqs2 was downloaded to ", dest, " but could not be executed. ",
                     "Please install it via conda instead: 'conda install -c conda-forge -c bioconda mmseqs2'.",
                     call. = FALSE)

        if (!quiet) message("Installed MMseqs2 ", out[1], " in ", bin_dir)

        invisible(bin_dir)
}


#' @rdname mmseqs_install
#' @export
mmseqs_path <- function() {

        if (nzchar(Sys.which("mmseqs"))) return(NULL)

        dir <- mmseqs_bin_dir()
        if (file.exists(file.path(dir, mmseqs_exe_name()))) return(dir)

        stop("MMseqs2 was not found. Run mmseqs_install() or install it via conda: ",
             "'conda install -c conda-forge -c bioconda mmseqs2'.", call. = FALSE)
}


# internal: name of the executable that is called (Windows builds ship a .bat wrapper)
mmseqs_exe_name <- function() {
        if (.Platform$OS.type == "windows") "mmseqs.bat" else "mmseqs"
}


# internal: where mmseqs_install() unpacks the archive
mmseqs_cache_dir <- function() {
        file.path(tools::R_user_dir("orthologr", which = "cache"), "mmseqs")
}


# internal: directory holding the executable of the mmseqs_install() copy.
# The archives contain 'mmseqs/bin/mmseqs'; on Windows 'mmseqs/mmseqs.bat'
# (the .bat file must stay one folder above 'bin').
mmseqs_bin_dir <- function() {
        if (.Platform$OS.type == "windows") {
                file.path(mmseqs_cache_dir(), "mmseqs")
        } else {
                file.path(mmseqs_cache_dir(), "mmseqs", "bin")
        }
}


# internal: if the user gave no path and mmseqs is not on the PATH, fall back
# to the copy installed by mmseqs_install()
mmseqs_resolve_path <- function(path) {

        if (!is.null(path) || nzchar(Sys.which("mmseqs"))) return(path)

        dir <- mmseqs_bin_dir()
        if (file.exists(file.path(dir, mmseqs_exe_name()))) return(dir)

        path
}


# internal: name of the pre-compiled archive for a platform. Returns NA if no
# build is offered. `cpu_flags` are the CPU flags of a Linux x86_64 machine
# (default: read from /proc/cpuinfo).
mmseqs_asset <- function(sysname, machine, cpu_flags = NULL) {

        if (identical(sysname, "Darwin"))
                return("mmseqs-osx-universal.tar.gz")

        if (identical(sysname, "Windows"))
                return("mmseqs-win64.zip")

        if (identical(sysname, "Linux")) {

                if (machine %in% c("aarch64", "arm64"))
                        return("mmseqs-linux-arm64.tar.gz")

                if (machine %in% c("x86_64", "amd64")) {

                        if (is.null(cpu_flags)) {
                                cpu_flags <- tryCatch({
                                        info <- readLines("/proc/cpuinfo", warn = FALSE)
                                        flag_line <- grep("^flags", info, value = TRUE)[1]
                                        strsplit(sub("^flags\\s*:\\s*", "", flag_line), "\\s+")[[1]]
                                }, error = function(e) character(0))
                        }

                        if ("avx2" %in% cpu_flags)   return("mmseqs-linux-avx2.tar.gz")
                        if ("sse4_1" %in% cpu_flags) return("mmseqs-linux-sse41.tar.gz")
                        return("mmseqs-linux-sse2.tar.gz")
                }
        }

        NA_character_
}
