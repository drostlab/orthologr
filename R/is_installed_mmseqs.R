# internal: check whether MMseqs2 can be executed
#
# Runs `mmseqs version`, either from the system PATH (default) or from the
# directory given by `mmseqs_exec_path` (e.g. '/opt/homebrew/bin' or the
# directory returned by mmseqs_path()). Returns TRUE if MMseqs2 answered with a
# version string and stops with an informative message otherwise.
is_installed_mmseqs <- function(mmseqs_exec_path = NULL) {

        if (!is.null(mmseqs_exec_path))
                mmseqs_exec_path <- normalizePath(mmseqs_exec_path, mustWork = FALSE)

        command <- if (is.null(mmseqs_exec_path)) {
                "mmseqs version"
        } else {
                paste0(shQuote(file.path(mmseqs_exec_path, "mmseqs")), " version")
        }

        sys_out <- tryCatch(
                suppressWarnings(system(command, intern = TRUE, ignore.stderr = TRUE)),
                error = function(e) NULL
        )

        if (is.null(sys_out) || length(sys_out) == 0 ||
            !is.null(attr(sys_out, "status")) && attr(sys_out, "status") != 0)
                stop(
                        "It seems like you don't have MMseqs2 installed locally on your machine or the PATH variable to the MMseqs2 program is not set correctly.",
                        " Please run mmseqs_install(), or use the 'path' argument to specify the directory of your mmseqs executable,",
                        " e.g. path = '/usr/local/bin' or path = '/opt/miniconda3/bin'.",
                        call. = FALSE
                )

        TRUE
}
