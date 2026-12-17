mmseqs_available <- isTRUE(tryCatch(is_installed_mmseqs(), error = function(e) FALSE))

test_that("is_installed_mmseqs() returns TRUE when MMseqs2 is on PATH", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        expect_true(is_installed_mmseqs())
})

test_that("is_installed_mmseqs() returns TRUE when a valid exec path is provided", {
        skip_if_not(mmseqs_available, "MMseqs2 is not installed or not on PATH")
        mmseqs_dir <- dirname(Sys.which("mmseqs"))
        skip_if(nchar(mmseqs_dir) == 0, "Could not resolve the mmseqs directory")
        expect_true(is_installed_mmseqs(mmseqs_exec_path = mmseqs_dir))
})

test_that("is_installed_mmseqs() errors with an informative message for a path without MMseqs2", {
        empty_dir <- tempfile("no_mmseqs_here_")
        dir.create(empty_dir)
        on.exit(unlink(empty_dir, recursive = TRUE), add = TRUE)
        expect_error(
                is_installed_mmseqs(mmseqs_exec_path = empty_dir),
                regexp = "MMseqs2 installed locally"
        )
})

test_that("is_installed_mmseqs() errors when mmseqs is neither on PATH nor installed", {
        old_path <- Sys.getenv("PATH")
        on.exit(Sys.setenv(PATH = old_path), add = TRUE)
        Sys.setenv(PATH = tempdir())
        expect_error(is_installed_mmseqs(), regexp = "MMseqs2 installed locally")
})
