# ---------------------------------------------------------------------------
# Offline tests: use a fake cache directory (R_USER_CACHE_DIR) and a fake
# 'mmseqs' file, so no download happens. Safe for GitHub Actions / CRAN.
# ---------------------------------------------------------------------------

# run `code` with a fresh, empty user cache and (optionally) an empty PATH
with_fake_mmseqs_cache <- function(code, empty_path = FALSE) {
        old <- Sys.getenv(c("R_USER_CACHE_DIR", "PATH"), unset = NA)
        on.exit({
                for (v in names(old)) {
                        if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, stats::setNames(list(old[[v]]), v))
                }
        }, add = TRUE)
        fake_cache <- tempfile("fake_mmseqs_cache_")
        dir.create(fake_cache)
        on.exit(unlink(fake_cache, recursive = TRUE), add = TRUE)
        Sys.setenv(R_USER_CACHE_DIR = fake_cache)
        if (empty_path) Sys.setenv(PATH = fake_cache)
        force(code)
}

place_fake_mmseqs <- function() {
        dir <- orthologr:::mmseqs_bin_dir()
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
        file.create(file.path(dir, orthologr:::mmseqs_exe_name()))
        dir
}

test_that("mmseqs_asset() chooses the macOS universal build", {
        expect_equal(orthologr:::mmseqs_asset("Darwin", "arm64"), "mmseqs-osx-universal.tar.gz")
        expect_equal(orthologr:::mmseqs_asset("Darwin", "x86_64"), "mmseqs-osx-universal.tar.gz")
})

test_that("mmseqs_asset() chooses the Windows build", {
        expect_equal(orthologr:::mmseqs_asset("Windows", "x86-64"), "mmseqs-win64.zip")
})

test_that("mmseqs_asset() chooses the Linux build from the CPU flags", {
        expect_equal(orthologr:::mmseqs_asset("Linux", "x86_64", cpu_flags = c("sse2", "sse4_1", "avx2")),
                     "mmseqs-linux-avx2.tar.gz")
        expect_equal(orthologr:::mmseqs_asset("Linux", "x86_64", cpu_flags = c("sse2", "sse4_1")),
                     "mmseqs-linux-sse41.tar.gz")
        expect_equal(orthologr:::mmseqs_asset("Linux", "x86_64", cpu_flags = "sse2"),
                     "mmseqs-linux-sse2.tar.gz")
        expect_equal(orthologr:::mmseqs_asset("Linux", "amd64", cpu_flags = character(0)),
                     "mmseqs-linux-sse2.tar.gz")
})

test_that("mmseqs_asset() chooses the Linux arm64 build", {
        expect_equal(orthologr:::mmseqs_asset("Linux", "aarch64"), "mmseqs-linux-arm64.tar.gz")
        expect_equal(orthologr:::mmseqs_asset("Linux", "arm64"), "mmseqs-linux-arm64.tar.gz")
})

test_that("mmseqs_asset() returns NA for unsupported platforms", {
        expect_true(is.na(orthologr:::mmseqs_asset("Linux", "ppc64le")))
        expect_true(is.na(orthologr:::mmseqs_asset("SunOS", "x86_64")))
})

test_that("mmseqs_exe_name() depends on the operating system", {
        expect_equal(orthologr:::mmseqs_exe_name(),
                     if (.Platform$OS.type == "windows") "mmseqs.bat" else "mmseqs")
})

test_that("mmseqs_cache_dir() lives in the R user cache", {
        with_fake_mmseqs_cache({
                cache <- orthologr:::mmseqs_cache_dir()
                dir.create(cache, recursive = TRUE)
                expect_true(startsWith(normalizePath(cache),
                                       normalizePath(Sys.getenv("R_USER_CACHE_DIR"))))
                expect_equal(basename(cache), "mmseqs")
        })
})

test_that("mmseqs_bin_dir() points to the folder of the executable inside the archive layout", {
        with_fake_mmseqs_cache({
                if (.Platform$OS.type == "windows") {
                        expect_equal(basename(orthologr:::mmseqs_bin_dir()), "mmseqs")
                } else {
                        expect_equal(basename(orthologr:::mmseqs_bin_dir()), "bin")
                        expect_equal(basename(dirname(orthologr:::mmseqs_bin_dir())), "mmseqs")
                }
        })
})

test_that("mmseqs_resolve_path() keeps a user-supplied path", {
        with_fake_mmseqs_cache({
                expect_equal(orthologr:::mmseqs_resolve_path("/my/own/path"), "/my/own/path")
        })
})

test_that("mmseqs_resolve_path() returns NULL when nothing is installed and PATH has no mmseqs", {
        with_fake_mmseqs_cache({
                expect_null(orthologr:::mmseqs_resolve_path(NULL))
        }, empty_path = TRUE)
})

test_that("mmseqs_resolve_path() falls back to the mmseqs_install() copy", {
        with_fake_mmseqs_cache({
                dir <- place_fake_mmseqs()
                expect_equal(orthologr:::mmseqs_resolve_path(NULL), dir)
        }, empty_path = TRUE)
})

test_that("mmseqs_path() errors when MMseqs2 is nowhere to be found", {
        with_fake_mmseqs_cache({
                expect_error(mmseqs_path(), regexp = "mmseqs_install")
        }, empty_path = TRUE)
})

test_that("mmseqs_path() returns the install directory when only the cached copy exists", {
        with_fake_mmseqs_cache({
                dir <- place_fake_mmseqs()
                expect_equal(mmseqs_path(), dir)
        }, empty_path = TRUE)
})

test_that("mmseqs_install() does not download again when MMseqs2 is already installed", {
        with_fake_mmseqs_cache({
                dir <- place_fake_mmseqs()
                expect_message(res <- mmseqs_install(), "already installed")
                expect_equal(res, dir)
        })
})

test_that("mmseqs_install(quiet = TRUE) stays silent when already installed", {
        with_fake_mmseqs_cache({
                place_fake_mmseqs()
                expect_silent(mmseqs_install(quiet = TRUE))
        })
})

test_that("mmseqs_install() reports a failed download", {
        with_fake_mmseqs_cache({
                # an unknown release tag makes the download fail; no network access is required for the error
                expect_error(
                        suppressWarnings(mmseqs_install(version = "this-release-does-not-exist", quiet = TRUE)),
                        regexp = "Could not download MMseqs2"
                )
        })
})

# ---------------------------------------------------------------------------
# Online test: only run when explicitly allowed (downloads ~10-20 MB)
# ---------------------------------------------------------------------------

test_that("mmseqs_install() downloads a working MMseqs2 binary", {
        skip_on_cran()
        skip_if_not(identical(Sys.getenv("ORTHOLOGR_TEST_DOWNLOADS"), "true"),
                    "set ORTHOLOGR_TEST_DOWNLOADS=true to test the real download")
        skip_if_offline("mmseqs.com")
        with_fake_mmseqs_cache({
                dir <- suppressMessages(mmseqs_install(quiet = TRUE))
                expect_true(file.exists(file.path(dir, orthologr:::mmseqs_exe_name())))
                expect_true(is_installed_mmseqs(mmseqs_exec_path = dir))
        }, empty_path = FALSE)
})
