test_that("substitutionrate() Li returns numeric columns matching seqinr", {
  aln_file <- system.file("seqs/pal2nal.aln", package = "orthologr")
  res <- substitutionrate(
    file = aln_file,
    est.method = "Li",
    format = "fasta",
    quiet = TRUE
  )
  aln <- seqinr::read.alignment(file = aln_file, format = "fasta")
  ref <- seqinr::kaks(aln)

  expect_true(is.numeric(res[["dN"]]))
  expect_true(is.numeric(res[["dS"]]))
  expect_true(is.numeric(res[["dNdS"]]))
  expect_equal(res[["dN"]], as.numeric(ref$ka), tolerance = 1e-12)
  expect_equal(res[["dS"]], as.numeric(ref$ks), tolerance = 1e-12)
  expect_equal(
    res[["dNdS"]],
    as.numeric(ref$ka) / as.numeric(ref$ks),
    tolerance = 1e-12
  )
})

test_that("substitutionrate() Li keeps small scientific-notation dN values", {
  codons1 <- rep(c("GCT", "TTT", "CAA", "AAG", "GAG", "GTC", "CCT"), 558)
  codons2 <- codons1
  codons2[1] <- "GGT"
  codons2[2:31] <- ifelse(codons2[2:31] == "GCT", "GCC", codons2[2:31])
  tf <- tempfile(fileext = ".fasta")
  on.exit(unlink(tf), add = TRUE)
  writeLines(
    c(
      ">seq1",
      paste0("ATG", paste(codons1, collapse = "")),
      ">seq2",
      paste0("ATG", paste(codons2, collapse = ""))
    ),
    tf
  )

  ref <- seqinr::kaks(seqinr::read.alignment(tf, format = "fasta"))
  expect_gt(as.numeric(ref$ka), 9.9e-5)
  expect_lt(as.numeric(ref$ka), 1.0e-4)

  res <- substitutionrate(
    file = tf,
    est.method = "Li",
    format = "fasta",
    quiet = TRUE
  )
  expect_true(is.numeric(res[["dN"]]))
  expect_equal(res[["dN"]], as.numeric(ref$ka), tolerance = 1e-12)
  expect_equal(
    res[["dNdS"]],
    as.numeric(ref$ka) / as.numeric(ref$ks),
    tolerance = 1e-12
  )
})

test_that("substitutionrate() Li sets saturated rates to numeric NA", {
  tf <- tempfile(fileext = ".fasta")
  on.exit(unlink(tf), add = TRUE)
  writeLines(
    c(
      ">seq1",
      "ATGGCTGCCGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCT",
      ">seq2",
      "ATGTTCTTCTTCTTCTTCTTCTTCTTCTTCTTCTTCTTCTTCTTC"
    ),
    tf
  )
  res <- substitutionrate(
    file = tf,
    est.method = "Li",
    format = "fasta",
    quiet = TRUE
  )
  expect_true(is.numeric(res[["dN"]]))
  expect_true(is.numeric(res[["dS"]]))
  expect_true(is.numeric(res[["dNdS"]]))
  expect_true(is.na(res[["dN"]]))
  expect_true(is.na(res[["dS"]]))
  expect_true(is.na(res[["dNdS"]]))
})

test_that("substitutionrate() Li works in filter_dNdS and divergence_map", {
  aln_file <- system.file("seqs/pal2nal.aln", package = "orthologr")
  res <- substitutionrate(
    file = aln_file,
    est.method = "Li",
    format = "fasta",
    quiet = TRUE
  )
  tbl <- data.table::rbindlist(lapply(seq_len(5), function(i) {
    row <- data.table::copy(res)
    row[, query_id := paste0("g", i)]
    row[, dNdS := c(0.1, 0.5, 1.0, 1.5, 15.0)[i]]
    row
  }))

  filtered <- suppressMessages(filter_dNdS(tbl, dnds.threshold = 2))
  expect_equal(nrow(filtered), 4L)
  expect_false("g5" %in% filtered[["query_id"]])

  div_map <- divergence_map(tbl, n_quantile = 5)
  expect_equal(nrow(div_map), 5L)
  expect_true(is.numeric(div_map[["divergence_strata"]]))
})
