fixture <- function(...) {
  system.file("extdata", "FP_combined_STY", ..., package = "prolfquappPTMreaders")
}

site_folder <- function(site_tables) {
  dir <- tempfile("combined_site_")
  dir.create(dir)
  file.copy(fixture("database.fasta"), dir)
  for (name in site_tables) {
    file.copy(fixture("combined_site_STY_79.9663.tsv"), file.path(dir, name))
  }
  dir
}

test_that("the combined site reader finds a non-phospho site table", {
  dir <- site_folder("combined_site_K_100.0160.tsv")
  on.exit(unlink(dir, recursive = TRUE))

  files <- get_FP_combined_STY_files(dir)

  expect_equal(basename(files$data), "combined_site_K_100.0160.tsv")
})

test_that("the combined site reader refuses a folder with several site tables", {
  dir <- site_folder(c("combined_site_STY_79.9663.tsv", "combined_site_M_15.9949.tsv"))
  on.exit(unlink(dir, recursive = TRUE))

  expect_error(get_FP_combined_STY_files(dir), "combined_site_M_15.9949.tsv")
})
