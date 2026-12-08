cvo_pattern <- "*CombinedVariantOutput\\.tsv$"

tree_paths <- c(
    "top_CombinedVariantOutput.tsv",
    "runA/s1/s1_CombinedVariantOutput.tsv",
    "runB/s2/s2_CombinedVariantOutput.tsv",
    "runB/s2/s2_MetricsOutput.tsv",
    "notes.txt"
)

test_that("list_tso500_files respects recursive", {
    root <- local_file_tree(tree_paths)

    flat <- list_tso500_files(root, cvo_pattern, recursive = FALSE)
    expect_equal(basename(flat), "top_CombinedVariantOutput.tsv")

    nested <- list_tso500_files(root, cvo_pattern, recursive = TRUE)
    expect_setequal(
        basename(nested),
        c("top_CombinedVariantOutput.tsv", "s1_CombinedVariantOutput.tsv", "s2_CombinedVariantOutput.tsv")
    )
    expect_true(all(file.exists(nested)))
})

test_that("pattern filters on the relative path", {
    root <- local_file_tree(tree_paths)

    files <- list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = "^runA/")
    expect_equal(files, file.path(root, "runA/s1/s1_CombinedVariantOutput.tsv"))

    files <- list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = glob2rx("runB/*"))
    expect_equal(files, file.path(root, "runB/s2/s2_CombinedVariantOutput.tsv"))
})

test_that("pattern cannot widen the built-in pattern", {
    root <- local_file_tree(tree_paths)

    files <- list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = "\\.tsv$")
    expect_false(any(grepl("MetricsOutput", files)))
    expect_length(files, 3)
})

test_that("no matching files returns an empty vector", {
    root <- local_file_tree(tree_paths)

    expect_length(list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = "^runC/"), 0)
})

test_that("invalid recursive and pattern arguments are rejected", {
    root <- local_file_tree(tree_paths)

    expect_error(list_tso500_files(root, cvo_pattern, recursive = NA), "`recursive`")
    expect_error(list_tso500_files(root, cvo_pattern, recursive = "yes"), "`recursive`")
    expect_error(list_tso500_files(root, cvo_pattern, recursive = c(TRUE, FALSE)), "`recursive`")
    expect_error(list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = c("a", "b")), "`pattern`")
    expect_error(list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = NA_character_), "`pattern`")
    expect_error(list_tso500_files(root, cvo_pattern, recursive = TRUE, pattern = 1), "`pattern`")
})

test_that("name_tso500_files uses file names when unique", {
    root <- local_file_tree(c("runA/a_MetricsOutput.tsv", "runB/b_MetricsOutput.tsv"))
    files <- list_tso500_files(root, "MetricsOutput\\.tsv$", recursive = TRUE)

    expect_equal(name_tso500_files(files, root, "\\.tsv$"), c("a_MetricsOutput", "b_MetricsOutput"))
})

test_that("name_tso500_files falls back to relative paths for duplicate file names", {
    root <- local_file_tree(c("runA/MetricsOutput.tsv", "runB/MetricsOutput.tsv"))
    files <- list_tso500_files(root, "MetricsOutput\\.tsv$", recursive = TRUE)

    expect_equal(name_tso500_files(files, root, "\\.tsv$"), c("runA/MetricsOutput", "runB/MetricsOutput"))
    expect_equal(
        name_tso500_files(c("dir/runA/MetricsOutput.tsv", "dir//runB/MetricsOutput.tsv"), "dir", "\\.tsv$"),
        c("runA/MetricsOutput", "runB/MetricsOutput")
    )
})
