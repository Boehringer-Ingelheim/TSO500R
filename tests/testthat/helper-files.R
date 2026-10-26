local_file_tree <- function(paths, contents = "", env = parent.frame()) {
    root <- tempfile("tso500r-")
    dir.create(root)
    withr::defer(unlink(root, recursive = TRUE), envir = env)
    for (p in paths) {
        dir.create(dirname(file.path(root, p)), recursive = TRUE, showWarnings = FALSE)
        writeLines(contents, file.path(root, p))
    }
    root
}
