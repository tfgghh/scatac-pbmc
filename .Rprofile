# Enable UTF-8 paths during interactive and scripted Windows sessions.
if (.Platform$OS.type == "windows") {
  invisible(try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE))
}
if (dir.exists(".r-library")) .libPaths(c(normalizePath(".r-library"), .libPaths()))
