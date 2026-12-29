# Turn the raw doubles written by fixtures.m into one .rds per case.
a <- commandArgs(TRUE)
read_dir <- function(d) {
  f <- list.files(d, pattern = "[.]bin$")
  re <- "^(.*)_([0-9]+)x([0-9]+)[.]bin$"
  out <- lapply(f, function(n) {
    dm <- as.integer(c(sub(re, "\\2", n), sub(re, "\\3", n)))
    v <- readBin(file.path(d, n), "double", prod(dm), endian = "little")
    if (any(dm == 1L)) v else matrix(v, dm[1])
  })
  names(out) <- sub(re, "\\1", f)
  out
}
dir.create(a[2], showWarnings = FALSE, recursive = TRUE)
for (case in list.dirs(a[1], recursive = FALSE))
  saveRDS(read_dir(case), file.path(a[2], paste0(basename(case), ".rds")), compress = "xz")
top <- read_dir(a[1])
if (length(top)) saveRDS(top, file.path(a[2], "_primitives.rds"), compress = "xz")
print(file.size(list.files(a[2], full.names = TRUE)))
