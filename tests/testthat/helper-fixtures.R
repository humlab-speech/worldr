fixture <- function(name) readRDS(test_path("fixtures", paste0(name, ".rds")))

# Equal to the MATLAB result within `rel` of its value, or within `abs`
expect_parity <- function(object, expected, rel = 1e-10, abs = 1e-12, label = deparse(substitute(object))) {
  o <- as.vector(object)
  e <- as.vector(expected)
  if (!length(e)) return(expect_length(o, 0))
  expect_identical(length(o), length(e), label = paste("length of", label))
  special <- !is.finite(e)
  expect_identical(o[special] + 0, e[special] + 0, label = paste("non-finite values of", label))
  if (all(special)) return(invisible(object))
  worst <- max(0, (base::abs(o - e) - pmax(abs, rel * base::abs(e)))[!special])
  expect(worst <= 0, sprintf("%s differs from MATLAB by up to %g (limit: relative %g, absolute %g).",
                             label, max(base::abs(o - e)[!special]), rel, abs))
  invisible(object)
}

# The fixtures hold every 7th value of long results and the last one, with the full length in `<name>_n`
thin <- function(n) unique(c(seq(1, n, 7), n))
expect_thin_parity <- function(object, m, name, ...) {
  expect_identical(as.numeric(length(object)), m[[paste0(name, "_n")]], label = paste("length of", name))
  expect_parity(object[thin(length(object))], m[[name]], ..., label = name)
}
