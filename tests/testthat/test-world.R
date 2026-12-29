as_f0 <- function(k) list(temporal_positions = k[1, ], f0 = k[2, ], vuv = k[3, ])

expect_f0 <- function(object, m, label) {
  expect_identical(object$temporal_positions, m[1, ], label = paste("times of", label))
  expect_identical(as.numeric(object$vuv), m[3, ], label = paste("voicing of", label))
  expect_parity(object$f0, m[2, ], label = label)
}

for (case in c("addf8", "arctic", "vaiueo2d", "a1", "as11025", "as32000", "as48000", "as96000"))
  test_that(paste("WORLD equals MATLAB:", case), {
    m <- fixture(case)
    x <- m$x
    fs <- m$fs
    f0 <- harvest(x, fs)
    expect_f0(f0, m$harvest, "harvest()")
    expect_f0(harvest(x, fs, 50, 400, 7), m$harvest_opt, "harvest(), other options")
    expect_f0(dio(x, fs), m$dio, "dio()")
    expect_f0(dio(x, fs, 60, 500, 4, channels_in_octave = 4, allowed_range = 0.2), m$dio_opt, "dio(), other options")
    expect_parity(stonemask(x, fs, as_f0(m$dio)), m$stonemask)

    f0 <- as_f0(m$harvest)
    s <- cheaptrick(x, fs, f0)
    expect_parity(s$spectrogram[, m$cols], m$sp)
    expect_parity(colSums(s$spectrogram / max(s$spectrogram)), m$linpower)
    a <- d4c(x, fs, f0)
    expect_parity(a$aperiodicity[, m$cols], m$ap)
    r <- d4c_requiem(x, fs, f0)
    expect_parity(r$band_aperiodicity, m$bap, abs = 1e-10)   # in dB, down to -60

    # Waveforms cross zero, so their error is judged on the scale of their peak
    expect_thin_parity(synthesis(a, s), m, "synthesis", abs = 1e-10 * max(abs(m$synthesis)))
    seeds <- get_seeds_signals(fs)
    expect_parity(seeds$pulse, m$pulse)
    expect_thin_parity(seeds$noise[, 1], m, "noise1")
    expect_thin_parity(synthesis_requiem(r, s, seeds), m, "requiem", abs = 1e-10 * max(abs(m$requiem)))

    if (!is.null(m$sp_opt)) {
      expect_parity(cheaptrick(x, fs, f0, q1 = -0.09, fft_size = 4096)$spectrogram[thin(2049), m$cols], m$sp_opt)
      expect_parity(d4c(x, fs, f0, threshold = 0.5, fft_size = 4096)$aperiodicity[thin(2049), m$cols], m$ap_opt)
    }
  })

test_that("the building blocks equal MATLAB", {
  p <- fixture("_primitives")
  expect_identical(worldr:::rng_cpp(0, 5, 7)$rand, p$rand)
  expect_identical(worldr:::rng_cpp(1, 5, 7)$rand, p$rand1)
  expect_identical(as.numeric(worldr:::rng_cpp(1, 20, 7)$randi), p$randi)
  expect_parity(worldr:::rng_cpp(1, 50000, 7)$randn[seq(1, 50000, 5)], p$randn, rel = 1e-13, abs = 0)
  x <- cumsum(fixture("as96000")$x)
  for (r in c(2, 3, 4, 5, 6, 11, 12, 24))
    expect_thin_parity(worldr:::decimate_cpp(x, r), p, paste0("decimate", r), abs = 1e-10 * max(abs(x)))
})

test_that("envelope_power() sums the envelope of cheaptrick()", {
  m <- fixture("addf8")
  for (x in list(m$x, numeric(8000), c(numeric(4000), m$x))) {
    f0 <- harvest(x, 8000)
    s <- cheaptrick(x, 8000, f0)$spectrogram
    expect_equal(envelope_power(x, 8000, f0), colSums(s) / max(s), tolerance = 1e-13)
    s <- cheaptrick(x, 8000, f0, q1 = -0.09, fft_size = 1024)$spectrogram
    expect_equal(envelope_power(x, 8000, f0, q1 = -0.09, fft_size = 1024), colSums(s) / max(s), tolerance = 1e-13)
  }
})

test_that("silent, short and invalid input is handled", {
  f0 <- harvest(numeric(8000), 8000)
  expect_true(all(f0$f0 == 0))
  expect_true(all(dio(numeric(8000), 8000)$f0 == 0))
  expect_true(all(is.finite(cheaptrick(numeric(8000), 8000, f0)$spectrogram)))
  expect_true(all(is.finite(harvest(sin(1:400 / 9), 8000)$f0)))
  expect_error(harvest(c(1, NA), 8000), "finite")
  expect_error(harvest(matrix(0, 10, 2), 8000), "one channel")
  expect_error(harvest(1:10 / 10, 8000, f0_floor = 100, f0_ceil = 90), "f0_ceil")
  expect_error(cheaptrick(1:10 / 10, 8000, list(f0 = 1)), "source")
})

test_that("invalid arguments give clear errors", {
  x <- sin(1:4000 / 9)
  f0 <- harvest(x, 8000)
  expect_error(harvest(x, 0), "`fs`")
  expect_error(harvest(x, 8000, frame_period = 0), "`frame_period`")
  for (f in list(stonemask, cheaptrick, envelope_power, d4c, d4c_requiem))
    expect_error(f(x, 8000, c(100, 120)), "`source` must be a list")
  expect_error(cheaptrick(x, 8000, replace(f0, "temporal_positions", list(rev(f0$temporal_positions)))), "increase")
  expect_error(cheaptrick(x, 8000, f0, fft_size = 1001), "`fft_size`")
  s <- cheaptrick(x, 8000, f0)
  a <- d4c(x, 8000, f0)
  expect_error(synthesis(replace(a, "aperiodicity", list(a$aperiodicity[-1, ])), s), "rows and")
  expect_error(synthesis(a, c(1, 2)), "`spectrum` must be a list")
  expect_error(synthesis_requiem(d4c_requiem(x, 8000, f0), c(1, 2)), "`spectrum` must be a list")
  expect_error(synthesis_requiem(d4c_requiem(x, 8000, f0), s, get_seeds_signals(16000)), "`seeds`")
  expect_error(get_seeds_signals(8000, fft_size = -1), "`fft_size`")
  expect_error(get_seeds_signals(8000, number_of_samples = -1), "`number_of_samples`")
})

test_that("R's random numbers are left alone", {
  set.seed(1); a <- runif(1)
  set.seed(1); x <- sin(1:4000 / 9); f0 <- harvest(x, 8000); synthesis(d4c(x, 8000, f0), cheaptrick(x, 8000, f0))
  expect_identical(runif(1), a)
})
