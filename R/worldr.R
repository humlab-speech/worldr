#' worldr: the WORLD vocoder with MATLAB-equivalent output
#'
#' A C++ port of the MATLAB version (0.2.3) of WORLD
#' \insertCite{Morise2016}{worldr}, a system that splits speech into F0,
#' spectral envelope and aperiodicity, and resynthesises it from them.
#'
#' The usual order is [harvest()] (or [dio()] and [stonemask()]), then
#' [cheaptrick()] and [d4c()], and finally [synthesis()].
#'
#' @references \insertAllCited{}
#' @useDynLib worldr, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Rdpack reprompt
#' @keywords internal
"_PACKAGE"

check_signal <- function(x, fs) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < 2L || !all(is.finite(x)))
    stop("`x` must be a numeric vector of finite samples (one channel).", call. = FALSE)
  if (!is.numeric(fs) || length(fs) != 1L || !is.finite(fs) || fs <= 0)
    stop("`fs` must be a single positive number.", call. = FALSE)
}

check_number <- function(..., min = 0) {
  a <- list(...)
  for (n in names(a))
    if (!is.numeric(a[[n]]) || length(a[[n]]) != 1L || !is.finite(a[[n]]) || a[[n]] <= min)
      stop("`", n, "` must be a single number above ", min, ".", call. = FALSE)
}

check_f0 <- function(source, vuv = FALSE) {
  n <- if (is.list(source)) length(source$temporal_positions) else 0L
  if (n < 2L || length(source$f0) != n || anyNA(source$f0) ||
      !length(source$vuv) %in% c(n, if (!vuv) 0L))
    stop("`source` must be a list like the one returned by harvest(), with ",
         "`temporal_positions`, `f0` and `vuv` of equal length.", call. = FALSE)
  if (is.unsorted(source$temporal_positions, strictly = TRUE))
    stop("`source$temporal_positions` must increase.", call. = FALSE)
}

check_spectrum <- function(spectrum) {
  if (!is.list(spectrum))
    stop("`spectrum` must be a list like the one returned by cheaptrick().", call. = FALSE)
}

check_fft_size <- function(fft_size, fs) {
  if (is.null(fft_size)) return(fft_size_cpp(fs))
  if (!is.numeric(fft_size) || length(fft_size) != 1L || !is.finite(fft_size) ||
      fft_size < 8 || fft_size %% 2 != 0)
    stop("`fft_size` must be a single even number of at least 8.", call. = FALSE)
  as.integer(fft_size)
}

check_matrix <- function(m, name, rows = NULL, cols) {
  if (!is.matrix(m) || !is.numeric(m) || ncol(m) != cols || (!is.null(rows) && nrow(m) != rows))
    stop("`", name, "` must be a numeric matrix with ", if (!is.null(rows)) paste(rows, "rows and "),
         cols, " columns.", call. = FALSE)
}

#' F0 estimation with Harvest
#'
#' Estimates the F0 contour of a speech signal with Harvest
#' \insertCite{Morise2017}{worldr}. Harvest filters the signal with many
#' band-pass filters to collect F0 candidates, refines and scores the
#' candidates by instantaneous frequency, and connects them to a contour. It
#' was designed to leave few voiced frames undetected, and is the most
#' time-consuming analysis step in WORLD.
#'
#' The estimation always uses 1 ms frames internally; `frame_period` only
#' selects which of them are returned.
#'
#' @param x Numeric vector with the samples of one channel.
#' @param fs Sampling frequency in Hz.
#' @param f0_floor,f0_ceil Lowest and highest F0 to look for, in Hz.
#' @param frame_period Time between frames, in ms.
#'
#' @returns A list with three vectors of equal length: `temporal_positions`
#'   (frame times in seconds), `f0` (Hz, 0 in unvoiced frames) and `vuv`
#'   (1 in voiced and 0 in unvoiced frames).
#' @seealso [dio()] for a faster and less robust method.
#' @references \insertAllCited{}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.5, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' f0 <- harvest(x, fs)
#' median(f0$f0[f0$vuv == 1])
#' @export
harvest <- function(x, fs, f0_floor = 71, f0_ceil = 800, frame_period = 5) {
  check_signal(x, fs)
  check_number(f0_floor = f0_floor, frame_period = frame_period)
  check_number(f0_ceil = f0_ceil, min = f0_floor)
  harvest_cpp(x, fs, f0_floor, f0_ceil, frame_period)
}

#' F0 estimation with DIO
#'
#' Estimates the F0 contour of a speech signal with DIO
#' \insertCite{Morise2009}{worldr}, which low-pass filters the signal at
#' several cut-off frequencies and picks the F0 whose zero crossings, peaks
#' and dips agree best. Refine the result with [stonemask()].
#'
#' @inheritParams harvest
#' @param channels_in_octave Number of low-pass filters per octave.
#' @param target_fs Sampling frequency (Hz) the signal is decimated to.
#' @param allowed_range Largest relative F0 change allowed between frames.
#'
#' @returns A list like the one from [harvest()].
#' @references \insertAllCited{}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.5, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' f0 <- dio(x, fs)
#' f0$f0 <- stonemask(x, fs, f0)
#' median(f0$f0[f0$vuv == 1])
#' @export
dio <- function(x, fs, f0_floor = 71, f0_ceil = 800, frame_period = 5,
                channels_in_octave = 2, target_fs = 4000, allowed_range = 0.1) {
  check_signal(x, fs)
  check_number(f0_floor = f0_floor, frame_period = frame_period, target_fs = target_fs,
               channels_in_octave = channels_in_octave, allowed_range = allowed_range)
  check_number(f0_ceil = f0_ceil, min = f0_floor)
  dio_cpp(x, fs, f0_floor, f0_ceil, frame_period, channels_in_octave, target_fs, allowed_range)
}

#' F0 refinement with StoneMask
#'
#' Refines F0 estimates by the instantaneous frequency of the first harmonics,
#' as described in the overview of WORLD \insertCite{Morise2016}{worldr}. An
#' estimate that would change by more than 20% is left as it is.
#'
#' @inheritParams harvest
#' @param source A list with `temporal_positions` and `f0`, such as the one
#'   from [dio()].
#'
#' @returns A numeric vector with the refined F0 of each frame, in Hz.
#' @references \insertAllCited{}
#' @inherit dio examples
#' @export
stonemask <- function(x, fs, source) {
  check_signal(x, fs)
  check_f0(source)
  stonemask_cpp(x, fs, source$temporal_positions, source$f0)
}

#' Spectral envelope estimation with CheapTrick
#'
#' Estimates the spectral envelope at each frame with CheapTrick
#' \insertCite{Morise2015}{worldr}: F0-adaptive windowing, smoothing of the
#' power spectrum, and spectral recovery by liftering
#' \insertCite{Morise2015b}{worldr}. Unvoiced frames, and frames with an F0
#' below `3 * fs / (fft_size - 3)`, are analysed as if F0 were 500 Hz.
#'
#' As in the original, noise of the order of the machine precision is added
#' before the logarithm is taken. It is what MATLAB draws at the start of a
#' session, so results are reproducible, and R's random number state is untouched.
#'
#' @inheritParams harvest
#' @param source F0 information: the list returned by [harvest()] or [dio()].
#' @param q1 Spectral recovery parameter.
#' @param fft_size FFT length. `NULL` gives the smallest power of two that can
#'   handle an F0 of 71 Hz.
#'
#' @returns A list with `temporal_positions`, `spectrogram` (power, one row for
#'   each of the `fft_size / 2 + 1` frequencies from 0 to `fs / 2`, one column
#'   per frame) and `fs`.
#' @references \insertAllCited{}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.3, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' sp <- cheaptrick(x, fs, harvest(x, fs))
#' dim(sp$spectrogram)
#' @export
cheaptrick <- function(x, fs, source, q1 = -0.15, fft_size = NULL) {
  check_signal(x, fs)
  check_f0(source)
  check_number(q1 = q1, min = -Inf)
  s <- cheaptrick_cpp(x, fs, source$temporal_positions, source$f0, as.numeric(source$vuv),
                      check_fft_size(fft_size, fs), q1)
  list(temporal_positions = source$temporal_positions, spectrogram = s, fs = fs)
}

#' Intensity contour from the spectral envelope
#'
#' Gives the power of each frame, summed over all frequencies of the
#' [cheaptrick()] envelope and divided by the largest value that the envelope
#' has anywhere in the recording. Use it when you need only the intensity: the
#' envelope of each frame is discarded at once, so long recordings need little
#' memory.
#'
#' @inheritParams cheaptrick
#'
#' @returns A numeric vector with one value for each frame of `source`. It
#'   equals `colSums(s) / max(s)`, where `s` is the `spectrogram` from
#'   [cheaptrick()] with the same arguments. Take `10 * log10()` of it for dB.
#' @seealso [cheaptrick()] for the envelope itself.
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.3, by = 1 / fs)
#' x <- t * rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' f0 <- harvest(x, fs)
#' p <- envelope_power(x, fs, f0)
#' plot(f0$temporal_positions, 10 * log10(p), type = "l", xlab = "Time (s)", ylab = "Power (dB)")
#' @export
envelope_power <- function(x, fs, source, q1 = -0.15, fft_size = NULL) {
  check_signal(x, fs)
  check_f0(source)
  check_number(q1 = q1, min = -Inf)
  envelope_power_cpp(x, fs, source$temporal_positions, source$f0, as.numeric(source$vuv),
                     check_fft_size(fft_size, fs), q1)
}

#' Aperiodicity estimation with D4C
#'
#' `d4c()` estimates the aperiodicity of each frame with D4C
#' \insertCite{Morise2016b}{worldr}, for use with [synthesis()].
#' `d4c_requiem()` returns the same estimates per frequency band, for use with
#' [synthesis_requiem()].
#'
#' Frames are first classified by the share of their power below 4 kHz
#' ("D4C Love Train"). Frames that fail this test, and frames that are unvoiced
#' in `source`, are fully aperiodic.
#'
#' @inheritParams cheaptrick
#' @param threshold Lowest share of power below 4 kHz in a voiced frame, from
#'   0 to 1. With 0, all frames with an F0 are treated as voiced.
#' @param fft_size FFT length, which must be the one used in [cheaptrick()].
#'
#' @returns `source`, with one added matrix that has one column per frame:
#'   \describe{
#'     \item{`d4c()`}{`aperiodicity`, amplitude ratios from 0 to 1 at the
#'       frequencies of the spectrogram.}
#'     \item{`d4c_requiem()`}{`band_aperiodicity`, in dB, at 0 Hz, each
#'       multiple of 3 kHz, and `fs / 2`.}
#'   }
#' @references \insertAllCited{}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.3, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' f0 <- harvest(x, fs)
#' range(d4c(x, fs, f0)$aperiodicity)
#' d4c_requiem(x, fs, f0)$band_aperiodicity[, 30]
#' @export
d4c <- function(x, fs, source, threshold = 0.85, fft_size = NULL) {
  check_d4c(x, fs, source, threshold)
  source$aperiodicity <- d4c_cpp(x, fs, source$temporal_positions, source$f0, as.numeric(source$vuv),
                                 threshold, check_fft_size(fft_size, fs))$aperiodicity
  source
}

#' @rdname d4c
#' @export
d4c_requiem <- function(x, fs, source, threshold = 0.85) {
  check_d4c(x, fs, source, threshold)
  source$band_aperiodicity <- d4c_cpp(x, fs, source$temporal_positions, source$f0, as.numeric(source$vuv),
                                      threshold, 0L)$band_aperiodicity
  source
}

check_d4c <- function(x, fs, source, threshold) {
  check_signal(x, fs)
  check_f0(source)
  check_number(threshold = threshold, min = -1)
}

#' Waveform synthesis
#'
#' Synthesises speech from F0, aperiodicity and spectral envelope
#' \insertCite{Morise2016}{worldr}. Each vocal cord vibration contributes a
#' minimum-phase periodic response and a noise response.
#'
#' The noise is the sequence that MATLAB draws, from a generator with a fixed seed
#' and the ziggurat method of \insertCite{Marsaglia2000;textual}{worldr}. The same
#' input always gives the same output, and R's random number state is untouched.
#'
#' @param source The list returned by [d4c()].
#' @param spectrum The list returned by [cheaptrick()].
#'
#' @returns A numeric vector with the synthesised samples, at the sampling
#'   frequency `spectrum$fs`.
#' @references \insertAllCited{}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.3, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' f0 <- harvest(x, fs)
#' y <- synthesis(d4c(x, fs, f0), cheaptrick(x, fs, f0))
#' # raise the pitch by a fifth
#' src <- d4c(x, fs, f0)
#' src$f0 <- src$f0 * 1.5
#' y <- synthesis(src, cheaptrick(x, fs, f0))
#' @export
synthesis <- function(source, spectrum) {
  check_f0(source, vuv = TRUE)
  check_spectrum(spectrum)
  n <- length(source$f0)
  check_matrix(spectrum$spectrogram, "spectrum$spectrogram", cols = n)
  check_matrix(source$aperiodicity, "source$aperiodicity", nrow(spectrum$spectrogram), n)
  check_number(`spectrum$fs` = spectrum$fs)
  synthesis_cpp(source$temporal_positions, source$f0, source$vuv, spectrum$fs,
                spectrum$spectrogram, source$aperiodicity)
}

#' Waveform synthesis with the Requiem generator
#'
#' `synthesis_requiem()` builds an excitation signal from band-wise pulses and
#' velvet noise, and filters it with the spectral envelope by overlap-add.
#' `get_seeds_signals()` makes the pulses and the noise.
#'
#' The noise is the sequence that the MATLAB code generates. Each call to
#' `synthesis_requiem()` reads it from the start; the MATLAB code continues
#' where the previous call in the session ended.
#'
#' @param source The list returned by [d4c_requiem()].
#' @param spectrum The list returned by [cheaptrick()].
#' @param seeds The list returned by `get_seeds_signals()`.
#' @param fs Sampling frequency in Hz.
#' @param fft_size Length of the pulses; `NULL` for the original default.
#' @param number_of_samples Length of the noise; `NULL` for the original
#'   default.
#'
#' @returns `synthesis_requiem()` returns a numeric vector with the synthesised
#'   samples. `get_seeds_signals()` returns a list of two matrices, `pulse` and
#'   `noise`, with one column per frequency band.
#' @references \insertRef{Morise2016}{worldr}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.3, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' f0 <- harvest(x, fs)
#' y <- synthesis_requiem(d4c_requiem(x, fs, f0), cheaptrick(x, fs, f0))
#' @export
synthesis_requiem <- function(source, spectrum, seeds = get_seeds_signals(spectrum$fs)) {
  check_f0(source, vuv = TRUE)
  check_spectrum(spectrum)
  n <- length(source$f0)
  check_matrix(spectrum$spectrogram, "spectrum$spectrogram", cols = n)
  check_number(`spectrum$fs` = spectrum$fs)
  bands <- NROW(source$band_aperiodicity)
  check_matrix(source$band_aperiodicity, "source$band_aperiodicity", cols = n)
  if (!is.matrix(seeds$pulse) || !is.matrix(seeds$noise) || ncol(seeds$pulse) != bands || ncol(seeds$noise) != bands)
    stop("`seeds` must come from get_seeds_signals() with the sampling frequency of `spectrum`.", call. = FALSE)
  synthesis_requiem_cpp(source$temporal_positions, source$f0, source$vuv, spectrum$fs, spectrum$spectrogram,
                        source$band_aperiodicity, seeds$pulse, seeds$noise)
}

#' @rdname synthesis_requiem
#' @export
get_seeds_signals <- function(fs, fft_size = NULL, number_of_samples = NULL) {
  check_number(fs = fs)
  if (!is.null(fft_size)) check_number(fft_size = fft_size)
  if (!is.null(number_of_samples)) check_number(number_of_samples = number_of_samples)
  seeds_cpp(fs, if (is.null(fft_size)) 0L else fft_size, if (is.null(number_of_samples)) 0L else number_of_samples)
}
