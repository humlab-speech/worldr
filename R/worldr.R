#' worldr: the WORLD vocoder with MATLAB-equivalent output
#'
#' Splits speech into F0, spectral envelope and aperiodicity, lets you change
#' them, and turns them back into sound. The results equal those of the MATLAB
#' version (0.2.3) of WORLD \insertCite{Morise2016}{worldr}.
#'
#' The usual order is:
#' \enumerate{
#'   \item F0 with [harvest()], or with [dio()] and [stonemask()] when speed or
#'     power matters most.
#'   \item The spectral envelope with [cheaptrick()], or only the intensity with
#'     [envelope_power()].
#'   \item The aperiodicity with [d4c()].
#'   \item A new waveform with [synthesis()].
#' }
#' See `vignette("worldr")` for a worked example.
#'
#' @references \insertAllCited{}
#' @useDynLib worldr, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Rdpack reprompt
#' @keywords internal
"_PACKAGE"

check_signal <- function(x, fs) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < 2L || !is.finite(min(x)) || !is.finite(max(x)))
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
#' Estimates the F0 contour of a speech signal. This is the F0 method to start
#' with: it was designed to leave few voiced frames undetected. Pass the result
#' on to [cheaptrick()] and [d4c()].
#'
#' Frames without voicing have `f0` 0, so leave them out before you compute
#' statistics, as in the example. Narrow `f0_floor` and `f0_ceil` to the range of
#' the speaker if you see octave errors.
#'
#' A larger `frame_period` does not save time, because the estimation always uses
#' 1 ms frames internally and `frame_period` selects which of them are returned.
#' Harvest takes about 1.3 s per minute of speech on an Apple M1 Pro, more than
#' all other analysis steps for speech at 16 kHz. [dio()] is the low-power
#' alternative.
#'
#' @section Method:
#' Band-pass filters collect F0 candidates, which are refined and scored by
#' instantaneous frequency and connected to a contour
#' \insertCite{Morise2017}{worldr}.
#'
#' @param x Numeric vector with the samples of one channel.
#' @param fs Sampling frequency in Hz.
#' @param f0_floor,f0_ceil Lowest and highest F0 to look for, in Hz.
#' @param frame_period Time between frames, in ms.
#'
#' @returns A list with three vectors of equal length: `temporal_positions`
#'   (frame times in seconds), `f0` (Hz, 0 in unvoiced frames) and `vuv`
#'   (1 in voiced and 0 in unvoiced frames).
#' @seealso [dio()] for a much faster and less robust method.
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

#' Fast F0 estimation with DIO
#'
#' Estimates the F0 contour of a speech signal at a small fraction of the cost of
#' [harvest()]. Choose it for large collections, slow machines or battery power,
#' when the recordings are clean enough for a less robust method. Refine the
#' result with [stonemask()], as in the example.
#'
#' For one minute of speech at 16 kHz on an Apple M1 Pro, `dio()` takes about
#' 0.04 s and [stonemask()] 0.05 s, against 1.3 s for [harvest()].
#'
#' Frames without voicing have `f0` 0. Very short signals give an error, because
#' voiced stretches near the ends cannot be judged.
#'
#' @section Method:
#' The signal is low-pass filtered at several cut-off frequencies, and the F0 is
#' the one whose zero crossings, peaks and dips agree best
#' \insertCite{Morise2009}{worldr}.
#'
#' @inheritParams harvest
#' @param channels_in_octave Number of low-pass filters per octave. More filters
#'   give more candidates and take longer.
#' @param target_fs Sampling frequency (Hz) the signal is decimated to.
#' @param allowed_range Largest relative F0 change allowed between frames; 0.1
#'   is 10%.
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
#' Makes the F0 estimates from [dio()] more precise. Replace the `f0` of the
#' [dio()] result with the value of this function, as in the example. Results of
#' [harvest()] are refined already.
#'
#' Unvoiced frames stay 0. An estimate that would change by more than 20% is left
#' as it is.
#'
#' @section Method:
#' F0 is recomputed from the instantaneous frequency of the first harmonics
#' \insertCite{Morise2016}{worldr}.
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
#' Estimates the spectral envelope of each frame: the spectrum without the
#' harmonics of the voice. Use it to look at the resonances of the vocal tract, or
#' pass it to [synthesis()] to rebuild the signal.
#'
#' Row `k` of the spectrogram is the frequency `(k - 1) * fs / fft_size`, so with
#' `n` rows the frequencies are `seq(0, fs / 2, length.out = n)`. Values are
#' power; take `10 * log10()` for dB. The matrix takes about 100 MB per minute at
#' 16 kHz and 200 MB at 48 kHz. If all you need is the intensity of each frame,
#' [envelope_power()] avoids it.
#'
#' @section Method:
#' The power spectrum of an F0-adaptive window is smoothed and then corrected by
#' liftering \insertCite{Morise2015,Morise2015b}{worldr}. Unvoiced frames, and
#' frames with an F0 below `3 * fs / (fft_size - 3)`, are analysed as if F0 were
#' 500 Hz. As in the original, noise of the order of the machine precision is
#' added; it is the same in each call and leaves R's random numbers alone.
#'
#' @inheritParams harvest
#' @param source F0 information: the list returned by [harvest()] or [dio()].
#' @param q1 Spectral recovery parameter. Keep the default unless you want to
#'   reproduce an analysis with another value.
#' @param fft_size FFT length, an even number. `NULL` gives the smallest power of
#'   two that can handle an F0 of 71 Hz. Choose a larger one for lower voices.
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
#' Estimates how noisy the voice is in each frame and at each frequency, from 0
#' for a purely periodic to 1 for a purely noisy voice. [synthesis()] needs it to mix
#' pulses and noise. `d4c_requiem()` gives the same estimates per frequency band,
#' for [synthesis_requiem()].
#'
#' Both functions return `source` with one matrix added, so the result holds
#' everything that the synthesis needs besides the envelope. Frames that are
#' unvoiced in `source` are fully aperiodic. So are frames with too little of their
#' power below 4 kHz, which `threshold` controls.
#'
#' The sampling frequency must be at least 7900 Hz.
#'
#' @section Method:
#' D4C \insertCite{Morise2016b}{worldr}, with the voicing test called "D4C Love
#' Train" in WORLD.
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
#' Turns F0, aperiodicity and spectral envelope back into sound. Change them first
#' to change the voice: multiply `source$f0` to move the pitch, as in the example.
#'
#' The samples can go beyond -1 and 1 after a change, so scale them before you write a
#' sound file. The same input always gives the same output, and R's random number
#' state is untouched.
#'
#' @section Method:
#' Each vocal cord vibration adds a minimum-phase periodic response and a noise
#' response \insertCite{Morise2016}{worldr}. The noise is the sequence that MATLAB
#' draws, by the method of \insertCite{Marsaglia2000;textual}{worldr}.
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
#' source <- d4c(x, fs, f0)
#' spectrum <- cheaptrick(x, fs, f0)
#' y <- synthesis(source, spectrum)
#' # raise the pitch by a fifth
#' source$f0 <- source$f0 * 1.5
#' higher <- synthesis(source, spectrum)
#' median(harvest(higher, fs)$f0)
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
#' An alternative to [synthesis()] that takes the aperiodicity per band from
#' [d4c_requiem()]. It took less than half the time of [synthesis()] in our
#' measurements.
#'
#' `synthesis_requiem()` makes the pulses and noise it needs. To synthesise many
#' signals with the same sampling frequency, make them once with
#' `get_seeds_signals()` and pass them as `seeds`.
#'
#' @section Method:
#' An excitation signal is built from band-wise pulses and velvet noise, and
#' filtered with the envelope by overlap-add. Each call reads the noise from its
#' start; the MATLAB code continues where the previous call in the session ended.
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
