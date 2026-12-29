# Spectral envelope estimation with CheapTrick

Estimates the spectral envelope of each frame: the spectrum without the
harmonics of the voice. Use it to look at the resonances of the vocal
tract, or pass it to
[`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md)
to rebuild the signal.

## Usage

``` r
cheaptrick(x, fs, source, q1 = -0.15, fft_size = NULL)
```

## Arguments

- x:

  Numeric vector with the samples of one channel.

- fs:

  Sampling frequency in Hz.

- source:

  F0 information: the list returned by
  [`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md)
  or [`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md).

- q1:

  Spectral recovery parameter. Keep the default unless you want to
  reproduce an analysis with another value.

- fft_size:

  FFT length, an even number. `NULL` gives the smallest power of two
  that can handle an F0 of 71 Hz. Choose a larger one for lower voices.

## Value

A list with `temporal_positions`, `spectrogram` (power, one row for each
of the `fft_size / 2 + 1` frequencies from 0 to `fs / 2`, one column per
frame) and `fs`.

## Details

Row `k` of the spectrogram is the frequency `(k - 1) * fs / fft_size`,
so with `n` rows the frequencies are `seq(0, fs / 2, length.out = n)`.
Values are power; take `10 * log10()` for dB. The matrix takes about 100
MB per minute at 16 kHz and 200 MB at 48 kHz. If all you need is the
intensity of each frame,
[`envelope_power()`](https://humlab-speech.github.io/worldr/reference/envelope_power.md)
avoids it.

## Method

The power spectrum of an F0-adaptive window is smoothed and then
corrected by liftering (Morise 2015, 2015) . Unvoiced frames, and frames
with an F0 below `3 * fs / (fft_size - 3)`, are analysed as if F0 were
500 Hz. As in the original, noise of the order of the machine precision
is added; it is the same in each call and leaves R's random numbers
alone.

## References

Morise M (2015). “CheapTrick, a Spectral Envelope Estimator for
High-Quality Speech Synthesis.” *Speech Communication*, **67**, 1–7.
[doi:10.1016/j.specom.2014.09.003](https://doi.org/10.1016/j.specom.2014.09.003)
.  
  
Morise M (2015). “Error Evaluation of an F0-Adaptive Spectral Envelope
Estimator in Robustness against the Additive Noise and F0 Error.” *IEICE
Transactions on Information and Systems*, **E98.D**(7), 1405–1408.
[doi:10.1587/transinf.2015EDL8015](https://doi.org/10.1587/transinf.2015EDL8015)
.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.3, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
sp <- cheaptrick(x, fs, harvest(x, fs))
dim(sp$spectrogram)
#> [1] 513  61
```
