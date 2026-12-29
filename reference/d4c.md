# Aperiodicity estimation with D4C

Estimates how noisy the voice is in each frame and at each frequency,
from 0 for a purely periodic to 1 for a purely noisy voice.
[`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md)
needs it to mix pulses and noise. `d4c_requiem()` gives the same
estimates per frequency band, for
[`synthesis_requiem()`](https://humlab-speech.github.io/worldr/reference/synthesis_requiem.md).

## Usage

``` r
d4c(x, fs, source, threshold = 0.85, fft_size = NULL)

d4c_requiem(x, fs, source, threshold = 0.85)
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

- threshold:

  Lowest share of power below 4 kHz in a voiced frame, from 0 to 1. With
  0, all frames with an F0 are treated as voiced.

- fft_size:

  FFT length, which must be the one used in
  [`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md).

## Value

`source`, with one added matrix that has one column per frame:

- `d4c()`:

  `aperiodicity`, amplitude ratios from 0 to 1 at the frequencies of the
  spectrogram.

- `d4c_requiem()`:

  `band_aperiodicity`, in dB, at 0 Hz, each multiple of 3 kHz, and
  `fs / 2`.

## Details

Both functions return `source` with one matrix added, so the result
holds everything that the synthesis needs besides the envelope. Frames
that are unvoiced in `source` are fully aperiodic. So are frames with
too little of their power below 4 kHz, which `threshold` controls.

The sampling frequency must be at least 7900 Hz.

## Method

D4C (Morise 2016) , with the voicing test called "D4C Love Train" in
WORLD.

## References

Morise M (2016). “D4C, a Band-Aperiodicity Estimator for High-Quality
Speech Synthesis.” *Speech Communication*, **84**, 57–65.
[doi:10.1016/j.specom.2016.09.001](https://doi.org/10.1016/j.specom.2016.09.001)
.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.3, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
f0 <- harvest(x, fs)
range(d4c(x, fs, f0)$aperiodicity)
#> [1] 0.001 1.000
d4c_requiem(x, fs, f0)$band_aperiodicity[, 30]
#> [1] -6e+01  0e+00 -1e-12
```
