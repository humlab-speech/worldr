# Intensity contour from the spectral envelope

Gives the power of each frame, summed over all frequencies of the
[`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md)
envelope and divided by the largest value that the envelope has anywhere
in the recording. Use it when you need only the intensity: the envelope
of each frame is discarded at once, so long recordings need little
memory.

## Usage

``` r
envelope_power(x, fs, source, q1 = -0.15, fft_size = NULL)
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

A numeric vector with one value for each frame of `source`. It equals
`colSums(s) / max(s)`, where `s` is the `spectrogram` from
[`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md)
with the same arguments. Take `10 * log10()` of it for dB.

## See also

[`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md)
for the envelope itself.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.3, by = 1 / fs)
x <- t * rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
f0 <- harvest(x, fs)
p <- envelope_power(x, fs, f0)
plot(f0$temporal_positions, 10 * log10(p), type = "l", xlab = "Time (s)", ylab = "Power (dB)")
```
