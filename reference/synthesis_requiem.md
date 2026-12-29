# Waveform synthesis with the Requiem generator

An alternative to
[`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md)
that takes the aperiodicity per band from
[`d4c_requiem()`](https://humlab-speech.github.io/worldr/reference/d4c.md).
It took less than half the time of
[`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md)
in our measurements.

## Usage

``` r
synthesis_requiem(source, spectrum, seeds = get_seeds_signals(spectrum$fs))

get_seeds_signals(fs, fft_size = NULL, number_of_samples = NULL)
```

## Arguments

- source:

  The list returned by
  [`d4c_requiem()`](https://humlab-speech.github.io/worldr/reference/d4c.md).

- spectrum:

  The list returned by
  [`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md).

- seeds:

  The list returned by `get_seeds_signals()`.

- fs:

  Sampling frequency in Hz.

- fft_size:

  Length of the pulses; `NULL` for the original default.

- number_of_samples:

  Length of the noise; `NULL` for the original default.

## Value

`synthesis_requiem()` returns a numeric vector with the synthesised
samples. `get_seeds_signals()` returns a list of two matrices, `pulse`
and `noise`, with one column per frequency band.

## Details

`synthesis_requiem()` makes the pulses and noise it needs. To synthesise
many signals with the same sampling frequency, make them once with
`get_seeds_signals()` and pass them as `seeds`.

## Method

An excitation signal is built from band-wise pulses and velvet noise,
and filtered with the envelope by overlap-add. Each call reads the noise
from its start; the MATLAB code continues where the previous call in the
session ended.

## References

Morise M, Yokomori F, Ozawa K (2016). “WORLD: A Vocoder-Based
High-Quality Speech Synthesis System for Real-Time Applications.” *IEICE
Transactions on Information and Systems*, **E99.D**(7), 1877–1884.
[doi:10.1587/transinf.2015EDP7457](https://doi.org/10.1587/transinf.2015EDP7457)
.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.3, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
f0 <- harvest(x, fs)
y <- synthesis_requiem(d4c_requiem(x, fs, f0), cheaptrick(x, fs, f0))
```
