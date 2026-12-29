# F0 estimation with Harvest

Estimates the F0 contour of a speech signal. This is the F0 method to
start with: it was designed to leave few voiced frames undetected. Pass
the result on to
[`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md)
and [`d4c()`](https://humlab-speech.github.io/worldr/reference/d4c.md).

## Usage

``` r
harvest(x, fs, f0_floor = 71, f0_ceil = 800, frame_period = 5)
```

## Arguments

- x:

  Numeric vector with the samples of one channel.

- fs:

  Sampling frequency in Hz.

- f0_floor, f0_ceil:

  Lowest and highest F0 to look for, in Hz.

- frame_period:

  Time between frames, in ms.

## Value

A list with three vectors of equal length: `temporal_positions` (frame
times in seconds), `f0` (Hz, 0 in unvoiced frames) and `vuv` (1 in
voiced and 0 in unvoiced frames).

## Details

Frames without voicing have `f0` 0, so leave them out before you compute
statistics, as in the example. Narrow `f0_floor` and `f0_ceil` to the
range of the speaker if you see octave errors.

A larger `frame_period` does not save time, because the estimation
always uses 1 ms frames internally and `frame_period` selects which of
them are returned. Harvest takes about 1.3 s per minute of speech on an
Apple M1 Pro, more than all other analysis steps for speech at 16 kHz.
[`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md) is
the low-power alternative.

## Method

Band-pass filters collect F0 candidates, which are refined and scored by
instantaneous frequency and connected to a contour (Morise 2017) .

## References

Morise M (2017). “Harvest: A High-Performance Fundamental Frequency
Estimator from Speech Signals.” In *Interspeech 2017*, 2321–2325.
[doi:10.21437/Interspeech.2017-68](https://doi.org/10.21437/Interspeech.2017-68)
.

## See also

[`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md) for a
much faster and less robust method.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.5, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
f0 <- harvest(x, fs)
median(f0$f0[f0$vuv == 1])
#> [1] 120.0016
```
