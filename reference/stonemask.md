# F0 refinement with StoneMask

Makes the F0 estimates from
[`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md) more
precise. Replace the `f0` of the
[`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md)
result with the value of this function, as in the example. Results of
[`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md)
are refined already.

## Usage

``` r
stonemask(x, fs, source)
```

## Arguments

- x:

  Numeric vector with the samples of one channel.

- fs:

  Sampling frequency in Hz.

- source:

  A list with `temporal_positions` and `f0`, such as the one from
  [`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md).

## Value

A numeric vector with the refined F0 of each frame, in Hz.

## Details

Unvoiced frames stay 0. An estimate that would change by more than 20%
is left as it is.

## Method

F0 is recomputed from the instantaneous frequency of the first harmonics
(Morise et al. 2016) .

## References

Morise M, Yokomori F, Ozawa K (2016). “WORLD: A Vocoder-Based
High-Quality Speech Synthesis System for Real-Time Applications.” *IEICE
Transactions on Information and Systems*, **E99.D**(7), 1877–1884.
[doi:10.1587/transinf.2015EDP7457](https://doi.org/10.1587/transinf.2015EDP7457)
.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.5, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
f0 <- dio(x, fs)
f0$f0 <- stonemask(x, fs, f0)
median(f0$f0[f0$vuv == 1])
#> [1] 120.0078
```
