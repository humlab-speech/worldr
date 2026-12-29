# Waveform synthesis

Turns F0, aperiodicity and spectral envelope back into sound. Change
them first to change the voice: multiply `source$f0` to move the pitch,
as in the example.

## Usage

``` r
synthesis(source, spectrum)
```

## Arguments

- source:

  The list returned by
  [`d4c()`](https://humlab-speech.github.io/worldr/reference/d4c.md).

- spectrum:

  The list returned by
  [`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md).

## Value

A numeric vector with the synthesised samples, at the sampling frequency
`spectrum$fs`.

## Details

The samples can go beyond -1 and 1 after a change, so scale them before
you write a sound file. The same input always gives the same output, and
R's random number state is untouched.

## Method

Each vocal cord vibration adds a minimum-phase periodic response and a
noise response (Morise et al. 2016) . The noise is the sequence that
MATLAB draws, by the method of Marsaglia and Tsang (2000) .

## References

Marsaglia G, Tsang WW (2000). “The Ziggurat Method for Generating Random
Variables.” *Journal of Statistical Software*, **5**(8), 1–7.
[doi:10.18637/jss.v005.i08](https://doi.org/10.18637/jss.v005.i08) .  
  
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
source <- d4c(x, fs, f0)
spectrum <- cheaptrick(x, fs, f0)
y <- synthesis(source, spectrum)
# raise the pitch by a fifth
source$f0 <- source$f0 * 1.5
higher <- synthesis(source, spectrum)
median(harvest(higher, fs)$f0)
#> [1] 179.9892
```
