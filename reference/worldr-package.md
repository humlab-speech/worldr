# worldr: the WORLD vocoder with MATLAB-equivalent output

Splits speech into F0, spectral envelope and aperiodicity, lets you
change them, and turns them back into sound. The results equal those of
the MATLAB version (0.2.3) of WORLD (Morise et al. 2016) .

## Details

The usual order is:

1.  F0 with
    [`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md),
    or with
    [`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md)
    and
    [`stonemask()`](https://humlab-speech.github.io/worldr/reference/stonemask.md)
    when speed or power matters most.

2.  The spectral envelope with
    [`cheaptrick()`](https://humlab-speech.github.io/worldr/reference/cheaptrick.md),
    or only the intensity with
    [`envelope_power()`](https://humlab-speech.github.io/worldr/reference/envelope_power.md).

3.  The aperiodicity with
    [`d4c()`](https://humlab-speech.github.io/worldr/reference/d4c.md).

4.  A new waveform with
    [`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md).

See
[`vignette("worldr")`](https://humlab-speech.github.io/worldr/articles/worldr.md)
for a worked example.

## References

Morise M, Yokomori F, Ozawa K (2016). “WORLD: A Vocoder-Based
High-Quality Speech Synthesis System for Real-Time Applications.” *IEICE
Transactions on Information and Systems*, **E99.D**(7), 1877–1884.
[doi:10.1587/transinf.2015EDP7457](https://doi.org/10.1587/transinf.2015EDP7457)
.

## See also

Useful links:

- <https://humlab-speech.github.io/worldr/>

- <https://github.com/humlab-speech/worldr>

- Report bugs at <https://github.com/humlab-speech/worldr/issues>

## Author

**Maintainer**: Fredrik Nylén <fredrik.nylen@umu.se>
([ORCID](https://orcid.org/0000-0003-3373-0934))

Authors:

- Fredrik Nylén <fredrik.nylen@umu.se>
  ([ORCID](https://orcid.org/0000-0003-3373-0934))

Other contributors:

- Masanori Morise (Author of the MATLAB implementation of WORLD that
  this package ports) \[contributor, copyright holder\]

- Martin Reinecke (pocketfft C++ header) \[contributor\]

- Peter Bell (pocketfft C++ header) \[contributor, copyright holder\]

- Max-Planck-Society (pocketfft C++ header) \[copyright holder\]
