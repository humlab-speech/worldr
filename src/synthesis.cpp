// Ports of Synthesis.m, SynthesisRequiem.m and GetSeedsSignals.m (WORLD 0.2.3, M. Morise)
#include "world.h"

namespace world {
using cd = std::complex<double>;
namespace {

struct Pulses {
  Vec axis;                // sample times
  std::vector<char> voiced;
  std::vector<int> index;  // 1-based sample of each pulse
  Vec at, shift;           // time and sub-sample shift (s)
};

Pulses time_base(const F0& src, double fs) {
  Pulses p;
  p.axis = colon(src.t.front(), 1 / fs, src.t.back());
  const Vec f = interp_sorted(src.t, src.f0, p.axis), v = interp_sorted(src.t, src.vuv, p.axis);
  const size_t n = p.axis.size();
  p.voiced.resize(n);
  Vec wrap(n);
  double phase = 0;
  for (size_t i = 0; i < n; ++i) {
    p.voiced[i] = v[i] > 0.5;
    const double f0 = p.voiced[i] && f[i] != 0 ? f[i] : 500;
    phase += 2 * kPi * f0 / fs;
    wrap[i] = rem(phase, 2 * kPi);
  }
  for (size_t i = 0; i + 1 < n; ++i) {
    if (!(std::abs(wrap[i + 1] - wrap[i]) > kPi)) continue;
    const int at = int(std::round(p.axis[i] * fs)) + 1;
    if (at < 1 || at >= int(n)) throw std::runtime_error("synthesis: frame times must start at 0");
    const double y1 = wrap[at - 1] - 2.0 * kPi, y2 = wrap[at];
    p.at.push_back(p.axis[i]);
    p.index.push_back(at);
    p.shift.push_back(-y1 / (y2 - y1) / fs);
  }
  return p;
}

// y(idx) = y(idx) + add with idx = clamp(first + k): of repeated indices only the last one counts
void overlap_add(Vec& y, long first, const Vec& add, double gain = 1) {
  const long n = long(y.size()), len = long(add.size());
  for (long k = 0; k < len; ++k) {
    const long i = first + k;
    if ((i < 0 && k + 1 < len) || (i >= n - 1 && k + 1 < len)) continue;
    y[std::max(0L, std::min(n - 1, i))] += add[k] * gain;
  }
}

// exp() of the folded cepstrum: spectrum with the given power spectrum and minimum phase, bins 0..n/2.
// The Nyquist quefrency is doubled like the others, as in the original.
struct MinimumPhase {
  int n;
  Vec cep;
  CVec s;
  explicit MinimumPhase(int n_) : n(n_), cep(n_), s(n_ / 2 + 1) {}
  const CVec& operator()(const Vec& power) {
    for (int k = 0; k <= n / 2; ++k) {
      cep[k] = std::log(std::abs(power[k])) / 2;
      if (k > 0 && k < n / 2) cep[n - k] = cep[k];
    }
    rfft_many(cep.data(), s.data(), n, 1);
    // folded cepstrum: quefrency 0, then n/2..n-1 (the mirror of n/2..1) doubled
    std::fill(cep.begin(), cep.end(), 0.0);
    cep[0] = s[0].real();
    for (int k = 1; k <= n / 2; ++k) cep[n - k] = s[k].real() * 2;
    rfft_many(cep.data(), s.data(), n, 1);
    for (cd& v : s) v = std::exp(std::conj(v) / double(n));
    return s;
  }
};

Vec shifted(const Vec& x) {  // fftshift, even length
  Vec y(x.size());
  std::rotate_copy(x.begin(), x.begin() + x.size() / 2, x.end(), y.begin());
  return y;
}
}  // namespace

Vec synthesis(const F0& src, double fs, const double* spectrogram, const double* aperiodicity, int rows) {
  MatlabRng rng(1);
  const Pulses p = time_base(src, fs);
  const int fft = (rows - 1) * 2, frames = int(src.t.size()), pulses = int(p.index.size());
  Vec y(p.axis.size(), 0.0), dc = hanning(fft), frame_no(frames);
  double total = 0;
  for (double v : dc) total += v;
  for (double& v : dc) v /= total;
  for (int i = 0; i < frames; ++i) frame_no[i] = i + 1;
  const Vec where = interp_sorted(src.t, frame_no, p.at);
  const double coefficient = 2.0 * kPi * fs / fft;

  MinimumPhase minimum(fft);
  Vec slice(rows), periodic(rows), aperiodic(rows), noise;
  for (int i = 0; i < pulses; ++i) {
    const double w = std::max(1.0, std::min(double(frames), where[i]));
    const int a = int(std::floor(w)) - 1, b = int(std::ceil(w)) - 1;
    const double ta = src.t[a], tb = src.t[b], r = ta == tb ? 0 : (std::max(ta, std::min(tb, p.at[i])) - ta) / (tb - ta);
    for (int k = 0; k < rows; ++k) {
      auto mix = [&](double u, double v) { return u + r * (v - u); };
      const double aa = aperiodicity[size_t(a) * rows + k], ab = aperiodicity[size_t(b) * rows + k];
      slice[k] = mix(spectrogram[size_t(a) * rows + k], spectrogram[size_t(b) * rows + k]);
      aperiodic[k] = mix(aa * aa, ab * ab);
      periodic[k] = mix(std::max(0.001, 1 - aa * aa), std::max(0.001, 1 - ab * ab));
    }
    const int size = p.index[std::min(pulses - 1, i + 1)] - p.index[i];
    const long first = p.index[i] - 1 - fft / 2 + 1;

    if (p.voiced[p.index[i] - 1] && aperiodic[0] <= 0.999) {
      for (int k = 0; k < rows; ++k) {
        periodic[k] *= slice[k];
        if (periodic[k] == 0) periodic[k] = kEps;
        slice[k] *= aperiodic[k];
      }
      CVec s = minimum(periodic);
      for (int k = 0; k < rows; ++k) s[k] *= std::polar(1.0, -coefficient * p.shift[i] * k);
      s[rows - 1] = s[rows - 1].real();     // real(ifft()) keeps only this part
      Vec response = shifted(irfft(s, fft));
      double sum = 0;
      for (double v : response) sum += v;
      for (int k = 0; k < fft; ++k) response[k] -= dc[k] * sum;
      overlap_add(y, first, response, std::sqrt(std::max(1, size)));
    }
    for (double& v : slice) if (v == 0) v = kEps;

    noise.resize(std::max(3, size));
    double mean = 0;
    for (double& v : noise) mean += v = rng.normal();
    mean /= noise.size();
    for (double& v : noise) v -= mean;
    // fftfilt(noise, response): linear convolution cut to the length of the response
    const int m = pow2_at_least(double(fft) + noise.size() - 1);
    CVec h = rfft(shifted(irfft(minimum(slice), fft)), m);
    const CVec e = rfft(noise, m);
    for (size_t k = 0; k < h.size(); ++k) h[k] *= e[k];
    Vec response = irfft(h, m);
    response.resize(fft);
    overlap_add(y, first, response);
  }
  return y;
}

Seeds seeds(double fs, int fft_size, int noise_length) {
  if (fft_size <= 0) fft_size = int(1024 * std::pow(2, std::ceil(std::log2(fs / 48000))));
  if (noise_length <= 0) noise_length = pow2_at_least(fs / 2);
  const double interval = 3000, range = 2 * interval;
  const int bands = 2 + int(std::floor(std::min(15000.0, fs / 2 - interval) / interval));
  if (bands < 2 || fft_size < 2 || fft_size % 2 || noise_length % 2)
    throw std::invalid_argument("seeds: need fs >= 6000 and even lengths");
  Seeds out{fft_size, noise_length, bands, Vec(size_t(fft_size) * bands), Vec(size_t(noise_length) * bands)};

  // Modified velvet noise: one +-2 pulse per 4 samples, signs balanced within segments of random length
  MatlabRng rng(1);
  int period[3], k = 0;
  for (int base : {8, 30, 60}) period[k++] = 8 * int(std::round(base * fs / 48000));
  Vec velvet(size_t(noise_length) + period[2] + 1, 0.0);
  for (int at = 0; at < noise_length;) {
    const int len = period[rng.integer(3) - 1], cells = len / 4;
    if (!len) throw std::invalid_argument("seeds: sampling rate too low");
    Vec sign(cells, 2.0);
    std::fill(sign.begin() + cells / 2, sign.end(), -2.0);
    for (int i = 0; i < cells; ++i) std::swap(sign[rng.integer(cells) - 1], sign[i]);
    for (int i = 0; i < cells; ++i) velvet[at + 4 * i + rng.integer(4) - 1] = sign[i];
    at += len;
  }
  const CVec velvet_s = rfft(velvet, noise_length);

  const Vec window = hanning(fft_size);
  double wsum = 0;
  for (double v : window) wsum += v;
  for (int b = 0; b < bands; ++b) {
    CVec spec(fft_size / 2 + 1);
    for (int i = 0; i <= fft_size / 2; ++i) {
      const double w = i * fs / fft_size;
      double v = 0.5 + 0.5 * std::cos((w - interval * b) / range * 2 * kPi);
      if (w > interval * (b + 1) || w < interval * (b - 1)) v = 0;
      if (b == bands - 1 && w > interval * b) v = 1;
      spec[i] = v;
    }
    Vec pulse = shifted(irfft(spec, fft_size));
    CVec s = rfft(pulse, noise_length);     // the noise uses the pulse before its DC is removed
    for (size_t i = 0; i < s.size(); ++i) s[i] *= velvet_s[i];
    const Vec noise = irfft(s, noise_length);
    if (b == 0) {
      double sum = 0;
      for (double v : pulse) sum += v;
      for (int i = 0; i < fft_size; ++i) pulse[i] -= sum * window[i] / wsum;
    }
    std::copy(pulse.begin(), pulse.end(), out.pulse.begin() + size_t(b) * fft_size);
    std::copy(noise.begin(), noise.end(), out.noise.begin() + size_t(b) * noise_length);
  }
  return out;
}

Vec synthesis_requiem(const F0& src, double fs, const double* spectrogram, int rows, const double* bands,
                      const Seeds& s) {
  const Pulses p = time_base(src, fs);
  const int n = int(p.axis.size()), frames = int(src.t.size()), pulses = int(p.index.size());

  // Excitation: per band, aperiodic noise plus pulses
  Vec excitation(n, 0.0), response(s.fft_size), track(frames);
  std::vector<Vec> ap(s.bands);
  for (int b = 0; b < s.bands; ++b) {
    for (int i = 0; i < frames; ++i) track[i] = std::pow(10, bands[size_t(i) * s.bands + b] / 10);
    ap[b] = interp_sorted(src.t, track, p.axis);
    const double* noise = &s.noise[size_t(b) * s.noise_length];
    for (int i = 0; i < n; ++i) excitation[i] += noise[i % s.noise_length] * ap[b][i];
  }
  Vec periodic(n, 0.0);
  for (int i = 0; i < pulses; ++i) {
    const int at = p.index[i] - 1;
    if (!p.voiced[at] || ap[0][at] > 0.999) continue;
    const double gain = std::sqrt(std::max(1, p.index[std::min(pulses - 1, i + 1)] - p.index[i]));
    std::fill(response.begin(), response.end(), 0.0);
    for (int b = 0; b < s.bands; ++b)
      for (int k = 0; k < s.fft_size; ++k) response[k] += s.pulse[size_t(b) * s.fft_size + k] * (1 - ap[b][at]);
    overlap_add(periodic, long(at) - s.fft_size / 2 + 1, response, gain);
  }
  for (int i = 0; i < n; ++i) excitation[i] += periodic[i];

  // Overlap-add of minimum-phase filtered frames
  const int fft = (rows - 1) * 2, hop = int(std::round((src.t[1] - src.t[0]) * fs)), len = 2 * hop - 1;
  const Vec win = hanning(len);
  MinimumPhase minimum(fft);
  Vec y(n, 0.0), seg(len), power(rows);
  for (int i = 1; i < frames - 2; ++i) {
    const long first = long(i) * hop - (hop - 1) - 1;
    for (int k = 0; k < len; ++k) seg[k] = excitation[std::min<long>(n - 1, first + k)] * win[k];
    std::copy(spectrogram + size_t(i) * rows, spectrogram + size_t(i + 1) * rows, power.begin());
    CVec e = rfft(seg, fft);
    const CVec& h = minimum(power);
    for (int k = 0; k < rows; ++k) e[k] *= h[k];
    overlap_add(y, first, irfft(e, fft));
  }
  return y;
}
}
