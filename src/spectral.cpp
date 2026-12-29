// Ports of CheapTrick.m, D4C.m and D4CRequiem.m (WORLD 0.2.3, M. Morise)
#include "world.h"

namespace world {
using cd = std::complex<double>;
namespace {

// Pitch-adaptive windowed segment without DC. blackman = false gives a Hann window. Returns the energy of the window.
double windowed(const Signal& x, double fs, double f0, double t, double half_length, bool blackman, Vec& out) {
  const int half = int(std::round(half_length * fs / f0)), len = 2 * half + 1, n = int(x.size());
  const double origin = std::round(t * fs + 0.001);
  Vec w(len);
  out.resize(len);
  double sw = 0, sx = 0, energy = 0;
  for (int i = 0; i <= half; ++i) {   // even window
    const double c = std::cos(kPi * ((i - half) / fs / half_length) * f0);
    w[i] = w[len - 1 - i] = blackman ? 0.08 * (2 * c * c - 1) + 0.5 * c + 0.42 : 0.5 * c + 0.5;
  }
  for (int i = 0; i < len; ++i) {
    out[i] = x[clamp_index(origin + i - half, n)] * w[i];
    sw += w[i];
    sx += out[i];
    energy += w[i] * w[i];
  }
  const double r = (sx / len) / (sw / len);
  for (int i = 0; i < len; ++i) out[i] -= w[i] * r;
  return energy;
}

struct Spectrum {    // work space for one FFT size; spectra hold bins 0..n/2
  int n, bins;
  Vec pad;
  CVec s;
  Vec cum;
  explicit Spectrum(int n_) : n(n_), bins(n_ / 2 + 1), pad(n_), s(bins), cum(2 * size_t(n_)) {}

  void transform(const Vec& x) { rfft(x.data(), pad.data(), int(x.size()), n, s.data()); }
  void power(const Vec& x, Vec& p) {
    transform(x);
    p.resize(bins);
    for (int k = 0; k < bins; ++k) p[k] = std::norm(s[k]);
  }

  // Adds the mirror image around f0 / 2 to the bins below f0
  void dc_correct(Vec& p, double fs, double f0) const {
    const double df = fs / n;
    int knots = 0;
    while (knots < n && double(knots) / n * fs < f0 + df) ++knots;
    if (knots > bins) throw std::invalid_argument("F0 is too high for the sampling rate");
    const Vec old(p.begin(), p.begin() + knots);
    for (int k = 0; double(k) / n * fs < f0; ++k) {
      const double q = double(k) / n * fs;
      int i = int((f0 - q) / df);                      // knots at f0 - i * df, falling
      i = std::min(i, knots - 2);
      p[k] += lerp(f0 - (i + 1) * df, f0 - i * df, old[i + 1], old[i], q);
    }
  }

  // Moving average of width `width` (Hz) over the periodic spectrum, by differences of its running sum
  void smooth(const Vec& p, double fs, double width, Vec& out) {
    const double df = fs / n;
    const double x0 = -fs + df / 2, x1 = double(2 * n - 1) / n * fs - fs + df / 2;
    auto place = [&](double q) { return (std::max(x0, std::min(x1, q)) - x0) / df; };
    // only the part of the running sum that is read
    const int last = std::min(2 * n - 1, int(place(fs / 2 + width)) + 2);
    double total = 0;
    for (int k = 0, m = 0, by = 1; k <= last; ++k, m += by) {
      if (m == n / 2) by = -1;
      if (m == 0) by = 1;
      cum[k] = total += p[m] * df;
    }
    auto at = [&](double q) {
      const double pos = place(q), base = std::floor(pos);
      const int i = int(base);
      return cum[i] + (i + 1 < 2 * n ? cum[i + 1] - cum[i] : 0.0) * (pos - base);
    };
    out.resize(bins);
    for (int k = 0; k < bins; ++k) {
      const double c = double(k) / n * fs;
      out[k] = at(c + width) - at(c - width);
    }
  }
};
}  // namespace

int cheaptrick_fft_size(double fs) { return pow2_at_least(3 * fs / 71 + 1); }

void cheaptrick(const Signal& x, double fs, const Vec& t, const Vec& f0, const Vec& vuv, int fft_size, double q1,
                const std::function<double*(size_t)>& column) {
  Spectrum sp(fft_size);
  const double lowest = fs * 3.0 / (fft_size - 3.0);
  MatlabRng rng(0);
  Vec wave, p, sm, lifter(sp.bins), recovery(sp.bins);
  CVec cep(sp.bins);
  double lifted = 0;   // the F0 that `lifter` and `recovery` are for; unvoiced frames share theirs
  for (size_t i = 0; i < t.size(); ++i) {
    double f = !vuv.empty() && vuv[i] == 0 ? 500 : f0[i];
    if (!(f >= lowest)) f = 500;
    const double energy = windowed(x, fs, f, t[i], 1.5, false, wave);
    sp.power(wave, p);
    for (double& v : p) v /= energy;
    sp.dc_correct(p, fs, f);
    sp.smooth(p, fs, f / 3, sm);
    // log |.|: MATLAB takes complex logs of negative rounding residue, whose imaginary part drops out later
    for (int k = 0; k < sp.bins; ++k) {
      const double v = std::log(std::abs(sm[k] * 1.5 / f + std::abs(rng.normal()) * kEps));
      sp.pad[k] = v;
      if (k > 0 && k < fft_size / 2) sp.pad[fft_size - k] = v;
    }
    rfft_many(sp.pad.data(), cep.data(), fft_size, 1);
    if (f != lifted)
      for (int k = 0; k < sp.bins; ++k) {
        const double q = k / fs, a = kPi * f * q;
        lifter[k] = k ? std::sin(a) / a : 1.0;
        recovery[k] = (1 - 2 * q1) + 2 * q1 * std::cos(2 * kPi * q * f);
      }
    lifted = f;
    for (int k = 0; k < sp.bins; ++k) cep[k] = cep[k].real() * lifter[k] * recovery[k];
    irfft_many(cep.data(), sp.pad.data(), fft_size, 1);
    double* col = column(i);
    for (int k = 0; k < sp.bins; ++k) col[k] = std::exp(sp.pad[k]);
  }
}

namespace {
bool love_train(const Signal& x, double fs, double f0, double t, double threshold, Spectrum& sp, Vec& wave) {
  if (f0 == 0) return false;
  const double df = fs / sp.n;
  const int b0 = int(std::ceil(100 / df)) + 1, b1 = int(std::ceil(4000 / df)) + 1, b2 = int(std::ceil(7900 / df)) + 1;
  if (b2 > sp.n) throw std::invalid_argument("D4C needs a sampling rate of at least 7900 Hz");
  windowed(x, fs, std::max(f0, 40.0), t, 1.5, true, wave);
  sp.transform(wave);
  double sum = 0, at1 = 0;
  for (int k = b0; k < b2; ++k) {     // bins 0..b0-1 are zeroed; above n/2 the spectrum mirrors
    sum += std::norm(sp.s[k <= sp.n / 2 ? k : sp.n - k]);
    if (k == b1 - 1) at1 = sum;
  }
  return at1 / sum > threshold;
}
}  // namespace

Bands d4c_bands(const Signal& x, double fs, const Vec& t, const Vec& f0, const Vec& vuv, double threshold) {
  const double interval = 3000;
  const int bands = std::max(0, int(std::floor(std::min(15000.0, fs / 2 - interval) / interval)));
  Spectrum love(pow2_at_least(3 * fs / 40 + 1)), sp(pow2_at_least(4 * fs / 47 + 1));
  const int n = sp.n, half = int(std::floor(interval / (fs / n)));
  const Vec window = nuttall(2 * half + 1);
  const int boundary = int(std::round(double(n) / window.size() * 8));

  Bands out{bands + 2, Vec((bands + 2) * t.size(), -0.000000000001), std::vector<char>(t.size(), 0)};
  Vec wave, ramp, centroid(sp.bins), p, delay, wide, seg(window.size());
  for (size_t i = 0; i < t.size(); ++i) {
    double f = !vuv.empty() && vuv[i] == 0 ? 0 : f0[i];
    if (!love_train(x, fs, f, t[i], threshold, love, wave)) continue;
    out.voiced[i] = 1;
    double* col = &out.ap[i * out.rows];
    col[0] = -60;
    if (!bands) continue;
    f = std::max(47.0, f);

    std::fill(centroid.begin(), centroid.end(), 0.0);
    for (double shift : {1 / f / 4, -(1 / f / 4)}) {
      windowed(x, fs, f, t[i] + shift, 2, true, wave);
      double e = 0;
      for (double v : wave) e += v * v;
      e = std::sqrt(e);
      ramp.resize(wave.size());
      for (size_t k = 0; k < wave.size(); ++k) {
        wave[k] /= e;
        ramp[k] = wave[k] * double(k + 1);
      }
      sp.transform(wave);
      const CVec s = sp.s;
      sp.transform(ramp);
      for (int k = 0; k < sp.bins; ++k)
        centroid[k] += sp.s[k].real() * s[k].real() + s[k].imag() * sp.s[k].imag();
    }
    sp.dc_correct(centroid, fs, f);

    windowed(x, fs, f, t[i], 2, false, wave);
    sp.power(wave, p);
    sp.dc_correct(p, fs, f);
    sp.smooth(p, fs, f / 2, delay);
    for (int k = 0; k < sp.bins; ++k) p[k] = centroid[k] / (delay[k] / f);
    sp.smooth(p, fs, f / 2 / 2, delay);
    for (double& v : delay) v /= f / 2;
    sp.smooth(delay, fs, f / 2, wide);
    for (int k = 0; k < sp.bins; ++k) delay[k] -= wide[k] / f;

    for (int b = 1; b <= bands; ++b) {
      const int center = int(std::floor(interval * b / (fs / n)));
      for (int k = -half; k <= half; ++k) {
        const int at = center + k;
        seg[k + half] = delay[at <= n / 2 ? at : n - at] * window[k + half];
      }
      sp.power(seg, p);
      // share of the power outside the `boundary + 1` strongest bins
      std::nth_element(p.begin(), p.begin() + (n / 2 - boundary), p.end());
      double low = 0, rest = 0;
      for (int k = 0; k < sp.bins; ++k) (k < n / 2 - boundary ? low : rest) += p[k];
      const double coarse = -10 * std::log10(low / (low + rest));
      col[b] = -std::max(0.0, coarse - (f - 100) * 2 / 100);
    }
  }
  return out;
}

Vec d4c(const Bands& b, double fs, int fft_size) {
  const int bins = fft_size / 2 + 1, frames = int(b.voiced.size());
  Vec out(size_t(bins) * frames, 1 - 0.000000000001), knots(b.rows), axis(bins);
  for (int k = 0; k + 1 < b.rows; ++k) knots[k] = k * 3000.0;
  knots[b.rows - 1] = fs / 2;
  for (int k = 0; k < bins; ++k) axis[k] = k * fs / fft_size;
  for (int i = 0; i < frames; ++i) {
    if (!b.voiced[i]) continue;
    const Vec v = interp_sorted(knots, Vec(&b.ap[size_t(i) * b.rows], &b.ap[size_t(i) * b.rows] + b.rows), axis);
    for (int k = 0; k < bins; ++k) out[size_t(i) * bins + k] = std::pow(10, v[k] / 20);
  }
  return out;
}
}
