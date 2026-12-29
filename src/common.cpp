#include "world.h"
#include "pocketfft_hdronly.h"

namespace world {
using cd = std::complex<double>;

void rfft_many(const double* in, cd* out, int n, int count) {
  const pocketfft::shape_t shape{size_t(count), size_t(n)};
  const pocketfft::stride_t si{ptrdiff_t(n * sizeof(double)), sizeof(double)};
  const pocketfft::stride_t so{ptrdiff_t((n / 2 + 1) * sizeof(cd)), sizeof(cd)};
  pocketfft::r2c(shape, si, so, size_t(1), true, in, out, 1.0);
}

void irfft_many(const cd* in, double* out, int n, int count) {
  const pocketfft::shape_t shape{size_t(count), size_t(n)};
  const pocketfft::stride_t si{ptrdiff_t((n / 2 + 1) * sizeof(cd)), sizeof(cd)};
  const pocketfft::stride_t so{ptrdiff_t(n * sizeof(double)), sizeof(double)};
  pocketfft::c2r(shape, si, so, size_t(1), false, in, out, 1.0 / n);
}

void rfft(const double* x, double* scratch, int len, int n, cd* out) {
  len = std::min(len, n);
  std::copy(x, x + len, scratch);
  std::fill(scratch + len, scratch + n, 0.0);
  rfft_many(scratch, out, n, 1);
}

CVec rfft(const Vec& x, int n) {
  Vec p(n);
  CVec out(n / 2 + 1);
  rfft(x.data(), p.data(), int(x.size()), n, out.data());
  return out;
}

Vec irfft(const CVec& half, int n) {
  Vec out(n);
  irfft_many(half.data(), out.data(), n, 1);
  return out;
}

// Values and count exactly as MATLAB's colon operator: built from both ends towards the middle
Vec colon(double start, double step, double stop) {
  const double tol = 2 * kEps * std::max(std::abs(start), std::abs(stop));
  long n = std::lround((stop - start) / step);
  if (start + n * step - stop > tol) --n;
  if (n < 0) return Vec();
  double last = start + n * step;
  if (last - stop > -tol) last = stop;
  Vec v(n + 1);
  for (long k = 0; k <= n / 2; ++k) {
    v[k] = start + k * step;
    v[n - k] = last - k * step;
  }
  if (n % 2 == 0) v[n / 2] = (start + last) / 2;
  return v;
}

double rem(double x, double y) {
  const double q = std::abs(x / y);
  return std::abs(q - std::floor(q + 0.5)) > kEps * q ? std::fmod(x, y) : 0.0;
}

Vec hanning(int n) {
  Vec w(n);
  for (int k = 0; k < (n + 1) / 2; ++k) w[k] = w[n - 1 - k] = 0.5 * (1 - std::cos(2 * kPi * (k + 1) / (n + 1)));
  return w;
}

Vec nuttall(int n) {
  Vec w(n);
  for (int k = 0; k < n; ++k) {
    const double t = k * 2.0 * kPi / (n - 1);
    w[k] = 0.355768 - 0.487396 * std::cos(t) + 0.144232 * std::cos(2 * t) - 0.012604 * std::cos(3 * t);
  }
  return w;
}

void remove_mean(Vec& x) {
  double m = 0;
  for (double v : x) m += v;
  m /= x.size();
  for (double& v : x) v -= m;
}

namespace {
// Direct form II transposed, third order, a[0] == 1. Starts in the steady state for its first input.
struct Filter3 {
  const double *b, *a;
  double s0, s1, s2;
  Filter3(const double* b_, const double* a_, const double* zi, double first)
      : b(b_), a(a_), s0(zi[0] * first), s1(zi[1] * first), s2(zi[2] * first) {}
  double operator()(double in) {
    const double out = b[0] * in + s0;
    s0 = b[1] * in + s1 - a[1] * out;
    s1 = b[2] * in + s2 - a[2] * out;
    s2 = b[3] * in - a[3] * out;
    return out;
  }
};
}

// decimate(x, r, 3): cheby1(3, 0.05, 0.8 / r), filtfilt, then every r-th sample counted from the end
Vec decimate3(const Signal& x, int r, int pad) {
  const int given = int(x.size()), n = given + 2 * pad, edge = 9;
  if (r > 1 && n <= edge) throw std::invalid_argument("signal too short to be downsampled");
  const double mu = std::asinh(1 / std::sqrt(std::pow(10, 0.1 * 0.05) - 1)) / 3;
  const double warp = std::tan(kPi * 0.8 / r / 2);
  cd pole[3];
  cd gain = 1.0 / 8;
  for (int k = 0; k < 3; ++k) {
    const double th = kPi * (2 * k + 1) / 6;
    const cd p = cd(-std::sinh(mu) * std::sin(th), std::cosh(mu) * std::cos(th)) * warp;
    pole[k] = (1.0 + p) / (1.0 - p);
    gain *= -2.0 * p / (1.0 - p);                    // 1 - pole, without cancellation
  }
  const double a[4] = {1, -(pole[0] + pole[1] + pole[2]).real(),
                       (pole[0] * pole[1] + pole[0] * pole[2] + pole[1] * pole[2]).real(),
                       -(pole[0] * pole[1] * pole[2]).real()};
  const double k = gain.real(), b[4] = {k, 3 * k, 3 * k, k};
  // steady state of the filter for a unit step (gain 1 at DC)
  const double z2 = b[3] - a[3], z1 = b[2] - a[2] + z2, z0 = 1 - b[0];
  const double zi[3] = {z0, z1, z2};

  auto sample = [&](int i) { return x[std::max(0, std::min(given - 1, i - pad))]; };
  if (r == 1) {
    Vec out(n);
    for (int i = 0; i < n; ++i) out[i] = sample(i);
    return out;
  }
  // filtfilt continues the signal by its point reflection at either end
  auto extended = [&](int i) {
    i -= edge;
    return i < 0 ? 2 * sample(0) - sample(-i) : i >= n ? 2 * sample(n - 1) - sample(2 * n - 2 - i) : sample(i);
  };
  // The backward pass needs the output of the forward pass from its end. To avoid storing all of it, the first run
  // stores the state of the filter at the start of each segment, and segments are filtered again when needed.
  const int total = n + 2 * edge, segment = 4096, last = (total - 1) / segment;
  std::vector<Filter3> state{Filter3(b, a, zi, extended(0))};
  for (int s = 0; s < last; ++s) {
    Filter3 f = state.back();
    for (int i = s * segment; i < (s + 1) * segment; ++i) f(extended(i));
    state.push_back(f);
  }
  const int nout = (n + r - 1) / r, first = r - (r * nout - n) - 1;
  Vec out(nout), y(segment);
  Filter3 backward(b, a, zi, 0);
  int next = nout - 1;
  for (int s = last; s >= 0; --s) {
    const int from = s * segment, count = std::min(segment, total - from);
    for (int i = 0; i < count; ++i) y[i] = state[s](extended(from + i));
    if (s == last) backward = Filter3(b, a, zi, y[count - 1]);
    for (int i = count - 1; i >= 0; --i) {
      const double v = backward(y[i]);
      if (next >= 0 && from + i == edge + first + next * r) out[next--] = v;
    }
  }
  return out;
}

Vec interp_sorted(const Vec& x, const Vec& y, const Vec& q) {
  Vec out(q.size());
  size_t i = 0;
  for (size_t j = 0; j < q.size(); ++j) {
    while (i + 2 < x.size() && x[i + 1] <= q[j]) ++i;
    out[j] = lerp(x[i], x[i + 1], y[i], y[i + 1], q[j]);
  }
  return out;
}
}
