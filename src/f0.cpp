// Ports of Harvest.m, Dio.m and StoneMask.m (WORLD 0.2.3, M. Morise)
#include "world.h"

namespace world {
using cd = std::complex<double>;
namespace {

struct Events { Vec at, f0; };  // interval centres (s) and interval-based F0

// Zero crossings of x (falling: e[0], rising: e[1]) and of its first difference (peaks: e[2], dips: e[3]), in one pass
void crossings(const double* x, int n, double fs, Events* e) {
  double prev[4] = {};
  bool any[4] = {};
  for (int k = 0; k < 4; ++k) {
    e[k].at.clear();
    e[k].f0.clear();
  }
  auto event = [&](int k, int i, double v, double w) {
    if (!(v > 0 && w < 0) && !(v < 0 && w > 0)) return;
    k += v < 0;
    const double at = (i + 1) - v / (w - v);
    if (any[k]) {
      e[k].at.push_back((prev[k] + at) / 2 / fs);
      e[k].f0.push_back(fs / (at - prev[k]));
    }
    prev[k] = at;
    any[k] = true;
  };
  double d = n > 1 ? x[1] - x[0] : 0;
  for (int i = 0; i + 1 < n; ++i) {
    if ((x[i] > 0) != (x[i + 1] > 0)) event(0, i, x[i], x[i + 1]);
    if (i + 2 == n) break;
    const double next = x[i + 2] - x[i + 1];
    if ((d > 0) != (next > 0)) event(2, i, d, next);
    d = next;
  }
}

// F0 of the four event types at every frame; false if any type has too few events
struct Contours {
  Events e[4];
  Vec f0[4];
  bool compute(const double* x, int n, double fs, const Vec& t) {
    crossings(x, n, fs, e);
    for (auto& k : e) if (k.at.size() < 3) return false;
    for (int k = 0; k < 4; ++k) f0[k] = interp_sorted(e[k].at, e[k].f0, t);
    return true;
  }
};

struct Refiner {
  const Signal x;
  double fs;
  double tie;   // added before rounding sample positions: 0.001 in Harvest, 0 in StoneMask
  int n = 0;    // FFT length that defines the bins
  Vec w, idx, main, diff;

  // Prepares the signal around t, times the window and times its derivative. At most 6 bins of their
  // spectra are needed, so bin() sums those directly instead of computing FFTs.
  void frame(double t, double f0) {
    const int half = int(std::ceil(3 * fs / f0 / 2)), len = 2 * half + 1;
    n = pow2_at_least(len) * 2;
    const double span = len / fs;
    w.assign(len + 2, 0.0);
    idx.resize(len);
    main.resize(len);
    diff.resize(len);
    for (int i = 0; i < len; ++i) idx[i] = std::round((t + (i - half) / fs) * fs + tie);
    // cos over the window by rotation, unless rounding ties made the sample positions non-consecutive
    // (StoneMask at frame times halfway between samples)
    bool consecutive = true;
    for (int i = 1; i < len; ++i) consecutive = consecutive && idx[i] == idx[0] + i;
    const double step = 2 * kPi / fs / span, start = 2 * kPi * ((idx[0] - 1) / fs - t) / span;
    cd rot(std::cos(start), std::sin(start));
    const cd by(std::cos(step), std::sin(step));
    for (int i = 0; i < len; ++i) {
      const double c = consecutive ? rot.real() : std::cos(2 * kPi * ((idx[i] - 1) / fs - t) / span);
      w[i + 1] = 0.42 + 0.5 * c + 0.08 * (2 * c * c - 1);
      rot = cd(rot.real() * by.real() - rot.imag() * by.imag(), rot.real() * by.imag() + rot.imag() * by.real());
    }
    const int last = int(x.size());
    for (int i = 0; i < len; ++i) {
      const double s = x[clamp_index(idx[i] - 1, last)];
      main[i] = s * w[i + 1];
      diff[i] = s * (-((w[i + 1] - w[i]) + (w[i + 2] - w[i + 1])) / 2);
    }
  }

  // Amplitude and instantaneous frequency at 0-based bin k of the last frame
  void bin(int k, double& amplitude, double& frequency) const {
    if (k < 0 || k >= n) throw std::runtime_error("F0 refinement: harmonic outside the spectrum");
    // four interleaved rotators: the loop vectorises, and rounding grows over len / 4 steps only
    const double turn = 2 * kPi * k / n, c4 = std::cos(turn * 4), s4 = std::sin(turn * 4);
    double c[4], s[4], mr[4] = {}, mi[4] = {}, dr[4] = {}, di[4] = {};
    for (int j = 0; j < 4; ++j) {
      c[j] = std::cos(turn * j);
      s[j] = std::sin(turn * j);
    }
    const int len = int(main.size());
    const double *a = main.data(), *b = diff.data();
    int i = 0;
    for (; i + 4 <= len; i += 4)
      for (int j = 0; j < 4; ++j) {
        mr[j] += a[i + j] * c[j];
        mi[j] -= a[i + j] * s[j];
        dr[j] += b[i + j] * c[j];
        di[j] -= b[i + j] * s[j];
        const double next = c[j] * c4 - s[j] * s4;
        s[j] = c[j] * s4 + s[j] * c4;
        c[j] = next;
      }
    for (int j = 0; i < len; ++i, ++j) {
      mr[j] += a[i] * c[j];
      mi[j] -= a[i] * s[j];
      dr[j] += b[i] * c[j];
      di[j] -= b[i] * s[j];
    }
    const double re = mr[0] + mr[1] + mr[2] + mr[3], im = mi[0] + mi[1] + mi[2] + mi[3];
    const double dre = dr[0] + dr[1] + dr[2] + dr[3], dim = di[0] + di[1] + di[2] + di[3];
    const double power = re * re + im * im;
    amplitude = std::sqrt(power);
    frequency = double(k) / n * fs + (re * dim - im * dre) / power * fs / 2 / kPi;
  }
};

// ---- Harvest -------------------------------------------------------------------------------

// Refined candidates of the frames, one after the other. The original has a matrix that is as high as the frame with most
// candidates needs, filled up with zeros. A run of zeros has the effect of one zero, so only one is stored.
struct Cands {
  std::vector<size_t> start{0};   // of each frame, and the end of the last one
  Vec f0, score;
  int frames() const { return int(start.size()) - 1; }
  int rows(int i) const { return int(start[i + 1] - start[i]); }
  const double* col(int i) const { return &f0[start[i]]; }
};

// SelectBestF0 of Harvest.m; the comparison form matters for NaN and ties (the last best wins)
double select_best(double ref, const double* c, int n, double allowed, double* error = nullptr) {
  double best = 0, err = allowed;
  for (int i = 0; i < n; ++i) {
    const double e = std::abs(ref - c[i]) / ref;
    if (e > err) continue;
    best = c[i];
    err = e;
  }
  if (error) *error = err;
  return best;
}

// Band-pass filtering in 152 channels, by overlap-save with block spectra of the signal shared by all
// channels, and averaging of each run of at least 10 channels with a valid F0 (raw candidates,
// DetectOfficialF0Candidates). Runs are accumulated channel by channel, so no channels x frames matrix.
std::vector<Vec> raw_candidates(const Vec& y, double fs, const Vec& bounds, const Vec& t,
                                double f0_floor, double f0_ceil) {
  const int len = int(y.size()), frames = int(t.size()), nch = int(bounds.size());
  const int longest = 2 * int(std::round(fs / bounds[0] * 2)) + 1;
  const int block = std::max(1024, pow2_at_least(4.0 * longest)), hop = block - longest + 1;
  const int blocks = (len + hop - 1) / hop, bins = block / 2 + 1;
  // block b yields filtered samples b*hop .. b*hop+hop-1 for a filter that reaches H back and H forward;
  // stored with `lead` = longest / 2 samples before the first output
  const int lead = longest / 2;
  const int batch = 8;   // blocks per FFT call: enough to vectorise, and few enough for the cache
  Vec work(size_t(batch) * block);
  CVec spec(size_t(blocks) * bins), prod(size_t(batch) * bins);
  for (int b0 = 0; b0 < blocks; b0 += batch) {
    const int count = std::min(batch, blocks - b0);
    std::fill(work.begin(), work.end(), 0.0);
    for (int b = 0; b < count; ++b) {
      // MATLAB reads one sample beyond the centre of the filter: output i is centred on i + 1
      const long from = long(b0 + b) * hop - lead + 1;
      for (int i = 0; i < block; ++i)
        if (from + i >= 0 && from + i < len) work[size_t(b) * block + i] = y[from + i];
    }
    rfft_many(work.data(), &spec[size_t(b0) * bins], block, count);
  }

  std::vector<Vec> found(frames);
  std::vector<int> run(frames, 0);
  Vec sum(frames, 0.0), filt(block), filtered(len);
  auto close_run = [&](int i) {
    if (run[i] >= 10) found[i].push_back(sum[i] / run[i]);
    run[i] = 0;
    sum[i] = 0;
  };
  Contours c;
  CVec h(bins);
  for (int ch = 1; ch + 1 < nch; ++ch) {  // the first and last channel never count
    const double f = bounds[ch];
    const int half = int(std::round(fs / f * 2));
    const Vec w = nuttall(2 * half + 1);
    std::fill(filt.begin(), filt.end(), 0.0);
    // zero-phase placement: centre at sample 0
    for (int i = -half; i <= half; ++i)
      filt[(i + block) % block] = w[i + half] * std::cos(2 * kPi * f * i / fs);
    rfft_many(filt.data(), h.data(), block, 1);
    for (int b0 = 0; b0 < blocks; b0 += batch) {
      const int count = std::min(batch, blocks - b0);
      const cd* s = &spec[size_t(b0) * bins];
      for (int b = 0; b < count; ++b)
        for (int k = 0; k < bins; ++k) prod[size_t(b) * bins + k] = s[size_t(b) * bins + k] * h[k].real();  // even filter: real spectrum
      irfft_many(prod.data(), work.data(), block, count);
      for (int b = 0; b < count; ++b) {
        const double* o = &work[size_t(b) * block + lead];
        std::copy(o, o + std::min(hop, len - (b0 + b) * hop), &filtered[size_t(b0 + b) * hop]);
      }
    }
    if (!c.compute(filtered.data(), len, fs, t)) {
      for (int i = 0; i < frames; ++i) close_run(i);
      continue;
    }
    const double hi = f * 1.1, lo = f * 0.9;
    for (int i = 0; i < frames; ++i) {
      const double v = (c.f0[0][i] + c.f0[1][i] + c.f0[2][i] + c.f0[3][i]) / 4;
      if (v > hi || v < lo || v > f0_ceil || v < f0_floor || !(v > 0)) close_run(i);
      else { ++run[i]; sum[i] += v; }
    }
  }
  for (int i = 0; i < frames; ++i) close_run(i);
  return found;
}

// Refiner for one F0 at up to 7 frame times. The rotators of the spectral bins are the same for all of them, so they
// are computed once, and the windows of all frames advance together.
struct SharedRefiner {
  static const int kMost = 7;
  Refiner r;
  int half = 0, len = 0, harmonics = 0, stride = 0;
  double f0 = 0;
  int bins[6];
  Vec cosine, sine, window;   // harmonics x len, harmonics x len, frames x len

  void prepare(double f) {
    f0 = f;
    half = int(std::ceil(3 * r.fs / f0 / 2));
    len = 2 * half + 1;
    r.n = pow2_at_least(len) * 2;
    harmonics = int(std::min(std::floor(r.fs / 2 / f0), 6.0));
    stride = (len + 3) / 4 * 4;
    cosine.resize(size_t(6) * stride);
    sine.resize(cosine.size());
    window.resize(size_t(kMost) * stride);
    for (int h = 0; h < harmonics; ++h) {
      bins[h] = int(std::round(f0 * r.n / r.fs * (h + 1)));
      const double turn = 2 * kPi * bins[h] / r.n, c4 = std::cos(turn * 4), s4 = std::sin(turn * 4);
      double c[4], s[4], *pc = &cosine[size_t(h) * stride], *ps = &sine[size_t(h) * stride];
      for (int j = 0; j < 4; ++j) {
        c[j] = std::cos(turn * j);
        s[j] = std::sin(turn * j);
      }
      for (int i = 0; i < stride; i += 4)
        for (int j = 0; j < 4; ++j) {
          pc[i + j] = c[j];
          ps[i + j] = s[j];
          const double next = c[j] * c4 - s[j] * s4;
          s[j] = c[j] * s4 + s[j] * c4;
          c[j] = next;
        }
    }
  }

  // Refined F0 and score at the times t[0..count-1]
  void run(const double* t, int count, double* refined, double* score) {
    const double fs = r.fs, span = len / fs, step = 2 * kPi / fs / span;
    double re[kMost] = {}, im[kMost] = {}, first[kMost];
    bool plain[kMost];
    for (int s = 0; s < count; ++s) {
      first[s] = std::round((t[s] + (0 - half) / fs) * fs + r.tie);
      // consecutive sample positions, unless rounding is near a tie
      const double u = t[s] * fs + r.tie;
      plain[s] = std::abs(u - std::floor(u) - 0.5) > 1e-6;
      const double start = 2 * kPi * ((first[s] - 1) / fs - t[s]) / span;
      re[s] = std::cos(start);
      im[s] = std::sin(start);
    }
    const double br = std::cos(step), bi = std::sin(step);
    double* w = window.data();
    for (int i = 0; i < len; ++i)
      for (int s = 0; s < kMost; ++s) {
        w[size_t(s) * stride + i] = re[s];
        const double next = re[s] * br - im[s] * bi;
        im[s] = re[s] * bi + im[s] * br;
        re[s] = next;
      }
    for (int s = 0; s < count; ++s) {
      if (plain[s]) apply(int(first[s]) - 1, &w[size_t(s) * stride]);
      else r.frame(t[s], f0);
      double num = 0, den = 0, var = 0;
      for (int h = 0; h < harmonics; ++h) {
        double amp, freq;
        bin(h, amp, freq);
        num += amp * freq;
        den += amp * (h + 1);
        var += std::abs((freq / (h + 1) - f0) / f0);
      }
      refined[s] = num / den;
      score[s] = 1 / (0.000000000001 + var / harmonics);
    }
  }

  // Signal from sample `from` times the window with cosine c, and times the derivative of the window
  void apply(int from, const double* c) {
    r.w.resize(len + 2);
    r.main.resize(len);
    r.diff.resize(len);
    double *w = r.w.data(), *m = r.main.data(), *d = r.diff.data();
    w[0] = w[len + 1] = 0;
    for (int i = 0; i < len; ++i) w[i + 1] = 0.42 + 0.5 * c[i] + 0.08 * (2 * c[i] * c[i] - 1);
    const int last = int(r.x.size());
    const double* x = r.x.data() + from;
    if (from < 0 || from + len > last) {
      r.idx.resize(len);
      for (int i = 0; i < len; ++i) r.idx[i] = r.x[clamp_index(from + i, last)];
      x = r.idx.data();
    }
    for (int i = 0; i < len; ++i) {
      m[i] = x[i] * w[i + 1];
      d[i] = x[i] * (-((w[i + 1] - w[i]) + (w[i + 2] - w[i + 1])) / 2);
    }
  }

  // As Refiner::bin(), with the stored rotators
  void bin(int h, double& amplitude, double& frequency) const {
    const double *a = r.main.data(), *b = r.diff.data(), *c = &cosine[size_t(h) * stride], *s = &sine[size_t(h) * stride];
    double mr[4] = {}, mi[4] = {}, dr[4] = {}, di[4] = {};
    int i = 0;
    for (; i + 4 <= len; i += 4)
      for (int j = 0; j < 4; ++j) {
        mr[j] += a[i + j] * c[i + j];
        mi[j] -= a[i + j] * s[i + j];
        dr[j] += b[i + j] * c[i + j];
        di[j] -= b[i + j] * s[i + j];
      }
    for (int j = 0; i < len; ++i, ++j) {
      mr[j] += a[i] * c[i];
      mi[j] -= a[i] * s[i];
      dr[j] += b[i] * c[i];
      di[j] -= b[i] * s[i];
    }
    const double re = mr[0] + mr[1] + mr[2] + mr[3], im = mi[0] + mi[1] + mi[2] + mi[3];
    const double dre = dr[0] + dr[1] + dr[2] + dr[3], dim = di[0] + di[1] + di[2] + di[3];
    const double power = re * re + im * im;
    amplitude = std::sqrt(power);
    frequency = double(bins[h]) / r.n * r.fs + (re * dim - im * dre) / power * r.fs / 2 / kPi;
  }
};

// Candidates of the 3 frames on either side are added to each frame, then refined and scored
Cands refine(const Vec& y, double fs, const Vec& t, const std::vector<Vec>& found, double f0_floor,
             double f0_ceil) {
  const int frames = int(t.size());
  size_t most = 0, total = 0;
  for (const auto& f : found) {
    most = std::max(most, f.size());
    total += f.size();
  }
  Cands c;
  c.start.reserve(size_t(frames) + 1);
  c.f0.reserve(7 * total + 8 * size_t(frames));   // an upper limit; what is not used does not occupy memory
  c.score.reserve(c.f0.capacity());
  // Frames that still get candidates: i is complete after the turn of i + 3. Those of `from` are followed by zeros
  // unless there are `most` of them, and so are frames near the ends.
  Vec open_f0[7], open_score[7];
  auto add = [&](int i, double f, double s) {
    Vec& v = open_f0[i % 7];
    if (f == 0 && !v.empty() && v.back() == 0) return;
    v.push_back(f);
    open_score[i % 7].push_back(s);
  };
  auto close = [&](int i) {
    if (i + 3 >= frames || open_f0[i % 7].empty()) add(i, 0, 0);
    c.f0.insert(c.f0.end(), open_f0[i % 7].begin(), open_f0[i % 7].end());
    c.score.insert(c.score.end(), open_score[i % 7].begin(), open_score[i % 7].end());
    c.start.push_back(c.f0.size());
    open_f0[i % 7].clear();
    open_score[i % 7].clear();
  };
  for (int i = 0; i < std::min(3, frames); ++i) add(i, 0, 0);
  SharedRefiner r{Refiner{y, fs, 0.001}};
  for (int from = 0; from < frames; ++from) {
    const int a = std::max(0, from - 3), count = std::min(frames - 1, from + 3) - a + 1;
    for (size_t j = 0; j < found[from].size(); ++j) {
      double refined[7], score[7];
      r.prepare(found[from][j]);
      r.run(&t[a], count, refined, score);
      for (int k = 0; k < count; ++k) {
        if (refined[k] < f0_floor || refined[k] > f0_ceil || score[k] < 2.5) refined[k] = score[k] = 0;
        add(a + k, refined[k], score[k]);
      }
    }
    if (found[from].size() < most)
      for (int k = 0; k < count; ++k) add(a + k, 0, 0);
    if (from >= 3) close(from - 3);
  }
  for (int i = std::max(0, frames - 3); i < frames; ++i) close(i);
  return c;
}

// Sets candidates without a similar one in the frame before or after to 0
Cands remove_unreliable(Cands c) {
  if (c.frames() < 1) return c;
  Vec before(c.col(0), c.col(0) + c.rows(0)), now;   // as they were before any were set to 0
  for (int i = 1; i + 1 < c.frames(); ++i) {
    now.assign(c.col(i), c.col(i) + c.rows(i));
    for (size_t j = 0; j < now.size(); ++j) {
      const double ref = now[j];
      if (ref == 0) continue;
      double e1, e2;
      select_best(ref, c.col(i + 1), c.rows(i + 1), 1, &e1);
      select_best(ref, before.data(), int(before.size()), 1, &e2);
      if (std::fmin(e1, e2) > 0.05) c.f0[c.start[i] + j] = c.score[c.start[i] + j] = 0;
    }
    before.swap(now);
  }
  return c;
}

struct Section { int st, ed; Vec f0; };  // 0-based inclusive frame range and its F0
// Voiced stretches; the first and last frame count as unvoiced
std::vector<Section> sections(const Vec& f0) {
  std::vector<Section> s;
  const int n = int(f0.size());
  for (int i = 1; i + 1 < n; ++i)
    if (f0[i] != 0) {
      const int st = i;
      while (i + 2 < n && f0[i + 1] != 0) ++i;
      s.push_back({st, i, Vec(f0.begin() + st, f0.begin() + i + 1)});
    }
  return s;
}

// ExtendF0: follow the candidates from `origin` in direction `shift`; returns the values visited
Vec extend(double from, int origin, int last, int shift, const Cands& c, int& reached) {
  Vec v;
  reached = origin;
  for (int i = origin, misses = 0; shift > 0 ? i <= last : i >= last; i += shift) {
    const double f = select_best(from, c.col(i + shift), c.rows(i + shift), 0.18);
    v.push_back(f);
    if (f != 0) { from = f; misses = 0; reached = i + shift; }
    else if (++misses == 4) break;
  }
  return v;
}

double search_score(double f0, const Cands& c, int i) {
  double score = 0;
  const double *f = c.col(i), *s = &c.score[c.start[i]];
  for (int j = 0; j < c.rows(i); ++j)
    if (f0 == f[j] && score < s[j]) score = s[j];
  return score;
}

// FixStep3 + MergeF0. Sections are stored sparsely, not as sections x frames.
Vec extend_and_merge(const Vec& f0, const Cands& c) {
  const int n = int(f0.size());
  std::vector<Section> kept;
  for (auto& s : sections(f0)) {
    int ed, st;
    const Vec fwd = extend(s.f0.back(), s.ed, std::min(n - 2, s.ed + 100), 1, c, ed);
    const Vec back = extend(s.f0.front(), s.st, std::max(1, s.st - 100), -1, c, st);
    Vec v(back.rend() - (s.st - st), back.rend());
    v.insert(v.end(), s.f0.begin(), s.f0.end());
    v.insert(v.end(), fwd.begin(), fwd.begin() + (ed - s.ed));
    double mean = 0;
    for (double x : v) mean += x;
    mean /= v.size();
    if (2200 / mean < ed - st) kept.push_back({st, ed, v});
  }
  if (kept.empty()) return f0;
  std::stable_sort(kept.begin(), kept.end(), [](const Section& a, const Section& b) { return a.st < b.st; });
  Vec out(n, 0.0);
  int st1 = kept[0].st, ed1 = kept[0].ed;
  std::copy(kept[0].f0.begin(), kept[0].f0.end(), out.begin() + st1);
  for (size_t k = 1; k < kept.size(); ++k) {
    const Section& s = kept[k];
    int from = s.st;
    if (s.st > ed1) {
      st1 = s.st;
    } else {
      if (st1 <= s.st && ed1 >= s.ed) continue;
      double score1 = 0, score2 = 0;
      for (int i = s.st; i <= ed1; ++i) {
        score1 += search_score(out[i], c, i);
        score2 += search_score(s.f0[i - s.st], c, i);
      }
      if (score1 > score2) from = ed1;
    }
    for (int i = from; i <= s.ed; ++i) out[i] = s.f0[i - s.st];
    ed1 = s.ed;
  }
  return out;
}

Vec fix_contour(const Cands& c) {
  const int n = c.frames();
  Vec base(n);
  for (int i = 0; i < n; ++i) {   // max() skips NaN and takes the first maximum
    int best = -1;
    const double* s = &c.score[c.start[i]];
    for (int j = 0; j < c.rows(i); ++j)
      if (!std::isnan(s[j]) && (best < 0 || s[j] > s[best])) best = j;
    base[i] = c.col(i)[std::max(best, 0)];
  }
  Vec f = base;   // step 1: remove jumps
  f[0] = 0;
  if (n > 1) f[1] = 0;
  for (int i = 2; i < n; ++i) {
    if (base[i] == 0) continue;
    const double ref = base[i - 1] * 2 - base[i - 2];
    if (std::abs((base[i] - ref) / ref) > 0.008 && std::abs((base[i] - base[i - 1]) / base[i - 1]) > 0.008) f[i] = 0;
  }
  for (const auto& s : sections(f))   // step 2: remove short sections
    if (s.ed - s.st < 6) std::fill(f.begin() + s.st, f.begin() + s.ed + 1, 0.0);
  f = extend_and_merge(f, c);         // step 3
  const auto secs = sections(f);      // step 4: bridge short gaps
  for (size_t k = 0; k + 1 < secs.size(); ++k) {
    const int gap = secs[k + 1].st - secs[k].ed - 1;
    if (gap >= 9) continue;
    // the original adds and subtracts 1 Hz here, where indices were probably meant; kept
    const double b0 = secs[k].f0.back() + 1, b1 = secs[k + 1].f0.front() - 1, slope = (b1 - b0) / (gap + 1);
    for (int j = 1; j <= gap; ++j) f[secs[k].ed + j] = b0 + slope * j;
  }
  return f;
}

// Zero-phase second-order smoothing of each voiced section, continued by its end values.
// The filter forgets its start within 300 samples (0.875^300 < 1e-17), so longer padding changes nothing.
Vec smooth_contour(const Vec& f0) {
  const double b0 = 0.0078202080334971724, b1 = 0.015640416066994345, b2 = 0.0078202080334971724;
  const double a1 = -1.7347257688092754, a2 = 0.76600660094326412;
  const int pad = 300, n = int(f0.size());
  Vec padded(n + 2, 0.0), out = f0;   // the original pads too, so its first and last frame do count
  std::copy(f0.begin(), f0.end(), padded.begin() + 1);
  for (const auto& s : sections(padded)) {
    Vec v(pad, s.f0.front());
    v.insert(v.end(), s.f0.begin(), s.f0.end());
    v.insert(v.end(), pad, s.f0.back());
    for (int pass = 0; pass < 2; ++pass) {
      double z0 = 0, z1 = 0;
      for (double& x : v) {
        const double in = x, y = b0 * in + z0;
        z0 = b1 * in + z1 - a1 * y;
        z1 = b2 * in - a2 * y;
        x = y;
      }
      std::reverse(v.begin(), v.end());
    }
    std::copy(v.begin() + pad, v.end() - pad, out.begin() + s.st - 1);
  }
  return out;
}
}  // namespace

F0 harvest(const Signal& x, double fs, double f0_floor, double f0_ceil, double frame_period) {
  const double duration = x.size() / fs, floor_adj = f0_floor * 0.9, ceil_adj = f0_ceil * 1.1;
  const Vec t = colon(0, 0.001, duration);
  const int nch = int(std::ceil(std::log2(ceil_adj / floor_adj) * 40));
  Vec bounds(nch);
  for (int i = 0; i < nch; ++i) bounds[i] = floor_adj * std::pow(2.0, (i + 1) / 40.0);

  Vec y;
  double actual_fs = fs;
  if (fs > 8000) {
    const int r = int(std::round(fs / 8000)), blocks = int(std::ceil(140.0 / r));
    const Vec d = decimate3(x, r, blocks * r);
    y.assign(d.begin() + blocks, d.end() - blocks);
    actual_fs = fs / r;
  } else {
    y.assign(x.begin(), x.end());
  }
  remove_mean(y);

  const auto found = raw_candidates(y, actual_fs, bounds, t, f0_floor, f0_ceil);
  const Vec contour = fix_contour(remove_unreliable(refine(y, actual_fs, t, found, f0_floor, f0_ceil)));
  const Vec smooth = smooth_contour(contour);

  F0 out;
  out.t = colon(0, frame_period / 1000, duration);
  for (double at : out.t) {
    const int i = int(std::min(double(smooth.size()) - 1, std::round(at * 1000)));
    out.f0.push_back(smooth[i]);
    out.vuv.push_back(contour[i] != 0);
  }
  return out;
}

// ---- Dio -----------------------------------------------------------------------------------

namespace {
double select_best_dio(double current, double past, const double* c, int n, double allowed) {
  const double ref = (current * 3 - past) / 2;
  double best = c[0], err = std::abs(ref - c[0]);
  for (int i = 1; i < n; ++i) {
    const double e = std::abs(ref - c[i]);
    if (e < err) { err = e; best = c[i]; }
  }
  return std::abs(1 - best / ref) > allowed ? 0 : best;
}

// Position of max(nuttall(4 * h)). The two middle samples are equal in theory, so rounding in MATLAB's
// matrix product decides between them; the cases where the second one wins are tabulated from R2025b.
int nuttall_peak(int h) {
  for (int k : {1, 3, 4, 5, 6, 8, 12, 19, 37, 43, 46}) if (k == h) return 2 * h + 1;
  return 2 * h;
}
}

F0 dio(const Signal& x, double fs, double f0_floor, double f0_ceil, double frame_period,
       double channels_in_octave, double target_fs, double allowed_range) {
  F0 out;
  out.t = colon(0, frame_period / 1000, x.size() / fs);
  const int frames = int(out.t.size());
  const int nch = int(std::ceil(std::log2(f0_ceil / f0_floor) * channels_in_octave));
  Vec y;
  double afs = fs;
  if (fs >= target_fs) {
    const int r = int(std::round(fs / target_fs));
    y = decimate3(x, r);
    afs = fs / r;
  } else {
    y.assign(x.begin(), x.end());
  }
  remove_mean(y);
  const int len = int(y.size());

  const int n = pow2_at_least(len + std::round(afs / f0_floor / 2) * 4), cut = int(std::round(afs / 50));
  Vec low = hanning(2 * cut + 1), kernel(n, 0.0);
  double total = 0;
  for (double v : low) total += v;
  if (2 * cut + 1 > n) throw std::invalid_argument("signal too short for DIO");
  for (int i = -cut; i <= cut; ++i) kernel[(i + n) % n] = -low[i + cut] / total + (i == 0);
  CVec spec = rfft(y, n);
  const CVec k = rfft(kernel, n);
  for (size_t i = 0; i < spec.size(); ++i) spec[i] *= k[i];

  struct Cand { double f0, score; };
  std::vector<Cand> cand(size_t(nch) * frames);
  Contours c;
  for (int ch = 0; ch < nch; ++ch) {
    const double bound = f0_floor * std::pow(2.0, (ch + 1) / channels_in_octave);
    const int half = int(std::round(afs / bound / 2));
    if (half < 1) throw std::invalid_argument("f0_ceil is too high for the sampling rate used by DIO");
    CVec s = rfft(nuttall(4 * half), n);
    for (size_t i = 0; i < s.size(); ++i) s[i] *= spec[i];
    Vec f = irfft(s, n);
    const int bias = nuttall_peak(half);
    if (bias + len > n) throw std::invalid_argument("signal too short for DIO");
    const bool usable = c.compute(&f[bias], len, afs, out.t);
    for (int i = 0; i < frames; ++i) {
      double m = 0, sd = 1000;
      if (usable) {
        for (auto& v : c.f0) m += v[i];
        m /= 4;
        sd = 0;
        for (auto& v : c.f0) sd += (v[i] - m) * (v[i] - m);
        sd = std::sqrt(sd / 3);
      }
      if (m > bound || m < bound / 2 || m > f0_ceil || m < f0_floor) m = 0;
      if (m == 0) sd = 100000;
      cand[size_t(i) * nch + ch] = {m, std::exp(-(sd / std::max(0.0000001, m)))};
    }
  }
  Vec f0c(cand.size());
  for (int i = 0; i < frames; ++i) {
    auto at = cand.begin() + size_t(i) * nch;
    std::stable_sort(at, at + nch, [](const Cand& a, const Cand& b) { return a.score > b.score; });
    for (int j = 0; j < nch; ++j) f0c[size_t(i) * nch + j] = at[j].f0;
  }
  auto col = [&](int i) { return &f0c[size_t(i) * nch]; };

  // FixF0Contour
  const int vrm = int(std::round(1 / (frame_period / 1000) / f0_floor)) * 2 + 1, hw = (vrm - 1) / 2;
  if (frames <= vrm) throw std::invalid_argument("signal too short for DIO");
  Vec base(frames);
  for (int i = vrm; i < frames - vrm; ++i) base[i] = col(i)[0];
  Vec s1 = base;
  for (int i = vrm - 1; i < frames; ++i)
    if (i > 0 && std::abs((base[i] - base[i - 1]) / (0.000001 + base[i])) > allowed_range) s1[i] = 0;
  Vec f = s1;
  for (int i = hw; i < frames - hw; ++i)
    for (int j = -hw; j <= hw; ++j)
      if (s1[i + j] == 0) { f[i] = 0; break; }

  // the frames before each section start and at each section end, 1-based as in the original
  std::vector<int> edge{0};
  for (int i = 0; i + 1 < frames; ++i)
    if ((f[i] != 0) != (f[i + 1] != 0)) edge.push_back(i + 1);
  edge.push_back(frames - 1);
  std::vector<std::pair<int, int>> sec;   // the ends are always unvoiced, so sections alternate from edge[1]
  for (size_t i = 1; i + 2 < edge.size(); i += 2) sec.push_back({1 + edge[i], edge[i + 1]});

  auto at = [&](int i) -> double& { return f[i - 1]; };
  for (size_t i = 0; i < sec.size(); ++i) {
    const int limit = i + 1 == sec.size() ? frames - 1 : sec[i + 1].first;
    for (int j = sec[i].second; j <= limit; ++j)
      if ((at(j + 1) = select_best_dio(at(j), at(j - 1), col(j), nch, allowed_range)) == 0) break;
  }
  for (size_t i = sec.size(); i-- > 0;) {
    const int limit = i == 0 ? 2 : sec[i - 1].second;
    for (int j = sec[i].first; j >= limit; --j)
      if ((at(j - 1) = select_best_dio(at(j), at(j + 1), col(j - 2), nch, allowed_range)) == 0) break;
  }
  out.f0 = f;
  for (double v : f) out.vuv.push_back(v != 0);
  return out;
}

// ---- StoneMask -----------------------------------------------------------------------------

Vec stonemask(const Signal& x, double fs, const Vec& t, const Vec& f0) {
  Vec out = f0;
  Refiner r{x, fs, 0};
  auto weighted = [&](double f, int harmonics) {
    double num = 0, den = 0;
    for (int k = 1; k <= harmonics; ++k) {
      double amp, freq;
      r.bin(int(std::round(f * r.n / fs * k)), amp, freq);
      num += amp * freq;
      den += amp * k;
    }
    return num / den;
  };
  for (size_t i = 0; i < t.size(); ++i) {
    if (f0[i] == 0) continue;
    r.frame(t[i], f0[i]);
    double v = weighted(f0[i], 2);
    v = v < 0 ? 0 : std::isnan(v) ? v : weighted(v, 6);
    if (std::abs(v - f0[i]) / f0[i] <= 0.2) out[i] = v;   // NaN (digital silence) keeps the input F0
  }
  return out;
}
}
