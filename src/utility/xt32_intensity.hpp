/************************************************************************************************
  Intensity correction of one Hesai PandarXT-32 unit (motiv patch): the "intensity" block of its
  lidar_calib unit file (driver/xt32_unit_path), applied to each whole scan after its geometry (the
  unit file's base, model and mount mask), so that a surface reads the same from any distance, ring,
  angle and unit.

  A port of lidar_calib's lcal/xt32/intensity.py, operation by operation:
    I' = I exp(-(unit_log + ring_gain_log[ring] + f(log r) + log max(cos, cos_min)))
  rounded to 0.1 and kept within 0.1 ... 255, the raw reflectivity's range, so that tools that read
  intensity as 8 bits read it as before; a point with I = 0 keeps it.
  f: piecewise linear in log range on range_nodes_m (range_log), constant outside (numpy's interp);
  cos = |n . P| / (|n| |P|), with the surface normal of the scan's own range image,
    n = (P[c + k] - P[c - k]) x (P[r + 1] - P[r - 1])   (k = columns_each_side, c the column, r the ring),
  kept when both triples (P[c - k], P, P[c + k]) and (P[r - 1], P, P[r + 1]) are on a line within
  line_tol_m + line_tol_range |P| and both pairs span less than max_span_range |P|; without one,
  log cos = missing_log.
  Columns: the published order (time, the rings rising in each column), a new column where the ring does
  not grow, so single return only: a multiple-return scan is corrected with missing_log everywhere.
  Columns do not wrap around the scan's ends. A point at the origin (masked, or without a return) is
  nobody's neighbour and keeps its intensity.
  The normal's tests use +, -, *, / and sqrt in numpy's order, so the driver and the tool make the same
  decisions; log and exp may differ in the last bit.
  Fitted on TLS surfaces of three sites with the Robin-20 and the MK3-20 (2026-12-21/23).
************************************************************************************************/
#ifndef HESAI_ROS_XT32_INTENSITY_HPP_
#define HESAI_ROS_XT32_INTENSITY_HPP_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <sstream>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

class Xt32Intensity
{
public:
  static constexpr int kRings = 32;

  // Reads the unit file's "intensity" block; absent or null leaves the correction off. Returns false and
  // fills error, naming the key, for a block lidar_calib would refuse.
  bool Load(const YAML::Node& b, std::string& error)
  {
    enabled_ = false;
    if (!b || b.IsNull()) return true;
    if (!b.IsMap()) return Fail(error, "intensity is not a block of values");
    if (!Number(b["unit_log"], unit_log_)) return Fail(error, "intensity.unit_log is not a number");
    std::vector<double> gain;
    if (!Numbers(b["ring_gain_log"], gain) || gain.size() != kRings)
      return Fail(error, "intensity.ring_gain_log needs 32 values");
    std::copy(gain.begin(), gain.end(), gain_.begin());
    std::vector<double> nodes;
    if (!Numbers(b["range_nodes_m"], nodes)) return Fail(error, "intensity.range_nodes_m is not a list of numbers");
    if (!Numbers(b["range_log"], range_log_) || range_log_.size() != nodes.size())
      return Fail(error, "intensity.range_log needs " + std::to_string(nodes.size()) + " values");
    bool ascending = nodes.size() >= 2 && nodes[0] > 0;
    for (size_t j = 1; j < nodes.size(); ++j) ascending = ascending && nodes[j] > nodes[j - 1];
    if (!ascending) return Fail(error, "intensity.range_nodes_m needs two or more positive, strictly ascending values");
    log_nodes_.resize(nodes.size());
    for (size_t j = 0; j < nodes.size(); ++j) log_nodes_[j] = std::log(nodes[j]);
    const YAML::Node inc = b["incidence"];
    if (!inc || !inc.IsMap() || !inc["model"] || !inc["model"].IsScalar() || inc["model"].Scalar() != "lambert")
      return Fail(error, "intensity.incidence.model is lambert");
    if (!Number(inc["cos_min"], cos_min_) || !(cos_min_ > 0 && cos_min_ <= 1))
      return Fail(error, "intensity.incidence.cos_min is in (0, 1]");
    if (!Number(inc["missing_log"], missing_log_) || !(missing_log_ <= 0))
      return Fail(error, "intensity.incidence.missing_log is a number <= 0");
    const YAML::Node nrm = inc["normal"];
    if (!nrm || !nrm.IsMap()) return Fail(error, "intensity.incidence.normal is not a block of values");
    double k = 0;
    if (!Number(nrm["columns_each_side"], k) || k != std::floor(k) || k < 1 || k > 20)
      return Fail(error, "intensity.incidence.normal.columns_each_side is a whole number from 1 to 20");
    columns_ = static_cast<int>(k);
    if (!Number(nrm["line_tol_m"], tol_m_) || tol_m_ < 0)
      return Fail(error, "intensity.incidence.normal.line_tol_m is a number >= 0");
    if (!Number(nrm["line_tol_range"], tol_r_) || tol_r_ < 0)
      return Fail(error, "intensity.incidence.normal.line_tol_range is a number >= 0");
    if (!Number(nrm["max_span_range"], span_r_) || span_r_ < 0)
      return Fail(error, "intensity.incidence.normal.max_span_range is a number >= 0");
    enabled_ = true;
    return true;
  }

  bool Enabled() const { return enabled_; }

  std::string Describe() const
  {
    std::ostringstream s;
    s << "intensity: unit_log " << unit_log_ << ", " << log_nodes_.size() << " range nodes, Lambert (scan normal, "
      << columns_ << " columns each side)";
    return s.str();
  }

  // One scan, in place: x, y, z as published (metres, sensor frame), ring, intensity (raw in, corrected out), n
  // points in the published order. normals false for a multiple-return scan. Returns the points given a normal.
  size_t Apply(const float* x, const float* y, const float* z, const uint16_t* ring, float* intensity, size_t n,
               bool normals) const
  {
    if (!enabled_ || n == 0) return 0;
    std::vector<double> c(n, std::nan(""));
    size_t with = normals ? Cosines(x, y, z, ring, n, c) : 0;
    for (size_t i = 0; i < n; ++i) {
      const double px = x[i], py = y[i], pz = z[i];
      const double rr2 = px * px + py * py + pz * pz;
      if (!(rr2 > 0) || !std::isfinite(rr2)) continue;
      const double rho = std::sqrt(rr2);
      const double lc = std::isnan(c[i]) ? missing_log_ : std::log(std::max(c[i], cos_min_));
      const int r = ring[i] < kRings - 1 ? ring[i] : kRings - 1;
      const double corr = ((unit_log_ + gain_[r]) + Interp(std::log(rho))) + lc;
      const double raw = intensity[i];
      if (!(raw > 0)) continue;   // a point without reflectivity keeps it
      // Rounded to 0.1 and kept within 0.1 ... 255, the raw reflectivity's range: tools that take intensity as 8 bits
      // read it as before, and it has a few thousand values at most.
      const double v = std::nearbyint(raw * std::exp(-corr) * 10.0) / 10.0;
      intensity[i] = static_cast<float>(std::min(std::max(v, 0.1), 255.0));
    }
    return with;
  }

  // The incidence cosine of every point (NaN without a normal): lcal/xt32/intensity.py Intensity.cos
  size_t Cosines(const float* xf, const float* yf, const float* zf, const uint16_t* ring, size_t n,
                 std::vector<double>& out) const
  {
    std::vector<int64_t> col(n);
    col[0] = 0;
    for (size_t i = 1; i < n; ++i) col[i] = col[i - 1] + (ring[i] <= ring[i - 1] ? 1 : 0);
    const int64_t ncol = col[n - 1] + 1;
    std::vector<double> x(n), y(n), z(n), rho(n);
    std::vector<char> have(n);
    std::vector<int64_t> grid(static_cast<size_t>(ncol) * kRings, -1);
    for (size_t i = 0; i < n; ++i) {
      x[i] = xf[i];
      y[i] = yf[i];
      z[i] = zf[i];
      const double rr2 = x[i] * x[i] + y[i] * y[i] + z[i] * z[i];
      rho[i] = std::sqrt(rr2);
      have[i] = rr2 > 0 && ring[i] < kRings;
      if (have[i]) grid[static_cast<size_t>(col[i]) * kRings + ring[i]] = static_cast<int64_t>(i);
    }
    auto nb = [&](size_t i, int64_t dc, int dr) -> int64_t {
      const int64_t cc = col[i] + dc;
      const int rr = static_cast<int>(ring[i]) + dr;
      if (cc < 0 || cc >= ncol || rr < 0 || rr >= kRings) return -1;
      return grid[static_cast<size_t>(cc) * kRings + rr];
    };
    size_t with = 0;
    for (size_t i = 0; i < n; ++i) {
      if (!have[i]) continue;
      const int64_t L = nb(i, -columns_, 0), R = nb(i, columns_, 0), U = nb(i, 0, -1), D = nb(i, 0, 1);
      if (L < 0 || R < 0 || U < 0 || D < 0) continue;
      const double px = x[i], py = y[i], pz = z[i], r = rho[i];
      const double tol = tol_m_ + tol_r_ * r;
      const double span = span_r_ * r;
      double hx, hy, hz, hn, eh, vx, vy, vz, vn, ev;
      Line(x, y, z, L, R, px, py, pz, hx, hy, hz, hn, eh);
      Line(x, y, z, U, D, px, py, pz, vx, vy, vz, vn, ev);
      const double nx = hy * vz - hz * vy, ny = hz * vx - hx * vz, nz = hx * vy - hy * vx;
      const double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
      if (hn > 0 && vn > 0 && hn < span && vn < span && eh < tol && ev < tol && nn > 0) {
        out[i] = std::abs(nx * px + ny * py + nz * pz) / (nn * r);
        ++with;
      }
    }
    return with;
  }

private:
  static bool Fail(std::string& error, const std::string& what)
  {
    error = what;
    return false;
  }
  static bool Number(const YAML::Node& n, double& v)
  {
    if (!n || !n.IsScalar()) return false;
    try {
      v = n.as<double>();
    } catch (const std::exception&) {
      return false;
    }
    return std::isfinite(v);
  }
  static bool Numbers(const YAML::Node& n, std::vector<double>& v)
  {
    v.clear();
    if (!n || !n.IsSequence()) return false;
    for (const auto& e : n) {
      double d = 0;
      if (!Number(e, d)) return false;
      v.push_back(d);
    }
    return true;
  }

  // |b - a| and the distance of P from the line a -> b, as lcal's line()
  static void Line(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z, int64_t a,
                   int64_t b, double px, double py, double pz, double& hx, double& hy, double& hz, double& hn, double& e)
  {
    hx = x[b] - x[a];
    hy = y[b] - y[a];
    hz = z[b] - z[a];
    hn = std::sqrt(hx * hx + hy * hy + hz * hz);
    const double ax = px - x[a], ay = py - y[a], az = pz - z[a];
    const double cx = ay * hz - az * hy, cy = az * hx - ax * hz, cz = ax * hy - ay * hx;
    e = std::sqrt(cx * cx + cy * cy + cz * cz) / (hn > 0 ? hn : 1.0);
  }

  // numpy's interp on (log_nodes_, range_log_): constant outside, the node's value on a node
  double Interp(double v) const
  {
    const size_t m = log_nodes_.size();
    if (std::isnan(v)) return v;
    if (v < log_nodes_[0]) return range_log_[0];
    if (v >= log_nodes_[m - 1]) return range_log_[m - 1];
    const size_t j = static_cast<size_t>(std::upper_bound(log_nodes_.begin(), log_nodes_.end(), v) - log_nodes_.begin()) - 1;
    if (log_nodes_[j] == v) return range_log_[j];
    const double slope = (range_log_[j + 1] - range_log_[j]) / (log_nodes_[j + 1] - log_nodes_[j]);
    return slope * (v - log_nodes_[j]) + range_log_[j];
  }

  bool enabled_ = false;
  double unit_log_ = 0, cos_min_ = 0.1, missing_log_ = 0, tol_m_ = 0, tol_r_ = 0, span_r_ = 0;
  int columns_ = 3;
  std::array<double, kRings> gain_{};
  std::vector<double> log_nodes_, range_log_;
};

#endif  // HESAI_ROS_XT32_INTENSITY_HPP_
