/************************************************************************************************
  Calibration of one Hesai PandarXT-32 unit (motiv patch): its lidar_calib unit file (format
  lidar_calib/xt32-unit/1, JSON), applied to every decoded point before it is published. Its optional
  intensity block is applied to each whole scan afterwards (utility/xt32_intensity.hpp).

  A port of lidar_calib's offline tool (`lidar_calib xt32 apply`: lcal/xt32/base.py Base.apply, then
  lcal/xt32/model.py apply_to_points, then the mount mask), operation by operation and in numpy's order,
  so the driver publishes the cloud the tool writes:
    base, per point of ring r (0 = top):
      1. firing time: rotation about z by -2 pi hz 1.512 us (r - 15.5) firing_scale (- firing_da_rad);
      2. optical centre: the point is O + d t with |O + d t| = distance (forward, left; lateral_dl_m);
      3. near field: measured minus true by distance (along the ray b, horizontal tangent a, elevation
         tangent e, plus v sin el), subtracted; zero from the last node on;
      4. walk: range bias by log10(max(I, 0.5) / max(r, 0.3)^2), subtracted along the ray;
      5. elevation: el (1 + scale[r]) + offset[r]; rings with both zero stay.
    x and y stay in double through the base, z is rounded to float32 after each step (as the tool);
    model: p + sum_j theta_j B_j(p) in double from the float32 base output, for points farther than 0.3 m
    (lcal/xt32/model.py: per-ring blocks rg, az, el, hof, vof; tables nfa, nfb, nfe, rb, walk, azl, azr on
    hat functions; elg, scale, ocH, ocB), rounded to float32 once;
    mount mask: points whose raw coordinates fall in a mask sector go to the origin.
  The table blocks sum their two nonzero weights here, where numpy sums the whole row with BLAS: those
  terms may differ in the last bit of a double. The unit file's factory_elevation_mdeg (for bags recorded
  with nominal elevations) is not used: the SDK decodes with the unit's own angle table.
  The SDK must decode raw (no firetimes file, distance_correction_flag false, xt_spot_correction false,
  no transform), which the driver checks at start-up. Built without -ffast-math and without FMA, as the
  rest of the driver, so the arithmetic is the IEEE double arithmetic numpy does.
************************************************************************************************/
#ifndef HESAI_ROS_XT32_UNIT_HPP_
#define HESAI_ROS_XT32_UNIT_HPP_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <sstream>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

#include "utility/xt32_intensity.hpp"

class Xt32Unit
{
public:
  // Loads the unit file; spin_hz is used when the file leaves base.spin_hz null. Returns false and fills msg
  // on any error (the unit is then left disabled).
  bool Load(const std::string& path, double spin_hz, std::string& msg)
  {
    enabled_ = false;
    try {
      const YAML::Node u = YAML::LoadFile(path);
      if (!u["format"] || u["format"].as<std::string>() != "lidar_calib/xt32-unit/1") {
        msg = "xt32 unit " + path + ": not an XT-32 unit file (format lidar_calib/xt32-unit/1)";
        return false;
      }
      std::string error;
      if (!LoadBase(u["base"], spin_hz, error) || !LoadMount(u["mount"], error) || !LoadModel(u["model"], error) ||
          !intensity_.Load(u["intensity"], error)) {
        msg = "xt32 unit " + path + ": " + error;
        return false;
      }
      const YAML::Node unit = u["unit"];
      serial_ = unit && unit["serial"] ? unit["serial"].as<std::string>() : "";
      label_ = unit && unit["label"] ? unit["label"].as<std::string>() : "";
    } catch (const std::exception& e) {
      msg = "xt32 unit " + path + ": " + e.what();
      return false;
    }
    enabled_ = true;
    std::ostringstream what;
    what << "xt32 unit " << (serial_.empty() ? "(no serial)" : serial_) << (label_.empty() ? "" : " '" + label_ + "'")
         << " (" << path << "): base: firing, optical centre" << (has_nf_ ? ", near field" : "")
         << (has_walk_ ? ", walk" : "") << (has_elev_ ? ", elevation" : "") << ", " << hz_ << " Hz";
    if (!blocks_.empty()) {
      what << "; model:";
      for (size_t j = 0; j < blocks_.size(); ++j) what << (j ? "+" : " ") << kNames[blocks_[j].type];
    }
    if (!mask_.empty()) what << "; mount mask " << mask_.size() << " sectors";
    if (intensity_.Enabled()) what << "; " << intensity_.Describe();
    msg = what.str();
    return true;
  }

  bool Enabled() const { return enabled_; }

  // The unit file's intensity block, applied to each whole scan after the geometry (utility/xt32_intensity.hpp)
  const Xt32Intensity& Intensity() const { return intensity_; }

  // Whether the raw point (before Apply) is in the mount mask: it goes to the origin after Apply
  bool Masked(float px, float py, float pz) const
  {
    if (mask_.empty()) return false;
    const double x = px, y = py, z = pz;
    const double r = std::sqrt(x * x + y * y + z * z);
    const double az = std::fmod(std::atan2(y, x) * (180.0 / M_PI) + 360.0, 360.0);
    for (const auto& m : mask_) {
      const bool in_az = m[0] <= m[1] ? (az >= m[0] && az < m[1]) : (az >= m[0] || az < m[1]);
      if (in_az && r < m[2]) return true;
    }
    return false;
  }

  // Corrects one point in place (lidar frame, metres): the base, then the model
  void Apply(float& px, float& py, float& pz, uint16_t ring_in, float intensity) const
  {
    const int ring = ring_in < 31 ? ring_in : 31;
    ApplyBase(px, py, pz, ring, intensity);
    if (!blocks_.empty()) ApplyModel(px, py, pz, ring, intensity);
  }

private:
  enum Type { kRg, kAz, kEl, kHof, kVof, kElg, kScale, kOcH, kOcB, kNfa, kNfb, kNfe, kRb, kWalk, kAzl, kAzr, kTypes };
  static constexpr const char* kNames[kTypes] = {"rg",    "az",  "el",  "hof", "vof", "elg",  "scale", "ocH",
                                                 "ocB",   "nfa", "nfb", "nfe", "rb",  "walk", "azl",   "azr"};
  struct Block
  {
    Type type;
    size_t offset;
  };

  // lcal/xt32/model.py's nodes
  static const std::vector<double>& NearNodes()
  {
    static const std::vector<double> n{0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0};
    return n;
  }
  static const std::vector<double>& RangeNodes()
  {
    static const std::vector<double> n{0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 14.0, 20.0, 30.0, 60.0};
    return n;
  }
  static const std::vector<double>& WalkNodes()
  {
    static const std::vector<double> n{0.0, 3.0, 6.0, 10.0, 15.0, 25.0, 40.0, 60.0, 100.0, 255.0};
    return n;
  }
  static constexpr int kAzNodes = 180;  // -180, -178, ..., 178 deg

  static size_t Size(Type t)
  {
    switch (t) {
      case kRg: case kAz: case kEl: case kHof: case kVof: return 32;
      case kElg: case kScale: case kOcH: case kOcB: return 1;
      case kNfa: case kNfb: case kNfe: return NearNodes().size() - 1;  // the last node is fixed at zero
      case kRb: return RangeNodes().size();
      case kWalk: return WalkNodes().size();
      default: return kAzNodes;  // azl, azr
    }
  }

  static std::vector<double> Numbers(const YAML::Node& n, size_t size, const std::string& key, std::string& error)
  {
    std::vector<double> v;
    if (n && !n.IsNull()) v = n.as<std::vector<double>>();
    if (!v.empty() && v.size() != size) error = key + " needs " + std::to_string(size) + " values";
    return v;
  }

  bool LoadBase(const YAML::Node& b, double spin_hz, std::string& error)
  {
    const auto value = [&b](const char* key, double fallback) {
      return b && b[key] && !b[key].IsNull() ? b[key].as<double>() : fallback;
    };
    hz_ = value("spin_hz", spin_hz);
    const double scale = value("firing_scale", 0.0);
    const std::string order = b && b["ring_order"] && !b["ring_order"].IsNull() ? b["ring_order"].as<std::string>() : "top";
    if (order != "top" && order != "bottom") {
      error = "base.ring_order is top or bottom";
      return false;
    }
    const std::vector<double> da = Numbers(b ? b["firing_da_rad"] : YAML::Node(), 32, "base.firing_da_rad", error);
    const std::vector<double> dl = Numbers(b ? b["lateral_dl_m"] : YAML::Node(), 32, "base.lateral_dl_m", error);
    if (!error.empty()) return false;
    // -(2 pi hz 1.512e-6 scale) (r - 15.5), in base.py's order
    const double base = -(2.0 * M_PI * hz_ * 1.512e-6 * scale);
    std::array<double, 32> angle{};
    for (int r = 0; r < 32; ++r) angle[r] = base * (r - 15.5);
    if (order == "bottom") std::reverse(angle.begin(), angle.end());
    for (int r = 0; r < 32; ++r) {
      if (!da.empty()) angle[r] = angle[r] - da[r];
      cos_[r] = std::cos(angle[r]);
      sin_[r] = std::sin(angle[r]);
    }
    const YAML::Node oc = b ? b["optical_center"] : YAML::Node();
    fwd_ = oc && oc["forward_m"] ? oc["forward_m"].as<double>() : 0.0;
    const double left = oc && oc["left_m"] ? oc["left_m"].as<double>() : 0.0;
    any_lat_ = false;
    for (int r = 0; r < 32; ++r) {
      lat_[r] = -left;
      if (!dl.empty()) lat_[r] = lat_[r] + dl[r];
      any_lat_ = any_lat_ || lat_[r] != 0.0;
    }
    const YAML::Node nf = b ? b["near_field"] : YAML::Node();
    has_nf_ = nf && !nf.IsNull() && nf.size() > 0;
    if (has_nf_) {
      nf_r_ = nf["r_m"].as<std::vector<double>>();
      for (size_t j = 1; j < nf_r_.size(); ++j) {
        if (!(nf_r_[j] > nf_r_[j - 1])) {
          error = "base.near_field.r_m must be strictly ascending";
          return false;
        }
      }
      for (auto* t : {&nf_b_, &nf_a_, &nf_e_, &nf_v_}) t->assign(nf_r_.size(), 0.0);
      const char* keys[] = {"b_m", "a_m", "e_m", "v_m"};
      std::vector<double>* tables[] = {&nf_b_, &nf_a_, &nf_e_, &nf_v_};
      for (int k = 0; k < 4; ++k) {
        const std::vector<double> t = Numbers(nf[keys[k]], nf_r_.size(), std::string("base.near_field.") + keys[k], error);
        if (!error.empty()) return false;
        if (!t.empty()) *tables[k] = t;
      }
      has_v_ = std::any_of(nf_v_.begin(), nf_v_.end(), [](double v) { return v != 0.0; });
    }
    const YAML::Node walk = b ? b["walk"] : YAML::Node();
    has_walk_ = walk && !walk.IsNull() && walk.size() > 0;
    if (has_walk_) {
      walk_x_ = walk["x"].as<std::vector<double>>();
      walk_b_ = walk["b_m"].as<std::vector<double>>();
      if (walk_x_.size() != walk_b_.size() || walk_x_.empty()) {
        error = "base.walk needs x and b_m of the same length";
        return false;
      }
    }
    const YAML::Node el = b ? b["elevation"] : YAML::Node();
    has_elev_ = el && !el.IsNull() && el.size() > 0;
    if (has_elev_) {
      const std::vector<double> off = Numbers(el["offset_deg"], 32, "base.elevation.offset_deg", error);
      const std::vector<double> scl = Numbers(el["scale"], 32, "base.elevation.scale", error);
      if (!error.empty() || off.size() != 32 || scl.size() != 32) {
        if (error.empty()) error = "base.elevation needs 32 offset_deg and 32 scale values";
        return false;
      }
      for (int r = 0; r < 32; ++r) {
        elev_off_[r] = off[r] * (M_PI / 180.0);  // numpy.radians
        elev_scl_[r] = scl[r];
        elev_on_[r] = elev_off_[r] != 0.0 || elev_scl_[r] != 0.0;
      }
    }
    return true;
  }

  bool LoadMount(const YAML::Node& m, std::string& error)
  {
    mask_.clear();
    if (!m || m.IsNull() || !m["mask"] || m["mask"].IsNull()) return true;
    for (const auto& s : m["mask"]) {
      const std::vector<double> v = s.as<std::vector<double>>();
      if (v.size() != 3) {
        error = "mount.mask holds [az0_deg, az1_deg, rmax_m] sectors";
        return false;
      }
      mask_.push_back({v[0], v[1], v[2]});
    }
    return true;
  }

  bool LoadModel(const YAML::Node& m, std::string& error)
  {
    blocks_.clear();
    theta_.clear();
    if (!m || m.IsNull()) return true;
    size_t n = 0;
    for (const auto& name : m["blocks"].as<std::vector<std::string>>()) {
      const auto it = std::find_if(std::begin(kNames), std::end(kNames), [&name](const char* k) { return name == k; });
      if (it == std::end(kNames)) {
        error = "model block " + name + " is unknown";
        return false;
      }
      const Type t = static_cast<Type>(it - std::begin(kNames));
      blocks_.push_back({t, n});
      n += Size(t);
    }
    theta_ = m["theta"].as<std::vector<double>>();
    if (theta_.size() != n) {
      error = "model has " + std::to_string(theta_.size()) + " parameters, its blocks need " + std::to_string(n);
      return false;
    }
    return true;
  }

  // numpy.interp(x, xp, fp, right=0.0): fp[0] below the first node, 0 above the last one
  static double Interp(double x, const std::vector<double>& xp, const std::vector<double>& fp)
  {
    if (x > xp.back()) return 0.0;
    if (x < xp.front()) return fp.front();
    const size_t j = std::upper_bound(xp.begin(), xp.end(), x) - xp.begin() - 1;
    if (j == xp.size() - 1 || xp[j] == x) return fp[j];
    const double slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    double y = slope * (x - xp[j]) + fp[j];
    if (std::isnan(y)) {
      y = slope * (x - xp[j + 1]) + fp[j + 1];
      if (std::isnan(y) && fp[j] == fp[j + 1]) y = fp[j];
    }
    return y;
  }

  void ApplyBase(float& px, float& py, float& pz, int ring, float intensity) const
  {
    const double x = px, y = py;
    const double c = cos_[ring], s = sin_[ring];
    double xr = c * x - s * y;
    double yr = s * x + c * y;
    float zf = pz;
    if (fwd_ != 0.0) {  // exact optical-centre correction (GeometricCenter branch of the Hesai SDK)
      const double z = zf;
      const double h = std::hypot(xr, yr);
      const double dist = std::sqrt(h * h + z * z);
      if (h > 1e-6 && dist > 0.09 && std::isfinite(dist)) {
        const double left = -lat_[ring];
        const double o_t = fwd_ * h / dist;
        const double d = std::sqrt(o_t * o_t - (fwd_ * fwd_ + left * left) + dist * dist) - o_t;
        const double k = d / dist;
        const double xn = k * xr + (fwd_ * xr - left * yr) / h;
        const double yn = k * yr + (fwd_ * yr + left * xr) / h;
        xr = xn;
        yr = yn;
        zf = static_cast<float>(k * z);
      }
    } else if (any_lat_) {  // lateral offset only
      const double h = std::hypot(xr, yr);
      const double f = h > 1e-6 ? lat_[ring] / h : 0.0;
      const double xn = xr + f * yr, yn = yr - f * xr;
      xr = xn;
      yr = yn;
    }
    if (has_nf_) {
      const double z = zf;
      const double h = std::hypot(xr, yr);
      const double rho = std::sqrt(h * h + z * z);
      if (h > 1e-6 && std::isfinite(rho) && rho < nf_r_.back()) {
        const double b = Interp(rho, nf_r_, nf_b_), a = Interp(rho, nf_r_, nf_a_);
        double e = Interp(rho, nf_r_, nf_e_);
        if (has_v_) e = e + Interp(rho, nf_r_, nf_v_) * z / rho;
        const double dx = b * xr / rho - a * yr / h - e * z * xr / (h * rho);
        const double dy = b * yr / rho + a * xr / h - e * z * yr / (h * rho);
        const double dz = b * z / rho + e * h / rho;
        xr = xr - dx;
        yr = yr - dy;
        zf = static_cast<float>(z - dz);
      }
    }
    if (has_walk_) {
      const double z = zf;
      const double rho = std::sqrt(xr * xr + yr * yr + z * z);
      const bool ok = rho > 0.09 && std::isfinite(rho);
      const double rs = ok ? rho : 1.0;
      const double m = std::max(rs, 0.3);
      const double amp = std::log10(std::max(static_cast<double>(intensity), 0.5) / (m * m));
      const double k = 1.0 - (ok ? Interp(amp, walk_x_, walk_b_) : 0.0) / rs;
      xr = xr * k;
      yr = yr * k;
      zf = static_cast<float>(z * k);
    }
    if (has_elev_) {
      const double z = zf;
      const double h = std::hypot(xr, yr);
      const double rho = std::sqrt(h * h + z * z);
      if (h > 1e-6 && std::isfinite(rho) && elev_on_[ring]) {
        const double el = std::atan2(z, h) * (1.0 + elev_scl_[ring]) + elev_off_[ring];
        const double k = rho * std::cos(el) / h;
        xr = xr * k;
        yr = yr * k;
        zf = static_cast<float>(rho * std::sin(el));
      }
    }
    px = static_cast<float>(xr);
    py = static_cast<float>(yr);
    pz = zf;
  }

  // Hat functions on nodes, constant outside them (model.py hat_clamped): node i weighs 1 - f, node i + 1 f
  static void Hat(double v, const std::vector<double>& nodes, size_t& i, double& f)
  {
    const double r = std::min(std::max(v, nodes.front()), nodes.back());
    const size_t first_at_or_above = std::lower_bound(nodes.begin(), nodes.end(), r) - nodes.begin();
    i = first_at_or_above == 0 ? 0 : std::min(first_at_or_above - 1, nodes.size() - 2);
    f = (r - nodes[i]) / (nodes[i + 1] - nodes[i]);
  }

  // sum_j W_j theta_j of a table block for this point
  double Table(Type t, size_t offset, double rho, double az, float intensity) const
  {
    const double* th = theta_.data() + offset;
    size_t i;
    double f;
    if (t == kNfa || t == kNfb || t == kNfe) {  // zero from the last node on, which is fixed at zero
      if (rho >= NearNodes().back()) return 0.0;
      Hat(rho, NearNodes(), i, f);
      return i + 1 < Size(t) ? (1 - f) * th[i] + f * th[i + 1] : (1 - f) * th[i];
    }
    if (t == kRb || t == kWalk) {
      Hat(t == kRb ? rho : static_cast<double>(intensity), t == kRb ? RangeNodes() : WalkNodes(), i, f);
      return (1 - f) * th[i] + f * th[i + 1];
    }
    // azl, azr: periodic hats every 2 deg from -180
    const double u = (az * (180.0 / M_PI) - (-180.0)) / 2.0;
    const double fl = std::floor(u);
    const long k = static_cast<long>(fl);
    const size_t a = static_cast<size_t>(((k % kAzNodes) + kAzNodes) % kAzNodes);
    const double g = u - fl;
    return (1 - g) * th[a] + g * th[(a + 1) % kAzNodes];
  }

  void ApplyModel(float& px, float& py, float& pz, int ring, float intensity) const
  {
    const double p[3] = {px, py, pz};
    const double rho = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    if (!(std::isfinite(rho) && rho > 0.3)) return;
    const double az = std::atan2(p[1], p[0]);
    const double el = std::asin(std::min(std::max(p[2] / rho, -1.0), 1.0));
    const double ca = std::cos(az), sa = std::sin(az), ce = std::cos(el), se = std::sin(el);
    const double d[3] = {p[0] / rho, p[1] / rho, p[2] / rho};
    const double hl[3] = {-sa, ca, 0.0};
    const double te[3] = {-se * ca, -se * sa, ce};
    double D[3] = {0.0, 0.0, 0.0};
    for (const Block& b : blocks_) {
      double v[3];
      for (int c = 0; c < 3; ++c) {
        switch (b.type) {
          case kAz: v[c] = (rho * ce) * hl[c]; break;
          case kEl: case kElg: v[c] = rho * te[c]; break;
          case kRg: v[c] = d[c]; break;
          case kScale: v[c] = rho * d[c]; break;
          case kOcH: v[c] = -se * te[c]; break;
          case kOcB: case kHof: v[c] = hl[c]; break;
          case kRb: case kWalk: case kAzr: case kNfb: v[c] = -d[c]; break;
          case kAzl: case kNfa: v[c] = -hl[c]; break;
          case kVof: v[c] = ce * te[c]; break;
          default: v[c] = -te[c]; break;  // nfe
        }
      }
      double s;
      switch (b.type) {
        case kRg: case kAz: case kEl: case kHof: case kVof: s = theta_[b.offset + ring]; break;
        case kElg: case kScale: case kOcH: case kOcB: s = theta_[b.offset]; break;
        default: s = Table(b.type, b.offset, rho, az, intensity); break;
      }
      for (int c = 0; c < 3; ++c) D[c] = D[c] + s * v[c];
    }
    px = static_cast<float>(p[0] + D[0]);
    py = static_cast<float>(p[1] + D[1]);
    pz = static_cast<float>(p[2] + D[2]);
  }

  bool enabled_ = false, any_lat_ = false, has_nf_ = false, has_v_ = false, has_walk_ = false, has_elev_ = false;
  double hz_ = 10.0, fwd_ = 0.0;
  std::array<double, 32> cos_{}, sin_{}, lat_{}, elev_off_{}, elev_scl_{};
  std::array<bool, 32> elev_on_{};
  std::vector<double> nf_r_, nf_b_, nf_a_, nf_e_, nf_v_, walk_x_, walk_b_, theta_;
  std::vector<std::array<double, 3>> mask_;
  std::vector<Block> blocks_;
  std::string serial_, label_;
  Xt32Intensity intensity_;
};

#endif  // HESAI_ROS_XT32_UNIT_HPP_
