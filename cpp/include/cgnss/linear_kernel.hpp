#pragma once

#include <Eigen/Cholesky>
#include <Eigen/Core>
#include <cmath>
#include <limits>

namespace cgnss::native {
inline constexpr int n = 15;
inline constexpr int max_obs = 24;
template<int N> using CovT = Eigen::Matrix<double, N, N>;
template<int N> using StateT = Eigen::Matrix<double, N, 1>;
template<int N> using JacobianT = Eigen::Matrix<double, Eigen::Dynamic, N, 0, max_obs, N>;
template<int N> using GainT = Eigen::Matrix<double, N, Eigen::Dynamic, 0, N, max_obs>;
using Obs = Eigen::Matrix<double, Eigen::Dynamic, 1, 0, max_obs, 1>;
using ObsCov = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, max_obs, max_obs>;
using Cov = CovT<n>;
using State = StateT<n>;
using Jacobian = JacobianT<n>;
using Gain = GainT<n>;

inline constexpr double pi = 3.141592653589793238462643383279502884;
inline double wrap(double x) {
    auto d = std::fmod(x, 2*pi);
    if (d >= pi) d -= 2*pi;
    if (d < -pi) d += 2*pi;
    return d;
}
inline double log_circula(double u, double v, double r, double loc = 0) {
    if (!(r >= 0 && r < 1) || !std::isfinite(u) || !std::isfinite(v) || !std::isfinite(loc))
        return std::numeric_limits<double>::quiet_NaN();
    const double s = std::sin(wrap(wrap(u)-wrap(v)-wrap(loc))/2);
    return std::log1p(-r) + std::log1p(r) - std::log((1-r)*(1-r)+4*r*s*s);
}
inline double circular_mi(double r) {
    if (!(r >= 0 && r < 1)) return std::numeric_limits<double>::quiet_NaN();
    return -std::log1p(-r*r);
}

// Predict only the covariance. The caller supplies the discrete transition
// and process noise for its own chosen state coordinates and dynamics.
template<int N>
inline CovT<N> predict_covariance(const CovT<N>& p, const CovT<N>& transition, const CovT<N>& q) {
    CovT<N> left, out;
    left.noalias() = transition*p;
    out.noalias() = left*transition.transpose();
    out += q;
    return (0.5*(out+out.transpose())).eval();
}

// Linearized, single-epoch correction. P must be a symmetric PSD prior;
// R must be symmetric positive definite (may be dense), and inputs must
// already be in consistent coordinates. No state injection or reset here.
template<int N>
inline bool update(const CovT<N>& p, const JacobianT<N>& h, const ObsCov& r, const Obs& innovation,
                   StateT<N>& dx, CovT<N>& posterior) {
    const auto m = h.rows();
    if (m < 1 || m > max_obs || r.rows()!=m || r.cols()!=m || innovation.rows()!=m ||
        !p.allFinite() || !h.allFinite() || !r.allFinite() || !innovation.allFinite() ||
        !p.isApprox(p.transpose(), 1e-12) || !r.isApprox(r.transpose(), 1e-12)) return false;

    const Eigen::LLT<ObsCov> noise(r);
    if (noise.info()!=Eigen::Success) return false;
    GainT<N> cross(N,m), k(N,m), kr(N,m);
    cross.noalias() = p*h.transpose();
    ObsCov s(m,m);
    s.noalias() = h*cross;
    s += r;
    const Eigen::LLT<ObsCov> factor(s);
    if (factor.info()!=Eigen::Success) return false;
    k = factor.solve(cross.transpose()).transpose();

    CovT<N> a, ap, joseph;
    a.noalias() = -k*h;
    a.diagonal().array() += 1.0;
    ap.noalias() = a*p;
    joseph.noalias() = ap*a.transpose();
    kr.noalias() = k*r;
    joseph.noalias() += kr*k.transpose();
    const StateT<N> delta = k*innovation;
    if (!joseph.allFinite() || !delta.allFinite()) return false;
    dx = delta;
    posterior = (0.5*(joseph+joseph.transpose())).eval();
    return true;
}
} // namespace cgnss::native
