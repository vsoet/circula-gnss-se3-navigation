#include "cgnss/linear_kernel.hpp"

namespace {
using namespace cgnss::native;
template<int Rows, int Cols>
using Row = Eigen::Matrix<double, Rows, Cols, Eigen::RowMajor>;
}

namespace {
template<int N>
int update_impl(int m, const double* p, const double* h, const double* r,
                               const double* innovation, double* dx, double* posterior) {
    using namespace cgnss::native;
    if (m<1 || m>max_obs || !p || !h || !r || !innovation || !dx || !posterior) return 0;
    const CovT<N> pp = Eigen::Map<const Row<N,N>>(p);
    const JacobianT<N> hh = Eigen::Map<const Row<Eigen::Dynamic,N>>(h,m,N);
    const ObsCov rr = Eigen::Map<const Row<Eigen::Dynamic,Eigen::Dynamic>>(r,m,m);
    const Obs v = Eigen::Map<const Eigen::VectorXd>(innovation,m);
    StateT<N> d;
    CovT<N> result;
    if (!update(pp,hh,rr,v,d,result)) return 0;
    Eigen::Map<StateT<N>> out_dx(dx);
    Eigen::Map<Row<N,N>> out_cov(posterior);
    out_dx = d;
    out_cov = result;
    return 1;
}
} // namespace

extern "C" {
#ifdef _WIN32
#define CGNSS_EXPORT __declspec(dllexport)
#else
#define CGNSS_EXPORT __attribute__((visibility("default")))
#endif

CGNSS_EXPORT int cgnss_update(int m, const double* p, const double* h, const double* r,
                        const double* innovation, double* dx, double* posterior) {
    return update_impl<15>(m,p,h,r,innovation,dx,posterior);
}

CGNSS_EXPORT int cgnss_update18(int m, const double* p, const double* h, const double* r,
                        const double* innovation, double* dx, double* posterior) {
    return update_impl<18>(m,p,h,r,innovation,dx,posterior);
}
CGNSS_EXPORT double cgnss_log_circula(double u,double v,double r,double loc) {
    return cgnss::native::log_circula(u,v,r,loc);
}
CGNSS_EXPORT double cgnss_circular_mi(double r) {
    return cgnss::native::circular_mi(r);
}
}
