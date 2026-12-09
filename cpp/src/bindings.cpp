#include "cgnss/linear_kernel.hpp"
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <cstdint>

namespace py = pybind11;
using Array = py::array_t<double, py::array::c_style>;
extern "C" int cgnss_update(int, const double*, const double*, const double*, const double*,
                            double*, double*);

extern "C" int cgnss_update18(int, const double*, const double*, const double*, const double*,
                              double*, double*);

namespace {
bool overlaps(const Array& a, const Array& b) {
    const auto x=reinterpret_cast<std::uintptr_t>(a.data());
    const auto y=reinterpret_cast<std::uintptr_t>(b.data());
    return x<=y ? y-x<static_cast<std::uintptr_t>(a.nbytes())
                : x-y<static_cast<std::uintptr_t>(b.nbytes());
}
bool shape(const Array& a, std::initializer_list<py::ssize_t> extents) {
    if (a.ndim()!=static_cast<py::ssize_t>(extents.size())) return false;
    py::ssize_t i=0;
    for (auto n : extents) if (a.shape(i++)!=n) return false;
    // NumPy can expose otherwise contiguous but unaligned arrays.
    return reinterpret_cast<std::uintptr_t>(a.data()) % alignof(double)==0;
}
}

PYBIND11_MODULE(_cgnss_native, m) {
    using namespace cgnss::native;
    m.doc() = "Numerical kernel for offline civilian navigation experiments";
    m.def("update_into", [](const Array& p,const Array& h,const Array& r,const Array& v,
                            Array& dx,Array& posterior) {
        const auto count=h.ndim()==2?h.shape(0):0;
        const auto width=p.ndim()==2?p.shape(0):0;
        if (width!=n && width!=18) throw py::value_error("state width must be 15 or 18");
        if(count<1 || count>max_obs || !shape(p,{width,width}) || !shape(h,{count,width})
            || !shape(r,{count,count}) || !shape(v,{count}) || !shape(dx,{width})
            || !shape(posterior,{width,width}) || !dx.writeable() || !posterior.writeable())
            throw py::value_error("invalid array shape, alignment or output mutability");
        for(const auto* input : {&p,&h,&r,&v})
            if(overlaps(*input,dx) || overlaps(*input,posterior))
                throw py::value_error("output buffers overlap an input");
        if(overlaps(dx,posterior)) throw py::value_error("output buffers overlap");
        const auto update = width==n?cgnss_update:cgnss_update18;
        return update(static_cast<int>(count),p.data(),h.data(),r.data(),v.data(),
                            dx.mutable_data(),posterior.mutable_data())!=0;
    }, py::arg("prior").noconvert(), py::arg("jacobian").noconvert(),
       py::arg("noise").noconvert(), py::arg("innovation").noconvert(),
       py::arg("delta_out").noconvert(), py::arg("posterior_out").noconvert(),
       "Dense Joseph update; caller-owned C-contiguous float64 buffers");
    m.def("log_circula", &log_circula, py::arg("u"),py::arg("v"),py::arg("r"),py::arg("location")=0);
    m.def("circular_mi",&circular_mi);
}
