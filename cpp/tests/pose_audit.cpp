#include "cgnss/pose_kernel.hpp"
#include <iostream>
#include <chrono>
#include <vector>
#include <algorithm>
using namespace cgnss::native;
template<int N> void run() {
    Pose x,y; CovT<N> p=CovT<N>::Identity(),q,z;
    const Vec3 gyro(.1,-.2,.3),f(0,0,9.80665),g(0,0,-9.80665);
    const Eigen::Matrix<double,12,1> noise=Eigen::Matrix<double,12,1>::Constant(.01);
    JacobianT<N> h(6,N);h.setRandom(); Obs r(6);r.setConstant(.01);
    ObsCov v(6,6);v.setIdentity();
    Vec3 c(1,2,3),c2;
    if(N==18){CovT<18> cl;Vec3 zero=Vec3::Zero(),one=Vec3::Ones();clone_antenna(x,Cov::Identity(),one,zero,cl);if(!zero.isApprox(one)||!cl.allFinite()) std::abort();}
    std::vector<double> ts;ts.reserve(50000);
    Eigen::internal::set_is_malloc_allowed(false);
    for(int i=-1000;i<50000;++i) {
        const auto t=std::chrono::steady_clock::now();
        if(!predict_pose<N>(x,p,gyro,f,.005,noise,g,y,q)||
           !correct_pose<N>(y,q,h,v,r,c,y,z,c2)) std::abort();
        const auto now=std::chrono::steady_clock::now();
        if(i>=0)ts.push_back(std::chrono::duration<double,std::micro>(now-t).count());
    }
    Eigen::internal::set_is_malloc_allowed(true);
    std::sort(ts.begin(),ts.end());
    std::cout<<N<<" "<<ts[24999]<<" "<<ts[47499]<<" "<<ts[49499]<<" "<<ts.back()<<" "<<z(0,0)<<"\n";
}
int main(){run<15>();run<18>();}
