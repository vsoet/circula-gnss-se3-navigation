#include "cgnss/linear_kernel.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <new>
#include <stdexcept>
#include <string_view>
#include <vector>

using namespace cgnss::native;

namespace {
// Counts run-time C++ allocations in addition to Eigen's own malloc guard.
// Allocations performed before entering the guarded hot loop are allowed.
thread_local bool no_heap = false;
thread_local std::size_t forbidden_calls = 0;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void* checked_malloc(std::size_t nbytes) {
    if (no_heap) ++forbidden_calls;
    if (auto ptr = std::malloc(nbytes == 0 ? 1 : nbytes)) return ptr;
    throw std::bad_alloc();
}
}

void* operator new(std::size_t bytes) { return checked_malloc(bytes); }
void* operator new[](std::size_t bytes) { return checked_malloc(bytes); }
void operator delete(void* ptr) noexcept { std::free(ptr); }
void operator delete[](void* ptr) noexcept { std::free(ptr); }
void operator delete(void* ptr,std::size_t) noexcept { std::free(ptr); }
void operator delete[](void* ptr,std::size_t) noexcept { std::free(ptr); }

namespace {
void verify_inputs_and_outputs() {
    const Cov identity = Cov::Identity();
    Jacobian h(1,n);
    h.setZero(); h(0,0)=1;
    ObsCov r(1,1);
    r(0,0)=1;
    Obs v(1);
    v(0)=4;
    State dx=State::Zero();
    Cov out=Cov::Zero();
    require(update(identity,h,r,v,dx,out),"valid scalar fixture rejected");
    require(std::abs(dx(0)-2)<1e-12 && std::abs(out(0,0)-.5)<1e-12,"closed-form scalar oracle");
    require(out.bottomRightCorner<14,14>().isApprox(identity.bottomRightCorner<14,14>()),"unobserved blocks");
    const Cov expected=out; const State expected_dx=dx;
    r(0,0)=-.01;
    require(!update(identity,h,r,v,dx,out),"nonphysical noise accepted");
    require(out.isApprox(expected) && dx.isApprox(expected_dx),"failure clobbers outputs");
    r(0,0)=1; v(0)=std::numeric_limits<double>::infinity();
    require(!update(identity,h,r,v,dx,out),"nonfinite innovation accepted");
}

volatile double sink=0;
template<int N>
void trial(int m, int count) {
    CovT<N> p=CovT<N>::Identity(), transition=CovT<N>::Identity(), q=CovT<N>::Identity()*.001;
    for(int i=0;i<N-1;++i) {
        p(i,i+1)=p(i+1,i)=.02;
        transition(i,i+1)=.05;
    }
    JacobianT<N> h(m,N);
    for(int i=0;i<m;++i) for(int j=0;j<N;++j) h(i,j)=std::sin((i+1)*(j+2)*.23)/3;
    ObsCov r=ObsCov::Constant(m,m,.015);
    r.diagonal().array()+=.11;
    Obs innovation=Obs::Constant(m,.05);
    std::array<double,max_obs> phases{};
    for(int j=0;j<m;++j) phases[j]=j*.37;
    const double mi=circular_mi(.60);
    std::vector<double> samples(count);
    CovT<N> out;
    StateT<N> dx;

    using clock=std::chrono::steady_clock;
    const auto before_calls=forbidden_calls;
    bool ok=true;
    no_heap=true;
    Eigen::internal::set_is_malloc_allowed(false);
    for(int i=-1000;i<count;++i) {
        innovation(0)=double(i%127)*.001;
        phases[0]=.01*double(i%127);
        const auto start=clock::now();
        const CovT<N> prior=predict_covariance(p,transition,q);
        ok &= update(prior,h,r,innovation,dx,out);
        double score=0;
        for(int a=0;a<m;++a) for(int b=a+1;b<m;++b)
            score+=log_circula(phases[a],phases[b],.60);
        const auto elapsed=clock::now()-start;
        if(i>=0) samples[i]=std::chrono::duration<double,std::micro>(elapsed).count();
        sink += dx((i+1000)%N)+out(0,0)+score+mi;
    }
    Eigen::internal::set_is_malloc_allowed(true);
    no_heap=false;
    require(ok,"measurement correction failed during audit");
    require(forbidden_calls==before_calls,"heap allocation during audit");
    require(std::isfinite(sink),"nonfinite audit checksum");
    std::sort(samples.begin(),samples.end());
    const auto pctl=[&](double p){return samples[std::size_t(std::ceil(p*count))-1];};
    std::cout << N << ',' << m << ',' << count << ',' << pctl(.50) << ',' << pctl(.95)
              << ',' << pctl(.99) << ',' << samples.back() << ',' << (forbidden_calls-before_calls)
              << '\n';
}
}

int main(int argc,char** argv) try {
    verify_inputs_and_outputs();
    const int count=(argc>1 && std::string_view(argv[1])=="--test") ? 100 : 50000;
    std::cout<<"state_size,observations,trials,p50_us,p95_us,p99_us,max_us,ordinary_new_calls\n";
    for(int m : {1,6,12,24}) trial<15>(m,count);
    for(int m : {1,6,12,24}) trial<18>(m,count);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n'; return 1;
}
