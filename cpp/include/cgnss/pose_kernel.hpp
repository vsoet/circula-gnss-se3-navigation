#pragma once
#include "linear_kernel.hpp"

namespace cgnss::native {
using Vec3=Eigen::Vector3d;
using Mat3=Eigen::Matrix3d;
struct Pose {
    Mat3 r=Mat3::Identity();
    Vec3 v=Vec3::Zero(), p=Vec3::Zero(), bg=Vec3::Zero(), ba=Vec3::Zero();
};

inline Mat3 skew(const Vec3& v) {
    Mat3 m;
    m << 0,-v.z(),v.y(), v.z(),0,-v.x(), -v.y(),v.x(),0;
    return m;
}

struct Gamma { Mat3 e, j, k; };

inline Gamma gamma(const Vec3& v) {
    const Mat3 K=skew(v), K2=K*K, I=Mat3::Identity();
    const double t=v.norm(), t2=t*t;
    double s,a,b,c;
    if(t<.02) {
        const double t4=t2*t2;
        s=1-t2/6+t4/120; a=.5-t2/24+t4/720;
        b=1./6-t2/120+t4/5040; c=1./24-t2/720+t4/40320;
    } else {
        s=std::sin(t)/t; a=(1-std::cos(t))/t2;
        b=(1-s)/t2; c=(.5-a)/t2;
    }
    return {I+s*K+a*K2,I+a*K+b*K2,.5*I+b*K+c*K2};
}

inline Pose flow(const Pose& x, const Vec3& gyro, const Vec3& accel, const Vec3& g, double dt) {
    const Gamma m=gamma((gyro-x.bg)*dt);
    const Vec3 f=accel-x.ba;
    return {x.r*m.e, x.v+dt*(g+x.r*m.j*f), x.p+x.v*dt+dt*dt*(.5*g+x.r*m.k*f), x.bg,x.ba};
}

inline Pose inject_pose(const Pose& x, const State& d) {
    const Gamma m=gamma(d.head<3>());
    return {m.e*x.r,m.e*x.v+m.j*d.segment<3>(3),m.e*x.p+m.j*d.segment<3>(6),
            x.bg+d.segment<3>(9),x.ba+d.segment<3>(12)};
}

inline Cov reset_pose(const State& d) {
    using Mat9=Eigen::Matrix<double,9,9>;
    Mat9 ad=Mat9::Zero();
    const Mat3 w=skew(d.head<3>());
    for(int i=0;i<9;i+=3) ad.block<3,3>(i,i)=w;
    ad.block<3,3>(3,0)=skew(d.segment<3>(3));
    ad.block<3,3>(6,0)=skew(d.segment<3>(6));
    Cov out=Cov::Identity();
    Mat9 z=Mat9::Identity();
    for(int i=1;i<20;++i) {
        z=(z*ad/(i+1)).eval();
        out.block<9,9>(0,0)+=z;
    }
    return out;
}

template<int N>
inline bool predict_pose(const Pose& x,const CovT<N>& prior,const Vec3& gyro,const Vec3& accel,
                         double dt,const Eigen::Matrix<double,12,1>& noise,const Vec3& g,
                         Pose& xp,CovT<N>& posterior) {
    static_assert(N==15 || N==18);
    if(!(dt>0 && dt<=.1) || !noise.allFinite() || (noise.array()<0).any()) return false;
    const Pose mid=flow(x,gyro,accel,g,.5*dt);
    Cov a=Cov::Zero();
    a.block<3,3>(0,9)=-mid.r;
    a.block<3,3>(3,0)=skew(g);
    a.block<3,3>(3,9)=-skew(mid.v)*mid.r;
    a.block<3,3>(3,12)=-mid.r;
    a.block<3,3>(6,3)=Mat3::Identity();
    a.block<3,3>(6,9)=-skew(mid.p)*mid.r;
    const Cov f=Cov::Identity()+dt*a+(.5*dt*dt)*(a*a);
    Eigen::Matrix<double,15,12> w=Eigen::Matrix<double,15,12>::Zero();
    w.block<9,6>(0,0)=a.block<9,6>(0,9);
    w.block<6,6>(9,6).setIdentity();
    for(int i=0;i<12;++i) w.col(i)*=noise(i);
    const Eigen::Matrix<double,15,12> fw=f*w;
    const Cov q=.5*dt*(w*w.transpose()+fw*fw.transpose());
    CovT<N> out;
    out.template block<15,15>(0,0)=predict_covariance<15>(prior.template block<15,15>(0,0),f,q);
    if constexpr (N==18) {
        out.template block<15,3>(0,15)=f*prior.template block<15,3>(0,15);
        out.template block<3,15>(15,0)=out.template block<15,3>(0,15).transpose();
        out.template block<3,3>(15,15)=prior.template block<3,3>(15,15);
    }
    const Pose y=flow(x,gyro,accel,g,dt);
    if(!out.allFinite()||!y.r.allFinite()||!y.v.allFinite()||!y.p.allFinite()) return false;
    xp=y;
    posterior=out;
    return true;
}

inline void clone_antenna(const Pose& x,const Cov& prior,const Vec3& lever,Vec3& clone,CovT<18>& out) {
    clone=x.p+x.r*lever;
    Eigen::Matrix<double,3,15> h=Eigen::Matrix<double,3,15>::Zero();
    h.block<3,3>(0,0)=-skew(clone);
    h.block<3,3>(0,6).setIdentity();
    out.block<15,15>(0,0)=prior;
    out.block<15,3>(0,15)=prior*h.transpose();
    out.block<3,15>(15,0)=out.block<15,3>(0,15).transpose();
    out.block<3,3>(15,15)=h*out.block<15,3>(0,15);
}

template<int N>
inline bool correct_pose(const Pose& x,const CovT<N>& prior,const JacobianT<N>& h,const ObsCov& r,
                         const Obs& res,const Vec3& clone,Pose& xp,CovT<N>& posterior,Vec3& next_clone) {
    static_assert(N==15 || N==18);
    StateT<N> d;
    CovT<N> jcov;
    if(!update<N>(prior,h,r,res,d,jcov)||d.template head<3>().norm()>1) return false;
    CovT<N> j=CovT<N>::Identity();
    j.template block<15,15>(0,0)=reset_pose(d.template head<15>());
    const CovT<N> p=j*jcov*j.transpose();
    const Pose y=inject_pose(x,d.template head<15>());
    Vec3 c=clone;
    if constexpr(N==18) c+=d.template tail<3>();
    if(!p.allFinite()||!y.r.allFinite()||!y.v.allFinite()||!y.p.allFinite()||
       !y.bg.allFinite()||!y.ba.allFinite()||!c.allFinite()) return false;
    xp=y;
    posterior=.5*(p+p.transpose());
    next_clone=c;
    return true;
}
} // namespace cgnss::native
