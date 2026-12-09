"""Right-error extended-pose filter for passive offline ground data.

Convention: X = (R, v, p), body to local Cartesian, and error is X_true X_est^-1.
Gyro and accelerometer biases are additive body-frame states. With biases the
system is an imperfect IEKF, not a claim of full group-affine bias dynamics.
"""
from dataclasses import dataclass
import math

import numpy as np

I3 = np.eye(3)
I15 = np.eye(15)
ZERO = np.zeros(3)


def skew(a):
    x,y,z = a
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]], dtype=float)


def gamma(phi):
    """SO(3) exponential and first two velocity/position integrals."""
    K = skew(phi)
    K2 = K @ K
    t = np.linalg.norm(phi)
    t2=t*t
    if t<.02:
        s=1-t2/6+t2*t2/120
        a=.5-t2/24+t2*t2/720
        b=1/6-t2/120+t2*t2/5040
        c=1/24-t2/720+t2*t2/40320
    else:
        s=math.sin(t)/t
        a=(1-math.cos(t))/t2
        b=(1-s)/t2
        c=(.5-a)/t2
    return I3+s*K+a*K2, I3+a*K+b*K2, .5*I3+b*K+c*K2


@dataclass
class State:
    R: np.ndarray
    v: np.ndarray
    p: np.ndarray
    bg: np.ndarray
    ba: np.ndarray

    @staticmethod
    def origin():
        return State(I3.copy(),*(np.zeros(3) for _ in range(4)))


def inject(x, delta):
    E,J,_=gamma(delta[:3])
    return State(E@x.R, E@x.v+J@delta[3:6], E@x.p+J@delta[6:9],
                 x.bg+delta[9:12], x.ba+delta[12:15])


def reset_jacobian(d):
    """d Log(Exp(d + e) Exp(-d)) / de at e=0, plus additive biases."""
    ad = np.zeros((9,9))
    for i in range(0,9,3):ad[i:i+3,i:i+3]=skew(d[:3])
    ad[3:6,:3]=skew(d[3:6])
    ad[6:9,:3]=skew(d[6:9])
    # Series is well conditioned over the permitted pose-correction range.
    reset=np.eye(15)
    M=np.eye(9)
    for n in range(1,20):
        M=(M@ad)/(n+1)
        reset[:9,:9]+=M
    return reset


def flow(x, gyro, accel, gravity, dt):
    w=(gyro-x.bg)*dt
    f=accel-x.ba
    E,J,K=gamma(w)
    return State(x.R@E, x.v+dt*(gravity+x.R@J@f),
                 x.p+x.v*dt+dt*dt*(.5*gravity+x.R@K@f),x.bg,x.ba)


def linearization(state, gravity):
    R,v,p=state.R,state.v,state.p
    A=np.zeros((15,15))
    A[:3,9:12]=-R
    A[3:6,:3]=skew(gravity)
    A[3:6,9:12]=-skew(v)@R
    A[3:6,12:15]=-R
    A[6:9,3:6]=I3
    A[6:9,9:12]=-skew(p)@R
    G = np.zeros((15,12))
    G[:9,:6]=A[:9,9:15]
    G[9:,6:]=np.eye(6)
    return A,G


def predict(x,P,gyro,accel,dt,noise_std,gravity=np.array([0.,0.,-9.80665]), *, with_transition=False):
    if not (0 < dt <= .1):
        raise ValueError("propagate with a fresh IMU sample in intervals <=0.1 s")
    if np.shape(noise_std)!=(12,) or not np.all(np.asarray(noise_std)>=0):
        raise ValueError("need twelve nonnegative continuous noise densities")
    mid=flow(x,gyro,accel,gravity,.5*dt)
    A,G=linearization(mid,gravity)
    F=I15+dt*A+.5*dt*dt*(A@A)
    W=G*np.asarray(noise_std)[None,:]
    Q=W@W.T
    FQ=F@W
    P=F@P@F.T+.5*dt*(Q+FQ@FQ.T)
    out=(flow(x,gyro,accel,gravity,dt),(P+P.T)*.5)
    return (*out,F) if with_transition else out


def position_jacobian(x, lever=ZERO):
    r=x.p+x.R@lever
    H=np.zeros((3,15))
    H[:,:3]=-skew(r)
    H[:,6:9]=I3
    return H


def update(x,P,H,res,R):
    """Linearized correction with Joseph covariance, then right-error reset."""
    U=P@H.T
    S=H@U+R
    L=np.linalg.cholesky((S+S.T)*.5)
    K=np.linalg.solve(L.T,np.linalg.solve(L,U.T)).T
    d=K@res
    # Large rotational steps should be diagnosed, not treated as a local update.
    if not np.all(np.isfinite(d)) or np.linalg.norm(d[:3])>1:
        return x,P,False
    M=I15-K@H
    P=M@P@M.T+K@R@K.T
    J=reset_jacobian(d)
    P=J@P@J.T
    return inject(x,d),(P+P.T)*.5,True


def contrast(m):
    """Orthonormal Helmert rows: removes one common clock without a pivot."""
    if m<2:raise ValueError("need at least two satellites")
    D=np.zeros((m-1,m))
    for k in range(1,m):
        s=math.sqrt(k*(k+1))
        D[k-1,:k]=1/s
        D[k-1,k]=-k/s
    return D
