"""Circular gate and passive time-differenced range updates for local replay."""
from dataclasses import dataclass
import numpy as np

from .se23 import I15, ZERO, contrast, inject, position_jacobian, predict, reset_jacobian

TAU=2*np.pi


def wrap(x):
    return (x+np.pi)%TAU-np.pi


def circ_density(d,r,shift):
    return np.log1p(-r*r)-np.log((1-r)**2 + 4*r*np.sin(wrap(d-shift)/2)**2)


def fit_difference(samples):
    z=np.exp(1j*np.asarray(samples)).mean()
    if not np.isfinite(z):
        raise ValueError("nonfinite circular fit")
    return min(.95,float(abs(z))),float(np.angle(z))


@dataclass(frozen=True)
class PhaseCalibration:
    """Marginal empirical PIT, with a fixed cut and a pooled fallback.

    Matrices of observed phase residuals are already centered on the circle.
    Edges use a fixed, earlier-observed set of common satellites per epoch.
    No trajectory is consulted by this object during filtering.
    """
    pooled: np.ndarray
    bins: tuple
    near: tuple
    far: tuple
    marginal_limit: float

    @staticmethod
    def band(elevation, cn0):
        return int(elevation>=30)+2*int(cn0>=37)

    def pit(self,a,elev,cn0):
        u=np.empty(len(a))
        for i,v in enumerate(wrap(a)):
            b=self.bins[self.band(elev[i],cn0[i])] if np.isfinite(cn0[i]) else self.pooled
            if len(b)<40:b=self.pooled
            lo=np.searchsorted(b,v,'left')
            hi=np.searchsorted(b,v,'right')
            u[i]=TAU*(.5*(lo+hi)+.5)/(len(b)+1)
        return u

    def weight(self,angles,los,elev,cn0,mode):
        if mode not in ("marginal","circula"):
            raise ValueError("unknown circular gate")
        # Circular distance from no phase error preserves branch invariance.
        z=np.abs(wrap(angles))
        scale=max(self.marginal_limit,.10)
        w=np.minimum(1.,scale/np.maximum(scale,z))
        if mode=="marginal" or len(angles)<4:
            return np.clip(w,.05,1.)
        u=self.pit(angles,elev,cn0)
        similarity=los@los.T
        i,j=np.triu_indices(len(angles),1)
        near=similarity[i,j]>=np.cos(np.pi/4)
        logd=np.empty(len(i))
        for mask,(r,mu) in ((near,self.near),(~near,self.far)):
            logd[mask]=circ_density(u[i[mask]]-u[j[mask]],r,mu)
        # Add only negative log-compatibilities. This is a pseudolikelihood
        # weighting rule, not an estimate of sample-wise mutual information.
        losses=np.zeros(len(u))
        n=np.zeros(len(u))
        for k in (i,j):
            np.add.at(losses,k,np.maximum(0.,-logd))
            np.add.at(n,k,1)
        return np.clip(w*np.exp(-losses/np.maximum(n,1)),.05,1.)


def fit_phase(calibration_epochs):
    all_values=[]; bands=[[] for _ in range(4)]
    for angles,los,elev,cn0 in calibration_epochs:
        angles=wrap(np.asarray(angles))
        all_values.extend(angles)
        for a,e,s in zip(angles,elev,cn0):
            bands[PhaseCalibration.band(e,s)].append(a)
    if len(all_values)<40:
        raise ValueError("too little phase calibration data")
    pooled=np.sort(all_values)
    bins=tuple(np.sort(b) for b in bands)
    limit=float(np.quantile(np.abs(pooled),.85))
    init=PhaseCalibration(pooled,bins,(0.,0.),(0.,0.),limit)
    diffs=[[],[]]
    for a,los,e,s in calibration_epochs:
        u=init.pit(a,e,s)
        i,j=np.triu_indices(len(a),1)
        n=np.einsum('ij,ij->i',los[i],los[j])>=np.cos(np.pi/4)
        diffs[0].extend((u[i]-u[j])[n])
        diffs[1].extend((u[i]-u[j])[~n])
    fit=[fit_difference(d) if len(d)>=40 else (0.,0.) for d in diffs]
    return PhaseCalibration(pooled,bins,*fit,limit)


def range_geometry(point, satellites):
    delta=point[None,:]-satellites
    distance=np.linalg.norm(delta,axis=1)
    if np.any(distance<1):
        raise ValueError("invalid range geometry")
    return distance,delta/distance[:,None]


def clock_center_phase(errors,wavelength):
    z=errors*TAU/wavelength
    # Only angles are used for scores; the actual phase update retains metre units.
    center=np.angle(np.sum(np.exp(1j*z)))
    return wrap(z-center)


def block(jac,res,sigma,w):
    d=contrast(len(res))
    var=np.broadcast_to(np.asarray(sigma)**2,(len(res),))/w
    return d@jac,d@res,(d*var[None,:])@d.T


def update_local(x,P,prev,H,y,V):
    """Joint state/previous-antenna update. Old antenna error is additive."""
    U=P@H.T
    S=H@U+V
    L=np.linalg.cholesky((S+S.T)*.5)
    K=np.linalg.solve(L.T,np.linalg.solve(L,U.T)).T
    d=K@y
    if not np.all(np.isfinite(d)) or np.linalg.norm(d[:3])>1.0:
        return x,P,prev,False
    B=np.eye(P.shape[0])-K@H
    C=B@P@B.T+K@V@K.T
    J=np.eye(P.shape[0])
    J[:15,:15]=reset_jacobian(d[:15])
    C=J@C@J.T
    return inject(x,d[:15]),(C+C.T)*.5,None if prev is None else prev+d[15:],True


def clone_antenna(x,P,lever=ZERO):
    H=position_jacobian(x,lever)
    U=P@H.T
    return x.p+x.R@lever,np.block([[P,U],[U.T,H@U]])


def propagate_joint(x,P,gyro,accel,dt,noise,g):
    x,Q,F=predict(x,P[:15,:15],gyro,accel,dt,noise,g,with_transition=True)
    if P.shape==(15,15):
        return x,Q
    U=F@P[:15,15:]
    return x,np.block([[Q,U],[U.T,P[15:,15:]]])
