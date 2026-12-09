import unittest
try:
    import numpy as np
except ImportError:
    np=None

if np is not None:
    from cgnss.se23 import State, contrast, position_jacobian
    from cgnss.fusion import (block, clock_center_phase, clone_antenna,
                              fit_phase, propagate_joint, update_local)


@unittest.skipIf(np is None,"NumPy not installed")
class FusionTests(unittest.TestCase):
    def test_contrast_retains_nondiagonal_noise(self):
        H=np.arange(20).reshape(5,4)
        r=np.arange(5.)
        D=contrast(5)
        w=np.linspace(.4,1,5)
        A,b,C=block(H,r,2,w)
        np.testing.assert_allclose(A,D@H)
        np.testing.assert_allclose(b,D@r)
        np.testing.assert_allclose(C,D@np.diag(4/w)@D.T)
        self.assertGreater(np.linalg.norm(C-np.diag(np.diag(C))),.1)

    def test_clone_position_and_prediction_cross_covariance(self):
        x=State.origin()
        P=np.eye(15)
        clone,Q=clone_antenna(x,P)
        np.testing.assert_allclose(Q[:15,15:],position_jacobian(x).T)
        X,S=propagate_joint(x,Q,np.zeros(3),np.array([0,0,9.8]),.02,
                            np.full(12,.1),np.array([0,0,-9.8]))
        np.testing.assert_allclose(X.p,clone)
        np.testing.assert_array_equal(S[15:,15:],Q[15:,15:])
        self.assertGreater(np.linalg.eigvalsh(S).min(),-1e-12)
        self.assertGreater(np.linalg.norm(S[:15,15:]),0)

    def test_joint_relative_update_respects_cross_terms(self):
        x=State.origin()
        P=np.eye(15)
        q,S=clone_antenna(x,P)
        H=np.c_[position_jacobian(x),-np.eye(3)]
        new,V,old,passed=update_local(x,S,q,H,np.array([1.,2.,3.]),np.eye(3))
        self.assertTrue(passed)
        # Exact clone has no relative prior uncertainty, hence no update.
        np.testing.assert_array_equal(new.p,x.p)
        np.testing.assert_array_equal(old,q)
        np.testing.assert_array_equal(V,S)

    def test_circular_scores_do_not_depend_on_cycle_count(self):
        rng=np.random.default_rng(20)
        a=rng.normal(0,.3,size=(100,6))
        los=rng.normal(size=(6,3))
        los=los/np.linalg.norm(los,axis=1)[:,None]
        e=np.array([60,22,47,62,15,30.])
        s=np.array([20,28,42,16,45,35.])
        fit=fit_phase([(p,los,e,s) for p in a])
        # Use non-knot probes so floating-point roundoff cannot change rank ties.
        z=np.array([.24,.18,-.42,.28,-.11,.48])
        for arm in ("marginal","circula"):
            w=fit.weight(z,los,e,s,arm)
            np.testing.assert_allclose(w,fit.weight(z+np.arange(6)*2*np.pi,los,e,s,arm))
            self.assertTrue(np.all((.05<=w)&(w<=1)))
        delta=clock_center_phase(np.array([.05,.01,-.01,.005]),.2)
        np.testing.assert_allclose(delta,clock_center_phase(np.array([.85,.81,.79,.805]),.2))
