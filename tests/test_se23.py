import unittest
try:
    import numpy as np
except ImportError:
    np=None

if np is not None:
    from cgnss.se23 import (State, contrast, flow, gamma, inject, linearization,
                             position_jacobian, predict, update)


@unittest.skipIf(np is None,"NumPy not installed")
class SE23Tests(unittest.TestCase):
    def setUp(self):
        self.g=np.array([0.,0.,-9.8])
        self.x=State(gamma(np.array([.3,-.1,.7]))[0],np.array([6.,-2.,1.]),
                     np.array([10.,-9.,2.]),np.array([.01,.02,-.04]),np.array([.05,0.,-.03]))

    def difference(self, true, nominal):
        E=true.R@nominal.R.T
        d=np.array([E[2,1]-E[1,2],E[0,2]-E[2,0],E[1,0]-E[0,1]])/2
        return np.r_[d,true.v-E@nominal.v,true.p-E@nominal.p,
                     true.bg-nominal.bg,true.ba-nominal.ba]

    def test_constant_accel_exact_without_rotation(self):
        s=flow(State.origin(),np.zeros(3),np.array([4.,0.,9.8]),self.g,.25)
        np.testing.assert_allclose(s.p,[.125,0,0],atol=1e-15)
        np.testing.assert_allclose(s.v,[1,0,0],atol=1e-15)

    def test_right_error_dynamics_numeric(self):
        w=np.array([.1,-.3,.5]); f=np.array([.5,0.,9.8])
        dt=1e-4
        x1=flow(self.x,w,f,self.g,dt)
        I=np.eye(15)
        eps=2e-5
        F=np.stack([(self.difference(flow(inject(self.x,eps*u),w,f,self.g,dt),x1)
                    -self.difference(flow(inject(self.x,-eps*u),w,f,self.g,dt),x1))/(2*eps)
                    for u in I],axis=1)
        np.testing.assert_allclose((F-I)/dt,linearization(self.x,self.g)[0],atol=.001)

    def test_position_lever_jacobian(self):
        e=np.array([2.,-1.,.5]); eye=np.eye(15)*1e-6
        p=lambda x:x.p+x.R@e
        J=np.stack([(p(inject(self.x,d))-p(inject(self.x,-d)))/2e-6 for d in eye],axis=1)
        np.testing.assert_allclose(J,position_jacobian(self.x,e),atol=2e-9)

    def test_joseph_and_predict_psd(self):
        x,P=predict(self.x,np.eye(15),np.zeros(3),-self.g,.02,np.full(12,.05),self.g)
        Y,V,ok=update(x,P,position_jacobian(x),np.array([.3,0,0]),np.eye(3))
        self.assertTrue(ok)
        self.assertLess(np.linalg.norm(Y.p-x.p-[.3,0,0]),.3)
        self.assertGreater(np.linalg.eigvalsh(V).min(),0)
        self.assertTrue(np.array_equal(V,V.T))
        np.testing.assert_allclose(Y.R@Y.R.T,np.eye(3),atol=1e-13)

    def test_clock_contrast_preserves_covariance(self):
        D=contrast(7)
        np.testing.assert_allclose(D@np.ones(7),0,atol=2e-15)
        np.testing.assert_allclose(D@D.T,np.eye(6),atol=2e-15)
