"""Numerical checks on the production time integrator; no network required."""
import unittest
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from scipy.signal import lsim
import sl_engine as e


def response(values, sub=1, case=0):
    motion = SimpleNamespace(dt=.005, t=np.arange(len(values))*.005, a=values)
    return e.solve(case, sub, motion, lambda *_: None, 0)


class Dynamics(unittest.TestCase):
    def test_rest(self):
        for case in range(3):
            out = response(np.zeros(51), case=case)
            np.testing.assert_array_equal(out['u'], 0)
            self.assertFalse(out['y'].any())

    def test_elastic_state_space(self):
        # Assemble tridiagonal stiffness independently of the difference matrix.
        for case in range(3):
            m,k,_,_,c,periods = e.model(case)
            K = np.diag(k+np.r_[k[1:],0])-np.diag(k[1:],1)-np.diag(k[1:],-1)
            I = np.eye(10)
            Z = I*0
            A = np.block([[Z,I],[-K/m[:,None],-c/m[:,None]]])
            B = np.r_[np.zeros(10),-np.ones(10)][:,None]
            t = np.arange(401)*.005
            ag = .001*np.sin(7*t)
            _,ref,_ = lsim((A,B,np.hstack([I,Z]),B[:10]), ag*e.G,t)
            errors = []
            for sub in (1,2):
                r = response(ag, sub, case)
                self.assertFalse(r['y'].any())
                errors.append(abs(r['u'][::sub]-ref).max()/abs(ref).max())
            print('ABC'[case], 'relative displacement errors:', *map(float,errors))
            self.assertLess(errors[1], .001)
            self.assertLess(errors[1], .4*errors[0])
            omega = np.sqrt(np.sort(np.linalg.eigvals(K/m[:,None])))
            np.testing.assert_allclose(2*np.pi/periods, omega, rtol=1e-9)

    def test_sdof_pulse_and_free_vibration(self):
        # Ten decoupled unit masses; constant acceleration until t=.5 s.
        # Check forced displacement, then discrete energy after release.
        n = np.ones(10)
        model = (n, 25*n, 2*n, n*0, np.zeros((10,10)), n*2*np.pi/5)
        with patch.object(e,'D',np.eye(10)), patch.object(e,'model',return_value=model):
            r = response(np.r_[np.ones(101),np.zeros(300)]/e.G, 4)
        t = r['t']; x = r['u'][:,0]
        np.testing.assert_allclose(x[:401], (np.cos(5*t[:401])-1)/25, atol=5e-7)
        v = np.diff(x)/np.diff(t)
        energy = .5*(v**2+25*((x[1:]+x[:-1])/2)**2)
        np.testing.assert_allclose(energy[405:],energy[405],rtol=1e-8)

    def test_yield(self):
        r = response(np.sin(np.arange(401)*.035),case=2)
        self.assertTrue(r['y'].any())
        self.assertGreater(r['energy'].sum(),0)
        self.assertLess(r['res'],1e-8)
