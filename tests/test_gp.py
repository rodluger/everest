#!/usr/bin/env python
# -*- coding: utf-8 -*-
'''
test_gp.py
----------

Test the GP kernels, the likelihood gradient and the hyperparameter
optimizer for both the `Basic` and the `QuasiPeriodic` kernels.

'''

import everest
from everest import gp
import numpy as np


def _light_curve(n=300, seed=1):
    '''
    A simple synthetic light curve (e-/s) with a quasi-periodic signal.

    '''

    rng = np.random.RandomState(seed)
    time = np.linspace(0., 30., n)
    errors = 5. * np.ones(n)
    flux = 1000. + 20. * np.sin(2 * np.pi * time / 7.) + \
        errors * rng.randn(n)
    return time, flux, errors


def test_quasiperiodic_kernel():
    '''
    The QuasiPeriodic covariance must be
    a^2 exp(-gamma sin^2(pi |dt| / P)), with P in days.

    '''

    time = np.linspace(0., 30., 50)
    w, a, g, p = 2., 3., 1.5, 7.
    K = gp.GP('QuasiPeriodic', [w, a, g, p]).get_matrix(time)
    dt = time[:, None] - time[None, :]
    Ktrue = a ** 2 * np.exp(-g * np.sin(np.pi * dt / p) ** 2)
    assert np.allclose(K, Ktrue), "Wrong QuasiPeriodic covariance."


def test_gradient():
    '''
    The analytic gradient returned by `NegLnLike` must agree with
    finite differences in the kernel parameters.

    '''

    time, flux, errors = _light_curve()
    for kernel, x in [('Basic', [4., 15., 3.]),
                      ('QuasiPeriodic', [4., 15., 1.5, 7.3])]:
        x = np.array(x)
        nll, ngr = gp.NegLnLike(x, time, flux, errors, kernel)
        num = np.zeros_like(x)
        for i in range(len(x)):
            h = 1e-6 * x[i]
            xp = np.array(x)
            xm = np.array(x)
            xp[i] += h
            xm[i] -= h
            num[i] = (gp.NegLnLike(xp, time, flux, errors, kernel)[0] -
                      gp.NegLnLike(xm, time, flux, errors, kernel)[0]) / \
                (2 * h)
        assert np.allclose(ngr, num, rtol=1e-4, atol=1e-6), \
            "Wrong %s gradient: %s vs. %s" % (kernel, ngr, num)


def test_default_guess():
    '''
    `GetKernelParams` must run with the default initial guess.

    '''

    # Newer versions of scipy return `task` as a string; the logging
    # in `GetKernelParams` expects bytes
    fmin_l_bfgs_b = gp.fmin_l_bfgs_b

    def fmin_bytes(*args, **kwargs):
        x, f, d = fmin_l_bfgs_b(*args, **kwargs)
        if not isinstance(d['task'], bytes):
            d['task'] = d['task'].encode('utf-8')
        return x, f, d

    gp.fmin_l_bfgs_b = fmin_bytes
    try:
        time, flux, errors = _light_curve()
        for kernel, npars in [('Basic', 3), ('QuasiPeriodic', 4)]:
            x = gp.GetKernelParams(time, flux, errors, kernel=kernel,
                                   giter=1, gmaxf=10)
            assert len(x) == npars, \
                "Wrong number of %s kernel parameters." % kernel
    finally:
        gp.fmin_l_bfgs_b = fmin_l_bfgs_b


if __name__ == '__main__':
    test_quasiperiodic_kernel()
    test_gradient()
    test_default_guess()
    print("All GP tests passed.")
