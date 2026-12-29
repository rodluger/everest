#!/usr/bin/env python
# -*- coding: utf-8 -*-
'''
test_transit_prior.py
---------------------

Check that the cross-validation step uses the same transit depth prior
covariance (in flux units) as the final model in `Basecamp.compute()`.

'''

import everest
from everest.detrender import Detrender
import numpy as np
from types import SimpleNamespace


class _TransitModel(object):
    '''
    A box-shaped stand-in for :py:class:`everest.transit.TransitModel`:
    unit depth shape, fractional depth and fractional depth variance.

    '''

    def __init__(self, depth=0.01, sig_RpRs=0.001):
        self.depth = depth
        self.var_depth = (2 * sig_RpRs) ** 2

    def __call__(self, time):
        return -1. * (np.abs(time - 5.) < 0.2)


def test_cv_transit_prior():
    '''

    '''

    n = 200
    rng = np.random.RandomState(2)
    time = np.linspace(0., 10., n)
    med = 3.5e5
    fraw = med * (1 + 1e-4 * rng.randn(n))
    fraw_err = np.sqrt(med) * np.ones(n)
    fpix = np.abs(rng.randn(n, 4)) + 1
    tm = _TransitModel()

    star = SimpleNamespace(
        fraw=fraw, fraw_err=fraw_err, time=time, kernel='Basic',
        kernel_params=[np.sqrt(med), 10. * np.sqrt(med), 1.],
        pld_order=1, lam_idx=0, transit_model=[tm],
        get_masked_chunk=lambda b: np.arange(n),
        X=lambda i, j=slice(None): fpix[j] / fpix[j].sum(axis=1)[:, None])

    mask = np.arange(80, 100)
    A, B, C, mK, f, m1, m2 = Detrender.cv_precompute(star, mask, 0)

    # Same prior covariance as in `Basecamp.compute()`
    X2 = tm(time[m2]).reshape(-1, 1)
    Ctrue = np.nanmedian(fraw) ** 2 * tm.var_depth * np.dot(X2, X2.T)
    assert np.allclose(C, Ctrue), \
        "Transit prior covariance in `cv_precompute` is not in flux units."


if __name__ == '__main__':
    test_cv_transit_prior()
    print("Transit prior test passed.")
