import numpy as np
from stage2.vortex_grid_lab import (periodic_derivative, divergence, curl,
    staggered_flux_projection, staggered_divergence, advection_rk4, run_benchmarks)


def test_spectral_derivative_sine():
    n=32; x=2*np.pi*np.arange(n)/n; q=np.sin(5*x)
    got=periodic_derivative(q,0,2*np.pi/n,'spectral')
    assert np.max(np.abs(got-5*np.cos(5*x))) < 1e-11


def test_spectral_div_curl_identity():
    n=16; h=2*np.pi/n
    x=2*np.pi*np.arange(n)/n; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    A=np.stack((np.sin(Y)*np.cos(Z),np.sin(Z)*np.cos(X),np.sin(X)*np.cos(Y)))
    assert np.max(np.abs(divergence(curl(A,(h,h,h),'spectral'),(h,h,h),'spectral'))) < 1e-11


def test_mac_projection_reduces_divergence():
    n=12; h=2*np.pi/n; rng=np.random.default_rng(42); v=rng.normal(size=(3,n,n,n))
    p=staggered_flux_projection(v,(h,h,h))
    d0=np.sqrt(np.mean(staggered_divergence(v,(h,h,h))**2))
    d1=np.sqrt(np.mean(staggered_divergence(p,(h,h,h))**2))
    assert d1 < 1e-11*d0


def test_spectral_advection_exact_to_time_integrator_accuracy():
    err,_=advection_rk4(32,3,1.0,0.1,'spectral')
    assert err < 3e-6


def test_fourth_order_derivative_converges_faster_than_second_order():
    errs={}
    for n in (16,32):
        x=2*np.pi*np.arange(n)/n; q=np.sin(3*x); exact=3*np.cos(3*x)
        h=2*np.pi/n
        errs[n]={m:np.linalg.norm(periodic_derivative(q,0,h,m)-exact)/np.sqrt(n) for m in ('fd2','fd4')}
    r2=errs[16]['fd2']/errs[32]['fd2']; r4=errs[16]['fd4']/errs[32]['fd4']
    assert r4 > r2*2.5


def test_benchmark_output_is_finite():
    data=run_benchmarks((8,))
    vals=[r['relative_l2_error'] for r in data['advection']]
    assert all(np.isfinite(vals))
    assert data['stretching'][0]['relative_error'] == 0.0
