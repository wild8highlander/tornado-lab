"""Stage 10: periodic-grid numerical verification laboratory.

This is a self-contained research harness, not a production atmospheric solver.
It compares Fourier and fourth-order finite-difference derivatives and provides
an exactly compatible staggered-flux Hodge projection on periodic grids.
"""
from __future__ import annotations
import argparse, json, math
from dataclasses import dataclass, asdict
from pathlib import Path
import numpy as np

_DATA_DIR = Path(__file__).resolve().parents[1] / 'data'


def periodic_derivative(a: np.ndarray, axis: int, dx: float, method: str) -> np.ndarray:
    if method == "spectral":
        n = a.shape[axis]
        k = 2*np.pi*np.fft.fftfreq(n, d=dx)
        shape = [1]*a.ndim; shape[axis] = n
        return np.fft.ifft(1j*k.reshape(shape)*np.fft.fft(a, axis=axis), axis=axis).real
    if method == "fd4":
        return (np.roll(a, 2, axis)-8*np.roll(a, 1, axis)
                +8*np.roll(a, -1, axis)-np.roll(a, -2, axis))/(12*dx)
    if method == "fd2":
        return (np.roll(a, -1, axis)-np.roll(a, 1, axis))/(2*dx)
    raise ValueError(f"unknown method: {method}")


def divergence(v: np.ndarray, spacing: tuple[float, ...], method: str) -> np.ndarray:
    return sum(periodic_derivative(v[i], i, spacing[i], method) for i in range(v.shape[0]))


def curl(v: np.ndarray, spacing: tuple[float, float, float], method: str) -> np.ndarray:
    d = lambda f, ax: periodic_derivative(f, ax, spacing[ax], method)
    return np.stack((d(v[2],1)-d(v[1],2), d(v[0],2)-d(v[2],0), d(v[1],0)-d(v[0],1)))


def staggered_flux_projection(v: np.ndarray, spacing: tuple[float, float, float]) -> np.ndarray:
    """Hodge-project periodic face-flux arrays using compatible MAC symbols.

    Components are face-normal fluxes, each stored on an N^3 periodic index
    lattice. The divergence symbol is (1-exp(-i theta))/h; its adjoint is used
    for the pressure-gradient correction. This is the Fourier-space projection
    associated with the staggered divergence/gradient pair.
    """
    if v.ndim != 4 or v.shape[0] != 3:
        raise ValueError("v must have shape (3,nx,ny,nz)")
    shape = v.shape[1:]
    vh = np.fft.fftn(v, axes=(1,2,3))
    symbols = []
    for ax, (n,h) in enumerate(zip(shape, spacing)):
        theta = 2*np.pi*np.fft.fftfreq(n)
        sh = [1,1,1]; sh[ax] = n
        symbols.append((1-np.exp(-1j*theta)).reshape(sh)/h)
    divh = sum(symbols[i]*vh[i] for i in range(3))
    denom = sum(np.abs(s)**2 for s in symbols)
    ph = np.zeros(shape, dtype=np.complex128)
    mask = denom > 0
    ph[mask] = divh[mask]/denom[mask]
    out = np.empty_like(vh)
    for i in range(3):
        out[i] = vh[i] - np.conjugate(symbols[i])*ph
    return np.fft.ifftn(out, axes=(1,2,3)).real


def staggered_divergence(v: np.ndarray, spacing: tuple[float, float, float]) -> np.ndarray:
    out = np.zeros(v.shape[1:], dtype=float)
    for ax,h in enumerate(spacing):
        out += (v[ax]-np.roll(v[ax],1,axis=ax))/h
    return out


def advection_rk4(n: int, mode: int, velocity: float, courant: float, method: str, periods: float=1.0):
    """Integrate q_t + U q_x=0 on [0,2pi), return relative L2 error."""
    x = 2*np.pi*np.arange(n)/n
    def deriv(q): return -velocity*periodic_derivative(q,0,2*np.pi/n,method)
    q = np.sin(mode*x)
    dx = 2*np.pi/n
    dt = courant*dx/max(abs(velocity),1e-30)
    t_end = periods*2*np.pi/max(abs(velocity),1e-30)
    steps = int(math.ceil(t_end/dt)); dt=t_end/steps
    for _ in range(steps):
        k1=deriv(q); k2=deriv(q+0.5*dt*k1); k3=deriv(q+0.5*dt*k2); k4=deriv(q+dt*k3)
        q += dt*(k1+2*k2+2*k3+k4)/6
    exact=np.sin(mode*(x-velocity*t_end))
    return float(np.linalg.norm(q-exact)/np.linalg.norm(exact)), steps


def run_benchmarks(resolutions=(16,32,64), mode=3):
    results={"schema":"stage10-vortex-grid-lab-v1", "scope":"periodic manufactured/analytic tests; not atmospheric tornado validation", "advection":[], "projection":[], "operator_identities":[], "stretching":[]}
    for n in resolutions:
        for method in ("fd2","fd4","spectral"):
            err,steps=advection_rk4(n,mode,1.0,0.12,method)
            results["advection"].append({"n":n,"method":method,"mode":mode,"relative_l2_error":err,"rk4_steps":steps})
        rng=np.random.default_rng(20261222+n)
        v=rng.normal(size=(3,n,n,n))
        h=2*np.pi/n
        vp=staggered_flux_projection(v,(h,h,h))
        before=float(np.sqrt(np.mean(staggered_divergence(v,(h,h,h))**2)))
        after=float(np.sqrt(np.mean(staggered_divergence(vp,(h,h,h))**2)))
        results["projection"].append({"n":n,"divergence_rms_before":before,"divergence_rms_after":after,"reduction_factor":before/max(after,1e-300)})
        # Compatible spectral curl-div identity on a smooth periodic vector field.
        axes=[2*np.pi*np.arange(n)/n for _ in range(3)]
        X,Y,Z=np.meshgrid(*axes,indexing='ij')
        A=np.stack((np.sin(Y)*np.cos(Z),np.sin(Z)*np.cos(X),np.sin(X)*np.cos(Y)))
        dc=float(np.max(np.abs(divergence(curl(A,(h,h,h),"spectral"),(h,h,h),"spectral"))))
        results["operator_identities"].append({"n":n,"spectral_div_curl_max_abs":dc})
    # Exact affine-flow vortex-stretching identity: u=(a x,-a y/2,-a z/2), omega=(w,0,0).
    a,w=0.7,1.3
    grad_u=np.diag([a,-a/2,-a/2]); omega=np.array([w,0.,0.])
    stretch=grad_u@omega
    results["stretching"].append({"case":"incompressible_affine_strain_manufactured_solution","strain_rate_s1":a,"initial_vorticity_s1":w,"computed_stretch_vector_s2":stretch.tolist(),"expected_x_component_s2":a*w,"relative_error":float(abs(stretch[0]-a*w)/abs(a*w)),"note":"algebraic manufactured identity, not a time-evolved CFD solution"})
    return results


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--resolutions',nargs='+',type=int,default=[16,32,64])
    ap.add_argument('--output',default=str(_DATA_DIR / 'stage10_benchmark.json'))
    args=ap.parse_args()
    data=run_benchmarks(tuple(args.resolutions))
    out=Path(args.output); out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(data,indent=2),encoding='utf-8')
    print(json.dumps({"output":str(out),"advection_cases":len(data['advection']),"projection_cases":len(data['projection'])},indent=2))

if __name__=='__main__': main()
