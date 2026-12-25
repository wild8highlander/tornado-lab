"""v17. Resolved anelastic dynamics on a graded Cartesian grid, no needle seeds."""
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csr_matrix
from .mass_flow import MassGrid, divergence_1d, UTC, SOUNDINGS
from .lab_3d import assemble_full_3d_state
from .config import ControlVector
from .mirror_hyperbolas import HyperbolaConfig
from .screw import screw_pair
from .boundary_birth import drag_coefficient, surface_stress, buoyancy_curl, competition
from .resolved_needles import Tracker, invariants

ROOT = Path(__file__).resolve().parents[3]
for path in (ROOT, ROOT/'lab'):
    if str(path) not in sys.path:
        sys.path.insert(0,str(path))
from lab.master_equation import smagorinsky_eddy_viscosity
from atmospheric_fv import DEFAULT_ATMOSPHERE, load_sounding_profile
from moisture import load_moisture_profile, virtual_temperature_k
from tornado_state import pressure_deficit_profile


class Mesh:
    """Volume-weighted D D* inversion, zero wall fluxes, and adjoint stress stencil."""
    def __init__(self, shape, focus=.4):
        if not 0 <= focus < 1 or len(shape)!=3 or min(shape)<8:
            raise ValueError('Invalid focus/grid')
        self.shape = shape
        self.axes, self.widths, self.ops, self.basis = [], [], [], []
        self.grad, self.negadj = [], []
        eigs = []
        for i,n in enumerate(shape):
            t = np.linspace(-1 if i<2 else 0,1,n+1)
            edge = (300 if i<2 else 480)*(t-focus*np.sin(np.pi*t)/np.pi)
            w = np.diff(edge)
            x = (edge[1:]+edge[:-1])/2
            self.axes.append(x)
            self.widths.append(w)
            d = divergence_1d(n,1.).toarray()/w[:,None]
            self.ops.append(csr_matrix(d))
            b = np.sqrt(w[:,None]/w[None,:])*d
            lam,v = np.linalg.eigh(b@b.T)
            eigs.append(lam)
            self.basis.append(v)
            g = np.gradient(np.eye(n),x,axis=0,edge_order=2)
            self.grad.append(csr_matrix(g))
            self.negadj.append(csr_matrix(-g.T*w[None,:]/w[:,None]))
        a,b,c = eigs
        self.lam = a[:,None,None]+b[None,:,None]+c[None,None,:]
        self.lam[0,0,0] = np.inf
        self.h = [w.reshape(tuple(-1 if j==i else 1 for j in range(3)))
                  for i,w in enumerate(self.widths)]
        self.vol = self.h[0]*self.h[1]*self.h[2]
        self.sqrt = np.sqrt(self.vol)
        self.min_h = np.array([w.min() for w in self.widths])

    apply = staticmethod(MassGrid.apply)

    def div(self,m):
        return sum(self.apply(d,m[i],i) for i,d in enumerate(self.ops))

    def project(self,m):
        y = self.sqrt*self.div(m)
        for i,v in enumerate(self.basis):
            y = self.apply(v.T,y,i)
        y /= self.lam
        for i,v in enumerate(self.basis):
            y = self.apply(v,y,i)
        p = -y/self.sqrt
        return m+np.stack([self.apply(d.T,p*self.h[i],i)/self.h[i]
                           for i,d in enumerate(self.ops)]),p

    def gradient(self,u):
        return np.array([[self.apply(g,a,i) for i,g in enumerate(self.grad)] for a in u])


def closure(grad,rho,h,cs=.12,fixed=None):
    """Same deviatoric strain and local filter-volume formula as atmospheric_fv."""
    dev = .5*(grad+grad.swapaxes(0,1))
    tr = (dev[0,0]+dev[1,1]+dev[2,2])/3
    for i in range(3):
        dev[i,i] -= tr
    ss = np.einsum('ij...,ij...->...',dev,dev)
    mu0 = DEFAULT_ATMOSPHERE['dynamic_viscosity_pa_s']
    mut = smagorinsky_eddy_viscosity(rho,ss,*h,cs) if fixed is None else np.zeros_like(rho)
    mu = mu0+mut if fixed is None else rho*fixed
    return 2*mu*dev,mu/rho,2*mu*ss,2*mut*ss


def stress_force(mesh,tau):
    return np.stack([sum(mesh.apply(d,row[j],j) for j,d in enumerate(mesh.negadj)) for row in tau])


def initial(mesh):
    cfg = ControlVector(domain_radius_m=300.,z_top_m=480.)
    x,y,z = mesh.axes
    xyz = np.meshgrid(x,y,z,indexing='ij')
    r = np.hypot(*xyz[:2])
    dry = load_sounding_profile(str(SOUNDINGS),utc=UTC)
    moist = load_moisture_profile(SOUNDINGS,UTC)
    interp = lambda s,k: np.interp(z,s['height_agl_m'],s[k])
    tv = virtual_temperature_k(interp(dry,'temperature_k'),interp(moist,'theta_k'),interp(moist,'theta_v_k'))
    rho0 = interp(dry,'pressure_pa')/(DEFAULT_ATMOSPHERE['gas_constant_j_kg_k']*tv)
    dp = pressure_deficit_profile(r,1.,cfg.u_max_ref,cfg.r0_m)*rho0*np.exp(-(z-z[0])/5000.)
    # T1: adjacent pressure on wall, arithmetic average on interior faces.
    face = np.concatenate((dp[:,:,:1],.5*(dp[:,:,1:]+dp[:,:,:-1]),dp[:,:,-1:]),axis=2)
    g = DEFAULT_ATMOSPHERE['gravity_m_s2']
    rho = rho0-np.diff(face,axis=2)/(mesh.h[2]*g)
    if not np.all(rho>0):
        raise ValueError('Unphysical reference density')
    base = assemble_full_3d_state(cfg,HyperbolaConfig(z_top_m=480.),*mesh.shape,axes=mesh.axes)
    raw = np.stack([base['u'+a+'_total'] for a in 'xyz'])
    u = mesh.project(rho*raw)[0]/rho
    pair = screw_pair(dict(X=xyz[0],Y=xyz[1],R=r,survival=np.ones_like(r)))
    pair.eliminate_zeros()
    return rho,u,r,pair


def transport(mesh,rho,u,v,chi):
    """Internal faces cancel after volume integration. No air diffusion here."""
    air,dv,scalar = np.zeros_like(u),np.zeros_like(v),np.zeros_like(chi)
    for i,h in enumerate(mesh.h):
        a = [slice(None)]*3
        a[i] = slice(None,-1)
        l = tuple(a)
        a[i] = slice(1,None)
        r = tuple(a)
        left,right = (slice(None),)+l,(slice(None),)+r
        hl,hr = h[l],h[r]
        dist = .5*(hl+hr)
        m = .5*(rho[l]*u[i][l]+rho[r]*u[i][r])
        f = .5*m*(u[left]+u[right])
        air[left] -= f/hl
        air[right] += f/hr
        d = (v[right]-v[left])/dist
        dv[left] += (6./hl-np.minimum(v[i][l],0))*d
        dv[right] -= (6./hr+np.maximum(v[i][r],0))*d
        flux = m*np.where(m>=0,chi[l],chi[r])-3*(rho[l]+rho[r])*(chi[r]-chi[l])/dist
        scalar[l] -= flux/hl
        scalar[r] += flux/hr
    return air,dv,scalar/rho


def rhs(mesh,rho,u,v,chi,pair,dt,cs,fixed, *, return_pressure=False):
    grad = mesh.gradient(u)
    tau,nu,loss,sgs = closure(grad,rho,mesh.h,cs,fixed)
    cd = drag_coefficient(.1,mesh.widths[2][0])
    speed = np.array([max(abs(a).max(),abs(b).max()) for a,b in zip(u,v)])
    rate = sum(speed/mesh.min_h)+2*max(6.,nu.max())*sum(mesh.min_h**-2)+.7
    rate += 2*cd*np.hypot(*speed[:2])/mesh.min_h[2]
    if not np.isfinite(rate) or dt*rate>.95:
        raise ValueError(f'Reduce dt: stability indicator {dt*rate}')
    air,dv,dc = transport(mesh,rho,u,v,chi)
    drag,back = (pair @ np.r_[u.ravel(),v.ravel()]).reshape((2,)+u.shape)
    wall = surface_stress(u,rho,cd)
    visc = stress_force(mesh,tau)
    buoy = -DEFAULT_ATMOSPHERE['gravity_m_s2']*rho*chi
    f = air+visc+rho*drag
    f[:2,:,:,0] += wall/mesh.widths[2][0]
    f[2] += buoy
    coriolis = ControlVector().coriolis_f
    f[0] += coriolis*rho*u[1]
    f[1] -= coriolis*rho*u[0]
    dm,pressure = mesh.project(f)
    dot = lambda a,b: np.einsum('i...,i...->...',a,b)
    surface = np.zeros_like(rho)
    surface[:,:,0] = dot(u[:2,:,:,0],wall)/mesh.widths[2][0]
    work = dict(advection=dot(u,air), pressure=dot(u,dm-f), air_drag=rho*dot(u,drag),
                buoyancy=buoy*u[2],wall=surface, visc_transport=dot(u,visc)+loss,
                sgs=-sgs, other_visc=sgs-loss)
    result = (dm/rho,dv+back,dc),work,nu,grad
    return (*result, pressure) if return_pressure else result




def vertical_terms(grad,omega):
    tilt = omega[0]*grad[2,0]+omega[1]*grad[2,1]
    stretch = omega[2]*grad[2,2]
    return tilt,stretch


def filter_ops(mesh,sigma):
    ops = []
    for x,w in zip(mesh.axes,mesh.widths):
        d = (x[:,None]-x[None,:])/sigma
        k = np.exp(-.5*d*d)*w[None,:]
        ops.append(k/k.sum(axis=1,keepdims=True))
    return ops


def transfer(mesh,rho,u,ops):
    """Signed Favre deformation work at one Gaussian filter scale [W/m³]."""
    def filt(x):
        for i,k in enumerate(ops):
            x = mesh.apply(k,x,i)
        return x
    rh = filt(rho)
    vel = np.array([filt(rho*v)/rh for v in u])
    grad = mesh.gradient(vel)
    out = np.zeros_like(rho)
    for i in range(3):
        for j in range(i+1):
            cov = filt(rho*u[i]*u[j])-rh*vel[i]*vel[j]
            out -= cov*(grad[i,j] if i==j else grad[i,j]+grad[j,i])
    return out


def run(shape=(36,36,24),focus=.4,dt=.05,steps=120,every=6,cs=.12,fixed=None,contrast=3.):
    if not (0 < dt < np.inf and steps>=1 and every>=1 and 0<=cs<np.inf and
            (fixed is None or 0<fixed<np.inf) and 0<=contrast<=15):
        raise ValueError('Invalid parameters')
    mesh = Mesh(shape,focus)
    rho,u,r,pair = initial(mesh)
    v = u*np.array([.85,.85,.75])[:,None,None,None]
    chi = -(contrast/300)*np.tanh(u[2]/3)*np.exp(-(r/42.)**2)
    vol,z = mesh.vol,mesh.axes[2]
    zones = dict(core=(r<=84)&(z>=30)&(z<=450),ground=(r<=150)&(z<60),
                 interface=(r<=84)&(z>=90)&(z<=240))
    filters = {str(k):filter_ops(mesh,k) for k in (20,40)}
    trackers = [Tracker(q) for q in (.00075,.001,.00125,.002)]
    integral = lambda x: float(np.sum(vol*x))
    energy = lambda a: .5*integral(rho*np.sum(a*a,axis=0))
    initial_ke = energy(u)
    budget = {}
    rk_error = 0.
    frames=[]
    for step in range(steps+1):
        y = (u,v,chi)
        k,work,nu,grad = rhs(mesh,rho,*y,pair,dt,cs,fixed)
        if step%every==0 or step==steps:
            fields = invariants(u,mesh.axes)
            omega = fields[1]
            tilt,stretch = vertical_terms(grad,omega)
            buoy = buoyancy_curl(chi,DEFAULT_ATMOSPHERE['gravity_m_s2'],mesh.axes)
            cascade = {name:transfer(mesh,rho,u,f) for name,f in filters.items()}
            def region(mask):
                weights = vol[mask]/vol[mask].sum()
                mean = lambda a: float(np.sum(a[mask]*weights))
                return dict(tilt_rms_s2=mean(tilt**2)**.5,stretch_rms_s2=mean(stretch**2)**.5,
                            tilt_z_enstrophy_s3=mean(omega[2]*tilt),
                            stretch_z_enstrophy_s3=mean(omega[2]*stretch),
                            buoy_h_enstrophy_s3=mean(np.sum(omega[:2]*buoy[:2],axis=0)),
                            omega_z_rms_s1=mean(omega[2]**2)**.5,nu_mean=mean(nu),
                            transfer_w_m3={key:mean(val) for key,val in cascade.items()})
            objects = []
            for tr in trackers:
                tr.observe(fields,mesh.axes,dt*step,widths=mesh.widths)
                obs = tr.frames[-1]['objects']
                for j,obj in enumerate(obs,1):
                    mask = tr.prev==j
                    wt = vol[mask]/vol[mask].sum()
                    obj['stretch_s1'] = float(wt@fields[2][mask])
                    obj['nu_local'] = float(wt@nu[mask])
                    obj.update(competition(obj,obj['nu_local']))
                    obj['width_in_max_cells'] = float(obj['min_width_m']/max(np.max(np.broadcast_to(h,shape)[mask]) for h in mesh.h))
                    obj['work_w'] = {name:float(np.sum(vol[mask]*val[mask])) for name,val in work.items()}
                    obj['region'] = region(mask)
                objects.append(obs)
            frames.append(dict(t=dt*step,ke_j=energy(u),max_div=float(abs(mesh.div(rho*u)).max()),
                               nu_min=float(nu.min()),nu_max=float(nu.max()),
                               power_w={name:integral(x) for name,x in work.items()},
                               zones={name:region(mask) for name,mask in zones.items()},objects=objects))
        if step==steps:
            break
        pred = tuple(a+dt*b for a,b in zip(y,k))
        k2,w2,_,_ = rhs(mesh,rho,*pred,pair,dt,cs,fixed)
        for name,x in work.items():
            budget[name] = budget.get(name,0.)+.5*dt*integral(x+w2[name])
        rk_error += .25*dt**2*energy(k2[0]-k[0])
        u,v,chi = (a+.5*dt*(b+c) for a,b,c in zip(y,k,k2))
    return dict(shape=shape,focus=focus,min_h=mesh.min_h.tolist(),max_h=[float(w.max()) for w in mesh.widths],
                dt=dt,steps=steps,cs=cs if fixed is None else None,fixed=fixed,contrast=contrast,
                frames=frames,thresholds=[t.report() for t in trackers],work_j=budget,
                rk_defect_j=rk_error,balance_error_j=energy(u)-initial_ke-sum(budget.values())-rk_error)
