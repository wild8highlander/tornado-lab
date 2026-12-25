"""v18: horizontal wall arcs, rising screws and pressure-sensitive rivets.

The event rules and the optional extra couplings are research closures, not
established tornado mechanisms. Pressure equilibration never resets velocity.
"""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import map_coordinates
from .cascade import Mesh, initial, rhs, stress_force
from .config import THETA_B_RAD


@dataclass(frozen=True)
class Model:
    turn_limit: float = .25      # differential turns across 60 m
    match: float = .10           # fraction of initial core pressure deficit
    tension: float = .01         # accumulated log extension
    pressure_rate: float = .01   # fraction of initial deficit / second
    memory_s: float = 2.
    mixing: float = 6.           # m²/s extra vertical coefficient
    screw_gain: float = .10
    b: bool = True
    feedback: bool = True

    def __post_init__(self):
        vals = (self.turn_limit,self.match,self.tension,self.pressure_rate,
                self.memory_s,self.mixing,self.screw_gain)
        if not all(np.isfinite(vals)) or min(vals)<0 or not (0<self.match<.5 and self.memory_s>0):
            raise ValueError('Invalid wall closure')


def heave(b):
    # Additive b-node in research/tornado_assembly/scripts/b_water.py.
    sin_beta = .75 - (np.sin(THETA_B_RAD) if b else 0.)
    return .5*(1.-sin_beta**2)


def wall_events(needle, screw, tension, change, gap, turns, armed, model):
    """Pressure relative to the same level; both signs of change can make a rivet."""
    rivet = needle & screw & (tension>model.tension) & (abs(change)>model.pressure_rate)
    mixing = (armed & (abs(turns)>=model.turn_limit) & (gap<=model.match))
    return rivet, mixing


def collapse(deficit, speed, p0, u0):
    """Separate diagnostic, not a switch in the dynamics."""
    return bool(p0>0 and u0>0 and abs(deficit)<.2*p0 and abs(speed)<.2*u0)


def ring_count(mask):
    # Connected arcs, including a closed ring and seam-crossing arcs.
    return int(np.sum(mask & ~np.roll(mask,1,axis=1))+mask.all(axis=1).sum())


class Wall:
    """Material azimuth labels at fixed heights. Radial positions follow measured RMW."""
    def __init__(self,mesh,model,n=64):
        self.mesh,self.model = mesh,model
        self.z = mesh.axes[2]
        self.base = np.arange(n)*2*np.pi/n
        self.phi = np.tile(self.base,(len(self.z),1))
        self.origin = self.phi.copy()
        self.dtheta = 2*np.pi/n
        self.ttl = np.zeros_like(self.phi)
        self.previous = None
        self.ref = None
        x,y,_ = mesh.axes
        self.rr = np.hypot(x[:,None],y)
        self.theta = np.arctan2(y,x[:,None])
        self.radii = np.linspace(0.,270.,109)
        self.lookup = self.coords(self.radii[:,None,None],self.origin)
        self.upper = np.abs(self.z[:,None]+60-self.z[None,:]).argmin(axis=1)
        self.lower = np.abs(self.z[:,None]-60-self.z[None,:]).argmin(axis=1)
        self.other = np.where(self.z+60<=self.z[-1],self.upper,self.lower)
        self.valid = (self.z>=self.z[1]) & (self.z<=self.z[-2])

    def coords(self,r,phi):
        x,y,_ = self.mesh.axes
        return np.array(np.broadcast_arrays(np.interp(r*np.cos(phi),x,np.arange(len(x))),
            np.interp(r*np.sin(phi),y,np.arange(len(y))),np.arange(len(self.z))[:,None]))

    def radius(self,u):
        vx,vy = (map_coordinates(v,self.lookup,order=1) for v in u[:2])
        vt = (vy*np.cos(self.base)-vx*np.sin(self.base)).mean(axis=2)
        k = np.argmax(vt,axis=0)
        if np.any((k==0)|(k==len(self.radii)-1)):
            raise ValueError('Peak outside radius search range')
        j = np.arange(len(k))
        l,c,r = vt[k-1,j],vt[k,j],vt[k+1,j]
        dx = .5*(l-r)/(l+r-2*c)
        return self.radii[k]+dx*(self.radii[1]-self.radii[0]),c+.25*dx*(r-l)

    def paint(self,values,rc):
        """Periodic interpolation onto a narrow annulus, no wrapping in height."""
        angle = self.theta.ravel()
        layers = [np.interp(angle,p,v,period=2*np.pi) for p,v in zip(self.phi,values)]
        result = np.stack(layers,axis=1).reshape(self.mesh.shape)
        return result*np.exp(-.5*((self.rr[:,:,None]-rc)/15.)**2)

    def diagnose(self,u,p,grad,dt):
        model = self.model
        rc,peak = self.radius(u)
        pos = self.coords(rc[:,None],self.phi)
        inner = self.coords(.8*rc[:,None],self.phi)
        def sample(a,points=pos):
            return map_coordinates(a,points,order=1)
        sn,cs = np.sin(self.phi),np.cos(self.phi)
        speed = cs*sample(u[1])-sn*sample(u[0])
        omega = speed/rc[:,None]
        wx = grad[2,1]-grad[1,2]
        wy = grad[0,2]-grad[2,0]
        wz = grad[1,0]-grad[0,1]
        wt = cs*sample(wy)-sn*sample(wx)
        wr = cs*sample(wx)+sn*sample(wy)
        needle = (abs(wt)>.02)&(abs(wt)>abs(wr))&self.valid[:,None]
        vertical = sample(wz,inner)
        w = sample(u[2],inner)
        # Local vertical rotation dominates planar strain; require ascent across two levels.
        qxy = -.5*(grad[0,0]**2+grad[1,1]**2+2*grad[0,1]*grad[1,0])
        mean_w = sample(u[2],self.coords(.8*rc[:,None],self.origin)).mean(axis=1)
        up = (w>np.maximum(.3,mean_w[:,None]))&(sample(qxy,inner)>.001)&(abs(vertical)>.05)
        # Test the neighbour at the SAME azimuth even after differential winding.
        near = inner.copy()
        near[2] += 1
        near[2] = np.minimum(near[2],len(rc)-1)
        screw = up & (sample(u[2],near)>.3) & (sample(qxy,near)>.001) & (sample(wz,near)*vertical>0) & self.valid[:,None]
        pw,ps = sample(p),sample(p,inner)
        # Fixed-angle mean: material labels may cluster as the wall moves.
        mean_p = sample(p,self.coords(rc[:,None],self.origin)).mean(axis=1)
        centre = sample(p,self.coords(0.,self.origin)).mean(axis=1)
        deficit = mean_p-centre
        if self.ref is None:
            self.ref = np.maximum(abs(deficit),10.)[:,None]
        anomaly = (pw-mean_p[:,None])/self.ref
        change = np.zeros_like(pw) if self.previous is None else (anomaly-self.previous)/dt
        gap = abs(pw-ps)/self.ref
        travel = self.phi-self.origin
        turns = (travel-travel[self.other])/(2*np.pi)
        # Extension of a horizontal material arc relative to the mean wall dilation.
        separation = np.roll(travel,-1,axis=1)-np.roll(travel,1,axis=1)
        extension = np.log(np.maximum(1+separation/(2*self.dtheta),1e-10))
        tension = np.maximum(extension,0.)
        # A displaced arc with a pressure change is not itself a vortex.
        # Require local planar rotation on the wall, not just in the updraft.
        wall_vortex = (sample(qxy)>0)&(abs(sample(wz))>.05)
        slip = travel-travel.mean(axis=1,keepdims=True)
        rivet,mix = wall_events(needle & wall_vortex & (abs(slip)>.005),
                                screw,tension,change,gap,turns,self.ttl>0,model)
        old = self.ttl>0
        depth = (self.z>=40)&(self.z<=200)
        record = dict(wall_vortices=int(wall_vortex.sum()),
                      rise_arcs=ring_count(rivet&(change>0)),fall_arcs=ring_count(rivet&(change<0)),
                      min_loaded_gap=float(gap[old].min()) if old.any() else None,
                      max_loaded_turns=float(abs(turns[old]).max()) if old.any() else None,
                      mean_gap_pa=float(abs(pw-ps)[self.valid].mean()),
                      max_extension=float(tension[self.valid].max()),
                      theta_slip_rad=float(np.std(travel,axis=1)[self.valid].mean()),
                      rc_m=rc.tolist(),peak_ms=peak.tolist(),deficit_pa=deficit.tolist(),
                      pressure_pa=float(deficit[depth].mean()),swirl_ms=float(peak[depth].mean()),
                      arcs=ring_count(needle),screw_sites=int(screw.sum()),
                      positive=int((rivet&(change>0)).sum()),negative=int((rivet&(change<0)).sum()),
                      loaded=int(old.sum()),twisted=int((old&(abs(turns)>=model.turn_limit)).sum()),
                      matched=int((old&(gap<=model.match)).sum()),mix_sites=int(mix.sum()),
                      max_turns=float(abs(turns[self.valid]).max()),
                      marker_min_gap=float((self.dtheta+np.roll(travel,-1,axis=1)-travel).min()))
        if hasattr(self, 'collective'):
            mix = self.collective(record, pos, inner, grad, needle, screw, rivet,
                                  old, gap, turns, mix, rc, dt)
        masks = (needle,screw,rivet&(change>0),rivet&(change<0),mix)
        record['markers'] = [np.round(self.phi% (2*np.pi),4).tolist(),
                             sum((a>0).astype(int)*(1<<i) for i,a in enumerate(masks)).tolist()]
        # Store history only after the observation; matching must FOLLOW a loaded state.
        if record['marker_min_gap']<=0:
            raise ValueError('Material markers crossed: reduce dt')
        lift = self.paint((needle&screw)*abs(vertical),.8*rc)
        drag = self.paint(rivet.astype(float),rc)
        diffuse = self.paint(mix.astype(float),rc)
        self.ttl = np.where(rivet&(gap>2*model.match),model.memory_s,np.maximum(0.,self.ttl-dt))
        self.previous = anomaly
        self.phi += dt*omega
        return record,lift,drag,diffuse


def forces(mesh,model,rho,u,grad,theta,maps):
    """Skew redirection, local braking and dissipative directional mixing."""
    lift,drag,mix = maps
    sn,cs = np.sin(theta)[:,:,None],np.cos(theta)[:,:,None]
    tangential = cs*u[1]-sn*u[0]
    rate = model.screw_gain*heave(model.b)*lift
    screw = rho*rate*np.stack([sn*u[2],-cs*u[2],tangential])
    brake = -.005*rho*drag*np.hypot(u[0],u[1])/15.*u
    coeff = rho*model.mixing*mix
    tensor = grad*coeff*np.array([.25,.25,1.])[None,:,None,None,None]
    diffusion = stress_force(mesh,tensor)
    return dict(screw=screw,rivet=brake,mixing=diffusion)


def run(shape=(36,36,24),dt=.05,steps=240,every=6,model=Model(),wall_class=Wall):
    if not 0<dt<np.inf or steps<1 or every<1:
        raise ValueError('Invalid integration parameters')
    mesh = Mesh(shape)
    wall = wall_class(mesh,model)
    rho,u,r,pair = initial(mesh)
    v = u*np.array([.85,.85,.75])[:,None,None,None]
    chi = -.01*np.tanh(u[2]/3)*np.exp(-(r/42.)**2)
    vol = mesh.vol
    integrate = lambda a: float(np.sum(a*vol))
    ke = lambda a: .5*integrate(rho*np.sum(a*a,axis=0))
    energy0 = ke(u)
    frames,work = [],{}
    defect = 0.
    n_events = {key:0 for key in ('positive','negative','mix_sites')}
    first_mix = None
    weak_for = 0.
    longest = 0.
    min_sep = np.inf
    max_div = 0.
    def stage(y,maps=None):
        k,power,_,grad,p = rhs(mesh,rho,*y,pair,dt,.12,None,return_pressure=True)
        extra = {}
        if maps is None:
            record,*maps = wall.diagnose(y[0],p,grad,dt)
        else:
            record = None
        if model.feedback:
            extra = forces(mesh,model,rho,y[0],grad,wall.theta,maps)
            if dt*(model.screw_gain*maps[0].max()+4*model.mixing*maps[2].max()*sum(mesh.min_h**-2))>.5:
                raise ValueError('Reduce dt for wall coupling')
            raw = sum(extra.values())
            dm,correction = mesh.project(raw)
            k = (k[0]+dm/rho,k[1],k[2])
            for key,force in dict(extra,wall_pressure=dm-raw).items():
                power[key] = np.sum(y[0]*force,axis=0)
        return k,{key:integrate(a) for key,a in power.items()},record,maps
    for i in range(steps+1):
        y = (u,v,chi)
        k,power,rec,maps = stage(y)
        min_sep = min(min_sep,rec['marker_min_gap'])
        max_div = max(max_div,float(abs(mesh.div(rho*u)).max()))
        if not i:
            p0,u0 = rec['pressure_pa'],rec['swirl_ms']
        weak = collapse(rec['pressure_pa'],rec['swirl_ms'],p0,u0)
        weak_for = (weak_for+dt if weak else 0.) if i else 0.
        longest = max(longest,weak_for)
        if rec['mix_sites'] and first_mix is None:
            first_mix = i*dt
        if i<steps:
            for key in n_events:
                n_events[key] += rec[key]
        if i%every==0 or i==steps:
            j = len(mesh.axes[2])//4
            flux = .5*(rho[:,:,j]*u[2,:,:,j]+rho[:,:,j-1]*u[2,:,:,j-1])
            up = float(np.sum(np.maximum(flux,0)*mesh.h[0][:,:,0]*mesh.h[1][:,:,0]))
            if wall_class is not Wall or shape!=(36,36,24) or dt!=.05 or model!=Model():
                del rec['markers']
            frames.append(dict(rec,t=i*dt,ke_j=ke(u),up_kg_s=up,wall_power_w=power.get('rivet',0.)))
        if i==steps:
            break
        predictor = tuple(a+dt*b for a,b in zip(y,k))
        k2,p2,_,_ = stage(predictor,maps)
        for key,x in power.items():
            work[key] = work.get(key,0.)+.5*dt*(x+p2[key])
        defect += .25*dt**2*ke(k2[0]-k[0])
        u,v,chi = (a+.5*dt*(b+c) for a,b,c in zip(y,k,k2))
    return dict(shape=shape,dt=dt,z_m=wall.z.tolist(),flux_height_m=float(mesh.widths[2][:j].sum()),
                marker_min_gap=float(min_sep),model=vars(model),frames=frames,work_j=work,rk_defect_j=defect,max_div=max_div,
                relative_balance=abs(ke(u)-energy0-sum(work.values())-defect)/energy0,
                site_samples=n_events,first_match_twist_s=first_mix,longest_weak_s=longest,
                collapse_detected=longest>=1.)
