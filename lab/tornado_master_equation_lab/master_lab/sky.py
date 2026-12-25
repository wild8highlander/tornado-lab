"""Opposed upper jets. No initial tornado, no target axis in the forcing."""
import numpy as np
from .cascade import Mesh,closure,stress_force,transport
from .config import THETA_B_RAD


def rotate(u,axis,angle):
    n=axis/np.maximum(np.linalg.norm(axis,axis=0),1e-30)
    perp=u-n*np.sum(n*u,axis=0)
    delta=np.sin(angle)*np.cross(n,u,axis=0)+(np.cos(angle)-1)*perp
    return u+np.where(np.any(axis!=0,axis=0),delta,0.)


def jets(mesh,offset):
    x,y,z=np.meshgrid(*mesh.axes,indexing='ij')
    u=np.zeros((3,)+mesh.shape)
    for sign in (-1,1):
        u[0]-=sign*24*np.exp(-.5*(((x-sign*108)/68)**2+((y-sign*offset)/62)**2+((z-335)/49)**2))
    return mesh.project(u)[0]


def release(mesh,u,g,sgs,angle,fraction):
    # Return a bounded part of the instantaneous SGS drain, not new energy.
    w=np.stack((g[2,1]-g[1,2],g[0,2]-g[2,0],g[1,0]-g[0,1]))
    gate=(mesh.axes[2]>=240)*np.clip(-(g[0,0]+g[1,1])/.1,0,1)
    budget=fraction*gate*sgs
    raw=budget*rotate(u,w,angle)/(1.+np.sum(u*u,axis=0))
    return raw,budget


def experiment(offset=30.,angle=THETA_B_RAD,fraction=None,shape=(28,28,20),dt=.1,steps=180):
    if fraction is None:
        fraction=np.sin(THETA_B_RAD)
    if not 0<=fraction<=1:
        raise ValueError('Invalid return fraction')
    mesh=Mesh(shape)
    rho=np.ones(shape)
    u=jets(mesh,offset)
    x,y,z=mesh.axes
    r=np.hypot(x[:,None],y)
    area=mesh.h[0][:,:,0]*mesh.h[1][:,:,0]*(r<=90)
    integ=lambda a:float(np.sum(mesh.vol*a))
    energy=lambda a:.5*integ(np.sum(a*a,axis=0))
    initial=energy(u)
    def stage(a):
        g=mesh.gradient(a)
        tau,nu,loss,sgs=closure(g,rho,mesh.h)
        if dt*(sum(np.max(abs(v))/h for v,h in zip(a,mesh.min_h))+2*nu.max()*sum(mesh.min_h**-2))>.75:
            raise ValueError('Reduce sky step')
        adv=transport(mesh,rho,a,np.zeros_like(a),rho)[0]
        force,budget=release(mesh,a,g,sgs,angle,fraction)
        k,p=mesh.project(adv+stress_force(mesh,tau)+force)
        work=integ(np.sum(a*force,axis=0))
        wz=g[1,0]-g[0,1]
        gamma=np.sum(area[:,:,None]*wz,axis=(0,1))
        unsigned=np.sum(area[:,:,None]*abs(wz),axis=(0,1))
        return k,np.array([integ(loss),integ(sgs),integ(budget),work]),gamma,unsigned
    totals=np.zeros(4)
    defect=0.
    frames=[]
    for i in range(steps+1):
        k,a,c,d=stage(u)
        if i%round(.5/dt)==0 or i==steps:
            frames.append(dict(t=i*dt,energy_j=energy(u),gamma=c.tolist(),unsigned=d.tolist(),
                               low=float(c[z<120].mean()),high=float(c[z>=240].mean())))
        if i==steps:
            break
        k2,b,_,_=stage(u+dt*k)
        totals+=dt*.5*(a+b)
        defect+=.25*dt**2*energy(k2-k)
        u+=.5*dt*(k+k2)
    return dict(offset_m=offset,angle_rad=angle,fraction=fraction,shape=shape,dt=dt,z=z.tolist(),
                loss_j=totals[0],sgs_j=totals[1],budget_j=totals[2],returned_j=totals[3],
                defect_j=defect,balance=abs(energy(u)-initial+totals[0]-totals[3]-defect)/initial,
                div=float(abs(mesh.div(u)).max()),frames=frames)
