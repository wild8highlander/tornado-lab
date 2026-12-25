"""v19. Two-layer graph on uniform azimuth bins, periodic only in theta."""
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from .wall_network import Wall


def network(h,v,links):
    # A horizontal and a vertical strand can exchange only through a joint.
    n=h.size
    i=np.arange(n).reshape(h.shape)
    a=np.r_[i.ravel(),i[:-1].ravel()+n,i[links]]
    b=np.r_[np.roll(i,-1,axis=1).ravel(),i[1:].ravel()+n,i[links]+n]
    active=np.r_[h.ravel(),v.ravel()]
    keep=active[a]&active[b]
    graph=csr_matrix((np.ones(keep.sum()),(a[keep],b[keep])),shape=(2*n,2*n))
    return graph+graph.T,active


def stats(graph,active):
    _,labels=connected_components(graph,directed=False)
    sizes=np.bincount(labels[active])
    return dict(nodes=int(active.sum()),components=int(np.count_nonzero(sizes)),
                largest=int(sizes.max(initial=0)))


def spread(graph,loaded,seed,state,dt):
    # One-second graph relaxation; unarmed vertices are insulating.
    if not 0<dt<=1:
        raise ValueError('Graph CFL')
    x=np.where(seed,1.,state*loaded)
    mean=(graph@x)/np.maximum(1.,graph@loaded.astype(float))
    return np.where(seed,1.,loaded*((1-dt)*x+dt*mean))


def regional(graph,active,armed,gap,limit):
    # A connected group must span both layers. Average absolute gaps, no cancellation.
    _,labels=connected_components(graph,directed=False)
    n=gap.size
    count=np.bincount(labels,minlength=len(labels))
    total=np.bincount(labels,weights=np.tile(gap.ravel(),2),minlength=len(labels))
    cross=np.zeros(len(labels),bool)
    cross[labels[:n][labels[:n]==labels[n:]]]=True
    accepted=cross & (count>=4) & (total<=limit*count)
    return active & armed & accepted[labels]


class Collective(Wall):
    regional_gate=False
    def collective(self,rec,pos,inner,g,h,v,r,loaded,gap,turns,mix,rc,dt):
        sn,cs=np.sin(self.phi),np.cos(self.phi)
        at=lambda a: map_coordinates(a,pos,order=1)
        sh=sn**2*at(g[0,0])+cs**2*at(g[1,1])-sn*cs*at(g[0,1]+g[1,0])
        sv=map_coordinates(g[2,2],inner,order=1)
        # Rebin to avoid overcounting clusters of material labels.
        sort=np.argsort(self.phi%(2*np.pi),axis=1)
        angles=np.take_along_axis(self.phi%(2*np.pi),sort,axis=1)
        j=np.arange(len(rc))[:,None]
        xp=np.pad(angles,((0,0),(1,1)),mode='wrap')
        xp[:,0]-=2*np.pi
        xp[:,-1]+=2*np.pi
        # search independently on each ring
        right=np.array([a.searchsorted(self.base) for a in angles])
        pick=np.where(self.origin-xp[j,right]<xp[j,right+1]-self.origin,right-1,right)
        idx=sort[j,pick%len(self.base)]
        bin_at=lambda a:a[j,idx]
        H,V,R,L,M=map(bin_at,(h,v,r,loaded,mix))
        graph,active=network(H,V,R|L)
        matched=bin_at(gap)<=self.model.match
        patch,mask=network(matched & self.valid[:,None],matched & self.valid[:,None],matched)
        equal=stats(patch,mask)
        depth=(self.z>=40)&(self.z<=200)
        seed=np.tile(M.ravel(),2)&active
        live=np.tile(L.ravel(),2)&active
        if self.regional_gate:
            twisted=bin_at(loaded & (abs(turns)>=self.model.turn_limit))
            joint=regional(graph,active,np.tile(twisted.ravel(),2),bin_at(gap),self.model.match)
            rec['regional_nodes']=int(joint.sum())
            seed |= joint
        self.state=spread(graph,live,seed,getattr(self,'state',np.zeros_like(seed,float)),dt)
        field=self.state.reshape(2,*h.shape).max(axis=0)
        ext=lambda a,m:float(np.maximum(bin_at(a)[m],0.).mean()) if m.any() else 0.
        rec.update(stats(graph,active),horizontal_s=ext(sh,H),vertical_s=ext(sv,V),
                   mean_abs_pa=float(abs(np.array(rec['deficit_pa'])[depth]).mean()),
                   equal_cells=equal['nodes']//2,largest_patch=equal['largest']//2,
                   spread_cells=int(((field>0)&~seed.reshape(2,*h.shape).any(axis=0)).sum()),
                   rows=[''.join(format(x,'x') for x in row) for row in
                         H.astype(int)+2*V+4*(R|L)+8*(matched&self.valid[:,None])])
        nearest=np.rint(self.phi/self.dtheta).astype(int)%len(self.base)
        return np.maximum(mix.astype(float),field[j,nearest]*loaded*(h|v))


class Regional(Collective):
    regional_gate=True
