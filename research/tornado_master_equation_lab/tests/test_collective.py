import numpy as np
from master_lab.connectivity import network,stats,spread,regional,Collective,Regional
from master_lab.wall_network import run
from master_lab.sky import experiment,rotate,THETA_B_RAD


def test_seam_and_no_vertical_wrap():
    h=np.zeros((4,8),bool)
    h[1,[0,-1]]=True
    v=np.zeros_like(h)
    v[[0,-1],0]=True
    g,a=network(h,v,h)
    assert stats(g,a)==dict(nodes=4,components=3,largest=2)


def test_only_rivet_transmits():
    h=np.ones((3,5),bool)
    v=h.copy()
    links=np.zeros_like(h)
    seed=np.zeros(2*h.size,bool)
    seed[0]=True
    for on in (False,True):
        links[0,0]=on
        g,a=network(h,v,links)
        x=np.zeros_like(seed,float)
        for _ in range(4):
            x=spread(g,a,seed,x,.1)
        assert (x[h.size+5]>0)==on
        assert x.min()>=0 and x.max()<=1
        assert not x[6]
        a[h.size]=False
        assert spread(g,a,seed,x,.1)[h.size]==0


def test_regional_threshold():
    h=np.ones((3,4),bool)
    g,a=network(h,h,h)
    gap=np.full(h.shape,.09)
    assert regional(g,a,a,gap,.1).all()
    gap[0]=.2
    assert not regional(g,a,a,gap,.1).any()
    g,a=network(h,h,~h)
    assert not regional(g,a,a,gap*0,.1).any()


def test_wall_inactive_parity():
    for cls in (Collective,Regional):
        d=run(steps=2,wall_class=cls)
        assert d['relative_balance']<1e-12 and d['work_j']['mixing']==0
        assert d['frames'][-1]['swirl_ms']==run(steps=2)['frames'][-1]['swirl_ms']


def test_rodrigues():
    u,w=np.random.default_rng(91).normal(size=(2,3,8,9,10))
    w[:,0]=0
    r=rotate(u,w,THETA_B_RAD)
    np.testing.assert_allclose(np.linalg.norm(r,axis=0),np.linalg.norm(u,axis=0))
    np.testing.assert_allclose(rotate(r,w,-THETA_B_RAD),u,atol=1e-14)


def test_sky_mirror_and_budget():
    left,head,right=[experiment(offset=y,steps=5,shape=(16,16,12)) for y in (-30,0,30)]
    assert abs(head['frames'][-1]['high'])<1e-9
    assert abs(left['frames'][-1]['high']+right['frames'][-1]['high'])<1e-9
    for d in (left,head,right):
        assert 0<d['returned_j']<=d['budget_j']<=d['sgs_j']<=d['loss_j']
        assert d['balance']<1e-12 and d['div']<1e-12
