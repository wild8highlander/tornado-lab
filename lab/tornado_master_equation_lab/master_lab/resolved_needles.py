"""v15: measure off-axis vortex tubes in the resolved velocity, without forcing."""
from __future__ import annotations

import numpy as np
from scipy.ndimage import label, find_objects
from scipy.optimize import linear_sum_assignment


def invariants(u, spacing):
    """Return rotation excess, vorticity and signed material stretching rate."""
    grad = np.array([np.gradient(component, *spacing, edge_order=2) for component in u])
    q = -.5*np.einsum('ij...,ji...->...', grad, grad)
    omega = np.stack([grad[2,1]-grad[1,2], grad[0,2]-grad[2,0], grad[1,0]-grad[0,1]])
    norm2 = np.sum(omega**2, axis=0)
    stretch = np.einsum('i...,ij...,j...->...', omega, grad, omega)
    stretch = np.divide(stretch, norm2, out=np.zeros_like(q), where=norm2 > 0)
    return q, omega, stretch


def components(fields, axes, threshold, widths=None):
    """Face-connected, elongated, rotation-dominated regions; retain wall flags."""
    if not 0 < threshold < np.inf:
        raise ValueError('Positive finite Q threshold required')
    q, omega, stretch = fields
    h = np.array([a[1]-a[0] for a in axes])
    mask = q > threshold
    for dim in range(3):
        np.moveaxis(mask, dim, 0)[[0,-1]] = False
    labels, _ = label(mask)
    objects = []
    keep = np.zeros_like(labels)
    for ident, box in enumerate(find_objects(labels), 1):
        cells = np.argwhere(labels[box] == ident)
        if len(cells) < 16:
            continue
        cells += [b.start for b in box]
        xyz = np.column_stack([a[cells[:,i]] for i,a in enumerate(axes)])
        radial = np.hypot(xyz[:,0], xyz[:,1])
        if widths is not None:
            local = np.column_stack([w[cells[:,i]] for i,w in enumerate(widths)])
            h = local.mean(axis=0)
            if np.any(radial <= np.hypot(local[:,0],local[:,1])):
                continue
            weight = local.prod(axis=1)
            weight /= weight.sum()
            centre = weight @ xyz
            rel = xyz-centre
            cov = (rel.T*weight) @ rel + np.diag(weight @ (local**2)/12)
        else:
            if radial.min() <= np.hypot(*h[:2]):
                continue
            centre = xyz.mean(axis=0)
            rel = xyz-centre
            cov = rel.T @ rel / len(rel) + np.diag(h*h/12)
        eig, vec = np.linalg.eigh(cov)
        axis = vec[:,-1]
        aspect = np.sqrt(eig[-1]/eig[-2])
        if aspect < 3:
            continue
        idx = tuple(cells.T)
        w = omega[(slice(None),)+idx]
        strength = np.linalg.norm(w,axis=0)
        coherence = abs(axis @ w.mean(axis=1))/strength.mean()
        if widths is not None:
            coherence = abs(axis @ (w @ weight))/(strength @ weight)
        if coherence < .65:
            continue
        along = rel @ axis
        length = np.ptp(along) + np.abs(axis) @ h
        width = np.sqrt(12*eig[0])
        # Reconstruct a polyline of slab centroids, not a prescribed straight line.
        groups = np.floor((along-along.min())/max(h)).astype(int)
        spine = [xyz[groups == i].mean(axis=0).round(3).tolist() for i in np.unique(groups)]
        wall = np.minimum(cells, np.array(q.shape)-1-cells).min(axis=0)
        keep[idx] = len(objects)+1
        objects.append(dict(cells=len(cells), centre_m=centre.tolist(), spine_m=spine,
                            min_wall_cells=wall.tolist(), length_m=float(length),
                            min_width_m=float(width), aspect=float(aspect), alignment=float(coherence),
                            mean_radius_m=float(radial.mean()), omega_peak_s1=float(strength.max()),
                            omega_rms_s1=float(np.sqrt(np.mean(strength**2))),
                            q_peak_s2=float(q[idx].max()), stretch_s1=float(stretch[idx].mean())))
    return keep, objects


class Tracker:
    """One-to-one consecutive matching by 3D intersection over union, no gap filling."""
    def __init__(self, threshold=.001):
        self.threshold = threshold
        self.prev = None
        self.ids = []
        self.serial = 0
        self.frames = []

    def observe(self, fields, axes, time, widths=None):
        labels, objs = components(fields, axes, self.threshold, widths)
        matches = {}
        if self.ids and objs:
            n, m = len(self.ids)+1, len(objs)+1
            hist = np.bincount((self.prev*m+labels).ravel(), minlength=n*m).reshape(n,m)
            inter = hist[1:,1:]
            union = hist[1:].sum(axis=1)[:,None] + hist[:,1:].sum(axis=0) - inter
            iou = inter/union
            for i,j in zip(*linear_sum_assignment(-iou)):
                if iou[i,j] >= .2:
                    matches[j] = self.ids[i]
        for j, obj in enumerate(objs):
            if j not in matches:
                self.serial += 1
                matches[j] = self.serial
            obj['id'] = matches[j]
        self.ids = [o['id'] for o in objs]
        self.prev = labels
        self.frames.append(dict(time_s=time, objects=objs))

    def report(self):
        tracks = []
        for ident in range(1,self.serial+1):
            seq = [(f['time_s'],o) for f in self.frames for o in f['objects'] if o['id']==ident]
            tracks.append(dict(id=ident, first_s=seq[0][0], last_s=seq[-1][0], frames=len(seq),
                               max_length_m=max(o['length_m'] for _,o in seq),
                               omega_peak_s1=max(o['omega_peak_s1'] for _,o in seq),
                               min_wall_cells=np.min([o['min_wall_cells'] for _,o in seq],axis=0).tolist(),
                               positive_stretch_frames=sum(o['stretch_s1']>0 for _,o in seq)))
        return dict(threshold_s2=self.threshold, peak_count=max(len(f['objects']) for f in self.frames),
                    tracks=tracks, counts=[len(f['objects']) for f in self.frames])
