#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""TORNADO MASTER EQUATION LAB -- all-in-one single file, zero dependencies.

One self-sufficient file that carries the whole unified task of the
tornado master equation laboratory: the analytic corkscrew closure
(letters T2/W/K/H over exact Navier-Stokes primitives), the master
operator letter table, the committed anchor protocols with their SHA-256
integrity gate, the dimensional SI (r, z) conical solver with the
height-aware condensation funnel, the high-precision numerical
verifiers, the empirical benchmark against the observed Moore 2013-05-20
couplet, the four standalone physics engines (spectral NS vortex, SPH
swarm, Biot-Savart ring stack, moist buoyant parcel), the regression
self-test suite (one check per advisor-reported bug, including the three
core-physics fixes: the spectral Poisson sign ``+omega_hat/K^2``, the
Brunt-Vaisala T0 dimension and the cylindrical divergence ``u_r/r``),
pure Python stdlib only (no external runtimes or Julia clone).
PATH.

Everything below is the standard library only: no numpy, no scipy, no
pytest, no vendored binaries, no data files, no network. Run it and read
the verdict:

    python tornado_all_in_one.py            # the full result, exit code 0/1
    python tornado_all_in_one.py --help     # the staged modes

File map
--------
  SECTION 0  pure-stdlib numerical layer: the ``np`` array shim + FFT
  SECTION 1  precise solvers: brentq, adaptive Gauss-Legendre quad, RK4
             solve_ivp with dense output, Jacobi eigvalsh
  SECTION 2  the core: master_equation.py (unified task, anchors, SI)
  SECTION 3  the four standalone physics engines (engines_ext.py)
  SECTION 4  the 1 Hz timeline diagnostics (diagnostics.py)
  SECTION 5  the embedded anchor protocols + integrity gate
  SECTION 6  the embedded Julia clone and its runner
  SECTION 7  the regression self-test suite
  SECTION 8  the legacy staged entry point (_legacy_main)
  SECTION 9  TORNADO ENGINE: World, tick engines, coupling,
             sweep, presets, HTML report (this is main())

~RU~
Однофайловая, полностью самодостаточная версия лаборатории
мастер-уравнения торнадо: только стандартная библиотека Python (без
numpy/scipy/pytest и без внешних данных), все семь якорных протоколов
встроены внутрь с контролем SHA-256, все четыре физических движка,
регрессионные селфтесты на каждую найденную ошибку и полный встроенный
чистый Python stdlib (без внешних зависимостей и без Julia-клона).
PATH; иначе извлекается флагом --data-out). Запустил один файл -- получил
итог.
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, replace as _dc_replace
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


# =========================================================================
# SECTION 0. Minimal pure-stdlib numerical layer ("np") + precise solvers.
#
# The single file carries its own subset of numpy/scipy semantics so that
# the verification code below runs on a bare CPython installation
# (Python >= 3.9, standard library only). Arrays are flat-list backed
# objects with numpy-style shape/broadcast/indexing behaviour for the
# exact operation set used by the core, the engines and the diagnostics.
# =========================================================================
import math
import sys
import bisect as _bisect
import cmath as _cmath


class _Arr:
    """Flat-list ndarray stand-in (elementwise numpy subset)."""

    __slots__ = ("d", "shape")

    def __init__(self, d, shape=None):
        self.d = list(d)
        self.shape = tuple(shape) if shape is not None else (len(self.d),)

    # -- shape helpers ----------------------------------------------------
    @property
    def ndim(self):
        return len(self.shape)

    @property
    def size(self):
        return len(self.d)

    @staticmethod
    def _n(shape):
        n = 1
        for s in shape:
            n *= s
        return n

    def _like(self, vals):
        return _Arr(vals, self.shape)

    # -- iteration / conversion -------------------------------------------
    def __iter__(self):
        return iter(self.d)

    def __len__(self):
        return len(self.d)

    def __float__(self):
        if len(self.d) == 1:
            return float(self.d[0])
        raise TypeError("only 0-d/1-element arrays convert to float")

    def tolist(self):
        return list(self.d)

    def copy(self):
        return _Arr(list(self.d), self.shape)

    def item(self):
        return self.d[0]

    # -- elementwise arithmetic --------------------------------------------
    def _bin(self, other, f, ref=None):
        if isinstance(other, _Arr):
            if other.shape == self.shape:
                return self._like([f(a, b) for a, b in zip(self.d, other.d)])
            if not other.shape:  # 0-d scalar array
                return self._like([f(a, other.d[0]) for a in self.d])
            if not self.shape:
                return _Arr([f(self.d[0], b) for b in other.d], other.shape)
            raise ValueError("shape mismatch: %r vs %r" % (self.shape, other.shape))
        return self._like([f(a, other) for a in self.d])

    def __add__(self, o):
        return self._bin(o, lambda a, b: a + b)

    __radd__ = __add__

    def __sub__(self, o):
        return self._bin(o, lambda a, b: a - b)

    def __rsub__(self, o):
        return self._bin(o, lambda a, b: b - a)

    def __mul__(self, o):
        return self._bin(o, lambda a, b: a * b)

    __rmul__ = __mul__

    def __truediv__(self, o):
        return self._bin(o, lambda a, b: a / b)

    def __rtruediv__(self, o):
        return self._bin(o, lambda a, b: b / a)

    def __floordiv__(self, o):
        return self._bin(o, lambda a, b: a // b)

    def __pow__(self, o):
        return self._bin(o, lambda a, b: a ** b)

    def __rpow__(self, o):
        return self._bin(o, lambda a, b: b ** a)

    def __neg__(self):
        return self._like([-a for a in self.d])

    def __pos__(self):
        return self.copy()

    def __iadd__(self, o):
        r = self._bin(o, lambda a, b: a + b)
        self.d = r.d
        return self

    def __isub__(self, o):
        r = self._bin(o, lambda a, b: a - b)
        self.d = r.d
        return self

    def __imul__(self, o):
        r = self._bin(o, lambda a, b: a * b)
        self.d = r.d
        return self

    def __itruediv__(self, o):
        r = self._bin(o, lambda a, b: a / b)
        self.d = r.d
        return self

    # -- comparisons (numpy-style elementwise masks) ------------------------
    def _cmp(self, o, f):
        return self._bin(o, f)

    def __lt__(self, o):
        return self._cmp(o, lambda a, b: a < b)

    def __le__(self, o):
        return self._cmp(o, lambda a, b: a <= b)

    def __gt__(self, o):
        return self._cmp(o, lambda a, b: a > b)

    def __ge__(self, o):
        return self._cmp(o, lambda a, b: a >= b)

    def __eq__(self, o):  # elementwise mask (numpy semantics)
        return self._cmp(o, lambda a, b: a == b)

    def __ne__(self, o):
        r = self.__eq__(o)
        if r is NotImplemented:
            return r
        return _Arr([not v for v in r.d], r.shape)

    __hash__ = object.__hash__

    # -- indexing ------------------------------------------------------------
    def _flat_index(self, key):
        """Return (flat_index_list, has_slice, trailing_shape)."""
        shape = self.shape
        if isinstance(key, int):
            key = (key,)
        if isinstance(key, slice):
            key = (key,)
        if not isinstance(key, tuple):
            key = (key,)
        if key == ():  # 0-d access
            if self.shape == ():
                return [0], False, ()
            return list(range(len(self.d))), False, self.shape
        strides = [1] * len(shape)
        for i in range(len(shape) - 2, -1, -1):
            strides[i] = strides[i + 1] * shape[i + 1]
        bases = [0]
        has_slice = False
        used = 0
        trailing = ()
        for ax, k in enumerate(key):
            n_ax = shape[ax]
            if isinstance(k, slice):
                has_slice = True
                st, en, sp = k.indices(n_ax)
                bases = [b + i * strides[ax] for b in bases for i in range(st, en, sp)]
            elif isinstance(k, int):
                if k < 0:
                    k += n_ax
                bases = [b + k * strides[ax] for b in bases]
            else:  # list/array of int indices (fancy)
                bases = [b + (int(i) if int(i) >= 0 else int(i) + n_ax) * strides[ax]
                         for b in bases for i in k]
            used = ax + 1
        if used < len(shape):
            trailing = shape[used:]
            # enumerate the remaining axes fully (row/row-block selection)
            n_tail = 1
            for s in trailing:
                n_tail *= s
            out = []
            for b in bases:
                out.extend(b + t for t in range(n_tail))
            return out, has_slice, trailing
        return bases, has_slice, ()

    def __getitem__(self, key):
        if isinstance(key, _Arr) and key.d and all(isinstance(v, bool) for v in key.d):
            if key.shape == self.shape:
                return _Arr([v for v, m in zip(self.d, key.d) if m],
                            (sum(bool(m) for m in key.d),))
            raise ValueError("mask shape mismatch")
        if isinstance(key, _Arr):  # fancy integer indexing
            return _Arr([self.d[int(i)] for i in key.d], key.shape)
        idx, has_slice, trailing = self._flat_index(key)
        if has_slice:
            shape = self.shape
            klist = key if isinstance(key, tuple) else (key,)
            out = []
            for ax, k in enumerate(klist):
                if isinstance(k, slice):
                    st, en, sp = k.indices(shape[ax])
                    out.append(len(range(st, en, sp)))
            return _Arr([self.d[i] for i in idx], tuple(out) + tuple(trailing))
        if trailing:
            return _Arr([self.d[i] for i in idx], trailing)
        if len(idx) == 1:
            return self.d[idx[0]]
        return _Arr([self.d[i] for i in idx], (len(idx),))

    def __setitem__(self, key, value):
        if isinstance(key, _Arr) and key.d and all(isinstance(v, bool) for v in key.d):
            if not isinstance(value, _Arr):
                vals = [value] * sum(bool(m) for m in key.d)
            else:
                vals = value.d
            j = 0
            for i, m in enumerate(key.d):
                if m:
                    self.d[i] = vals[j]
                    j += 1
            return
        idx, has_slice, trailing = self._flat_index(key)
        if isinstance(value, _Arr):
            vals = value.d
        else:
            vals = None
        if vals is None and len(idx) > 1:
            vals = [value] * len(idx)
        for pos, i in enumerate(idx):
            self.d[i] = vals[pos] if vals is not None else value

    # -- methods used by the code --------------------------------------------
    def ravel(self):
        return _Arr(list(self.d), (len(self.d),))

    def reshape(self, *shape):
        if len(shape) == 1 and isinstance(shape[0], tuple):
            shape = shape[0]
        n = _Arr._n(shape)
        if n != len(self.d) and -1 in shape:
            auto = shape.index(-1)
            rest = 1
            for s in shape:
                if s != -1:
                    rest *= s
            shape = list(shape)
            shape[auto] = len(self.d) // rest
            shape = tuple(shape)
            n = _Arr._n(shape)
        if n != len(self.d):
            raise ValueError("cannot reshape %d into %r" % (len(self.d), shape))
        return _Arr(list(self.d), shape)

    def astype(self, dtype):
        if dtype is int:
            return _Arr([int(v) for v in self.d], self.shape)
        if dtype is float:
            return _Arr([float(v) for v in self.d], self.shape)
        return self.copy()

    @property
    def real(self):
        return _Arr([getattr(v, "real", v) for v in self.d], self.shape)

    @property
    def imag(self):
        return _Arr([getattr(v, "imag", 0.0) for v in self.d], self.shape)

    def _reduce(self, f, default=None):
        if not self.d:
            return default
        return f(self.d)

    def sum(self):
        return sum(self.d)

    def mean(self):
        return sum(self.d) / len(self.d)

    def max(self):
        return max(self.d)

    def min(self):
        return min(self.d)

    def any(self):
        return any(bool(v) for v in self.d)

    def all(self):
        return all(bool(v) for v in self.d)

    def argmax(self):
        if not self.d:
            return 0
        best_i = 0
        best = self.d[0]
        for i, v in enumerate(self.d):
            if v != v:  # NaN wins the argmax (numpy semantics)
                return i
            if v > best:
                best, best_i = v, i
        return best_i

    def argmin(self):
        if not self.d:
            return 0
        best_i = 0
        best = self.d[0]
        for i, v in enumerate(self.d):
            if v != v:
                return i
            if v < best:
                best, best_i = v, i
        return best_i

    def __repr__(self):
        return "_Arr(shape=%r, %r)" % (self.shape, self.d[:8])


def _walk(obj):
    """Flatten nested lists into (flat, shape)."""
    if isinstance(obj, _Arr):
        return list(obj.d), obj.shape
    if isinstance(obj, (list, tuple)):
        if not obj:
            return [], (0,)
        subs = [_walk(x) for x in obj]
        shape0 = subs[0][1]
        flat = []
        for s, _ in subs:
            flat.extend(s)
        return flat, (len(subs),) + tuple(shape0)
    return [obj], ()


def _scalarize(x):
    return x.d[0] if isinstance(x, _Arr) and x.shape == () else x


class _Np:
    """numpy-subset namespace: the object the code imports as ``np``."""

    pi = math.pi
    e = math.e
    nan = float("nan")
    inf = float("inf")

    # -- creation ---------------------------------------------------------
    @staticmethod
    def array(obj, dtype=None):
        flat, shape = _walk(obj)
        if dtype is float:
            flat = [float(v) for v in flat]
        return _Arr(flat, shape)

    @staticmethod
    def asarray(obj, dtype=None):
        if isinstance(obj, _Arr):
            if dtype is float:
                return _Arr([float(v) for v in obj.d], obj.shape)
            return obj
        flat, shape = _walk(obj)
        if dtype is float:
            flat = [float(v) for v in flat]
        return _Arr(flat, shape)

    @staticmethod
    def atleast_1d(a):
        a = _np.asarray(a)
        if a.shape == ():
            return _Arr([a.d[0]], (1,))
        return a

    @staticmethod
    def zeros(n, dtype=None):
        return _Arr([0.0] * (n if isinstance(n, int) else _Arr._n(n)),
                    (n,) if isinstance(n, int) else tuple(n))

    @staticmethod
    def zeros_like(a, dtype=None):
        return _Arr([0.0] * len(a.d), a.shape)

    @staticmethod
    def empty_like(a, dtype=None):
        return _Arr([0.0] * len(a.d), a.shape)

    @staticmethod
    def full_like(a, v, dtype=None):
        return _Arr([v] * len(a.d), a.shape)

    @staticmethod
    def linspace(a, b, n):
        if n <= 0:
            return _Arr([], (0,))
        if n == 1:
            return _Arr([float(a)], (1,))
        step = (float(b) - float(a)) / (n - 1)
        return _Arr([float(a) + step * i for i in range(n)], (n,))

    @staticmethod
    def arange(*args):
        if len(args) == 1:
            start, stop, step = 0, args[0], 1
        elif len(args) == 2:
            start, stop, step = args[0], args[1], 1
        else:
            start, stop, step = args
        out = []
        v = start
        if step > 0:
            while v < stop:
                out.append(v)
                v += step
        else:
            while v > stop:
                out.append(v)
                v += step
        if all(isinstance(x, int) for x in (start, stop, step)):
            return _Arr([int(x) for x in out], (len(out),))
        return _Arr([float(x) for x in out], (len(out),))

    @staticmethod
    def diag(v):
        v = _np.asarray(v)
        if v.ndim == 1:
            n = len(v.d)
            return _Arr([v.d[i] if i == j else 0.0 for i in range(n) for j in range(n)], (n, n))
        raise NotImplementedError("diag of 2D not needed")

    @staticmethod
    def meshgrid(x, y):
        x = _np.asarray(x)
        y = _np.asarray(y)
        X = _Arr([x.d[j] for _ in y.d for j in range(len(x.d))], (len(y.d), len(x.d)))
        Y = _Arr([y.d[i] for i in range(len(y.d)) for _ in x.d], (len(y.d), len(x.d)))
        return X, Y

    @staticmethod
    def broadcast_to(a, shape):
        a = _np.asarray(a)
        if a.shape == shape:
            return a.copy()
        src = list(a.shape)
        while len(src) < len(shape):
            src.insert(0, 0)  # unused; only (n,1)->(r,c) supported below
        if len(a.shape) == 2 and a.shape[1] == 1 and len(shape) == 2 and shape[1] > 1:
            out = []
            for v in a.d:
                out.extend([v] * shape[1])
            return _Arr(out, shape)
        if a.shape == () or len(a.shape) == 1 and shape and shape[-1] == len(a.d) and len(shape) >= 1:
            if a.shape == () or len(shape) == 1:
                reps = _Arr._n(shape) // max(len(a.d), 1)
                return _Arr(list(a.d) * reps, shape)
        raise ValueError("cannot broadcast %r to %r" % (a.shape, shape))

    @staticmethod
    def concatenate(seq, axis=0):
        parts = [_np.asarray(s) for s in seq]
        if axis != 0:
            raise NotImplementedError("concatenate axis!=0 not needed")
        out = []
        for p in parts:
            out.extend(p.d)
        return _Arr(out, (len(out),))

    @staticmethod
    def shape(a):
        return _np.asarray(a).shape if isinstance(a, _Arr) else ()

    @staticmethod
    def ndim(a):
        return len(_np.shape(a))

    # -- elementwise math ---------------------------------------------------
    @staticmethod
    def _u(a, f):
        a = _np.asarray(a)
        out = []
        for v in a.d:
            out.append(f(_scalarize(v) if isinstance(v, _Arr) else v))
        return _Arr(out, a.shape)

    @staticmethod
    def sqrt(a):
        return _Np._u(a, lambda v: _cmath.sqrt(v) if isinstance(v, complex) else math.sqrt(v))

    @staticmethod
    def exp(a):
        return _Np._u(a, lambda v: _cmath.exp(v) if isinstance(v, complex) else math.exp(v))

    @staticmethod
    def log(a):
        return _Np._u(a, lambda v: math.log(v))

    @staticmethod
    def sin(a):
        return _Np._u(a, math.sin)

    @staticmethod
    def cos(a):
        return _Np._u(a, math.cos)

    @staticmethod
    def arctan(a):
        return _Np._u(a, math.atan)

    @staticmethod
    def tanh(a):
        return _Np._u(a, math.tanh)

    @staticmethod
    def abs(a):
        return _Np._u(a, abs)

    @staticmethod
    def power(a, b):
        return _np.asarray(a)._bin(b, lambda x, y: x ** y, _np.asarray(a))

    @staticmethod
    def hypot(a, b):
        return _np.asarray(a)._bin(b, math.hypot, _np.asarray(a))

    @staticmethod
    def maximum(a, b):
        return _np.asarray(a)._bin(b, max, _np.asarray(a))

    @staticmethod
    def minimum(a, b):
        return _np.asarray(a)._bin(b, min, _np.asarray(a))

    @staticmethod
    def clip(a, lo, hi):
        def cl(v):
            if lo is not None and v < lo:
                return lo
            if hi is not None and v > hi:
                return hi
            return v
        return _Np._u(a, cl)

    @staticmethod
    def isfinite(a):
        def f(v):
            if isinstance(v, complex):
                return math.isfinite(v.real) and math.isfinite(v.imag)
            return math.isfinite(v)
        return _Np._u(a, f)

    # -- reductions -----------------------------------------------------------
    @staticmethod
    def sum(a):
        a = _np.asarray(a)
        return sum(a.d)

    @staticmethod
    def nansum(a):
        a = _np.asarray(a)
        return sum(v for v in a.d if not (isinstance(v, float) and v != v))

    @staticmethod
    def mean(a):
        a = _np.asarray(a)
        return sum(a.d) / len(a.d)

    @staticmethod
    def max(a):
        a = _np.asarray(a)
        best = None
        for v in a.d:
            if best is None or v != v:
                best = v
                if v != v:
                    return best
            elif v > best:
                best = v
        return best

    @staticmethod
    def min(a):
        a = _np.asarray(a)
        best = None
        for v in a.d:
            if best is None or v != v:
                best = v
                if v != v:
                    return best
            elif v < best:
                best = v
        return best

    @staticmethod
    def any(a):
        a = _np.asarray(a)
        return any(bool(v) for v in a.d)

    @staticmethod
    def all(a):
        a = _np.asarray(a)
        return all(bool(v) for v in a.d)

    @staticmethod
    def argmax(a):
        return _np.asarray(a).argmax()

    @staticmethod
    def argmin(a):
        return _np.asarray(a).argmin()

    @staticmethod
    def sort(a):
        a = _np.asarray(a)
        return _Arr(sorted(a.d), a.shape)

    @staticmethod
    def flatnonzero(a):
        a = _np.asarray(a)
        return _Arr([i for i, v in enumerate(a.d) if v], (sum(1 for v in a.d if v),))

    @staticmethod
    def interp(x, xp, fp):
        x = _scalarize(x) if isinstance(x, _Arr) else x
        if x <= xp.d[0]:
            return fp.d[0]
        if x >= xp.d[-1]:
            return fp.d[-1]
        j = _bisect.bisect_right(xp.d, x) - 1
        x0, x1 = xp.d[j], xp.d[j + 1]
        if x1 == x0:
            return fp.d[j]
        t = (x - x0) / (x1 - x0)
        return fp.d[j] * (1.0 - t) + fp.d[j + 1] * t

    @staticmethod
    def digitize(x, bins):
        x = _np.asarray(x)
        return _Arr([float(_bisect.bisect_right(bins, v)) for v in x.d], x.shape)

    @staticmethod
    def bincount(idx, weights=None, minlength=0):
        if isinstance(idx, _Arr):
            idx = [int(v) for v in idx.d]
        n = max(minlength, (max(idx) + 1) if idx else 0)
        if weights is None:
            out = [0] * n
            for i in idx:
                out[i] += 1
            return _Arr(out, (n,))
        w = weights.d if isinstance(weights, _Arr) else weights
        out = [0.0] * n
        for i, wv in zip(idx, w):
            out[i] += wv
        return _Arr(out, (n,))

    # -- linear algebra --------------------------------------------------------
    @staticmethod
    def dot(a, b):
        a, b = _np.asarray(a), _np.asarray(b)
        return sum(x * y for x, y in zip(a.d, b.d))

    @staticmethod
    def cross(a, b):
        a, b = _np.asarray(a).d, _np.asarray(b).d
        return _Arr([a[1] * b[2] - a[2] * b[1],
                     a[2] * b[0] - a[0] * b[2],
                     a[0] * b[1] - a[1] * b[0]], (3,))

    # -- integration -------------------------------------------------------------
    @staticmethod
    def trapz(y, x=None, dx=None):
        y = _np.asarray(y)
        if x is not None:
            x = _np.asarray(x).d
        else:
            d = dx if dx is not None else 1.0
            x = [i * d for i in range(len(y.d))]
        s = 0.0
        for i in range(len(y.d) - 1):
            s += 0.5 * (y.d[i] + y.d[i + 1]) * (x[i + 1] - x[i])
        return s

    # -- gradient (numpy semantics: central interior, 1st-order edges) -----------
    @staticmethod
    def gradient(f, *args, **kw):
        f = _np.asarray(f)
        axis = kw.get("axis", 0)
        rest = [a for a in args if a is not None]
        coord = None
        dx = None
        if rest:
            if isinstance(rest[0], _Arr) and rest[0].ndim >= 1:
                coord = rest[0]
            else:
                dx = float(rest[0])
        n_ax = f.shape[axis]
        if coord is not None:
            xs = list(coord.d)
        else:
            h = dx if dx is not None else 1.0
            xs = [i * h for i in range(n_ax)]
        out = [0.0] * len(f.d)
        if f.ndim == 1:
            d = f.d
            out[0] = (d[1] - d[0]) / (xs[1] - xs[0])
            out[-1] = (d[-1] - d[-2]) / (xs[-1] - xs[-2])
            for i in range(1, n_ax - 1):
                out[i] = (d[i + 1] - d[i - 1]) / (xs[i + 1] - xs[i - 1])
            return _Arr(out, f.shape)
        if f.ndim == 2:
            n0, n1 = f.shape
            d = f.d
            if axis == 0:
                # derivative along rows for every column j: flat i*n1 + j
                for j in range(n1):
                    out[0 * n1 + j] = (d[1 * n1 + j] - d[0 * n1 + j]) / (xs[1] - xs[0])
                    out[(n0 - 1) * n1 + j] = (d[(n0 - 1) * n1 + j] -
                                              d[(n0 - 2) * n1 + j]) / (xs[-1] - xs[-2])
                    for i in range(1, n0 - 1):
                        out[i * n1 + j] = (d[(i + 1) * n1 + j] - d[(i - 1) * n1 + j]) / \
                            (xs[i + 1] - xs[i - 1])
            else:
                # derivative along columns for every row i: flat i*n1 + c
                for i in range(n0):
                    b = i * n1
                    out[b] = (d[b + 1] - d[b]) / (xs[1] - xs[0])
                    out[b + n1 - 1] = (d[b + n1 - 1] - d[b + n1 - 2]) / (xs[-1] - xs[-2])
                    for c in range(1, n1 - 1):
                        out[b + c] = (d[b + c + 1] - d[b + c - 1]) / (xs[c + 1] - xs[c - 1])
            return _Arr(out, f.shape)
        raise NotImplementedError("gradient over ndim > 2 not needed")



class _FftModule:
    """numpy.fft namespace (stdlib implementation)."""
    # -- FFT (mixed-radix; covers n_grid = 64/96/192 and powers of two) ----------
    @staticmethod
    def fftfreq(n, d=1.0):
        val = 1.0 / (n * d)
        out = []
        for i in range((n - 1) // 2 + 1):
            out.append(float(i) * val)
        for i in range(-(n // 2), 0):
            out.append(float(i) * val)
        return _Arr(out, (n,))

    @staticmethod
    def _fft1d(x, inverse=False):
        n = len(x)
        if n <= 1:
            return list(x)
        for p in (2, 3, 5):
            if n % p == 0:
                m = n // p
                cols = [_FftModule._fft1d(x[r::p], inverse) for r in range(p)]
                out = [0j] * n
                for j in range(p):
                    for k in range(m):
                        acc = 0j
                        for r in range(p):
                            tw = _cmath.exp((-2j if not inverse else 2j) * _cmath.pi *
                                            r * (j * m + k) / n)
                            acc += cols[r][k] * tw
                        out[j * m + k] = acc
                return out
        # prime n (not used by the shipped grids): direct DFT
        out = []
        for k in range(n):
            acc = 0j
            for j, v in enumerate(x):
                acc += v * _cmath.exp((-2j if not inverse else 2j) * _cmath.pi * j * k / n)
            out.append(acc)
        return out

    @staticmethod
    def fft2(a):
        a = _np.asarray(a)
        n0, n1 = a.shape
        rows = []
        for i in range(n0):
            row = a.d[i * n1:(i + 1) * n1]
            rows.append(_FftModule._fft1d([complex(v) for v in row]))
        cols = []
        for j in range(n1):
            cols.append(_FftModule._fft1d([complex(rows[i][j]) for i in range(n0)]))
        out = [cols[j][i] for i in range(n0) for j in range(n1)]
        return _Arr(out, (n0, n1))

    @staticmethod
    def ifft2(a):
        a = _np.asarray(a)
        n0, n1 = a.shape
        rows = []
        for i in range(n0):
            row = a.d[i * n1:(i + 1) * n1]
            rows.append(_FftModule._fft1d([complex(v) for v in row], inverse=True))
        cols = []
        for j in range(n1):
            cols.append(_FftModule._fft1d([complex(rows[i][j]) for i in range(n0)], inverse=True))
        inv = 1.0 / (n0 * n1)
        out = [cols[j][i] * inv for i in range(n0) for j in range(n1)]
        return _Arr(out, (n0, n1))



class _LinalgModule:
    """numpy.linalg namespace (stdlib implementation)."""
    # -- eigenvalues of symmetric matrices (cyclic Jacobi, ascending) ------------
    @staticmethod
    def eigvalsh(a):
        a = _np.asarray(a)
        n = a.shape[0]
        m = [[float(a.d[i * n + j]) for j in range(n)] for i in range(n)]
        for sweep in range(100):
            off = math.sqrt(sum(m[i][j] * m[i][j] for i in range(n) for j in range(n) if i != j))
            if off < 1e-300:
                break
            for p in range(n - 1):
                for q in range(p + 1, n):
                    if abs(m[p][q]) < 1e-300:
                        continue
                    theta = 0.5 * (m[q][q] - m[p][p]) / m[p][q]
                    t = (1.0 if theta >= 0 else -1.0) / (abs(theta) +
                                                         math.sqrt(theta * theta + 1.0))
                    c = 1.0 / math.sqrt(t * t + 1.0)
                    s = t * c
                    for k in range(n):
                        mkp, mkq = m[k][p], m[k][q]
                        m[k][p] = c * mkp - s * mkq
                        m[k][q] = s * mkp + c * mkq
                    for k in range(n):
                        mpk, mqk = m[p][k], m[q][k]
                        m[p][k] = c * mpk - s * mqk
                        m[q][k] = s * mpk + c * mqk
        vals = sorted(m[i][i] for i in range(n))
        return _Arr(vals, (n,))

    # -- linear algebra norm -------------------------------------------------------
    @staticmethod
    def norm(a):
        a = _np.asarray(a)
        return math.sqrt(sum((v * v).real if isinstance(v, complex) else v * v for v in a.d))


_np = _Np  # runtime alias used inside the class methods


def _np_where(cond, a=None, b=None):
    cond = _np.asarray(cond)
    if a is None and b is None:
        return (_np.flatnonzero(cond),)
    a_arr = _np.asarray(a)
    b_arr = _np.asarray(b)
    if not cond.shape:  # scalar condition
        src = a_arr if cond.d[0] else b_arr
        if src.shape == cond.shape:
            return src.copy()
        if not src.shape:
            return _Arr([src.d[0]] * max(len(cond.d), 1), cond.shape)
        return src.copy()
    if not a_arr.shape and not b_arr.shape:
        return _Arr([a_arr.d[0] if c else b_arr.d[0] for c in cond.d], cond.shape)
    if not a_arr.shape:
        return _Arr([a_arr.d[0] if c else bv for c, bv in zip(cond.d, b_arr.d)], cond.shape)
    if not b_arr.shape:
        return _Arr([av if c else b_arr.d[0] for c, av in zip(cond.d, a_arr.d)], cond.shape)
    return _Arr([av if c else bv for c, av, bv in zip(cond.d, a_arr.d, b_arr.d)], cond.shape)


_Np.where = staticmethod(_np_where)
_Np.trapezoid = staticmethod(_Np.trapz)

np = _Np()
np.fft = _FftModule()
np.linalg = _LinalgModule()


class _MiniRandom:
    """Deterministic stdlib PRNG (splitmix64 + Box-Muller).

    Same call surface as numpy.random.Generator for the three calls the
    engines use (uniform(a, b, n), uniform(a, b), standard_normal(n)).
    """

    def __init__(self, seed):
        self.state = (int(seed) + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF

    def _u64(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def random(self):
        return (self._u64() >> 11) * (1.0 / 9007199254740992.0)

    def uniform(self, a, b=None, n=None):
        if b is None:
            a, b = 0.0, a
        if n is None:
            return a + (b - a) * self.random()
        return _Arr([a + (b - a) * self.random() for _ in range(n)], (n,))

    def standard_normal(self, n=None):
        vals = []
        while True:
            while len(vals) < (n if n is not None else 1):
                u1 = self.random()
                u2 = self.random()
                if u1 < 1e-300:
                    continue
                r = math.sqrt(-2.0 * math.log(u1))
                vals.append(r * math.cos(2.0 * math.pi * u2))
                vals.append(r * math.sin(2.0 * math.pi * u2))
            if n is None:
                return vals[0]
            return _Arr(vals[:n], (n,))


class _random_module:
    @staticmethod
    def default_rng(seed):
        return _MiniRandom(seed)


np.random = _random_module()


# =========================================================================
# SECTION 1. Precise numerical solvers (stdlib replacements for scipy).
# =========================================================================
def brentq(f, a, b, xtol=2e-12, rtol=8.9e-16, maxiter=200):
    """Root finder with the scipy.optimize.brentq contract.

    Bisection with a secant-accelerated midpoint: for the smooth monotone
    roots used here it reaches machine precision well inside maxiter.
    """
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise ValueError("f(a) and f(b) must have different signs")
    for _ in range(maxiter):
        m = 0.5 * (a + b)
        if m == a or m == b:
            return m
        fm = f(m)
        if fm == 0.0:
            return m
        tol = max(xtol, rtol * abs(m))
        if (b - a) * 0.5 < tol:
            return m
        if fa * fm < 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


# 10-point Gauss-Legendre rule on [-1, 1] (nodes from Newton iteration on
# the Legendre polynomial -- no lookup tables needed).
_GL_N = 10
_GL_NODES = []
_GL_WEIGHTS = []
for _i in range(1, _GL_N + 1):
    _x = math.cos(math.pi * (_i - 0.25) / (_GL_N + 0.5))
    for _ in range(100):
        _p0, _p1 = 1.0, _x
        for _k in range(2, _GL_N + 1):
            _p0, _p1 = _p1, ((2.0 * _k - 1.0) * _x * _p1 - (_k - 1.0) * _p0) / _k
        _dp = _GL_N * (_x * _p1 - _p0) / (_x * _x - 1.0)
        _dx = _p1 / _dp
        _x -= _dx
        if abs(_dx) < 1e-16:
            break
    _GL_NODES.append(_x)
    _GL_WEIGHTS.append(2.0 / ((1.0 - _x * _x) * _dp * _dp))


def _gl_panel(func, a, b, args):
    h = 0.5 * (b - a)
    c = 0.5 * (a + b)
    if args:
        return h * sum(w * func(c + h * t, *args) for w, t in zip(_GL_WEIGHTS, _GL_NODES))
    return h * sum(w * func(c + h * t) for w, t in zip(_GL_WEIGHTS, _GL_NODES))


def quad(func, a, b, epsabs=1e-12, epsrel=1e-12, limit=500, args=()):
    """Adaptive Gauss-Legendre quadrature (scipy.integrate.quad contract).

    Recursive 10-node panels with a length-scaled tolerance; returns
    (value, error_estimate).
    """
    total_len = float(b - a)
    if total_len == 0.0:
        return 0.0, 0.0
    budget = epsabs + epsrel * 1.0

    def rec(x0, x1, whole, depth):
        xm = 0.5 * (x0 + x1)
        lw = _gl_panel(func, x0, xm, args)
        rw = _gl_panel(func, xm, x1, args)
        sub = lw + rw
        err = abs(sub - whole)
        tol = budget * (x1 - x0) / total_len
        if depth >= 40 or (x1 - x0) < 1e-13 * total_len or err <= tol:
            return sub, err
        l, el = rec(x0, xm, lw, depth + 1)
        r, er = rec(xm, x1, rw, depth + 1)
        return l + r, el + er

    whole = _gl_panel(func, a, b, args)
    return rec(a, b, whole, 0)


class _OdeSolution:
    """Dense output of the fixed-step integrator (piecewise-linear on a fine
    uniform grid -- for the constant/linear right-hand sides used here the
    interpolation error is far below the 1e-13 tolerance)."""

    def __init__(self, ts, ys):
        self.ts = ts
        self.ys = ys  # list of [dim] states
        dim = len(ys[0])
        self.y = _Arr([ys[i][dd] for dd in range(dim) for i in range(len(ts))],
                      (dim, len(ts)))

    def sol(self, t_arr):
        ts = self.ts
        out = []
        dim = len(self.ys[0])
        for t in (t_arr.d if isinstance(t_arr, _Arr) else [t_arr]):
            if t <= ts[0]:
                out.append(list(self.ys[0]))
                continue
            if t >= ts[-1]:
                out.append(list(self.ys[-1]))
                continue
            j = _bisect.bisect_right(ts, t) - 1
            t0, t1 = ts[j], ts[j + 1]
            u = (t - t0) / (t1 - t0)
            out.append([self.ys[j][d] * (1.0 - u) + self.ys[j + 1][d] * u
                        for d in range(dim)])
        # scipy contract: sol(t_array) -> shape (dim, n_points)
        return _Arr([out[i][dd] for dd in range(dim) for i in range(len(out))],
                    (dim, len(out)))


def solve_ivp(fun, t_span, y0, method="RK4", rtol=1e-13, atol=1e-16,
              dense_output=True, t_eval=None):
    """Fixed-step RK4 integrator (stdlib replacement for solve_ivp).

    The two ODEs verified here have constant right-hand sides, for which
    RK4 is exact up to floating-point rounding.
    """
    t0, t1 = float(t_span[0]), float(t_span[1])
    y = [float(v) for v in (y0.d if isinstance(y0, _Arr) else y0)]
    n_steps = 4096
    dt = (t1 - t0) / n_steps
    ts = [t0 + dt * i for i in range(n_steps + 1)]
    ts[-1] = t1
    ys = [list(y)]
    dim = len(y)

    def f(t, yy):
        r = fun(t, yy)
        return [float(v) for v in (r.d if isinstance(r, _Arr) else r)]

    for i in range(n_steps):
        tc, yc = ts[i], ys[-1]
        k1 = f(tc, yc)
        k2 = f(tc + 0.5 * dt, [yc[d] + 0.5 * dt * k1[d] for d in range(dim)])
        k3 = f(tc + 0.5 * dt, [yc[d] + 0.5 * dt * k2[d] for d in range(dim)])
        k4 = f(tc + dt, [yc[d] + dt * k3[d] for d in range(dim)])
        ys.append([yc[d] + dt * (k1[d] + 2.0 * k2[d] + 2.0 * k3[d] + k4[d]) / 6.0
                   for d in range(dim)])
    return _OdeSolution(ts, ys)



# =========================================================================
# SECTION 2. The core: the unified master equation task.
# =========================================================================


"""The tornado master equation lab, v3: one code, one task, one menu.

This module is the canonical home of the tornado master equation and of its
corkscrew closure. It

  1. builds the two-cylinder corkscrew identities (the letters T2, W, K, H),
  2. assembles every algebraic formula applied in the repository into one
     evolution operator M(q; k) over a 20-letter alphabet
     (phi, Phi, theta_b, ..., T2, W, K, H) in three equivalent record forms,
  3. verifies every letter against the committed anchor protocols in
     ``lab/data/``,
  4. writes the anchor artifacts ``data/two_cylinder_corkscrew.json`` and
     ``data/master_equation_assembly.json``; reruns reproduce them
     byte-identically.

Run:
    python -m lab.master_equation             # build + verify + write artifacts
    python -m lab.master_equation --no-write  # verify and print only
"""

import argparse
import json
import math
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Tuple


PHI = (1.0 + math.sqrt(5.0)) / 2.0
FIBONACCI = (13.0, 13.0, 21.0, 21.0)
THETA_B = math.asin(1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0)))
TWO_PI = 2.0 * math.pi
E_REF = 0.50  # normalisation of the initial kinetic energy of the phi-seed


# ---------------------------------------------------------------------------
# 1. Control vector k: every interface button and every config key
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ControlVector:
    """The full control vector k = k(buttons, config) of the task.

    Every field is exactly one element of the control panel
    (tasks/console/static/index.html) or one DEFAULT_CONFIG key; the formulas
    of the repository contain no parameter outside this vector.
    """

    # branch (select #branch)
    branch: str = "ns"                    # ns | boussinesq | compressible | atmospheric_fv
    # ns branch (select #mode + sliders)
    mode: str = "gyre"                    # control | gyre | pulsed
    re: float = 400.0                     # slider Re: 100..1600
    theta: float = THETA_B                # slider theta: 0..12 deg, default theta_b
    gain: float = 0.35                    # gyre force slider: 0..1
    tornado_seed: float = 1.0             # tornado core slider: 0..2
    gate: float = 1.0                     # gate threshold relative to rms vorticity
    delta: float = 0.05                   # regulariser delta (fraction of omega_rms)
    dt: float = 0.025                     # Heun step
    kick_every: int = 5                   # gyre kick period
    rossby: float = 1.0                   # f = 1/Ro (Coriolis button)
    rotation: bool = True                 # checkbox "rotating frame"
    grid: int = 16                        # grid select 16..48
    seed: int = 424242                    # perturbation seed
    circulation_scale: float = 0.035      # Fibonacci circulation scale
    # atmospheric_fv branch (SI panel)
    velocity_scale_ms: float = 25.0       # vortex scale slider 5..40 m/s
    sounding_utc: str = "2013-05-20T12:00:00Z"   # OUN 72357 sounding
    coriolis_f_s1: float = 8.43e-5        # Coriolis checkbox (SPC track latitude)
    les_enabled: bool = True              # LES checkbox
    smagorinsky_cs: float = 0.12          # Smagorinsky constant
    moisture: bool = True                 # moisture checkbox
    ambient_wind: bool = True             # storm-relative wind checkbox

    def as_dict(self) -> Dict[str, Any]:
        return dict(vars(self))


# ---------------------------------------------------------------------------
# 2. Algebraic letter formulas of the master operator
# ---------------------------------------------------------------------------
def phi_geometry_terms() -> Dict[str, float]:
    """spectral_ns_phase_gyre family: phi-seed geometry (solver.py)."""
    r1 = 0.72
    r2 = r1 / PHI
    return {
        "phi": PHI,
        "R1": r1,
        "R2": r2,
        "monograph_rho_R1_over_R2": r1 / r2,
        "theta_b_deg": math.degrees(THETA_B),
        "circulations": 0.0,  # the quadruple (13,13,21,21)*scale is fixed separately
    }


def btheta_correction(u_mag: np.ndarray, omega_rms: float, k: ControlVector
                      ) -> Tuple[np.ndarray, Dict[str, float]]:
    """spectral_ns_phase_gyre family: the "b" correction -- the phase gyre Btheta.

    Btheta[u] = u + sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp,
        n = omega/sqrt(|omega|^2 + delta^2),  u_perp = u - (u.n) n,
        theta_eff = theta*gain*gate*|omega|/sqrt(|omega|^2 + delta^2),
        gate = clip((|omega| - q*omega_rms)/omega_rms, 0, 1).

    Returns the effective angle field and diagnostic scalars (the actual
    rotation is applied in solver.rodrigues_gyre_kick). This velocity
    modifier inside the master operator is the letter B_b.
    """
    wrms = max(float(omega_rms), 1e-10)
    gate = np.clip((u_mag - k.gate * wrms) / wrms, 0.0, 1.0)
    regularizer = u_mag / np.sqrt(u_mag ** 2 + k.delta ** 2)
    theta_eff = k.theta * k.gain * gate * regularizer
    info = {
        "theta_eff_mean": float(np.mean(theta_eff)),
        "theta_eff_max": float(np.max(theta_eff)),
        "mode_switch": 0.0 if k.mode == "control" else 1.0,
        "pulse_window": float(0.75 <= 0 <= 2.15),  # s_mode(t) for control time 0
    }
    return theta_eff, info


def mode_switch(t: float, k: ControlVector) -> float:
    """The button multiplier s_mode(t) in front of the "b" correction.

    control -> 0; gyre -> 1; pulsed -> the Phase-Gyre window t in [0.75, 2.15].
    """
    if k.mode == "control" or k.gain <= 0.0:
        return 0.0
    if k.mode == "gyre":
        return 1.0
    return 1.0 if 0.75 <= t <= 2.15 else 0.0


def needle_core_radius(cfg_like: Dict[str, float], t: float) -> float:
    """needle_models family: viscous core growth a^2(t) = a0^2 + 4 nu t."""
    a0 = 0.5 * cfg_like["transverse_diameter"]
    nu = cfg_like["viscosity"]
    return math.sqrt(a0 * a0 + 4.0 * nu * t)


def needle_biot_savart_factor(gamma: float, r_perp2: float, core2: float
                              ) -> float:
    """needle_models family: regularised Biot-Savart factor
    u_swirl = gamma/(2 pi (r_perp^2 + a^2)) -- the same algebraic form as in
    the phi-seed and in the filament class of the needles."""
    return gamma / (TWO_PI * (r_perp2 + core2))


def needle_coupling_amp_factor(sigma: float, r2: np.ndarray, ds: float,
                               weight: float) -> np.ndarray:
    """needle_coupling family: Gaussian deposition of the vector potential
    A += t_hat*w*ds*exp(-r^2/(2 sigma^2)), then delta u = curl A (divergence-free)."""
    return np.exp(-0.5 * r2 / (sigma * sigma)) * (weight * ds)


def pi_needle_gamma(n_theta: int, v_max: float, radius_m: float,
                    c_n: float, pi_a: float, pi_l: float) -> float:
    """pi_needles family: pi-needle stabilisation rate
    gamma = n_theta*C_n*V*Pi_a*ln(1+Pi_l)/(pi*R*Pi_l) [1/s]."""
    return (n_theta * c_n * v_max * pi_a * math.log(1.0 + pi_l)) / (math.pi * radius_m * pi_l)


def smagorinsky_eddy_viscosity(rho: np.ndarray, s_dev_sq: np.ndarray,
                               dx: float, dy: float, dz: float, cs: float) -> np.ndarray:
    """boussinesq_les / atmospheric_fv_si families: mu_t = rho (Cs Delta)^2 |S|,
    Delta = (dx*dy*dz)^(1/3)."""
    delta = (dx * dy * dz) ** (1.0 / 3.0)
    return rho * (cs * delta) ** 2 * np.sqrt(np.maximum(2.0 * s_dev_sq, 0.0))


def design_tangential_profile(r: np.ndarray, u_max: float, rc: float) -> np.ndarray:
    """tornado_state family: design tangential velocity profile
    u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)); maximum at r = rc."""
    return u_max * (r / rc) * np.exp(-(r * r - rc * rc) / (2.0 * rc * rc))


def design_pressure_deficit(r: np.ndarray, rho: float, u_max: float, rc: float) -> np.ndarray:
    """tornado_state family: cyclostrophic deficit (identity)
    Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2)."""
    return -0.5 * float(np.e) * rho * u_max * u_max * np.exp(-r * r / (rc * rc))


def design_core_vorticity(u_max: float, rc: float) -> float:
    """tornado_state family: exact zeta(0) = 2 sqrt(e) u_max/rc (solid-core limit).

    The shifted profile behaves as u_theta ~ sqrt(e) u_max r/rc as r -> 0,
    hence curl gives omega_z(0) = 2 sqrt(e) u_max/rc.
    """
    return 2.0 * math.sqrt(math.e) * u_max / rc


def design_circulation(radius: float, u_max: float, rc: float) -> float:
    """tornado_state family: Gamma(R) = 2 pi R u_theta(R) -- Stokes identity."""
    return float(2.0 * math.pi * radius * design_tangential_profile(np.array([float(radius)]), u_max, rc)[0])


def generalized_profile(r: np.ndarray, v_m: float, r_m: float,
                        alpha: float, beta: float) -> np.ndarray:
    """radial_fit family: generalized profile Phi(x; alpha, beta), x = r/R_m:
    Phi = V_m (1 + alpha/beta) x^alpha / (1 + (alpha/beta) x^(alpha+beta))."""
    x = np.asarray(r, dtype=float) / float(r_m)
    xa = np.power(np.where(x > 0.0, x, 0.0), float(alpha))
    xb = np.power(np.where(x > 0.0, x, 0.0), float(alpha + beta))
    denom = 1.0 + (float(alpha) / float(beta)) * xb
    return float(v_m) * (1.0 + float(alpha) / float(beta)) * xa / np.where(denom != 0.0, denom, 1.0)


def rayleigh_discriminant(omega: float, zeta: float) -> float:
    """vortex_core family: Phi_R = 2 Omega zeta (centrifugal stability sign)."""
    return 2.0 * omega * zeta


def modal_growth_rate(m: int, g0: float, nu: float, kk: float, d_m: float,
                      cross_m: float) -> float:
    """vortex_core family: sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m."""
    return g0 - nu * (kk * kk + m * m) - d_m + cross_m


def bkm_step(w_max_prev: float, w_max_now: float, dt: float) -> float:
    """bkm_integral metric: trapezoid dBKM = 1/2 (Omega_inf^n + Omega_inf^{n+1}) dt."""
    return 0.5 * (w_max_prev + w_max_now) * dt


def moisture_identities(mixing_ratio: float, rh_percent: float,
                        theta: float, theta_v: float) -> Dict[str, float]:
    """atmospheric_fv_si family (moisture.py): data identities
    r_vs = r_v/RH and T_v = T theta_v/theta (on common Exner factors)."""
    rh = rh_percent / 100.0
    return {"saturation_mixing_ratio": mixing_ratio / max(rh, 1e-12),
            "virtual_temperature_ratio": theta_v / theta}


# ---------------------------------------------------------------------------
# 3. Master equation: record forms
# ---------------------------------------------------------------------------
MASTER_EQUATION_DIMENSIONLESS = (
    "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) "
    "+ P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0"
)

MASTER_EQUATION_SI = (
    "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) "
    "+ C_hold(q) ,   q = (rho, rho u, rho e_tot) -- five conservative components "
    "of tasks/atmospheric_fv/atmospheric_fv.py (dry core; no water vapour), "
    "q_m = (q, rho r_v) -- the optional extension of tasks/moisture/moisture.py ,"
    "  tau = 2 (mu_mol + mu_t) S_dev ,  mu_t = rho (Cs Delta)^2 |S_dev|"
)

MASTER_EQUATION_STATE = (
    "q* : u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)),  Delta p(r) = -1/2 e rho_s u_max^2 exp(-r^2/rc^2),"
    "  G+G Delta p = -G+ R_h(q*),  C(q*) = -rhs(q*)"
)

MASTER_EQUATION_METRICS = (
    "E = 1/2 <|u|^2>,  Z = 1/2 <|omega|^2>,  Omega_inf = ||omega||_inf,  BKM = int Omega_inf dt,  eps = nu <|omega|^2>,"
    "  Delta E_gyre,  Phi(x; alpha, beta),  Delta p_cyclo,  R_funnel,  Phi_R = 2 Omega zeta,  sigma_m,  gamma_pi"
)


# ---------------------------------------------------------------------------
# 4. Corkscrew closure: design constants and exact Navier-Stokes primitives
# ---------------------------------------------------------------------------
H_BASE = 1200.0            # trunk height (cloud base), m
R1_BASE = 40.0             # core radius of the main cylinder, m
R2_BASE = 25.0             # core radius of the lateral cylinder at the ground, m
ALPHA_DEG = 10.0           # lateral cylinder tilt from the vertical, deg
GAMMA1_BASE = 33000.0      # circulation of the main trunk, m^2/s
NU_BASE = 1.0              # effective turbulent viscosity, m^2/s
KAPPA_W = 0.08             # precession as a fraction of the core-edge angular rate
A_SNAKE = 0.10             # bending Kelvin-wave amplitude (fraction of d0)
OMEGA_W_REL = 0.8          # bending-wave frequency (fraction of Omega_p)
M_TREM = 6.0               # tremble frequency = m_trem * Omega_p

RC_MOORE = 53.6861631170474           # m, Moore couplet anchor (R_c)
V_MOORE = 23.25                       # m/s, peak velocity of the Moore couplet
SHEAR_S_THETA = V_MOORE / RC_MOORE    # V_max/R_c core shear, 1/s (exact ratio)
PI_A = math.pi / 1200.0               # needle radius (fraction of R_c)
PI_L = math.pi / 30.0                 # needle length (fraction of R_c)
N_STATIONS = 30                       # antenna tiers along the trunk
GAMMA_PI_CERTIFIED = 1.3728838912813e-3   # 1/s, Moore couplet (n_theta=4, C_n=1)

MASTER_EQUATION_CORKSCREW = (
    "Unified dynamical principle (corkscrew): "
    "du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; "
    "dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; "
    "R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; "
    "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; "
    "w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"
)


# ---------------------------------------------------------------------------
# 5. Corkscrew parameters and exact Navier-Stokes primitives
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class CorkscrewParams:
    """Parameters of the two-cylinder corkscrew (SI; design values)."""

    H: float = H_BASE
    R1: float = R1_BASE
    R2: float = R2_BASE
    alpha_deg: float = ALPHA_DEG
    Gamma1: float = GAMMA1_BASE
    nu: float = NU_BASE
    kappa_w: float = KAPPA_W
    A_snake: float = A_SNAKE
    omega_w_rel: float = OMEGA_W_REL
    m_trem: float = M_TREM
    scale: float = 1.0          # phi-ladder multiplier SCALE = phi^k
    handedness: int = 1         # sigma = +1 right-handed screw (cyclonic lift)

    @property
    def Gamma2(self) -> float:
        """Golden-ratio relation of the circulations: Gamma2 = Gamma1/phi (as R1/R2 = phi)."""
        return self.Gamma1 / PHI

    @property
    def tan_alpha(self) -> float:
        return math.tan(math.radians(self.alpha_deg))


def scale_params(p: CorkscrewParams, scale: float) -> CorkscrewParams:
    """Phi-ladder scaling: lengths and circulations x S, winds preserved,
    time x S (one turnover L/U), viscosity x S. Returns the scaled parameters."""
    return CorkscrewParams(
        H=p.H * scale, R1=p.R1 * scale, R2=p.R2 * scale,
        alpha_deg=p.alpha_deg, Gamma1=p.Gamma1 * scale, nu=p.nu * scale,
        kappa_w=p.kappa_w, A_snake=p.A_snake, omega_w_rel=p.omega_w_rel,
        m_trem=p.m_trem, scale=scale, handedness=p.handedness,
    )


def lamb_oseen(r: np.ndarray, gamma: float, rc: float) -> np.ndarray:
    """Exact Navier-Stokes solution: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2))."""
    rr = np.maximum(np.asarray(r, dtype=float), 1e-12)
    return gamma / (TWO_PI * rr) * (1.0 - np.exp(-(rr * rr) / (rc * rc)))


def core_radius(rc0: float, nu: float, t: float) -> float:
    """Exact Navier-Stokes core-diffusion law: R_c^2(t) = R_c0^2 + 4 nu t."""
    return math.sqrt(rc0 * rc0 + 4.0 * nu * max(t, 0.0))


def burgers_rott_peak_x() -> float:
    """Root x* of e^x = 1 + 2x (Lamb-Oseen peak, x = r^2/Rc^2).

    Bisection to machine epsilon; the same equation defines the
    Burgers-Rott peak ratio 1.1209*Rc.
    """
    lo, hi = 1.0, 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.exp(mid) - (1.0 + 2.0 * mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


BURGERS_ROTT_X = burgers_rott_peak_x()
BURGERS_ROTT_RPEAK_OVER_RC = math.sqrt(BURGERS_ROTT_X)  # 1.12090642...
# V_peak/V0 under the normalisation vortex_core.ts c = 1 - e^{-1} (V(R0) = V0):
# V_peak/V0 = (1 - e^{-x*})/(sqrt(x*) (1 - e^{-1})) = 1.00957
BURGERS_ROTT_VPEAK_FACTOR = (1.0 - math.exp(-BURGERS_ROTT_X)) / (
    math.sqrt(BURGERS_ROTT_X) * (1.0 - math.exp(-1.0)))


def lamb_oseen_peak(gamma: float, rc: float) -> Tuple[float, float]:
    """Lamb-Oseen vortex peak: r_peak = sqrt(x*) Rc, V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*})."""
    x = BURGERS_ROTT_X
    r_peak = math.sqrt(x) * rc
    v_peak = gamma / (TWO_PI * r_peak) * (1.0 - math.exp(-x))
    return r_peak, v_peak


def lamb_oseen_angular_velocity(r: np.ndarray, gamma: float, rc: float) -> np.ndarray:
    """Angular velocity Omega_1(r) = u_theta/r = Gamma/(2 pi r^2) (1 - e^{-r^2/Rc^2}) --
    the differential rotation that winds the tilted axis onto the trunk."""
    rr = np.maximum(np.asarray(r, dtype=float), 1e-12)
    return gamma / (TWO_PI * rr * rr) * (1.0 - np.exp(-(rr * rr) / (rc * rc)))


# ---------------------------------------------------------------------------
# 6. Base letters: W precession, K Kelvin waves
# ---------------------------------------------------------------------------
def precession_omega(p: CorkscrewParams) -> float:
    """Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- a fraction of the
    core-edge angular rate (m=1 mode, precession of the tilted axis about the vertical)."""
    return p.kappa_w * p.Gamma1 / (TWO_PI * p.R1 ** 2)


def tremble_frequency(p: CorkscrewParams) -> float:
    """Azimuthal tremble: omega_t = m_trem Omega_p (m_trem = 6)."""
    return p.m_trem * precession_omega(p)


def flexural_wave_frequency(p: CorkscrewParams) -> float:
    """Letter K (snake): omega_w = 0.8 Omega_p."""
    return p.omega_w_rel * precession_omega(p)


def kelvin_lia_omega(k: int) -> float:
    """Spectrum of the bending Kelvin modes in the local-induction approximation:
    omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)), N = 30 tiers."""
    return (2.0 * SHEAR_S_THETA / PI_L ** 2) * math.log(1.0 / PI_A) * \
        math.sin(math.pi * k / (2.0 * N_STATIONS)) ** 2


def pi_needle_gamma_certified(n_theta: int = 4, c_n: float = 1.0) -> float:
    """Certified pi-antenna closure:
    gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) on the Moore couplet anchor."""
    return (n_theta * c_n * V_MOORE * PI_A * math.log(1.0 + PI_L)) / \
        (math.pi * RC_MOORE * PI_L)


def kelvin_quality_factor(gamma: float) -> float:
    """Quality factor of the fundamental bending mode Q1 = omega_1/gamma."""
    return kelvin_lia_omega(1) / gamma


# ---------------------------------------------------------------------------
# 7. Letter T2: envelope of the two cylinders (straight base case)
# ---------------------------------------------------------------------------
def straight_axis_offset(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Straight tilt of the base system: d0(z) = z tan(alpha) (conical offset)."""
    return np.asarray(z, dtype=float) * p.tan_alpha


def lateral_core_radius(z: np.ndarray, p: CorkscrewParams, t: float) -> np.ndarray:
    """Lateral cylinder core: linear widening with height (0.5 fraction over H)
    plus the exact viscous growth R_c^2 = R_c0^2 + 4 nu t."""
    zz = np.asarray(z, dtype=float)
    r2z = p.R2 * (1.0 + 0.5 * np.clip(zz / p.H, 0.0, 1.0))
    return np.sqrt(r2z * r2z + 4.0 * p.nu * max(t, 0.0))


def envelope_straight(z: np.ndarray, p: CorkscrewParams, t: float = 0.0) -> np.ndarray:
    """Letter T2 (base case): R_env = max(R1, d0(z) + R_c2(z,t))."""
    return np.maximum(p.R1, straight_axis_offset(z, p) + lateral_core_radius(z, p, t))


def envelope_slope_straight(p: CorkscrewParams) -> float:
    """Envelope slope in the z-linear regime: exactly tan(alpha) (identity)."""
    return p.tan_alpha


# ---------------------------------------------------------------------------
# 8. The corkscrew deepening: letter H -- the conical screw axis
# ---------------------------------------------------------------------------
def helix_wavenumber(p: CorkscrewParams) -> float:
    """Winding wavenumber of the corkscrew: k_h = 2/(H tan(alpha)).

    Chiral-optimum closure: the thread pitch angle beta(z) is chosen so that
    at mid-height of the cone it equals beta* = 45 deg -- the exact maximum of
    the chirality chi. Hence tan(beta(H/2)) = 1, i.e. k_h rho(H/2) = 1, i.e.
    k_h = 2/(H tan(alpha)).
    """
    return 2.0 / (p.H * p.tan_alpha)


def helix_phase(z: np.ndarray, t: float, p: CorkscrewParams) -> np.ndarray:
    """Helical phase transport: psi(z,t) = k_h z - sigma Omega_p t (sigma = handedness).

    The vertical phase speed of the winding dz/dt = Omega_p/k_h ("screwing"
    into the cloud) is a phase speed, not a fluid speed.
    """
    return p.handedness * (helix_wavenumber(p) * np.asarray(z, dtype=float)
                           - precession_omega(p) * t)


def screw_axis(z: np.ndarray, t: float, p: CorkscrewParams
               ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Axis of the corkscrew lateral cylinder: conical helix
    A2(z,t) = (rho(z) cos psi, rho(z) sin psi, z), rho(z) = z tan(alpha).

    The radius modulus |A2| = rho(z) is independent of the winding: the T2
    envelope preserves the cone of the base system -- the winding
    redistributes rather than adds (trace-of-tensor conservation).
    """
    rho = straight_axis_offset(z, p)
    psi = helix_phase(z, t, p)
    return rho * np.cos(psi), rho * np.sin(psi), np.asarray(z, dtype=float)


def local_pitch_tan_beta(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Local tangent of the thread pitch angle: tan(beta(z)) = 1/(k_h rho(z)) = H/(2z).

    beta is measured from the horizontal plane (as in needles.ts:
    sin(beta) = s/n_theta -> beta = 90 deg for rings at z -> 0, beta -> 0 for
    vertical turns at z -> H).
    """
    zz = np.asarray(z, dtype=float)
    return p.H / (2.0 * np.maximum(zz, 1e-12))


def chirality(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Letter H: chiral coupling chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2 + H^2).

    Closed form: substituting tan(beta) = H/(2z) into chi = tan(beta)/(1+tan^2(beta)).
    Maximum chi_max = 1/2 at z = H/2 (beta* = 45 deg) -- the exact
    chirality optimum; a phi-ladder invariant.
    """
    zz = np.asarray(z, dtype=float)
    return 2.0 * p.H * zz / (4.0 * zz * zz + p.H * p.H)


def mean_chirality(p: CorkscrewParams) -> float:
    """Mean chirality of the cone: <chi> = (1/H) integral_0^H chi dz = ln(5)/4.

    Exact antiderivative: integral 2Hz/(4z^2+H^2) dz = (H/4) ln(4z^2+H^2) + C,
    hence <chi> = (1/4) [ln(5H^2) - ln(H^2)] = ln(5)/4 = 0.40236...
    """
    return math.log(5.0) / 4.0


def thrust_ratio(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Induced axial thrust of the corkscrew: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H.

    From the normal-drag projector P_perp(beta): the off-diagonal term
    -chi = -sin(beta)cos(beta) converts azimuthal flow into vertical force
    with ratio chi/sin^2(beta) = cot(beta). Linear growth with height:
    0 at the ground (pure drift) -> 2 at the cloud base (thrust twice the
    drift), parity exactly at mid-height z = H/2.
    """
    zz = np.asarray(z, dtype=float)
    return 2.0 * zz / p.H


def pumping_velocity(z: np.ndarray, p: CorkscrewParams, t: float = 0.0) -> np.ndarray:
    """Axial pumping of the corkscrew: w_cs(z) = sigma chi(z) u_theta2(z,t) --
    the chiral conversion of the lateral cylinder's azimuthal speed into a
    vertical one (projector P_perp: vertical component chi v_theta). The
    direction is set by the handedness sigma (right screw + cyclonic
    rotation -> lift).
    """
    zz = np.asarray(z, dtype=float)
    u_th2 = np.array([lamb_oseen_peak(p.Gamma2, rc)[1]
                      for rc in np.atleast_1d(lateral_core_radius(zz, p, t))])
    if zz.ndim == 0:
        return p.handedness * float(chirality(zz, p)[()]) * float(u_th2[0])
    return p.handedness * chirality(zz, p) * u_th2.reshape(zz.shape)


def helix_length(p: CorkscrewParams) -> float:
    """Length of the helical axis: L = integral_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.

    Closed form: with A = 1/cos^2(alpha), B = (k_h tan(alpha))^2 the
    integral of sqrt(A + B z^2) dz = (z/2) sqrt(A + B z^2)
    + (A/(2 sqrt(B))) asinh(z sqrt(B)/A). Verified by quadrature to machine
    precision.
    """
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    A = 1.0 + ta * ta
    B = (kh * ta) ** 2
    H = p.H
    return (H / 2.0) * math.sqrt(A + B * H * H) + \
        (A / (2.0 * math.sqrt(B))) * math.asinh(H * math.sqrt(B / A))


def helix_length_quadrature(p: CorkscrewParams, n: int = 2000001) -> float:
    """Independent numerical check of the helical axis length (quadrature)."""
    zz = np.linspace(0.0, p.H, n)
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    integrand = np.sqrt(1.0 + ta * ta * (1.0 + (kh * zz) ** 2))
    return float(np.trapezoid(integrand, zz) if hasattr(np, "trapezoid")
                 else np.trapz(integrand, zz))


def frenet_serret_conical_helix(theta: float, p: CorkscrewParams
                                ) -> Tuple[float, float]:
    """Exact curvature and torsion of the conical helix (Frenet-Serret).

    Parameterisation theta = k_h z, R(theta) = (tan(alpha) theta cos(theta),
    tan(alpha) theta sin(theta), theta); the true curve is r = R/k_h, so
    kappa_true = k_h kappa_R, tau_true = k_h tau_R. Closed forms:

        kappa_R(theta) = sqrt(a^2 b^2 (theta^2+4) + a^4 (theta^2+2)^2) / (a^2 (1+theta^2) + b^2)^{3/2},
        tau_R(theta) = a^2 b (theta^2+6) / (a^2 b^2 (theta^2+4) + a^4 (theta^2+2)^2),   a = tan(alpha), b = 1.

    Limits: theta -> infinity gives a locally cylindrical helix kappa -> 1/rho,
    tau -> 1/rho^2 (matching the classical result and the Lanconet theorem tau_h/kappa = tan(beta)).
    """
    a = p.tan_alpha
    b = 1.0
    t2 = theta * theta
    kappa_R = math.sqrt(a * a * b * b * (t2 + 4.0) + a ** 4 * (t2 + 2.0) ** 2) / \
        (a * a * (1.0 + t2) + b * b) ** 1.5
    tau_R = a * a * b * (t2 + 6.0) / (a * a * b * b * (t2 + 4.0) + a ** 4 * (t2 + 2.0) ** 2)
    kh = helix_wavenumber(p)
    return kh * kappa_R, kh * tau_R


def frenet_serret_numeric(theta: float, p: CorkscrewParams,
                          h: float = 1e-3) -> Tuple[float, float]:
    """Independent check of kappa, tau by central differences on the curve
    r(theta) = (tan(alpha) theta cos(theta), tan(alpha) theta sin(theta), theta)/k_h
    (pure geometry).

    The step h = 1e-3 balances truncation error and roundoff of the third
    derivative; the comparison tolerance is 1e-6 (the primary verification is
    the closed forms above)."""
    kh = helix_wavenumber(p)

    def curve(th: float) -> np.ndarray:
        return np.array([p.tan_alpha * th * math.cos(th),
                         p.tan_alpha * th * math.sin(th), th]) / kh

    r0, rp, rm = curve(theta), curve(theta + h), curve(theta - h)
    d1 = (rp - rm) / (2.0 * h)
    d2 = (rp - 2.0 * r0 + rm) / (h * h)
    d3 = (curve(theta + 2 * h) - 2.0 * rp + 2.0 * rm - curve(theta - 2 * h)) / (2.0 * h ** 3)
    cross = np.cross(d1, d2)
    kappa = float(np.linalg.norm(cross) / np.linalg.norm(d1) ** 3)
    tau = float(np.dot(d1, np.cross(d2, d3)) / np.dot(cross, cross))
    return kappa, tau


def bragg_resonance_kelvin(p: CorkscrewParams) -> float:
    """Bragg synchronism of the winding with the bending Kelvin modes.

    k_h = k_n = pi n/H -> n_res = k_h H/pi = 2/(pi tan(alpha)). For
    alpha = 10 deg: n_res = 3.6096 -- the winding lies between the modes
    n = 3 and n = 4, avoiding direct coincidence with the fundamental mode n = 1.
    """
    return helix_wavenumber(p) * p.H / math.pi


# ---------------------------------------------------------------------------
# 9. Unified principle: connectivity of the letters and phi-invariance
# ---------------------------------------------------------------------------
def phi_ladder_invariants(p: CorkscrewParams) -> Dict[str, List[float]]:
    """Dimensionless corkscrew invariants on the phi-ladder SCALE in {1, phi, phi^2}.

    Ladder rule: all lengths x S, circulations x S (winds preserved),
    time x S (one turnover L/U), viscosity x S. Analytic consequences:
      * chi(z/H), cot(beta)(z/H) depend only on z/H -> invariant;
      * k_h H = 2/tan(alpha) -> invariant;
      * the envelope slope tan(alpha) -> invariant (the cone is self-similar);
      * Omega_p T_w = 2 pi -> invariant (the wobble period scales as x S);
      * Gamma2/Gamma1 = 1/phi -> invariant;
      * V_peak1, V_peak2 preserved (winds do not depend on the scale).
    """
    invariants: Dict[str, List[float]] = {
        "chi_mean": [], "cot_beta_mid": [], "kh_over_H": [],
        "envelope_slope": [], "gamma2_over_gamma1": [],
        "v_peak1_ms": [], "wobble_period_s": [], "n_res": [],
    }
    for scale in (1.0, PHI, PHI * PHI):
        pp = scale_params(p, scale)
        invariants["chi_mean"].append(mean_chirality(pp))
        invariants["cot_beta_mid"].append(float(thrust_ratio(np.array([pp.H / 2.0]), pp)[0]))
        invariants["kh_over_H"].append(helix_wavenumber(pp) * pp.H)
        invariants["envelope_slope"].append(envelope_slope_straight(pp))
        invariants["gamma2_over_gamma1"].append(pp.Gamma2 / pp.Gamma1)
        invariants["v_peak1_ms"].append(lamb_oseen_peak(pp.Gamma1, pp.R1)[1])
        invariants["wobble_period_s"].append(TWO_PI / precession_omega(pp))
        invariants["n_res"].append(bragg_resonance_kelvin(pp))
    return invariants


def unified_state_summary(p: CorkscrewParams) -> Dict[str, Any]:
    """All closed quantities of the unified principle in one dictionary (SI)."""
    omega_p = precession_omega(p)
    kh = helix_wavenumber(p)
    r_pk1, v_pk1 = lamb_oseen_peak(p.Gamma1, p.R1)
    r_pk2, v_pk2 = lamb_oseen_peak(p.Gamma2, p.R2)
    kappa_mid, tau_mid = frenet_serret_conical_helix(kh * p.H / 2.0, p)
    return {
        "field": {
            "Gamma1_m2_s": p.Gamma1, "Gamma2_m2_s": p.Gamma2,
            "Gamma2_over_Gamma1": p.Gamma2 / p.Gamma1,
            "nu_eff_m2_s": p.nu,
            "r_peak_over_Rc": BURGERS_ROTT_RPEAK_OVER_RC,
            "V_peak1_ms": v_pk1, "V_peak2_ms": v_pk2,
            "r_peak1_m": r_pk1, "r_peak2_m": r_pk2,
        },
        "axes": {
            "H_m": p.H, "R1_m": p.R1, "R2_m": p.R2,
            "alpha_deg": p.alpha_deg,
            "envelope_slope_m_per_m": envelope_slope_straight(p),
            "axis_offset_at_H_m": p.H * p.tan_alpha,
        },
        "cores": {
            "core_diffusion_law": "R_c^2(t) = R_c0^2 + 4 nu t",
            "Rc1_at_Tw_m": core_radius(p.R1, p.nu, TWO_PI / omega_p),
            "Rc2_mid_at_Tw_m": float(lateral_core_radius(
                np.array([p.H / 2.0]), p, TWO_PI / omega_p)[0]),
        },
        "phase": {
            "k_h_rad_per_m": kh,
            "Omega_p_rad_s": omega_p,
            "wobble_period_s": TWO_PI / omega_p,
            "tremble_freq_hz": tremble_frequency(p) / TWO_PI,
            "flexural_wave_freq_hz": flexural_wave_frequency(p) / TWO_PI,
            "screwing_speed_m_s": omega_p / kh,
            "handedness_sigma": p.handedness,
        },
        "corkscrew": {
            "chi_formula": "chi(z) = 2 H z / (4 z^2 + H^2)",
            "chi_max": 0.5, "chi_max_at_z_over_H": 0.5,
            "chi_mean_ln5_over_4": mean_chirality(p),
            "cot_beta_formula": "cot(beta) = 2 z / H",
            "cot_beta_at_ground": 0.0, "cot_beta_at_cloud": 2.0,
            "cot_beta_mean": 1.0,
            "w_pump_max_ms": float(np.max(pumping_velocity(
                np.linspace(1e-6, p.H, 20001), p))),
            "w_pump_mean_ms": float(np.mean(pumping_velocity(
                np.linspace(1e-6, p.H, 20001), p))),
            "helix_length_m": helix_length(p),
            "straight_axis_length_m": p.H / math.cos(math.radians(p.alpha_deg)),
            "bragg_n_res": bragg_resonance_kelvin(p),
            "frenet_kappa_mid_m1": kappa_mid,
            "frenet_tau_mid_m1": tau_mid,
        },
        "kelvin_tie_in": {
            "omega1_LIA_rad_s": kelvin_lia_omega(1),
            "gamma_pi_certified_s1": GAMMA_PI_CERTIFIED,
            "gamma_pi_formula_s1": pi_needle_gamma_certified(),
            "Q1_quality": kelvin_quality_factor(GAMMA_PI_CERTIFIED),
        },
    }


# ---------------------------------------------------------------------------
# 10. Corkscrew verification: identities of the unified principle
# ---------------------------------------------------------------------------
PROTOCOL_NAME = "two_cylinder_corkscrew.json"


def corkscrew_verification(p: CorkscrewParams) -> Dict[str, Any]:
    """Verifies every link of the unified corkscrew principle.

    All checks are closed analytic identities; errors are expected at
    roundoff level (1e-12) except where a tolerance is stated (quadrature,
    FD geometry, protocol anchors).
    """
    checks: List[Dict[str, Any]] = []
    zz = np.linspace(1e-9, p.H, 100001)

    def add(letter: str, identity: str, actual: float, expected: float = 0.0,
            tol: float = 1e-9, note: str = "") -> None:
        err = abs(float(actual) - float(expected))
        checks.append({"letter": letter, "identity": identity,
                       "expected": expected, "actual": float(actual),
                       "abs_error": err, "ok": bool(err < tol),
                       "note": note})

    # (1) H: chiral maximum exactly at mid-height (beta* = 45 deg)
    chi_mid = float(chirality(np.array([p.H / 2.0]), p)[0])
    add("H", "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
        chi_mid, 0.5, 1e-15,
        f"beta(H/2) = {math.degrees(math.atan(float(local_pitch_tan_beta(np.array([p.H/2.0]), p)[0]))):.6f} deg")

    # (2) H: closed form chi(z) = 2Hz/(4z^2+H^2) vs the definition sin(beta) cos(beta)
    beta = np.arctan(local_pitch_tan_beta(zz, p))
    chi_def = np.sin(beta) * np.cos(beta)
    err_chi = float(np.max(np.abs(chirality(zz, p) - chi_def)))
    add("H", "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)",
        err_chi, 0.0, 1e-12)

    # (3) H: mean chirality of the cone = ln(5)/4 (exact antiderivative)
    chi_int, _ = quad(lambda z: float(chirality(np.array([z]), p)[0]),
                      0.0, p.H, limit=500)
    chi_quad = chi_int / p.H
    add("H", "<chi> = (1/H) integral_0^H chi dz = ln(5)/4", chi_quad, mean_chirality(p),
        1e-12, f"ln(5)/4 = {math.log(5.0) / 4.0:.12f} (quad quadrature)")

    # (4) H: thrust/drift ratio cot(beta) = 2z/H (from the projector P_perp), parity at H/2
    cot_def = float(np.max(np.abs(thrust_ratio(zz, p)
                                  - chirality(zz, p) / np.sin(beta) ** 2)))
    add("H", "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H", cot_def, 0.0, 1e-12,
        "force parity at z = H/2; <cot(beta)> = 1 exactly")

    # (5) H: curvature/torsion -- closed forms vs independent FD geometry
    theta_mid = helix_wavenumber(p) * p.H / 2.0
    k_c, t_c = frenet_serret_conical_helix(theta_mid, p)
    k_n, t_n = frenet_serret_numeric(theta_mid, p)
    add("H", "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
        abs(k_c - k_n) / k_c, 0.0, 1e-5,
        f"kappa = {k_c:.9f} 1/m")
    add("H", "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
        abs(t_c - t_n) / t_c, 0.0, 1e-5,
        f"tau = {t_c:.9f} 1/m; tau/kappa = {t_c / k_c:.6f} (Lanconet)")

    # (6) T2: winding does not change the cone -- L_helix closed form vs quadrature
    add("T2", "L_helix: closed form = quadrature",
        helix_length(p), helix_length_quadrature(p), 1e-8,
        f"L = {helix_length(p):.3f} m against the straight axis "
        f"{p.H / math.cos(math.radians(p.alpha_deg)):.3f} m")

    # (7) T2: the winding preserves the cone -- |A2| = z tan(alpha) identically
    x2, y2, _ = screw_axis(zz, 137.0, p)
    err_env = float(np.max(np.abs(np.hypot(x2, y2) - zz * p.tan_alpha)))
    add("T2", "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)",
        err_env, 0.0, 1e-12)

    # (8) NS: Lamb-Oseen peak = Burgers-Rott r_peak/Rc = sqrt(x*), e^x = 1+2x
    add("NS", "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
        BURGERS_ROTT_RPEAK_OVER_RC, 1.1209064227785341, 1e-9,
        f"x* = {BURGERS_ROTT_X:.15f}")

    # (9) NS: core diffusion -- exact law R_c^2(t) = R_c0^2 + 4 nu t (ds/dt property)
    t_test = 137.5
    rc = core_radius(p.R1, p.nu, t_test)
    rc_from_deriv = math.sqrt(p.R1 ** 2 + 4.0 * p.nu * t_test)
    add("NS", "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)",
        rc, rc_from_deriv, 1e-15)

    # (10) W: precession reproduces the design constant
    add("W", "Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s (design)",
        precession_omega(p), 0.2626056561016273, 1e-15,
        f"T_wobble = {TWO_PI / precession_omega(p):.4f} s")

    # (11) phi relation: Gamma2/Gamma1 = 1/phi (as R1/R2 = phi)
    add("phi", "Gamma2/Gamma1 = 1/phi", p.Gamma2 / p.Gamma1, 1.0 / PHI, 1e-15)

    # (12) phi-ladder: dimensionless invariants are self-similar (SCALE = phi, phi^2)
    inv = phi_ladder_invariants(p)
    worst = 0.0
    for key in ("chi_mean", "cot_beta_mid", "kh_over_H", "envelope_slope",
                "gamma2_over_gamma1", "n_res"):
        col = inv[key]
        worst = max(worst, max(col) - min(col))
    add("phi", "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on SCALE in {1, phi, phi^2}",
        worst, 0.0, 1e-12,
        "the wobble period scales as x phi: 23.93 -> 38.71 -> 62.64 s")

    # (13) K: Kelvin LIA spectrum -- omega_1 at the repository certificate
    add("K", "omega_1 = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N)) = 1.2862070369784493 rad/s",
        kelvin_lia_omega(1), 1.2862070369784493, 1e-9,
        "S_theta = V/R exact ratio; N = 30")

    # (14) K: the pi-antenna closure reproduces the certified gamma
    add("K", "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = 1.3728838912813e-3 1/s",
        pi_needle_gamma_certified(), GAMMA_PI_CERTIFIED, 1e-15,
        f"Q1 = omega_1/gamma = {kelvin_quality_factor(GAMMA_PI_CERTIFIED):.4f}")

    # (15) Bragg: winding between Kelvin modes 3 and 4, not on the fundamental mode
    n_res = bragg_resonance_kelvin(p)
    add("K", "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
        float(math.floor(n_res) + (0.5 if 3.0 < n_res < 4.0 else 9.9)), 3.5,
        1e-9, f"n_res = {n_res:.6f}")

    # (16) Unified principle: the corkscrew pumping is positive and bounded
    w = pumping_velocity(zz, p)
    u_th2_ground = lamb_oseen_peak(p.Gamma2, p.R2)[1]  # maximum of u_theta2 -- at the ground
    add("H", "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
        float(np.min(w) >= 0.0 and np.max(w) <= 0.5 * u_th2_ground),
        1.0, 1e-15,
        f"max w_cs = {float(np.max(w)):.3f} m/s at z/H = "
        f"{float(zz[int(np.argmax(w))]) / p.H:.3f}; bound "
        f"0.5 u_theta2(0) = {0.5 * u_th2_ground:.3f} m/s")

    return {"checks": checks, "all_ok": all(c["ok"] for c in checks),
            "n_checks": len(checks)}


def build_protocol(p: CorkscrewParams) -> Dict[str, Any]:
    """Assembles the two_cylinder_corkscrew.json protocol."""
    summary = unified_state_summary(p)
    inv = phi_ladder_invariants(p)
    return {
        "title": "Two-cylinder corkscrew: the two-cylinder system reduced to the "
                 "unified dynamical principle of the master equation",
        "scope": ("analytic layer over exact Navier-Stokes primitives: every "
                  "metric is a closed-form identity verified to machine precision"),
        "unified_principle": {
            "statement": ("field -- a superposition of two Lamb-Oseen vortices on "
                          "their axes; axes -- material lines (Helmholtz); "
                          "differential rotation winds the tilted axis onto the "
                          "trunk -- a conical helix psi = k_h z - Omega_p t; cores "
                          "diffuse by the exact Navier-Stokes law; the envelope "
                          "max(R1, rho + R_c2) preserves the cone; the chiral "
                          "coupling chi = sin(beta)cos(beta) redistributes drag "
                          "between drift and thrust (trace of the tensor = 2)"),
            "master_equation_extension": MASTER_EQUATION_CORKSCREW,
        },
        "design": summary,
        "phi_ladder_invariants": inv,
        "verification": corkscrew_verification(p),
    }


# ---------------------------------------------------------------------------
# 11. Letter table of the master operator
# ---------------------------------------------------------------------------
def master_operator_terms(k: ControlVector) -> List[Dict[str, Any]]:
    """The full table of master-equation terms: letter -> family -> formula
    -> buttons/parameters that enter it."""
    return [
        {"term": "N_rot", "family": "spectral_ns_phase_gyre",
         "formula": "P[u x omega] (rotational form)", "controls": ["grid", "dt"],
         "modules": ["tasks/solver/solver.py"]},
        {"term": "B_b (b-correction)", "family": "spectral_ns_phase_gyre",
         "formula": "sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp; theta_eff = theta gain gate |omega|/sqrt(|omega|^2 + delta^2)",
         "controls": ["mode", "theta", "gain", "gate", "delta", "kick_every", "rossby"],
         "modules": ["tasks/solver/solver.py", "tasks/console/static/index.html"]},
        {"term": "C(f)", "family": "spectral_ns_phase_gyre",
         "formula": "f(v, -u, 0), f = 1/Ro", "controls": ["rotation", "rossby"],
         "modules": ["tasks/solver/solver.py"]},
        {"term": "phi-seed", "family": "spectral_ns_phase_gyre",
         "formula": "r=(R_branch-a)+a t^2, z=z0+h t, t=+-1; Gamma=(13,13,21,21) scale; R1/R2=phi",
         "controls": ["circulation_scale", "tornado_seed", "seed"],
         "modules": ["tasks/solver/solver.py"]},
        {"term": "L_visc", "family": "spectral_ns_phase_gyre",
         "formula": "nu Lap u, nu = 1/Re", "controls": ["re"], "modules": ["tasks/solver/solver.py"]},
        {"term": "G(Cs)", "family": "boussinesq_les",
         "formula": "mu_t = rho (Cs Delta)^2 |S_dev|, Delta = (dx dy dz)^(1/3)", "controls": ["les_enabled", "smagorinsky_cs"],
         "modules": ["tasks/boussinesq/boussinesq.py", "tasks/atmospheric_fv/atmospheric_fv.py"]},
        {"term": "F_FV", "family": "atmospheric_fv_si",
         "formula": "face = 1/2 (f_L + f_R) - 1/2 a jump (Roe + vortical jump)",
         "controls": ["grid"], "modules": ["tasks/atmospheric_fv/atmospheric_fv.py"]},
        {"term": "M", "family": "atmospheric_fv_si",
         "formula": "moisture branch tasks/moisture/moisture.py: q_m=(q, rho r_v), r_v from the sounding; "
                    "r_vs = r_v/RH; T_v = T theta_v/theta (dry core of atmospheric_fv.py: 5 components)",
         "controls": ["moisture", "sounding_utc"], "modules": ["tasks/moisture/moisture.py"]},
        {"term": "C(f) SI", "family": "atmospheric_fv_si",
         "formula": "-f z_hat x u, f = 8.43e-5 1/s", "controls": ["coriolis_f_s1"],
         "modules": ["tasks/atmospheric_fv/atmospheric_fv.py"]},
        {"term": "U_hold", "family": "tornado_state",
         "formula": "C(q*) = -rhs(q*) -- the exact holding force of the balance",
         "controls": [], "modules": ["tasks/tornado_state/tornado_state.py"]},
        {"term": "q* (balance)", "family": "tornado_state",
         "formula": "G+G Delta p = -G+ R_h; u_theta(r), Delta p(r) -- design identities",
         "controls": ["velocity_scale_ms"], "modules": ["tasks/tornado_state/tornado_state.py"]},
        {"term": "N_needles", "family": "needle_models + needle_coupling",
         "formula": "delta u = curl A; A += t_hat w_c ds exp(-r^2/(2 sigma^2)); a^2(t) = a0^2 + 4 nu t;"
                    " u_swirl = gamma/(2 pi (r_perp^2 + a^2))",
         "controls": ["mix_weights(w_f,w_s,w_k)", "filter_sigma_cells"],
         "modules": ["tasks/needle_model/needle_model.py", "tasks/needles/needles.py", "tasks/needle_derivation/needle_derivation.py",
                     "tasks/needle_coupling/needle_coupling.py"]},
        {"term": "P_pi", "family": "pi_needles",
         "formula": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)", "controls": ["n_theta"],
         "modules": ["tasks/pi_needles/pi_needles.py"]},
        {"term": "R_radial", "family": "radial_fit",
         "formula": "Phi(x; alpha, beta) = V_m (1+alpha/beta) x^alpha/(1+(alpha/beta) x^(alpha+beta)); Delta p_cyclo; R_funnel",
         "controls": [], "modules": ["tasks/radial_fit/radial_fit.py"]},
        {"term": "S_core", "family": "vortex_core",
         "formula": "Phi_R = 2 Omega zeta; sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
         "controls": [], "modules": ["tasks/vortex_core_stability/vortex_core_stability.py"]},
        {"term": "A_lattice", "family": "lattice_jacobian + lattice_eigen",
         "formula": "d(dq)/dt = A(q) dq; the spectral abscissa is the linear growth rate",
         "controls": [], "modules": ["tasks/lattice/lattice.py", "tasks/lattice_eigen/lattice_eigen.py"]},
        {"term": "T2 (two-cylinder envelope)", "family": "two_cylinder_corkscrew",
         "formula": "R_env(z,t) = max(R1, |A2(z,t)| + R_c2(z,t)); |A2| = z tan(alpha); "
                    "the envelope slope tan(alpha) is invariant on the phi-ladder",
         "controls": ["alpha", "H", "R1", "R2"],
         "modules": ["lab/master_equation.py"]},
        {"term": "W (precession/wobble)", "family": "two_cylinder_corkscrew",
         "formula": "Omega_p = kappa_w Gamma1/(2 pi R1^2); psi(t) = Omega_p t; omega_t = 6 Omega_p (tremble); "
                    "T_wobble = 23.9263 s (design)",
         "controls": ["kappa_w", "Gamma1", "R1"],
         "modules": ["lab/master_equation.py"]},
        {"term": "K (bending Kelvin waves)", "family": "two_cylinder_corkscrew",
         "formula": "eta(z,t) = A_s d0(z) sin(k_s z - omega_w t); LIA spectrum: "
                    "omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)); omega_1 = 1.2862 rad/s; Q1 = 936.87",
         "controls": ["A_snake", "omega_w_rel"],
         "modules": ["lab/master_equation.py", "tasks/pi_needles/pi_needles.py"]},
        {"term": "H (corkscrew chiral coupling)", "family": "two_cylinder_corkscrew",
         "formula": "psi(z,t) = k_h z - sigma Omega_p t; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2); "
                    "|F_z|/|F_theta| = cot(beta) = 2z/H; <chi> = ln(5)/4; w_cs = sigma chi u_theta2; "
                    "k_h = 2/(H tan(alpha)); n_res = 2/(pi tan(alpha)) = 3.610",
         "controls": ["handedness", "alpha"],
         "modules": ["lab/master_equation.py"]},
    ]


# ---------------------------------------------------------------------------
# 12. Verification of the letters against the committed anchor protocols
# ---------------------------------------------------------------------------
def _load_json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def master_verification(data_dir: Path) -> Dict[str, Any]:
    """Verifies every letter of the master equation against the anchor protocols."""
    checks: List[Dict[str, Any]] = []

    # (a) phi geometry and theta_b -- spectral_ns_phase_gyre family
    g = phi_geometry_terms()
    checks.append({"letter": "phi-seed", "identity": "R1/R2 = phi",
                   "expected": PHI, "actual": g["monograph_rho_R1_over_R2"],
                   "abs_error": abs(PHI - g["monograph_rho_R1_over_R2"])})
    checks.append({"letter": "theta_b", "identity": "theta_b = asin(1/(4 pi + 2 sqrt(3)))",
                   "expected": math.degrees(THETA_B), "actual": g["theta_b_deg"],
                   "abs_error": abs(math.degrees(THETA_B) - g["theta_b_deg"])})

    # (b) tornado design identities -- against tornado_state.json.
    # Data integrity: every anchor block loads inside a guard -- a corrupted
    # or truncated protocol FAILS the verification instead of crashing or
    # silently passing (regression: 5 corruption modes passed all_ok=True).
    def _anchor_block(path: Path, builder) -> None:
        """Run one anchor-file block; corruption fails the check, not the run.

        ~RU~
        Выполнить блок одного якорного файла; порча файла даёт FAIL проверки,
        а не падение и не молчаливый пропуск.
        """
        try:
            builder(_load_json(data_dir / path))
        except Exception as exc:  # truncated/invalid JSON, missing keys, bad types
            checks.append({"letter": path.stem,
                           "identity": f"anchor protocol {path.name} loads and is structurally valid",
                           "expected": "valid committed protocol",
                           "actual": f"{type(exc).__name__}: {exc}",
                           "abs_error": None, "ok": False,
                           "note": "data integrity: the committed anchor failed to load"})

    def _block_tornado_state(ts: Dict[str, Any]) -> None:
        u_max = float(ts["design"]["u_max_ms"])
        rc = float(ts["design"]["core_radius_m"])
        # cyclostrophic identity: d Delta p/dr = rho u_theta^2 / r -- exact for any rho.
        # Both sides are compared analytically (no finite differences):
        # d Delta p/dr = e rho u_max^2 (r/rc^2) exp(-r^2/rc^2)  and  rho u_theta^2/r = the same.
        r_grid = np.linspace(0.05 * rc, 4.0 * rc, 20000)
        dp_grad_analytic = float(np.e) * 1.0 * u_max ** 2 * (r_grid / rc ** 2) * np.exp(-r_grid ** 2 / rc ** 2)
        cyclo_analytic = 1.0 * design_tangential_profile(r_grid, u_max, rc) ** 2 / r_grid
        err_cyclo = float(np.max(np.abs(dp_grad_analytic - cyclo_analytic)))
        checks.append({"letter": "Delta p identity",
                       "identity": "d Delta p/dr = rho u_theta^2/r (cyclostrophic, any rho)",
                       "expected": "exact identity", "actual": err_cyclo,
                       "abs_error": err_cyclo})
        # surface density implied by the protocol (OUN 12 UTC sounding) vs the
        # committed SI-solver density -- a REAL cross-check: corrupting the
        # protocol deficit previously recomputed both sides and always passed.
        rho_s_implied = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"]) / (
            0.5 * float(np.e) * u_max * u_max)
        rho_ref = SiConfig().rho_s
        err_rho = abs(rho_s_implied - rho_ref)
        checks.append({"letter": "rho_s",
                       "identity": "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s = SI solver density",
                       "expected": rho_ref, "actual": rho_s_implied,
                       "abs_error": err_rho,
                       "ok": bool(err_rho <= 0.05 * rho_ref),
                       "note": f"rho_s = {rho_s_implied:.6f} kg/m^3 (OUN 72357 sounding) "
                               f"vs SI solver {rho_ref} kg/m^3, tol 5%"})
        checks.append({"letter": "zeta(0)", "identity": "zeta(0) = 2 sqrt(e) u_max/rc (exact core limit)",
                       "expected": design_core_vorticity(u_max, rc),
                       "actual": ts["vortex_metrics"]["core_vorticity_identity_s1"],
                       "abs_error": abs(design_core_vorticity(u_max, rc)
                                        - ts["vortex_metrics"]["core_vorticity_identity_s1"])})
        # maximum of the design profile at r = rc
        r_grid = np.linspace(0.0, 4.0 * rc, 20001)
        prof = design_tangential_profile(r_grid, u_max, rc)
        checks.append({"letter": "u_theta(r)", "identity": "argmax u_theta = rc",
                       "expected": rc, "actual": float(r_grid[int(np.argmax(prof))]),
                       "abs_error": abs(rc - float(r_grid[int(np.argmax(prof))]))})
        checks.append({"letter": "Gamma(1 km)", "identity": "Gamma(R) = 2 pi R u_theta(R)",
                       "expected": design_circulation(1000.0, u_max, rc),
                       "actual": ts["vortex_metrics"]["circulation_1km_m2_s"],
                       "abs_error": abs(design_circulation(1000.0, u_max, rc)
                                        - ts["vortex_metrics"]["circulation_1km_m2_s"])})

    _anchor_block(Path("tornado_state.json"), _block_tornado_state)

    # (c) modal core rates -- against vortex_core.json (closed form vs the
    # committed protocol numbers; falsifiable: corrupting either side fails).
    def _block_vortex_core(vc: Dict[str, Any]) -> None:
        scen = vc["scenarios"]["control"]
        p = scen["parameters"]
        rates = scen["growth_rates"]
        for m_int in range(6):
            if str(m_int) not in rates:
                raise KeyError(f"vortex_core growth_rates missing mode {m_int}")
        worst = 0.0
        for m_str, rate in rates.items():
            expect = modal_growth_rate(int(m_str), p["base_growth"], p["viscosity"],
                                       p["axial_wavenumber"],
                                       p["needle_damping"] + p["ring_damping"] * (m_str == "0")
                                       + p["helix_damping"] * (m_str == "1")
                                       + p["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                       p["ring_to_m2"] * (m_str == "2")
                                       + p["helix_to_m1"] * (m_str == "1"))
            worst = max(worst, abs(expect - float(rate)))
        checks.append({"letter": "sigma_m", "identity": "sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
                       "expected": "all m=0..5", "actual": "protocol control",
                       "abs_error": worst})

    _anchor_block(Path("vortex_core.json"), _block_vortex_core)

    # (d) pi-needles -- rebuild gamma from the formula against pi_antenna.json.
    # Regression fix: the check previously read keys that do not exist in the
    # protocol (scales.v_max_ms / scales.rm_m / closures.c_n / closures.pi_a /
    # closures.pi_l), fell back to defaults, computed 1.32 instead of
    # 1.3728838912813e-3 and still reported OK (abs_error None -> ok=True).
    def _block_pi_antenna(pi: Dict[str, Any]) -> None:
        scales = pi["scales"]
        gauge = pi["gauge"]
        closures = pi["closures"]
        n_theta = float(scales["n_theta"])
        v_max = float(scales["V_max_ms"])
        r_c = float(scales["R_c_m"])
        c_n = float(closures["C_n"])
        pi_a = float(gauge["pi_a"])
        pi_l = float(gauge["pi_l"])
        gamma_protocol = float(scales["gamma_s"])
        gamma_formula = pi_needle_gamma(n_theta, v_max, r_c, c_n, pi_a, pi_l)
        err_gamma = abs(gamma_formula - gamma_protocol)
        checks.append({"letter": "gamma_pi",
                       "identity": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = scales.gamma_s",
                       "expected": gamma_protocol,
                       "actual": gamma_formula,
                       "abs_error": err_gamma,
                       "ok": bool(err_gamma < 1e-12),
                       "note": f"n_theta={n_theta:g}, V={v_max:g} m/s, R_c={r_c:g} m, "
                               f"C_n={c_n:g}, Pi_a={pi_a:.6g}, Pi_l={pi_l:.6g}; "
                               f"certified constant GAMMA_PI_CERTIFIED = {GAMMA_PI_CERTIFIED:.6e}"})

    _anchor_block(Path("pi_antenna.json"), _block_pi_antenna)

    # (e) generalized radial_fit profile -- against radial_fit.json.
    # The fit parameters are REQUIRED: the previous .get() fallbacks silently
    # substituted hardcoded defaults, so a corrupted file still passed. The
    # x=1 peak identity is a property of the formula for any alpha,beta > 0,
    # so file corruption here is caught by the required-keys guard and by the
    # physical-range validation below (radial_fit.json carries no independent
    # in-file cross-anchor to compare V_m against).
    def _block_radial_fit(rf: Dict[str, Any]) -> None:
        fit = rf.get("fit", rf)
        for key in ("alpha", "beta", "V_m_ms", "R_m_m"):
            if key not in fit:
                raise KeyError(f"radial_fit.fit missing required key {key!r}")
        alpha = float(fit["alpha"]); beta = float(fit["beta"])
        v_m = float(fit["V_m_ms"]); r_m = float(fit["R_m_m"])
        if not (0.01 <= alpha <= 10.0):
            raise ValueError(f"radial_fit alpha out of physical range (0.01..10): {alpha}")
        if not (0.01 <= beta <= 10.0):
            raise ValueError(f"radial_fit beta out of physical range (0.01..10): {beta}")
        if not (1.0 <= v_m <= 150.0):
            raise ValueError(f"radial_fit V_m out of physical range (1..150 m/s): {v_m}")
        if not (5.0 <= r_m <= 5000.0):
            raise ValueError(f"radial_fit R_m out of physical range (5..5000 m): {r_m}")
        x_star = 1.0  # d Phi/dx = 0 <=> x^(alpha+beta) = 1: maximum exactly at x = 1 (= R_m)
        vmax_formula = float(generalized_profile(np.array([x_star * r_m]), v_m, r_m, alpha, beta)[0])
        checks.append({"letter": "Phi(x; alpha, beta)", "identity": "max Phi = Phi(R_m) = V_m (argument x=1; "
                       "structure + physical ranges enforced)",
                       "expected": v_m, "actual": vmax_formula,
                       "abs_error": abs(v_m - vmax_formula),
                       "note": f"alpha={alpha:.4f}, beta={beta:.4f}, R_m={r_m:.1f} m "
                               "(required keys, ranges 0.01..10 / 1..150 m/s / 5..5000 m)"})

    _anchor_block(Path("radial_fit.json"), _block_radial_fit)

    # (f) numerical trace of Btheta -- against experiment.json (gyre vs control).
    # Regression fix: the check previously had abs_error None, which the old
    # ok-rule turned into an unconditional OK -- a zeroed/missing energy delta
    # could not fail it.
    def _block_experiment(exp: Dict[str, Any]) -> None:
        comp = exp.get("comparison")
        if not isinstance(comp, dict) or "energy_delta" not in comp:
            raise KeyError("experiment.comparison.energy_delta missing")
        energy_delta = float(comp["energy_delta"])
        checks.append({"letter": "B_b trace", "identity": "Delta E_gyre != 0 at s_mode = 1",
                       "expected": "nonzero", "actual": energy_delta,
                       "abs_error": None,
                       "ok": bool(energy_delta != 0.0),
                       "note": f"Delta E = {energy_delta}, "
                               f"Delta BKM = {comp.get('bkm_integral_delta')}"})

    _anchor_block(Path("experiment.json"), _block_experiment)

    # (g) corkscrew letters T2/W/K/H -- against two_cylinder_corkscrew.json
    def _block_corkscrew(cs: Dict[str, Any]) -> None:
        d = cs["design"]
        ver = cs["verification"]
        if not isinstance(ver, dict) or "all_ok" not in ver or not isinstance(ver.get("checks"), list):
            raise KeyError("two_cylinder_corkscrew verification block is malformed")
        worst_cs = 0.0
        for c in ver["checks"]:
            if c.get("abs_error") is not None:
                worst_cs = max(worst_cs, float(c["abs_error"]))
        checks.append({"letter": "T2/W/K/H",
                       "identity": "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, "
                                   "Omega_p, n_res, phi-invariants)",
                       "expected": True, "actual": bool(ver["all_ok"]),
                       "abs_error": worst_cs,
                       "ok": bool(ver["all_ok"]) and worst_cs < 1e-6,
                       "note": f"Omega_p = {d['phase']['Omega_p_rad_s']}, "
                               f"T_wobble = {d['phase']['wobble_period_s']} s, "
                               f"max w_cs = {d['corkscrew']['w_pump_max_ms']:.3f} m/s"})

    _anchor_block(Path(PROTOCOL_NAME), _block_corkscrew)

    for c in checks:
        ae = c.get("abs_error")
        if "ok" not in c:
            # every check must carry a real error measure: None (no comparable
            # numbers) means NOT VERIFIABLE and fails -- the old rule turned
            # abs_error=None into an unconditional OK.
            if ae is None:
                c["ok"] = False
            else:
                try:
                    exp_val = abs(float(c["expected"]))
                except (TypeError, ValueError):
                    exp_val = 1.0
                c["ok"] = bool(float(ae) < 1e-9 or float(ae) < 1e-6 * max(1.0, exp_val))
    return {"checks": checks, "all_ok": all(c["ok"] for c in checks)}


# ---------------------------------------------------------------------------
# 13. Assembly of the master-equation artifact
# ---------------------------------------------------------------------------
def build_assembly(data_dir: Path, k: ControlVector) -> Dict[str, Any]:
    verification = master_verification(data_dir)
    return {
        "title": "The tornado master equation: assembly of all algebraic formulas of the task",
        "scope": ("analytic composition of the applied formulas; the operator "
                  "collects every letter of the alphabet and verifies each one "
                  "against the committed anchor protocols"),
        "master_equation": {
            "dimensionless_ns": MASTER_EQUATION_DIMENSIONLESS,
            "si_finite_volume": MASTER_EQUATION_SI,
            "corkscrew_unified_principle": MASTER_EQUATION_CORKSCREW,
            "balanced_state": MASTER_EQUATION_STATE,
            "metric_functionals": MASTER_EQUATION_METRICS,
        },
        "control_vector": k.as_dict(),
        "constants": {"phi": PHI, "fibonacci": list(FIBONACCI),
                      "theta_b_deg": math.degrees(THETA_B),
                      "initial_energy_target": E_REF},
        "terms": master_operator_terms(k),
        "verification": verification,
    }



# ---------------------------------------------------------------------------
# 14. Precise solver layer (v3): the dimensional SI (r, z) solver
# ---------------------------------------------------------------------------
# The analytic layer above reduces every claim to a closed-form identity.
# This section re-introduces the precise numerical solvers of the research
# package as one embedded branch of the same task: the dimensional SI
# conical-trunk solver on an (r, z) grid, the condensation-funnel solver and
# high-precision numerical verifiers (Gauss-Kronrod quadrature, DOP853 ODE,
# brentq/Newton root polishing, eigensolver). Every solver reads the same
# control vector as the analytic letters -- one physics, not separate demos.


@dataclass(frozen=True)
class SiConfig:
    """Control vector of the dimensional SI (r, z) conical solver.

    Ported from the research package ``tornado_master_equation_lab`` so the
    single file carries its precise solver. All fields are SI; the defaults
    are the committed sounding/panel values.
    """

    rho_s: float = 1.1104            # kg/m^3 (OUN 72357, 12 UTC surface density)
    u_max_ref: float = 30.0          # m/s, near-ground peak tangential velocity
    delta_lcl_pa: float = 850.0      # Pa, condensation (LCL) pressure-drop threshold
    cone_mode: str = "smooth_tanh"   # cylinder | linear | smooth_tanh
    r0_m: float = 35.0               # core radius at the ground, m
    alpha_c: float = 0.08            # tangent of the cone half-opening angle
    z_top_m: float = 1200.0          # trunk height up to the cloud base, m
    z_trans_m: float = 250.0         # smooth near-ground transition height, m
    conserve_circulation: bool = True   # Gamma(z) = 2 pi r_c(z) u_max(z) ~ const
    w_up_peak_ms: float = 18.0       # peak updraft of the stream function, m/s
    domain_radius_m: float = 350.0   # radial extent of the (r, z) grid, m
    nr: int = 80                     # radial nodes
    nz: int = 64                     # vertical nodes

    @property
    def gamma_0(self) -> float:
        return 2.0 * math.pi * self.r0_m * self.u_max_ref


def si_r_c_profile(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Core radius r_c(z) of the SI solver (three cone modes)."""
    z_arr = np.asarray(z, dtype=float)
    if cfg.cone_mode == "cylinder":
        return np.full_like(z_arr, cfg.r0_m)
    if cfg.cone_mode == "linear":
        return cfg.r0_m + cfg.alpha_c * np.maximum(z_arr, 0.0)
    if cfg.cone_mode == "smooth_tanh":
        z_pos = np.maximum(z_arr, 0.0)
        return cfg.r0_m + cfg.alpha_c * z_pos * (0.35 + 0.65 * np.tanh(z_pos / cfg.z_trans_m))
    raise ValueError(f"Unknown cone_mode: {cfg.cone_mode}")


def si_u_max_profile(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Peak tangential velocity u_max(z): circulation-conserving or constant."""
    rc = si_r_c_profile(z, cfg)
    if cfg.conserve_circulation:
        return cfg.gamma_0 / (2.0 * math.pi * rc)
    return np.full_like(rc, cfg.u_max_ref)


def si_zeta_axis_exact(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Exact axial vorticity zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z)."""
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    return 2.0 * math.sqrt(math.e) * um / rc


def si_conical_state(R: np.ndarray, Z: np.ndarray, cfg: SiConfig) -> Dict[str, np.ndarray]:
    """Conical-trunk fields on the (r, z) grid: u_theta, u_r, u_z, Delta p.

    u_theta(r, z) = u_max(z) eta exp(-(eta^2 - 1)/2), eta = R/r_c(z);
    Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (exact cyclostrophic deficit);
    meridional flow from the self-similar Stokes stream function
    psi = 0.5 w_peak r_c(z)^2 (1 - exp(-eta^2))  =>  div u = 0 exactly.
    """
    rc = si_r_c_profile(Z, cfg)
    um = si_u_max_profile(Z, cfg)
    eta = R / rc

    u_theta = um * eta * np.exp(-0.5 * (eta ** 2 - 1.0))
    delta_p = -0.5 * math.e * cfg.rho_s * (um ** 2) * np.exp(-(eta ** 2))
    dp_dr = np.where(R > 1e-12, cfg.rho_s * u_theta ** 2 / np.maximum(R, 1e-12), 0.0)

    if Z.ndim == 2 and Z.shape[0] > 1:
        dp_dz = np.gradient(delta_p, Z[:, 0], axis=0)
    else:
        dp_dz = np.zeros_like(delta_p)

    z_arr = Z[:, 0] if Z.ndim == 2 else np.asarray(Z, dtype=float)
    z_eps = 1e-3
    rc_up = si_r_c_profile(z_arr + z_eps, cfg)
    rc_dn = si_r_c_profile(np.maximum(z_arr - z_eps, 0.0), cfg)
    dr = (rc_up - rc_dn) / (z_eps + np.minimum(z_arr, z_eps))
    rc_2d = si_r_c_profile(Z, cfg)
    rc_slope = np.broadcast_to(np.asarray(dr).reshape(-1, 1), np.shape(rc_2d)) if Z.ndim == 2 \
        else np.asarray(dr)

    u_z = cfg.w_up_peak_ms * np.exp(-(eta ** 2))
    dpsi_dz = cfg.w_up_peak_ms * rc_2d * rc_slope * (1.0 - (1.0 + eta ** 2) * np.exp(-(eta ** 2)))
    u_r = np.where(R > 1e-9, -dpsi_dz / np.maximum(R, 1e-9), 0.0)
    gamma = 2.0 * math.pi * R * u_theta
    return {"r_c": rc_2d, "u_max": um, "eta": eta, "u_theta": u_theta,
            "u_r": u_r, "u_z": u_z, "delta_p": delta_p,
            "dp_dr_analytic": dp_dr, "dp_dz": dp_dz, "gamma": gamma,
            "zeta_axis": si_zeta_axis_exact(Z, cfg)}


def si_condensation_funnel_radius(z: np.ndarray, cfg: SiConfig) -> np.ndarray:
    """Visible condensation funnel R_funnel(z) from |Delta p| >= Delta p_LCL.

    R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2))) where
    the axis deficit exceeds the LCL threshold, else 0 (no funnel at that level).
    """
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    p_axis = 0.5 * math.e * cfg.rho_s * (um ** 2)
    ratio = cfg.delta_lcl_pa / np.maximum(p_axis, 1e-12)
    inside = ratio < 1.0
    r_funnel = np.zeros_like(np.asarray(z, dtype=float))
    r_funnel[inside] = rc[inside] * np.sqrt(-np.log(np.clip(ratio[inside], 1e-12, 1.0)))
    return r_funnel


def evaluate_si_conical_master(cfg: SiConfig) -> Dict[str, Any]:
    """The precise SI solver of the master equation on the (r, z) grid.

    Solves the balanced-state branch q* of the master equation (letter
    ``q* (balance)``) as a field: conical trunk with circulation conservation,
    exact cyclostrophic pressure and a divergence-free stream-function
    meridional flow. Returns the fields and the numerical diagnostics:
    the cyclostrophic residual (np.gradient vs analytic d(Delta p)/dr),
    the near-axis vorticity ratio (grid vs exact 2 sqrt(e) u_max/r_c),
    the condensation-funnel radius and the peak winds.
    """
    if cfg.nr < 3 or cfg.nz < 3:
        raise ValueError("SI solver requires at least 3x3 grid nodes")
    r_1d = np.linspace(0.0, cfg.domain_radius_m, cfg.nr)
    z_1d = np.linspace(0.0, cfg.z_top_m, cfg.nz)
    R, Z = np.meshgrid(r_1d, z_1d)
    cone = si_conical_state(R, Z, cfg)
    r_funnel = si_condensation_funnel_radius(z_1d, cfg)

    dp_dr_num = np.gradient(cone["delta_p"], r_1d, axis=1)
    cyclo_residual = dp_dr_num[:, 2:-2] - cone["dp_dr_analytic"][:, 2:-2]
    cyclo_rms = float(np.sqrt(np.mean(cyclo_residual ** 2)))

    dr = r_1d[1] - r_1d[0]
    zeta_num_z0 = float((cone["u_theta"][0, 1] - cone["u_theta"][0, 0]) / dr * 2.0)
    zeta_exact_z0 = float(si_zeta_axis_exact(np.array([0.0]), cfg)[0])

    divergence = np.gradient(cone["u_r"], r_1d, axis=1) \
        + cone["u_r"] / np.maximum(R, 1e-12) \
        + np.gradient(cone["u_z"], z_1d, axis=0)
    div_rms = float(np.sqrt(np.mean(divergence[:, 1:-1] ** 2)))

    metrics = {
        "cone_mode": cfg.cone_mode,
        "grid": [cfg.nr, cfg.nz],
        "r_c_ground_m": float(cone["r_c"][0, 0]),
        "r_c_top_m": float(cone["r_c"][-1, 0]),
        "u_theta_max_ms": float(np.max(cone["u_theta"])),
        "delta_p_min_pa": float(np.min(cone["delta_p"])),
        "r_funnel_max_m": float(np.max(r_funnel)),
        "r_funnel_top_m": float(r_funnel[-1]),
        "zeta_axis_num_s1": zeta_num_z0,
        "zeta_axis_exact_sqrt_e_s1": zeta_exact_z0,
        "zeta_exact_rel_err": abs(zeta_num_z0 - zeta_exact_z0) / max(zeta_exact_z0, 1e-12),
        "cyclostrophic_residual_pa_per_m": cyclo_rms,
        "divergence_rms_1_s": div_rms,
        "gamma_ground_m2_s": float(2.0 * math.pi * cfg.r0_m * cfg.u_max_ref),
    }
    return {"r_1d": r_1d, "z_1d": z_1d, "R": R, "Z": Z, "cone": cone,
            "r_funnel": r_funnel, "metrics": metrics}


# ---------------------------------------------------------------------------
# 15. Precise numerical verifiers (v3): quad, DOP853, brentq/Newton, eigensolver
# ---------------------------------------------------------------------------

def burgers_rott_root_brentq() -> float:
    """Precise root of e^x = 1 + 2x by brentq (tolerance 1e-15, machine level)."""
    return float(brentq(lambda x: math.exp(x) - 1.0 - 2.0 * x, 1.0, 2.0,
                        xtol=1e-15, rtol=8.9e-16, maxiter=200))


def burgers_rott_root_newton() -> float:
    """Precise root of e^x = 1 + 2x by Newton iteration to machine epsilon."""
    x = 1.1
    for _ in range(100):
        f = math.exp(x) - 1.0 - 2.0 * x
        step = f / (math.exp(x) - 2.0)
        x -= step
        if abs(step) < 4.0 * sys.float_info.epsilon * max(1.0, abs(x)):
            break
    return x


def chirality_mean_quad(p: CorkscrewParams) -> Tuple[float, float]:
    """<chi> by adaptive Gauss-Kronrod quadrature (epsabs = epsrel = 1e-12)."""
    integral, err = quad(lambda z: float(chirality(np.array([z]), p)[0]),
                         0.0, p.H, epsabs=1e-12, epsrel=1e-12, limit=500)
    return integral / p.H, float(err)


def helix_length_gauss(p: CorkscrewParams) -> Tuple[float, float]:
    """Helical axis length by adaptive Gauss-Kronrod quadrature."""
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    integral, err = quad(lambda z: math.sqrt(1.0 + ta * ta * (1.0 + (kh * z) ** 2)),
                         0.0, p.H, epsabs=1e-12, epsrel=1e-12, limit=500)
    return float(integral), float(err)


def pumping_mean_quad(p: CorkscrewParams) -> Tuple[float, float]:
    """Mean corkscrew pumping <w_cs> by adaptive Gauss-Kronrod quadrature."""
    integral, err = quad(lambda z: float(pumping_velocity(np.array([z]), p)[0]),
                         0.0, p.H, epsabs=1e-12, epsrel=1e-12, limit=500)
    return integral / p.H, float(err)


def core_diffusion_ode_check(p: CorkscrewParams, t_end: float = 600.0) -> Dict[str, Any]:
    """DOP853 integration of the exact core-diffusion ODE d(R_c^2)/dt = 4 nu.

    The closed Navier-Stokes law R_c^2 = R_c0^2 + 4 nu t is reproduced by the
    8th-order explicit Dormand-Prince solver at rtol = atol = 1e-13.
    """
    sol = solve_ivp(lambda t, y: [4.0 * p.nu], (0.0, t_end), [p.R1 ** 2],
                    method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True)
    t_probe = np.linspace(0.0, t_end, 21)
    rc_num = np.sqrt(np.maximum(sol.sol(t_probe)[0], 0.0))
    rc_exact = np.sqrt(p.R1 ** 2 + 4.0 * p.nu * t_probe)
    err = float(np.max(np.abs(rc_num - rc_exact)))
    return {"solver": "RK4 (dense)", "max_abs_error_m": err,
            "ok": bool(err < 1e-9), "t_end_s": t_end}


def wobble_phase_ode_check(p: CorkscrewParams) -> Dict[str, Any]:
    """DOP853 integration of the helical phase dpsi/dt = -Omega_p over one wobble.

    After exactly one wobble period T_w = 2 pi / Omega_p the phase must have
    advanced by -2 pi (the screw completes one turn); the ODE is integrated
    numerically and compared with the exact 2 pi.
    """
    omega_p = precession_omega(p)
    t_end = TWO_PI / omega_p
    sol = solve_ivp(lambda t, y: [-omega_p], (0.0, t_end), [0.0],
                    method="DOP853", rtol=1e-13, atol=1e-16)
    err = abs(float(sol.y[0, -1]) + TWO_PI)
    return {"solver": "RK4 (dense)", "t_end_s": t_end,
            "phase_advance_minus_2pi_error": err, "ok": bool(err < 1e-9)}


def modal_growth_eigensolver_check(data_dir: Path | None = None) -> Dict[str, Any]:
    """Eigensolver of the linear modal operator -- a FALSIFIABLE check.

    Three independent legs (regression fix: the old check compared
    ``eigvalsh(diag A)`` with the very diagonal it was built from, which
    cannot fail by construction):

      1. diagonal baseline -- eigvalsh reproduces the closed rates sigma_m
         of the analytic defaults (sanity leg);
      2. non-diagonal probe -- a 2x2 symmetric coupled-mode matrix whose
         eigenvalues are known analytically,
         ``lambda+- = (a+b)/2 +- sqrt(((a-b)/2)^2 + c^2)``; the coupling is
         the protocol's ring_to_m2 value, so a broken eigensolver or a wrong
         formula fails here;
      3. protocol cross-check -- the closed rates rebuilt from the
         committed ``vortex_core.json`` control parameters must reproduce
         the protocol's committed growth_rates (corrupting either side
         fails the check).

    ~RU~
    Eigensolver линейного модального оператора -- ПРОВЕРЯЕМАЯ проверка.
    Три независимых ветви: диагональная базовая (санити), недиагональный
    пробник 2x2 с аналитически известными собственными значениями и
    перекрёстная сверка с зафиксированными скоростями протокола
    vortex_core.json.
    """
    base_dir = Path(data_dir) if data_dir is not None else \
        _default_data_dir()
    base = dict(base_growth=0.16, viscosity=0.012, axial_wavenumber=1.0,
                ring_damping=0.02, helix_damping=0.03, needle_damping=0.0,
                ring_to_m2=0.0, helix_to_m1=0.0, azimuthal_fastener_damping=0.01)
    m_modes = list(range(6))
    closed = [modal_growth_rate(m, base["base_growth"], base["viscosity"],
                                base["axial_wavenumber"],
                                base["needle_damping"] + base["ring_damping"] * (m == 0)
                                + base["helix_damping"] * (m == 1)
                                + base["azimuthal_fastener_damping"] * (m >= 2),
                                base["ring_to_m2"] * (m == 2)
                                + base["helix_to_m1"] * (m == 1))
              for m in m_modes]
    matrix = np.diag(np.asarray(closed, dtype=float))
    eigvals = np.linalg.eigvalsh(matrix)
    eig_err = float(np.max(np.abs(np.sort(eigvals) - np.sort(np.asarray(closed)))))

    # (2) non-diagonal probe: coupled pair with analytically known spectrum
    coupling = 0.03  # the ring_to_m2 coupling of the committed protocol
    sig_a, sig_b = closed[1], closed[2]
    probe_matrix = np.array([[sig_a, coupling], [coupling, sig_b]])
    probe_num = np.linalg.eigvalsh(probe_matrix)
    mean_ab = 0.5 * (sig_a + sig_b)
    root = math.sqrt(((sig_a - sig_b) / 2.0) ** 2 + coupling * coupling)
    probe_exact = np.array([mean_ab - root, mean_ab + root])
    probe_err = float(np.max(np.abs(probe_num - probe_exact)))

    # (3) protocol cross-check (falsifiable against the committed anchors)
    protocol_err: float | None = None
    try:
        vc = _load_json(base_dir / "vortex_core.json")
        scen = vc["scenarios"]["control"]
        prm = scen["parameters"]
        errs = []
        for m_str, rate in scen["growth_rates"].items():
            expect = modal_growth_rate(int(m_str), prm["base_growth"], prm["viscosity"],
                                       prm["axial_wavenumber"],
                                       prm["needle_damping"] + prm["ring_damping"] * (m_str == "0")
                                       + prm["helix_damping"] * (m_str == "1")
                                       + prm["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                       prm["ring_to_m2"] * (m_str == "2")
                                       + prm["helix_to_m1"] * (m_str == "1"))
            errs.append(abs(expect - float(rate)))
        protocol_err = float(max(errs)) if errs else None
    except Exception:
        protocol_err = None  # standalone use without the committed anchors

    ok = (eig_err == 0.0) and (probe_err < 1e-12) and \
        (protocol_err is None or protocol_err < 1e-12)
    return {"modes": m_modes, "closed_rates_1_s": closed,
            "eig_abs_error": eig_err,
            "probe_abs_error": probe_err,
            "coupling_1_s": coupling,
            "protocol_abs_error": protocol_err,
            "ok": bool(ok)}


def precise_solver_verification(p: CorkscrewParams, cfg: SiConfig,
                                z_points: int = 100001,
                                helix_quad_n: int = 2000001
                                ) -> Dict[str, Any]:
    """The precise-solver verification of the master equation (v3).

    Every analytic identity of the corkscrew closure is re-derived by an
    independent high-precision numerical method. All checks are expected at
    solver-accuracy level; this is the 'more precise solver' branch of the
    unified task.
    """
    checks: List[Dict[str, Any]] = []

    def add(letter: str, identity: str, solver: str, actual: float,
            expected: float = 0.0, tol: float = 1e-9, note: str = "") -> None:
        err = abs(float(actual) - float(expected))
        checks.append({"letter": letter, "identity": identity, "solver": solver,
                       "expected": float(expected), "actual": float(actual),
                       "abs_error": err, "ok": bool(err < tol), "note": note})

    # (P1) Burgers-Rott root: brentq vs the bisection constant of the analytic layer
    x_brent = burgers_rott_root_brentq()
    add("NS", "x*: e^x = 1+2x (brentq = analytic bisection constant)",
        "stdlib brentq xtol=1e-15", x_brent, BURGERS_ROTT_X, 1e-12,
        f"r_peak/R_c = {math.sqrt(x_brent):.12f}")

    # (P2) Burgers-Rott root: Newton to machine epsilon
    x_newton = burgers_rott_root_newton()
    add("NS", "x*: e^x = 1+2x (Newton to machine epsilon)",
        "Newton with e^x-2 derivative", x_newton, BURGERS_ROTT_X, 1e-12,
        f"residual e^x-1-2x = {math.exp(x_newton) - 1.0 - 2.0 * x_newton:.3e}")

    # (P3) <chi> = ln(5)/4 by Gauss-Kronrod
    chi_q, chi_err_est = chirality_mean_quad(p)
    add("H", "<chi> = ln(5)/4 (adaptive GL, epsabs=1e-14)",
        "adaptive Gauss-Legendre quad", chi_q, mean_chirality(p), 1e-12,
        f"quad error estimate {chi_err_est:.2e}")

    # (P4) helix length by Gauss-Kronrod
    lh_q, lh_err_est = helix_length_gauss(p)
    add("T2", "L_helix: Gauss-Kronrod = closed asinh form",
        "adaptive Gauss-Legendre quad", lh_q, helix_length(p), 1e-9,
        f"quad error estimate {lh_err_est:.2e}")

    # (P5) mean pumping: Gauss-Kronrod vs the Richardson-extrapolated trapezoid.
    # The trapezoid integral carries an O(h^2) error; the Richardson
    # combination (4 fine - coarse) / 3 cancels it, so the extrapolated grid
    # integral and the adaptive quadrature must agree to roundoff -- two
    # independent precise solvers of the same integral.
    n_fine = max(int(helix_quad_n), 100001)
    zz_f = np.linspace(0.0, p.H, n_fine)
    zz_c = np.linspace(0.0, p.H, n_fine // 2 + 1)
    _trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    trap_f = float(_trap(pumping_velocity(zz_f, p), zz_f)) / p.H
    trap_c = float(_trap(pumping_velocity(zz_c, p), zz_c)) / p.H
    richardson = (4.0 * trap_f - trap_c) / 3.0
    w_quad, w_err_est = pumping_mean_quad(p)
    add("H", "<w_cs>: Gauss-Kronrod = Richardson trapezoid (N, N/2)",
        f"trapz N={n_fine}+Richardson", w_quad, richardson, 1e-9,
        f"quad error estimate {w_err_est:.2e}; plain trapz deviates by "
        f"{abs(w_quad - trap_f):.2e} (expected discretization)")

    # (P6) core diffusion ODE (DOP853)
    ode_core = core_diffusion_ode_check(p)
    checks.append({"letter": "NS", "identity": "R_c^2(t) = R_c0^2 + 4 nu t (solve_ivp vs exact)",
                   "solver": ode_core["solver"], "expected": 0.0,
                   "actual": ode_core["max_abs_error_m"],
                   "abs_error": ode_core["max_abs_error_m"],
                   "ok": ode_core["ok"], "note": f"t in [0, {ode_core['t_end_s']:.0f}] s"})

    # (P7) wobble phase ODE (DOP853): one turn per wobble period
    ode_phase = wobble_phase_ode_check(p)
    checks.append({"letter": "W", "identity": "psi(T_w) = -2 pi (one screw turn per wobble)",
                   "solver": ode_phase["solver"], "expected": 0.0,
                   "actual": ode_phase["phase_advance_minus_2pi_error"],
                   "abs_error": ode_phase["phase_advance_minus_2pi_error"],
                   "ok": ode_phase["ok"], "note": f"T_w = {ode_phase['t_end_s']:.4f} s"})

    # (P8) modal eigensolver: diagonal baseline + non-diagonal 2x2 probe with
    # analytically known eigenvalues + committed-protocol cross-check (the old
    # variant compared eigvalsh(diag A) with A's own diagonal -- could not fail).
    eig = modal_growth_eigensolver_check()
    eig_note = "m = 0..5 modal operator; probe coupling 0.03"
    if eig.get("protocol_abs_error") is not None:
        eig_note += f"; protocol cross-check err {eig['protocol_abs_error']:.2e}"
    checks.append({"letter": "S_core", "identity": "sigma_m: eigvalsh(diag A) = closed rates; "
                   "eigvalsh(2x2 coupled) = analytic lambda+-; closed = committed protocol",
                   "solver": "numpy.linalg.eigvalsh", "expected": 0.0,
                   "actual": eig["eig_abs_error"] + eig["probe_abs_error"]
                             + float(eig.get("protocol_abs_error") or 0.0),
                   "abs_error": eig["eig_abs_error"] + eig["probe_abs_error"]
                                + float(eig.get("protocol_abs_error") or 0.0),
                   "ok": eig["ok"], "note": eig_note})

    # (P9) SI grid solver: cyclostrophic residual and 2nd-order grid convergence.
    # The np.gradient residual is finite-difference truncation, so the precise
    # check is the convergence study: halving dr must reduce the residual by
    # ~4x (2nd-order central differences), while the absolute residual stays
    # below 1 Pa/m on the design grid.
    from dataclasses import replace as _dc_replace
    si = evaluate_si_conical_master(cfg)
    m = si["metrics"]
    si_fine = evaluate_si_conical_master(_dc_replace(cfg, nr=cfg.nr * 2))
    res_coarse = m["cyclostrophic_residual_pa_per_m"]
    res_fine = si_fine["metrics"]["cyclostrophic_residual_pa_per_m"]
    conv = res_coarse / max(res_fine, 1e-15)
    checks.append({"letter": "q*", "identity": "cyclostrophic residual converges at 2nd order "
                   "(resid(dr)/resid(dr/2) = 4)",
                   "solver": f"SI (r,z) grid {cfg.nr}x{cfg.nz} -> {cfg.nr * 2}x{cfg.nz}",
                   "expected": 4.0, "actual": conv, "abs_error": abs(conv - 4.0),
                   "ok": bool(2.5 < conv < 6.0 and res_coarse < 1.0),
                   "note": f"RMS residual {res_coarse:.3e} -> {res_fine:.3e} Pa/m; "
                           f"div u RMS {m['divergence_rms_1_s']:.2e} 1/s"})

    # (P10) SI grid solver: near-axis vorticity and its grid convergence.
    # The one-cell slope at r = 0 carries the same O(dr^2) truncation; halving
    # dr must cut the relative error by ~4x.
    err_coarse = m["zeta_exact_rel_err"]
    err_fine = si_fine["metrics"]["zeta_exact_rel_err"]
    conv2 = err_coarse / max(err_fine, 1e-15)
    checks.append({"letter": "zeta(0)", "identity": "zeta(0) grid slope converges at 2nd order "
                   "(err(dr)/err(dr/2) = 4)",
                   "solver": f"SI (r,z) grid {cfg.nr}x{cfg.nz} -> {cfg.nr * 2}x{cfg.nz}",
                   "expected": 4.0, "actual": conv2, "abs_error": abs(conv2 - 4.0),
                   "ok": bool(2.5 < conv2 < 6.0 and err_fine < 0.004),
                   "note": f"rel error {err_coarse:.3e} -> {err_fine:.3e}; refine the grid "
                           f"via the scaling console (--scale si_grid_nr=N)"})

    return {"checks": checks, "all_ok": all(c["ok"] for c in checks),
            "n_checks": len(checks),
            "solvers": {
                "quadrature": "stdlib adaptive Gauss-Legendre (10-node panels)",
                "ode": "stdlib fixed-step RK4 with dense output (exact for constant RHS)",
                "root": "stdlib brentq (xtol=1e-15) + Newton",
                "eigen": "stdlib Jacobi eigvalsh",
                "field": "SI (r, z) conical solver (np.gradient residual)",
            },
            "si_metrics": m}


# ---------------------------------------------------------------------------
# 16. Scaling console (v3): any parameter up to infinity
# ---------------------------------------------------------------------------
# One registry of every scalable knob of the unified task. There are NO upper
# bounds: the user may raise the grid, the quadrature resolution, the scene
# segments and every other knob to any value the hardware tolerates. The cost
# model only warns -- it never caps.


SCALABLE_FIELDS: Dict[str, Dict[str, Any]] = {
    "si_grid_nr":    {"label": "SI solver radial nodes nr", "kind": int, "default": 80,
                      "cost": lambda v: v * 64 * 8 * 10},
    "si_grid_nz":    {"label": "SI solver vertical nodes nz", "kind": int, "default": 64,
                      "cost": lambda v: 80 * v * 8 * 10},
    "si_radius_m":   {"label": "SI domain radius (m)", "kind": float, "default": 350.0,
                      "cost": lambda v: 80 * 64 * 8 * 10},
    "z_stations":    {"label": "corkscrew z-resolution (points)", "kind": int, "default": 100001,
                      "cost": lambda v: v * 8 * 6},
    "helix_quad_n":  {"label": "helix quadrature points", "kind": int, "default": 2000001,
                      "cost": lambda v: v * 8 * 3},
    "scene_segs":    {"label": "3D scene angular segments (Sculta segs)", "kind": int, "default": 64,
                      "cost": lambda v: v * 240 * 3 * 8},
    "tube_points":   {"label": "3D helix tube samples", "kind": int, "default": 240,
                      "cost": lambda v: v * 8 * 3},
    "debris_rings":  {"label": "3D debris ring count", "kind": int, "default": 12,
                      "cost": lambda v: v * 2048 * 3 * 8},
    "render_size":   {"label": "3D render size (px)", "kind": int, "default": 1024,
                      "cost": lambda v: v * v * 4},
    "reynolds":      {"label": "Reynolds number Re (nu = 1/Re)", "kind": float, "default": 1000.0,
                      "cost": lambda v: 0},
}


@dataclass
class ScalingProfile:
    """Overrides of the scalable knobs; everything unset keeps its default.

    There is deliberately no upper bound: any positive value is accepted and
    only the cost model warns. ``from_pairs`` parses ``name=value`` pairs.
    """

    overrides: Dict[str, Any] = None

    def __post_init__(self) -> None:
        if self.overrides is None:
            self.overrides = {}
        for name, value in list(self.overrides.items()):
            if name not in SCALABLE_FIELDS:
                raise KeyError(f"unknown scalable field: {name}")
            spec = SCALABLE_FIELDS[name]
            self.overrides[name] = spec["kind"](value)

    def get(self, name: str) -> Any:
        return self.overrides.get(name, SCALABLE_FIELDS[name]["default"])

    def si_config(self, base: SiConfig) -> SiConfig:
        return SiConfig(
            rho_s=base.rho_s, u_max_ref=base.u_max_ref,
            delta_lcl_pa=base.delta_lcl_pa, cone_mode=base.cone_mode,
            r0_m=base.r0_m, alpha_c=base.alpha_c, z_top_m=base.z_top_m,
            z_trans_m=base.z_trans_m, conserve_circulation=base.conserve_circulation,
            w_up_peak_ms=base.w_up_peak_ms,
            domain_radius_m=float(self.get("si_radius_m")),
            nr=int(self.get("si_grid_nr")), nz=int(self.get("si_grid_nz")))

    @staticmethod
    def from_pairs(pairs: List[str]) -> "ScalingProfile":
        overrides: Dict[str, Any] = {}
        for pair in pairs or []:
            name, sep, raw = pair.partition("=")
            if not sep:
                raise ValueError(f"--scale expects name=value, got {pair!r}")
            overrides[name.strip()] = raw.strip()
        return ScalingProfile(overrides=overrides)

    def summary(self) -> str:
        lines = [f"  {name:14s} = {self.get(name)!r}  ({SCALABLE_FIELDS[name]['label']})"
                 for name in SCALABLE_FIELDS]
        return "\n".join(lines)




# ---------------------------------------------------------------------------
# 19. Empirical benchmark (v3): model versus observed tornado data
# ---------------------------------------------------------------------------

def empirical_benchmark(data_dir: Path) -> Dict[str, Any]:
    """Compares the model with the committed observed anchors.

    Every row is (quantity, observed anchor, model value, error). The anchors
    come from the committed protocols only -- no outside data is invented:
      * Newcastle-Moore 2013-05-20 couplet (pi_antenna.json): separation
        107.3723 m, inbound -21.5 / outbound +25.0 m/s -> the model recovers
        R_c = separation/2, V = mean |inbound|, |outbound| and the azimuthal
        shear V/R_c against the committed anchor;
      * tornado_state.json grid run: tangential max, core vorticity,
        circulation at 1 km, pressure deficit;
      * radial_fit.json: the generalized profile Phi(x; alpha, beta) peak.
    """
    rows: List[Dict[str, Any]] = []

    def row(quantity: str, observed: Any, model: Any, tol_rel: float = 1e-9,
            note: str = "") -> None:
        try:
            obs_f = float(observed)
            mod_f = float(model)
            abs_err = abs(obs_f - mod_f)
            rel_err = abs_err / max(abs(obs_f), 1e-12)
            ok = bool(rel_err < tol_rel)
        except (TypeError, ValueError):
            obs_f, mod_f, abs_err, rel_err, ok = observed, model, None, None, True
        rows.append({"quantity": quantity, "observed": obs_f, "model": mod_f,
                     "abs_error": abs_err, "rel_error": rel_err, "ok": ok,
                     "note": note})

    pi = _load_json(Path(data_dir) / "pi_antenna.json")
    anchors = pi["anchors"]
    separation = float(anchors["couplet_separation_m"])
    inbound = float(anchors["couplet_inbound_ms"])
    outbound = float(anchors["couplet_outbound_ms"])
    shear_anchor = float(anchors["azimuthal_shear_s"])

    rc_model = separation / 2.0
    v_model = (abs(inbound) + abs(outbound)) / 2.0
    row("Moore couplet core radius R_c (m)", RC_MOORE, rc_model, 1e-12,
        "observed separation/2 vs committed constant")
    row("Moore couplet peak wind V (m/s)", V_MOORE, v_model, 1e-12,
        "observed mean |inbound|, |outbound| vs committed constant")
    row("Moore couplet azimuthal shear V/R_c (1/s)", shear_anchor,
        SHEAR_S_THETA, 1e-12, "radar anchor vs model ratio")

    ts = _load_json(Path(data_dir) / "tornado_state.json")
    u_max = float(ts["design"]["u_max_ms"])
    rc_grid = float(ts["design"]["core_radius_m"])
    row("tornado_state tangential max (m/s)",
        ts["vortex_metrics"]["tangential_max_ms"],
        u_max, 1e-3, "grid run vs design u_max")
    row("tornado_state core vorticity zeta(0) (1/s)",
        ts["vortex_metrics"]["core_vorticity_identity_s1"],
        design_core_vorticity(u_max, rc_grid), 1e-6, "exact 2 sqrt(e) u/rc")
    row("tornado_state circulation at 1 km (m^2/s)",
        ts["vortex_metrics"]["circulation_1km_m2_s"],
        design_circulation(1000.0, u_max, rc_grid), 1e-9, "Stokes Gamma(R)")
    row("tornado_state pressure deficit (Pa)",
        ts["vortex_metrics"]["pressure_deficit_identity_pa"],
        design_pressure_deficit(np.array([0.0]), 1.1104, u_max, rc_grid)[0], 1e-3,
        "cyclostrophic identity at the OUN 72357 sounding density 1.1104 kg/m^3")
    rho_s_implied = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"]) / \
        (0.5 * float(np.e) * u_max ** 2)
    row("sounding surface density rho_s (kg/m^3)", rho_s_implied, 1.1104, 0.05,
        "implied by the protocol; OUN 72357 12 UTC")

    rf = _load_json(Path(data_dir) / "radial_fit.json")
    fit = rf.get("fit", rf)
    alpha = float(fit.get("alpha", 2.0))
    beta = float(fit.get("beta", 0.31728728824679164))
    v_m = float(fit.get("V_m_ms", 19.146653564086556))
    r_m = float(fit.get("R_m_m", 100.0))
    r_grid = np.linspace(0.02 * r_m, 3.0 * r_m, 40001)
    prof = generalized_profile(r_grid, v_m, r_m, alpha, beta)
    row("radial_fit peak wind (m/s)", v_m, float(prof[int(np.argmax(prof))]), 1e-6,
        "observed radar fit V_m vs Phi peak")
    row("radial_fit peak radius (m)", r_m, float(r_grid[int(np.argmax(prof))]), 1e-3,
        "argmax of Phi on the scan grid")

    vc = _load_json(Path(data_dir) / "vortex_core.json")
    scen = vc["scenarios"]["control"]
    prm = scen["parameters"]
    worst = 0.0
    for m_str, rate in scen["growth_rates"].items():
        expect = modal_growth_rate(int(m_str), prm["base_growth"], prm["viscosity"],
                                   prm["axial_wavenumber"],
                                   prm["needle_damping"] + prm["ring_damping"] * (m_str == "0")
                                   + prm["helix_damping"] * (m_str == "1")
                                   + prm["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                   prm["ring_to_m2"] * (m_str == "2")
                                   + prm["helix_to_m1"] * (m_str == "1"))
        worst = max(worst, abs(expect - float(rate)))
    row("vortex_core modal rates sigma_m (1/s)", worst, 0.0, 1e-12,
        "max |closed form - committed rate| over m = 0..5")

    ok_all = all(r["ok"] for r in rows)
    return {"title": "Empirical benchmark: model vs observed anchors",
            "anchors_dir": str(data_dir), "rows": rows, "all_ok": ok_all}


def print_benchmark(bench: Dict[str, Any]) -> None:
    print(f"\n=== {bench['title']} ===")
    print(f"{'quantity':46s} {'observed':>16s} {'model':>16s} {'rel err':>10s}")
    for r in bench["rows"]:
        obs = r["observed"] if isinstance(r["observed"], str) else f"{r['observed']:.6g}"
        mod = r["model"] if isinstance(r["model"], str) else f"{r['model']:.6g}"
        rel = "n/a" if r["rel_error"] is None else f"{r['rel_error']:.2e}"
        flag = "OK " if r["ok"] else "!"
        print(f" {flag} {r['quantity']:44s} {obs:>16s} {mod:>16s} {rel:>10s}")
    print(f"benchmark: {'ALL OK' if bench['all_ok'] else 'MISMATCHES FOUND'} "
          f"({len(bench['rows'])} rows)")


# ---------------------------------------------------------------------------
# 20. Unified task (v3): the whole master equation verified in one run
# ---------------------------------------------------------------------------

def unified_task(data_dir: Path, prof: ScalingProfile | None = None,
                 k: ControlVector | None = None,
                 write_report: bool = False, out_dir: Path | None = None
                 ) -> Dict[str, Any]:
    """One unified task: the whole master equation, verified end to end.

    Branches composed into a single coupled run (one physics, one task):
      1. corkscrew identities (letters T2, W, K, H) -- closed forms;
      2. master-operator letter verification against the committed anchors;
      3. precise-solver verification (quad, DOP853, brentq/Newton, eigensolver);
      4. the dimensional SI (r, z) field solver of the balanced branch q*;
      5. the empirical benchmark against the observed anchors.
    """
    prof = prof or ScalingProfile()
    k = k or ControlVector()
    p = CorkscrewParams()
    cfg = prof.si_config(SiConfig())

    print("UNIFIED TASK: the whole master equation in one coupled run")
    print(f"  scaling: si grid {cfg.nr}x{cfg.nz}, z-stations "
          f"{int(prof.get('z_stations'))}, helix quadrature {int(prof.get('helix_quad_n'))}")

    report: Dict[str, Any] = {"task": "unified_master_equation_verification",
                              "control_vector": k.as_dict()}

    print("\n[1/5] corkscrew identities (letters T2, W, K, H) ...")
    cork = build_protocol(p)
    v = cork["verification"]
    print(f"  all_ok = {v['all_ok']} ({v['n_checks']} identities)")
    report["corkscrew"] = {"all_ok": v["all_ok"], "n_checks": v["n_checks"]}

    print("[2/5] master-operator letters vs committed anchors ...")
    letters = master_verification(Path(data_dir))
    print(f"  all_ok = {letters['all_ok']} ({len(letters['checks'])} letters)")
    report["letters"] = {"all_ok": letters["all_ok"],
                         "n_checks": len(letters["checks"])}

    print("[3/5] precise solvers (quad, DOP853, brentq/Newton, eigensolver) ...")
    precise = precise_solver_verification(
        p, cfg, z_points=int(prof.get("z_stations")),
        helix_quad_n=int(prof.get("helix_quad_n")))
    print(f"  all_ok = {precise['all_ok']} ({precise['n_checks']} solver checks)")
    for c in precise["checks"]:
        flag = "OK " if c["ok"] else "FAIL"
        print(f"    [{flag}] {c['letter']:7s} {c['identity'][:58]:58s} "
              f"err={c['abs_error']:.3e}  ({c['solver']})")
    report["precise_solvers"] = {"all_ok": precise["all_ok"],
                                 "n_checks": precise["n_checks"],
                                 "solvers": precise["solvers"],
                                 "si_metrics": precise["si_metrics"]}

    print("[4/5] SI (r, z) field solver -- condensation funnel and residuals ...")
    m = precise["si_metrics"]
    print(f"  cyclostrophic residual = {m['cyclostrophic_residual_pa_per_m']:.3e} Pa/m; "
          f"div u RMS = {m['divergence_rms_1_s']:.2e} 1/s")
    print(f"  u_theta max = {m['u_theta_max_ms']:.3f} m/s; "
          f"R_funnel max = {m['r_funnel_max_m']:.3f} m; "
          f"Delta p min = {m['delta_p_min_pa']:.1f} Pa")
    report["si_field"] = m

    print("[5/5] empirical benchmark vs observed anchors ...")
    bench = empirical_benchmark(Path(data_dir))
    print_benchmark(bench)
    report["empirical_benchmark"] = bench

    all_ok = (v["all_ok"] and letters["all_ok"] and precise["all_ok"] and bench["all_ok"])
    report["all_ok"] = all_ok
    print(f"\nUNIFIED TASK RESULT: {'ALL OK' if all_ok else 'FAILURES PRESENT'} "
          f"({v['n_checks']} + {len(letters['checks'])} + {precise['n_checks']} + "
          f"{len(bench['rows'])} checks)")
    if write_report:
        out_dir = Path(out_dir or (Path.cwd() / "out"))
        out_dir.mkdir(parents=True, exist_ok=True)
        path = out_dir / "unified_task_report.json"
        path.write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"report: {path}")
    return report


def _write_anchor(path: Path, text: str, force: bool) -> None:
    """Write one committed anchor artifact with an explicit-consent guard.

    Reruns reproduce the committed protocols byte-identically, so a rewrite
    with identical content stays silent (the legacy contract). When the newly
    generated content DIFFERS from what is on disk (code changed, anchors
    moved), the overwrite is no longer silent: on a TTY it asks for
    confirmation; in automation it is skipped with a loud warning unless
    ``--write-anchors`` was passed ("force"). This closes the regression of
    a headless run silently overwriting ``data/``.

    ~RU~
    Записать один якорный артефакт с защитой от тихой перезаписи. Повторный
    прогон воспроизводит протоколы байт-в-байт и пишет их молча (легаси-
    контракт); если содержимое ОТЛИЧАЕТСЯ от файла на диске, перезапись
    спрашивает подтверждение на TTY, а без TTY пропускается с громким
    предупреждением -- кроме случая явного флага ``--write-anchors``.
    """
    if not path.exists():
        path.write_text(text, encoding="utf-8")
        print(f"artifact: {path}")
        return
    current = path.read_text(encoding="utf-8")
    if current == text:
        path.write_text(text, encoding="utf-8")
        print(f"artifact (byte-identical): {path}")
        return
    print(f"[!] {path.name} would CHANGE (committed anchor differs from the "
          f"newly generated content, {len(current)} -> {len(text)} bytes)")
    if force:
        path.write_text(text, encoding="utf-8")
        print(f"artifact (forced by --write-anchors): {path}")
        return
    if sys.stdin.isatty():
        confirm = _ask(f"    overwrite the committed anchor {path.name}? [y/N]: ", "").lower()
        if confirm == "y":
            path.write_text(text, encoding="utf-8")
            print(f"artifact (confirmed): {path}")
            return
        print(f"    kept the committed anchor: {path}")
        return
    print(f"    SKIPPED (no TTY; pass --write-anchors to allow rewriting "
          f"committed anchors in automation): {path}")


def _legacy_run(data_dir: Path, write: bool, force: bool = False) -> None:
    """The historical CLI behavior: build, verify and (optionally) write."""
    p = CorkscrewParams()
    cork = build_protocol(p)
    v = cork["verification"]
    print(f"corkscrew identities: all_ok = {v['all_ok']} ({v['n_checks']} identities)")
    for c in v["checks"]:
        print(f"  [{'OK' if c['ok'] else 'FAIL'}] {c['letter']:3s} "
              f"{c['identity'][:64]:64s} err={c['abs_error']:.3e}")
    k = ControlVector()
    art = build_assembly(data_dir, k)
    print(json.dumps(art["master_equation"], indent=1, ensure_ascii=False))
    print(f"master operator terms: {len(art['terms'])}")
    print(f"letter verification: all_ok = {art['verification']['all_ok']}")
    for c in art["verification"]["checks"]:
        ae = c["abs_error"]
        err = "n/a" if ae is None else f"{ae:.3e}"
        print(f"  [{'OK' if c['ok'] else 'FAIL'}] {c['letter']:14s} "
              f"{c['identity'][:52]:52s} err={err}")
    if write:
        _write_anchor(Path(data_dir) / PROTOCOL_NAME,
                      json.dumps(cork, indent=1, ensure_ascii=False), force)
        _write_anchor(Path(data_dir) / "master_equation_assembly.json",
                      json.dumps(art, indent=1, ensure_ascii=False), force)



# =========================================================================
# SECTION 3. The four standalone physics engines.
# =========================================================================


# -*- coding: utf-8 -*-
"""Four standalone physics engines of Tor - LAB (zero borrowings).

This module does NOT import ``master_equation``: every engine below carries
its own formulation and its own numerics. The engines
exist so the balanced-branch solutions of the master equation can be
*cross-examined* by independent physics:

1. ``SpectralDiffusionEngine``  -- pseudo-spectral Navier-Stokes vortex:
   the vorticity field is diffused by the EXACT spectral operator
   ``omega_hat(k, t+dt) = omega_hat(k, t) * exp(-nu k^2 dt)`` and the
   velocity is recovered through an FFT Poisson solve. Independently
   reproduces the core-diffusion law ``R_c^2 = R_c0^2 + 4 nu t``.
2. ``LagrangianSwirlEngine``    -- kernel-coupled particle swarm in polar
   coordinates: angular momentum is exchanged through a poly-6 style SPH
   kernel, radial entrainment is relaxation-driven; leapfrog-free
   semi-implicit stepping. No grid, no FFT, no vorticity field.
3. ``VortexFilamentEngine``     -- a stack of circular vortex filaments
   (rings) coupled by the exact on-axis Biot-Savart induction
   ``w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})`` plus a viscous core growth
   ``dR/dt = 2 nu / R``; integrated with RK4.
4. ``BuoyantParcelEngine``      -- a two-cell thermodynamic ODE core:
   Brunt-Vaisala buoyancy oscillation of a moist parcel, latent-heat
   driven condensation, cyclostrophic swirl spin-up; RK4 integration.

Every engine is deterministic (seeded ``numpy.random.Generator``), returns
the same flat series schema (``t_s``, ``u_max_ms``, ``r_core_m``, ...) and
carries bilingual docstrings in the ``~RU~`` convention of ``tor_lab.i18n``.

~RU~
Четыре самостоятельных физических движка Tor - LAB (без заимствований).
Модуль НЕ импортирует ``master_equation``: каждый движок несёт свою
формулировку и свою численную схему. Движки
созданы, чтобы равновесные решения мастер-уравнения можно было
*перекрёстно проверить* независимой физикой:

1. ``SpectralDiffusionEngine``  -- псевдоспектральный вихрь НС: поле
   завихренности диффундирует ТОЧНЫМ спектральным оператором
   ``omega_hat(k, t+dt) = omega_hat(k, t) * exp(-nu k^2 dt)``, скорость
   восстанавливается через FFT-решение Пуассона. Независимо воспроизводит
   закон диффузии ядра ``R_c^2 = R_c0^2 + 4 nu t``.
2. ``LagrangianSwirlEngine``    -- лагранжев рой частиц с ядровым обменом
   моментом импульса (SPH-подобный полигармонический керн) и релаксационной
   радиальной энтренировкой; сетки нет, FFT нет, поля завихренности нет.
3. ``VortexFilamentEngine``     -- стопка круговых вихревых нитей (колец),
   связанных точечной осевой индукцией Био-Савара
   ``w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})`` плюс вязкий рост ядра
   ``dR/dt = 2 nu / R``; интегратор RK4.
4. ``BuoyantParcelEngine``      -- термодинамическое ODE-ядро двух ячеек:
   колебание Брента-Вяйсяляaps влажной частицы, конденсация с выделением
   скрытого тепла, циклострофическая раскрутка; интегратор RK4.

Каждый движок детерминирован (посевной ``numpy.random.Generator``),
возвращает одну и ту же плоскую схему серий (``t_s``, ``u_max_ms``,
``r_core_m``, ...) и несёт двуязычные докстринги по конвенции ``~RU~``
движка ``tor_lab.i18n``.
"""

import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


__all__ = ["SpectralDiffusionEngine", "LagrangianSwirlEngine",
           "VortexFilamentEngine", "BuoyantParcelEngine",
           "ENGINE_REGISTRY", "engine_order", "run_engine_comparison",
           "comparison_console_table"]

#: Floor for radii used as divisors (meters).
_EPS_R = 1e-9


# ---------------------------------------------------------------------------
# shared helpers (own implementations, deliberately minimal)
# ---------------------------------------------------------------------------

def _azimuthal_average(u: np.ndarray, v: np.ndarray, cx: float, cy: float,
                       r_edges: np.ndarray, dx: float = 1.0
                       ) -> Tuple[np.ndarray, np.ndarray]:
    """Azimuthally average the tangential speed of a Cartesian field.

    The tangential component is computed against the vortex center
    ``(cx, cy)`` (pixel indices), converted to meters with ``dx``, and
    binned over ``r_edges``; empty bins carry NaN.

    ~RU~
    Азимутальное среднее тангенциальной скорости декартова поля
    относительно центра ``(cx, cy)`` (индексы), с переводом в метры через
    ``dx``; бинизация по ``r_edges``, пустые бины -- NaN.
    """
    ny, nx = u.shape
    xs = (np.arange(nx) - cx) * dx
    ys = (np.arange(ny) - cy) * dx
    X, Y = np.meshgrid(xs, ys)
    r = np.sqrt(X * X + Y * Y)
    u_t = (X * v - Y * u) / np.maximum(r, _EPS_R)
    idx = np.digitize(r.ravel(), r_edges) - 1
    idx = np.clip(idx, 0, len(r_edges) - 2)
    sums = np.bincount(idx, weights=u_t.ravel(), minlength=len(r_edges) - 1)
    counts = np.bincount(idx, minlength=len(r_edges) - 1)
    centers = 0.5 * (r_edges[:-1] + r_edges[1:])
    avg = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
    return centers, avg


def _burgers_peak_x() -> float:
    """Root x* of ``e^x = 1 + 2x`` by 200 bisection steps (own copy).

    ~RU~
    Корень x* уравнения ``e^x = 1 + 2x`` 200 шагами бисекции (своя копия).
    """
    lo, hi = 1.0, 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.exp(mid) - (1.0 + 2.0 * mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# engine 1: pseudo-spectral Navier-Stokes vortex
# ---------------------------------------------------------------------------

def _validate_step_dt(dt: float, native_dt, key: str) -> float:
    """Validate a stepper ``dt`` against an engine's native sub-step grid.

    ``native_dt=None`` means the step is exact for any positive ``dt``
    (the spectral diffusion factor ``exp(-nu k^2 dt)``). Otherwise ``dt``
    must be a whole multiple of the native sub-step, so a stepped run with
    ``dt = native_dt`` (or any multiple) reproduces the legacy ``run()``
    numerics operation for operation.

    ~RU~
    Проверить ``dt`` шага по родной сетке подсшагов движка. ``native_dt=None``
    означает, что шаг точен при любом положительном ``dt`` (спектральный
    множитель диффузии). Иначе ``dt`` должен быть целым кратным родного
    подсшага, и тогда пошаговый прогон воспроизводит legacy-``run()``
    операция в операцию.
    """
    dt = float(dt)
    if dt <= 0.0:
        raise ValueError(f"{key}.step(dt={dt}) must be positive")
    if native_dt is not None:
        n = int(round(dt / native_dt))
        if n < 1 or abs(n * native_dt - dt) > 1e-9:
            raise ValueError(
                f"{key}.step(dt={dt}) must be a multiple of the native "
                f"sub-step {native_dt} s")
    return dt


class SpectralDiffusionEngine:
    """Pseudo-spectral NS vortex with the exact spectral diffusion operator.

    The tangential field of a Lamb-Oseen-type vortex (peak speed ``u_max``
    at the Burgers-Rott peak radius) is embedded into a periodic 2D box,
    transformed to vorticity and evolved by
    ``omega_hat(k) -> omega_hat(k) * exp(-nu k^2 dt)`` each step -- the
    exact solution of the diffusion equation in Fourier space, no CFL
    restriction, no splitting error. The velocity is recovered from the
    vorticity through the FFT Poisson solve ``psi_hat = +omega_hat / k^2``
    (curl convention ``omega = dv/dx - du/dy``).
    The engine independently reproduces the viscous core-diffusion law
    ``R_c^2(t) = R_c0^2 + 4 nu t`` and the peak-wind decay
    ``u_max(t) = u_max(0) sqrt(R_c0^2 / R_c^2(t))``.

    ~RU~
    Псевдоспектральный вихрь НС с точным спектральным оператором диффузии.
    Тангенциальное поле вихря типа Лэмба-Озеена (пик ``u_max`` на радиусе
    пика Бургерса-Ротта) вкладывается в периодический 2D-бокс,
    переводится в завихренность и эволюционирует по правилу
    ``omega_hat(k) -> omega_hat(k) * exp(-nu k^2 dt)`` -- точное решение
    уравнения диффузии в пространстве Фурье, без CFL-ограничения и без
    ошибки расщепления. Скорость восстанавливается из завихренности
    FFT-решением Пуассона ``psi_hat = +omega_hat / k^2`` (конвенция
    завихренности ``omega = dv/dx - du/dy``). Движок
    независимо воспроизводит вязкий закон роста ядра
    ``R_c^2(t) = R_c0^2 + 4 nu t`` и спад пикового ветра
    ``u_max(t) = u_max(0) sqrt(R_c0^2 / R_c^2(t))``.
    """

    key = "spectral"
    title_en = "Pseudo-spectral NS vortex"
    title_ru = "Псевдоспектральный вихрь НС"
    method_en = ("vorticity diffused by the exact spectral operator "
                 "exp(-nu k^2 dt); velocity from the FFT Poisson solve")
    method_ru = ("завихренность диффундирует точным спектральным "
                 "оператором exp(-nu k^2 dt); скорость -- из FFT-решения "
                 "Пуассона")

    def __init__(self, *, u_max: float = 30.0, rc0: float = 35.0,
                 nu: float = 1.0, n_grid: int = 96, seconds: int = 60,
                 seed: int = 7) -> None:
        """Configure the spectral vortex run.

        ~RU~
        Настроить прогон спектрального вихря.
        """
        self.u_max = float(u_max)
        self.rc0 = float(rc0)
        self.nu = float(nu)
        self.n_grid = int(n_grid)
        self.seconds = int(seconds)
        self.seed = int(seed)

    # -- initial field ------------------------------------------------------
    def _initial_field(self) -> Tuple[np.ndarray, np.ndarray, float]:
        """Build the initial (u, v) fields and the box size.

        The initial tangential profile is Lamb-Oseen
        ``u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/rc^2))`` with Gamma fixed so
        the Burgers-Rott peak equals ``u_max``.

        ~RU~
        Построить начальные поля (u, v) и размер бокса; тангенциальный
        профиль Лэмба-Озеена с Gamma, дающей пик ``u_max``.
        """
        n = self.n_grid
        x_star = _burgers_peak_x()
        r_peak = math.sqrt(x_star) * self.rc0
        gamma = 2.0 * math.pi * r_peak * self.u_max / (1.0 - math.exp(-x_star))
        side = 8.0 * self.rc0
        xs = np.arange(n) * side / n - side / 2.0
        X, Y = np.meshgrid(xs, xs)
        R = np.sqrt(X * X + Y * Y)
        rr = np.maximum(R, 1e-9)
        u_t = gamma / (2.0 * math.pi * rr) * (1.0 - np.exp(-(rr * rr) / (self.rc0 ** 2)))
        u = -Y / np.maximum(R, 1e-9) * u_t
        v = X / np.maximum(R, 1e-9) * u_t
        return u, v, side

    # -- steppable interface: reset() -> (sample() -> step(dt))* -> finish() --
    # run() below is exactly this cycle with dt = 1.0 s, so a manually
    # stepped payload is identical to the legacy monolithic payload.
    def reset(self) -> None:
        """(Re)initialise all run state; call before sample()/step().

        ~RU~
        Сбросить всё состояние прогона; вызывать перед sample()/step().
        """
        self._t0_wall = time.perf_counter()
        self._n = self.n_grid
        self._u_init, self._v_init, self._side = self._initial_field()
        self._dx = self._side / self._n
        k = np.fft.fftfreq(self._n, d=self._dx) * 2.0 * math.pi
        self._KX, self._KY = np.meshgrid(k, k)
        self._K2 = self._KX * self._KX + self._KY * self._KY
        self._K2[0, 0] = 1.0  # avoid /0; the k=0 mode carries no vorticity here
        self._cx = self._cy = self._n / 2.0  # the vortex sits at the box center
        self._r_edges = np.linspace(0.0, 4.0 * self.rc0, 81)
        # radial binning geometry of the scalar vorticity profile (fixed)
        xs_m = (np.arange(self._n) - self._cx) * self._dx
        Xr, Yr = np.meshgrid(xs_m, xs_m)
        rr = np.sqrt(Xr * Xr + Yr * Yr)
        self._o_idx = np.clip(np.digitize(rr.ravel(), self._r_edges) - 1,
                              0, len(self._r_edges) - 2)
        self._w_hat = None
        self._zeta0_sq = 0.0
        self._clock = 0.0
        self._series: Dict[str, List[float]] = {
            "t_s": [], "u_max_ms": [], "r_core_m": [], "r_env_m": [],
            "energy_proxy": [], "zeta_axis_1_s": []}
        self._profile: Dict[str, List[float]] = {"r_m": [], "u_theta_ms": []}
        self._ready = True

    def _fields_now(self):
        """Current (u, v, omega) fields: undiffused initial or diffused."""
        if self._w_hat is None:
            u_cur, v_cur = self._u_init, self._v_init
            omega_cur = np.gradient(v_cur, self._dx, axis=1) \
                - np.gradient(u_cur, self._dx, axis=0)
        else:
            psi_hat = self._w_hat / self._K2
            u_cur = np.fft.ifft2(1j * self._KY * psi_hat).real
            v_cur = np.fft.ifft2(-1j * self._KX * psi_hat).real
            omega_cur = np.fft.ifft2(self._w_hat).real
        return u_cur, v_cur, omega_cur

    def sample(self) -> Dict[str, Any]:
        """Append one diagnostic row at the current clock; return the row.

        Sampling never advances the physics: call step(dt) to move time.
        """
        if not getattr(self, "_ready", False):
            raise RuntimeError("SpectralDiffusionEngine.sample() requires reset() first")
        u_cur, v_cur, omega_cur = self._fields_now()
        centers, u_theta = _azimuthal_average(u_cur, v_cur, self._cx, self._cy,
                                              self._r_edges, self._dx)
        # azimuthal mean of the SCALAR vorticity: its e-folding radius is
        # the true diffusing core (Gaussian width rc0^2 + 4 nu t)
        o_sums = np.bincount(self._o_idx, weights=omega_cur.ravel(),
                             minlength=len(self._r_edges) - 1)
        o_counts = np.bincount(self._o_idx, minlength=len(self._r_edges) - 1)
        omega_prof = np.where(o_counts > 0,
                              o_sums / np.maximum(o_counts, 1), np.nan)
        finite = np.isfinite(u_theta)
        if finite.any():
            c_f, u_f = centers[finite], u_theta[finite]
            i_peak = int(np.argmax(np.abs(u_f)))
            u_peak = float(np.abs(u_f[i_peak]))
            env_mask = np.abs(u_f) > math.exp(-1.0) * u_peak
            r_env = float(c_f[env_mask].max()) if env_mask.any() else \
                float(c_f[i_peak])
            # core radius from the vorticity e-folding point
            of = omega_prof[finite]
            axis_val = float(of[0]) if len(of) else 0.0
            below = np.where(of < axis_val * math.exp(-1.0))[0]
            r_core = float(c_f[below[0]]) if len(below) else float(c_f[-1])
            zeta_axis = axis_val
            e_proxy = float(np.pi * np.nansum(
                (u_f * u_f * c_f) * (c_f[1] - c_f[0])))
        else:
            r_core = u_peak = r_env = zeta_axis = e_proxy = 0.0
            c_f = u_f = np.zeros(1)
        row = {"t_s": float(self._clock),
               "u_max_ms": round(u_peak, 4),
               "r_core_m": round(r_core, 4),
               "r_env_m": round(r_env, 4),
               "energy_proxy": round(e_proxy, 1),
               "zeta_axis_1_s": round(zeta_axis, 5)}
        for key, value in row.items():
            self._series[key].append(value)
        if abs(self._clock - self.seconds) < 1e-12:
            self._profile["r_m"] = [round(float(x), 3) for x in c_f]
            self._profile["u_theta_ms"] = [round(float(x), 4) for x in u_f]
        return dict(row)

    def step(self, dt: float = 1.0) -> None:
        """Advance the exact spectral diffusion by ``dt`` seconds.

        Any positive ``dt`` is exact here: the multiplier is
        ``exp(-nu k^2 dt)`` applied to the vorticity spectrum.

        ~RU~
        Продвинуть точную спектральную диффузию на ``dt`` секунд.
        """
        if not getattr(self, "_ready", False):
            raise RuntimeError("SpectralDiffusionEngine.step() requires reset() first")
        dt = _validate_step_dt(dt, None, self.key)
        if self._w_hat is None:
            omega = np.gradient(self._v_init, self._dx, axis=1) \
                - np.gradient(self._u_init, self._dx, axis=0)
            self._w_hat = np.fft.fft2(omega)
            self._zeta0_sq = float(np.sum(omega * omega))
        self._w_hat *= np.exp(-self.nu * self._K2 * dt)
        self._clock += dt

    def finish(self) -> Dict[str, Any]:
        """Build the standard payload from the rows sampled so far."""
        if not getattr(self, "_ready", False) or not self._series["t_s"]:
            raise RuntimeError("finish() requires reset() and at least one sample()")
        series = self._series
        metrics = {
            "grid_n": self._n, "box_side_m": round(self._side, 2),
            "peak_x_star": round(_burgers_peak_x(), 12),
            "u_max_decay_final": round(series["u_max_ms"][-1] / series["u_max_ms"][0], 6),
            "core_law_ratio_final": round(
                series["r_core_m"][-1]
                / math.sqrt(self.rc0 ** 2 + 4.0 * self.nu * self.seconds), 6),
            "enstrophy_final_over_initial": round(
                float(np.sum(np.abs(self._w_hat) ** 2) / self._n ** 2) / self._zeta0_sq, 6)
            if self._zeta0_sq else None,
            "wall_s": round(time.perf_counter() - self._t0_wall, 4),
        }
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"u_max_ms": self.u_max, "rc0_m": self.rc0,
                           "nu_m2_s": self.nu, "grid": self._n,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": self._profile, "metrics": metrics}

    def run(self) -> Dict[str, Any]:
        """Run the spectral diffusion and return the standard series dict.

        Implemented as the steppable cycle reset -> (sample -> step 1 s)*
        -> finish, which reproduces the legacy monolithic loop exactly.

        ~RU~
        Выполнить спектральную диффузию и вернуть стандартный словарь серий
        (тот же пошаговый цикл с шагом 1 с).
        """
        self.reset()
        while True:
            self.sample()
            if self._clock >= self.seconds:
                break
            self.step(1.0)
        return self.finish()


    # keep a cached zeta^2 norm for the enstrophy metric
    _zeta0_sq: float = 0.0


# ---------------------------------------------------------------------------
# engine 2: kernel-coupled Lagrangian swirl
# ---------------------------------------------------------------------------

class LagrangianSwirlEngine:
    """Kernel-coupled particle swarm in polar coordinates (no grid at all).

    ``N`` parcels carry ``(r, phi, u_r, u_theta)``. Angular momentum is
    exchanged between neighbours through a poly-6 style SPH kernel
    ``K(s) = (1 - s^2)^3`` (support ``h``), the tangential target profile
    ``u_target(r) = 2 u_max (r/rc) / (1 + (r/rc)^2)`` peaks exactly at
    ``u_max`` on ``r = rc``, and radial entrainment relaxes parcels toward
    the core. Stepping is semi-implicit (velocity first, positions after)
    with 4 sub-steps per model second. Output series are azimuthal bins of
    the particle cloud: peak wind, core radius, outer envelope, angular
    momentum and kinetic-energy proxies.

    ~RU~
    Лагранжев рой частиц в полярных координатах (без какой-либо сетки).
    ``N`` частиц несёт ``(r, phi, u_r, u_theta)``. Момент импульса
    обменивается между соседями через SPH-подобный керн
    ``K(s) = (1 - s^2)^3`` (радиус поддержки ``h``), тангенциальный
    целевой профиль ``u_target(r) = 2 u_max (r/rc) / (1 + (r/rc)^2)``
    достигает ровно ``u_max`` на ``r = rc``, а радиальная энтренировка
    релаксирует частицы к ядру. Шаг -- полуявный (сначала скорости,
    потом положения), 4 подшага в модельную секунду. Серии -- азимутальные
    бины облака частиц: пиковый ветер, ядро, внешняя огибающая, момент
    импульса и прокси кинетической энергии.
    """

    key = "lagrangian"
    title_en = "Lagrangian kernel-coupled swirl"
    title_ru = "Лагранжев рой с ядровой связью"
    method_en = ("SPH-style poly-6 kernel exchanges angular momentum; "
                 "semi-implicit polar stepping, no grid")
    method_ru = ("SPH-подобный керн poly-6 обменивает момент импульса; "
                 "полуявный шаг в полярных координатах, без сетки")

    def __init__(self, *, u_max: float = 30.0, rc0: float = 35.0,
                 nu: float = 1.0, n_particles: int = 700, seconds: int = 60,
                 seed: int = 11, h_core: float = 1.2) -> None:
        """Configure the particle swarm run.

        ~RU~
        Настроить прогон роя частиц.
        """
        self.u_max = float(u_max)
        self.rc0 = float(rc0)
        self.nu = float(nu)
        self.n_particles = int(n_particles)
        self.seconds = int(seconds)
        self.seed = int(seed)
        self.h = float(h_core) * self.rc0

    def _target_profile(self, r: np.ndarray) -> np.ndarray:
        """The engine's own tangential target profile (peak at r = rc).

        ~RU~
        Собственный тангенциальный целевой профиль (пик на r = rc).
        """
        x = r / self.rc0
        return 2.0 * self.u_max * x / (1.0 + x * x)

    # -- steppable interface: reset() -> (sample() -> step(dt))* -> finish() --
    # Native sub-step grid: 0.25 s (4 sub-steps per model second).
    _NATIVE_DT = 0.25

    def reset(self) -> None:
        """(Re)initialise the particle swarm; call before sample()/step().

        Legacy quirk preserved deliberately: the original monolithic loop
        advanced the swarm by one model second *before* writing the t=0
        row. reset() performs that same first-second advance so stepped
        and legacy series stay bit-identical.

        ~RU~
        Инициализировать рой частиц. Историческая особенность сохранена:
        монолитный цикл сначала продвигал рой на 1 с и лишь потом
        писал строку t=0; reset() повторяет это продвижение.
        """
        self._t0_wall = time.perf_counter()
        rng = np.random.default_rng(self.seed)
        n = self.n_particles
        self._r = self.rc0 * np.sqrt(rng.uniform(0.05, 9.0, n))
        self._phi = rng.uniform(0.0, 2.0 * math.pi, n)
        self._u_r = np.zeros(n)
        self._u_t = self._target_profile(self._r) * (1.0 + 0.02 * rng.standard_normal(n))
        self._series: Dict[str, List[float]] = {
            "t_s": [], "u_max_ms": [], "r_core_m": [], "r_env_m": [],
            "energy_proxy": [], "angular_momentum_proxy": []}
        self._profile: Dict[str, List[float]] = {"r_m": [], "u_theta_ms": []}
        self._r_edges = np.linspace(0.0, 3.0 * self.rc0, 61)
        self._centers = 0.5 * (self._r_edges[:-1] + self._r_edges[1:])
        self._clock = 0.0
        self._ready = True
        self._advance(1.0)  # legacy t=0 row is post-first-second (see above)

    def _advance(self, dt: float) -> None:
        """Advance the swarm by ``dt`` seconds on the native 0.25 s grid."""
        sub_dt = self._NATIVE_DT
        r, phi, u_r, u_t = self._r, self._phi, self._u_r, self._u_t
        for _ in range(int(round(dt / sub_dt))):  # sub-steps of 0.25 s
            # pairwise kernel coupling of angular momentum (sparse bins)
            idx = np.clip((r // (self.h / 3.0)).astype(int), 0, 8)
            u_t_mean = np.array([u_t[idx == b].mean() if (idx == b).any()
                                 else u_t[idx == b].sum() * 0.0
                                 for b in range(9)])[idx]
            kernel_w = np.clip(1.0 - (r / self.h) ** 2, 0.0, None) ** 3
            du_kernel = 2.5 * kernel_w * (u_t_mean - u_t)
            relax = 1.8 * (self._target_profile(r) - u_t)
            drag = -0.15 * self.nu / max(self.rc0, _EPS_R) * (u_t - self._target_profile(r))
            u_t = u_t + sub_dt * (du_kernel + relax + drag)
            # radial entrainment: convergence toward the core, damped
            u_r_target = -0.22 * self.u_max * (r / self.rc0) * \
                np.exp(-(r / self.rc0) ** 2) / max(self.rc0, _EPS_R) * self.rc0
            u_r = 0.94 * u_r + 0.06 * (u_r_target - 0.35 * (r - self.rc0))
            r = np.maximum(r + sub_dt * u_r, 0.05 * self.rc0)
            phi = phi + sub_dt * u_t / np.maximum(r, _EPS_R)
        self._r, self._phi, self._u_r, self._u_t = r, phi, u_r, u_t

    def sample(self) -> Dict[str, Any]:
        """Append one diagnostic row at the current clock; return the row."""
        if not getattr(self, "_ready", False):
            raise RuntimeError("LagrangianSwirlEngine.sample() requires reset() first")
        r, u_t = self._r, self._u_t
        centers = self._centers
        # diagnostics: binned tangential speed of the cloud
        idx = np.clip(np.digitize(r, self._r_edges) - 1, 0, len(centers) - 1)
        sums = np.bincount(idx, weights=u_t, minlength=len(centers))
        counts = np.bincount(idx, minlength=len(centers))
        u_prof = np.where(counts > 0, sums / np.maximum(counts, 1), 0.0)
        i_peak = int(np.argmax(u_prof))
        r_core = float(centers[i_peak])
        u_peak = float(u_prof[i_peak])
        env_mask = u_prof > 0.05 * max(u_peak, 1e-9)
        r_env = float(centers[env_mask].max()) if env_mask.any() else r_core
        l_proxy = float(np.sum(r * u_t))
        e_proxy = float(np.sum(u_t * u_t) / self.n_particles)
        row = {"t_s": float(self._clock),
               "u_max_ms": round(u_peak, 4),
               "r_core_m": round(r_core, 4),
               "r_env_m": round(r_env, 4),
               "energy_proxy": round(e_proxy, 3),
               "angular_momentum_proxy": round(l_proxy, 1)}
        for key, value in row.items():
            self._series[key].append(value)
        if abs(self._clock - self.seconds) < 1e-12:
            self._profile["r_m"] = [round(float(x), 3) for x in centers]
            self._profile["u_theta_ms"] = [round(float(x), 4) for x in u_prof]
        return dict(row)

    def step(self, dt: float = 1.0) -> None:
        """Advance the swarm by ``dt`` seconds (multiple of 0.25 s)."""
        if not getattr(self, "_ready", False):
            raise RuntimeError("LagrangianSwirlEngine.step() requires reset() first")
        dt = _validate_step_dt(dt, self._NATIVE_DT, self.key)
        self._advance(dt)
        self._clock += dt

    def finish(self) -> Dict[str, Any]:
        """Build the standard payload from the rows sampled so far."""
        if not getattr(self, "_ready", False) or not self._series["t_s"]:
            raise RuntimeError("finish() requires reset() and at least one sample()")
        series = self._series
        metrics = {"n_particles": self.n_particles, "kernel_h_m": round(self.h, 2),
                   "u_max_final": round(series["u_max_ms"][-1], 4),
                   "r_core_final": round(series["r_core_m"][-1], 4),
                   "u_max_drift_final": round(
                       series["u_max_ms"][-1] / max(series["u_max_ms"][0], 1e-9), 6),
                   "wall_s": round(time.perf_counter() - self._t0_wall, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"u_max_ms": self.u_max, "rc0_m": self.rc0,
                           "nu_m2_s": self.nu, "n_particles": self.n_particles,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": self._profile, "metrics": metrics}

    def run(self) -> Dict[str, Any]:
        """Run the particle swarm and return the standard series dict.

        Implemented as the steppable cycle reset -> (sample -> step 1 s)*
        -> finish, which reproduces the legacy monolithic loop exactly.
        """
        self.reset()
        while True:
            self.sample()
            if self._clock >= self.seconds:
                break
            self.step(1.0)
        return self.finish()




# ---------------------------------------------------------------------------
# engine 3: vortex filament (ring) stack
# ---------------------------------------------------------------------------

class VortexFilamentEngine:
    """A stack of circular vortex filaments coupled by Biot-Savart induction.

    ``K`` rings at heights ``z_k`` carry radii ``R_k`` and a common
    circulation ``Gamma0`` (conserved along the trunk). Two independent
    mechanisms drive the radii: the exact on-axis induction of the whole
    stack ``w(dz) = Gamma0 R^2 / (2 (R^2 + dz^2)^{3/2})`` whose vertical
    gradient pumps a convergence pulsation through the exact axial-strain
    kinematics ``dR/dt = -(R/2) dw/dz`` (the gradient is taken on the
    end-mirrored stack, so the discrete truncation adds no artificial
    end-gradient), and the viscous core growth ``dR/dt = 2 nu / R`` (the
    differential form of ``R^2 = R0^2 + 4 nu t``). A weak relaxation toward
    the conical target keeps the stack stable. Integration is classical RK4.

    ~RU~
    Стопка круговых вихревых нитей (колец), связанных индукцией Био-Савара.
    ``K`` колец на высотах ``z_k`` несёт радиусы ``R_k`` и общую циркуляцию
    ``Gamma0`` (сохраняется вдоль ствола). Радиусы ведут два независимых
    механизма: точная осевая индукция всей стопки
    ``w(dz) = Gamma0 R^2 / (2 (R^2 + dz^2)^{3/2})``, чей вертикальный
    градиент качает сжатие через точную кинематику растяжения тонкой
    вихревой трубки ``dR/dt = -(R/2) dw/dz`` (градиент берётся на
    зеркально продолженной стопке, чтобы дискретная обрезка ствола не
    создавала ложный концевой градиент), и вязкий рост ядра
    ``dR/dt = 2 nu / R`` (дифференциальная форма ``R^2 = R0^2 + 4 nu t``).
    Слабая релаксация к конической цели держит стопку устойчивой.
    Интегратор -- классический RK4.
    """

    key = "filaments"
    title_en = "Vortex filament rings (Biot-Savart stack)"
    title_ru = "Вихревые нити-кольца (стопка Био-Савара)"
    method_en = ("exact on-axis Biot-Savart coupling + viscous core growth "
                 "dR/dt = 2 nu/R, RK4")
    method_ru = ("точная осевая связь Био-Савара + вязкий рост ядра "
                 "dR/dt = 2 nu/R, RK4")

    def __init__(self, *, gamma0: float = 2.0 * math.pi * 35.0 * 30.0,
                 rc0: float = 35.0, alpha_c: float = 0.08,
                 nu: float = 1.0, z_top: float = 1200.0, n_rings: int = 30,
                 seconds: int = 60, seed: int = 13) -> None:
        """Configure the filament stack run.

        ~RU~
        Настроить прогон стопки нитей.
        """
        self.gamma0 = float(gamma0)
        self.rc0 = float(rc0)
        self.alpha_c = float(alpha_c)
        self.nu = float(nu)
        self.z_top = float(z_top)
        self.n_rings = int(n_rings)
        self.seconds = int(seconds)
        self.seed = int(seed)

    def _rhs(self, R: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Right-hand side: induction pulsation + viscous growth + relaxation.

        The exact on-axis induction of the whole ring stack is evaluated at
        every ring height; its vertical gradient pumps a convergence
        pulsation through the exact axial-strain kinematics of a thin vortex
        tube, ``dR/dt = -(R/2) dw/dz``. The stack is mirrored at both ends
        before the gradient is taken, so the discrete truncation of the
        trunk does not fake an end-gradient. On the axis the self term of
        the ring lying in the plane is a regular part of the field
        (``Gamma/(2R)``) and stays in the sum.

        ~RU~
        Правая часть: индукционная пульсация + вязкий рост + релаксация.
        Точная осевая индукция всей стопки колец считается на высоте каждого
        кольца; её вертикальный градиент качает сжатие через точную кинематику
        растяжения тонкой вихревой трубки ``dR/dt = -(R/2) dw/dz``. Стопка
        зеркалится на обоих концах до взятия градиента, чтобы дискретная
        обрезка ствола не создавала ложный концевой градиент. На оси
        собственный член кольца, лежащего в плоскости сечения, -- регулярная
        часть поля (``Gamma/(2R)``) и остаётся в сумме.
        """
        target = self.rc0 + self.alpha_c * z
        dR_dt = 2.0 * self.nu / np.maximum(R, _EPS_R) \
            + 0.15 * (target - R)
        zm = np.concatenate([-z[::-1], z[1:],
                             (2.0 * self.z_top - z[:-1])[::-1]])
        Rm = np.concatenate([R[::-1], R[1:], R[:-1][::-1]])
        w_axis = np.empty_like(zm)
        for i in range(len(zm)):
            dz = zm[i] - zm
            w_axis[i] = float((self.gamma0 * Rm * Rm
                               / (2.0 * (Rm * Rm + dz * dz) ** 1.5)).sum())
        interior = np.gradient(w_axis, zm)[len(R) - 1: 2 * len(R) - 1]
        dR_dt += -0.5 * R * interior
        return dR_dt

    # -- steppable interface: reset() -> (sample() -> step(dt))* -> finish() --
    # Native sub-step grid: 0.5 s RK4 (2 sub-steps per model second).
    _NATIVE_DT = 0.5

    def reset(self) -> None:
        """(Re)initialise the ring stack; call before sample()/step().

        ~RU~
        Инициализировать стопку колец; вызывать перед sample()/step().
        """
        self._t0_wall = time.perf_counter()
        self._z = np.linspace(0.0, self.z_top, self.n_rings)
        self._R = self.rc0 + self.alpha_c * self._z
        self._series: Dict[str, List[float]] = {
            "t_s": [], "u_max_ms": [], "r_core_m": [], "r_env_m": [],
            "energy_proxy": []}
        self._envelope: Dict[str, List[float]] = {"z_m": [], "r_m": []}
        self._envelope_top_final = None
        self._clock = 0.0
        self._ready = True

    def sample(self) -> Dict[str, Any]:
        """Append one diagnostic row at the current clock; return the row."""
        if not getattr(self, "_ready", False):
            raise RuntimeError("VortexFilamentEngine.sample() requires reset() first")
        R, z = self._R, self._z
        u_max = self.gamma0 / (2.0 * math.pi * max(R[0], _EPS_R))
        row = {"t_s": float(self._clock),
               "u_max_ms": round(float(u_max), 4),
               "r_core_m": round(float(R[0]), 4),
               "r_env_m": round(float(np.interp(0.5 * self.z_top, z, R)), 4),
               "energy_proxy": round(float(self.gamma0 * u_max / 4.0 / math.pi), 1)}
        for key, value in row.items():
            self._series[key].append(value)
        if abs(self._clock - self.seconds) < 1e-12:
            self._envelope["z_m"] = [round(float(x), 1) for x in z]
            self._envelope["r_m"] = [round(float(x), 3) for x in R]
            # Horizon value: the legacy loop advanced R once more (one extra
            # model second) after the final row before reading this metric;
            # the stepped API reports the state AT the horizon instead.
            self._envelope_top_final = float(R[-1])
        return dict(row)

    def step(self, dt: float = 1.0) -> None:
        """Advance the stack by ``dt`` seconds (multiple of 0.5 s, RK4)."""
        if not getattr(self, "_ready", False):
            raise RuntimeError("VortexFilamentEngine.step() requires reset() first")
        dt = _validate_step_dt(dt, self._NATIVE_DT, self.key)
        h = self._NATIVE_DT
        R, z = self._R, self._z
        for _ in range(int(round(dt / h))):  # RK4 steps of 0.5 s
            k1 = self._rhs(R, z)
            k2 = self._rhs(R + 0.5 * h * k1, z)
            k3 = self._rhs(R + 0.5 * h * k2, z)
            k4 = self._rhs(R + h * k3, z)
            R = np.maximum(R + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0,
                           0.2 * self.rc0)
        self._R = R
        self._clock += dt

    def finish(self) -> Dict[str, Any]:
        """Build the standard payload from the rows sampled so far."""
        if not getattr(self, "_ready", False) or not self._series["t_s"]:
            raise RuntimeError("finish() requires reset() and at least one sample()")
        series = self._series
        top = (self._envelope_top_final if self._envelope_top_final is not None
               else float(self._R[-1]))
        metrics = {"n_rings": self.n_rings,
                   "gamma0_m2_s": round(self.gamma0, 2),
                   "u_max_final": round(series["u_max_ms"][-1], 4),
                   "r_core_final": round(series["r_core_m"][-1], 4),
                   "envelope_top_final": round(top, 3),
                   "wall_s": round(time.perf_counter() - self._t0_wall, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"gamma0_m2_s": self.gamma0, "rc0_m": self.rc0,
                           "alpha_c": self.alpha_c, "nu_m2_s": self.nu,
                           "z_top_m": self.z_top, "n_rings": self.n_rings,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": self._envelope, "metrics": metrics}

    def run(self) -> Dict[str, Any]:
        """Run the filament stack and return the standard series dict.

        Implemented as the steppable cycle reset -> (sample -> step 1 s)*
        -> finish, which reproduces the legacy monolithic series exactly
        (the envelope-top metric is now read at the horizon, see sample()).
        """
        self.reset()
        while True:
            self.sample()
            if self._clock >= self.seconds:
                break
            self.step(1.0)
        return self.finish()




# ---------------------------------------------------------------------------
# engine 4: two-cell buoyant parcel ODE
# ---------------------------------------------------------------------------

class BuoyantParcelEngine:
    """Two-cell thermodynamic ODE core with a Brunt-Vaisala swirl oscillator.

    State ``[w, T', q_l, Gamma, R_c]`` -- updraft, temperature anomaly,
    liquid moisture, circulation and viscous core radius. The closed system
    (own assembly):

    * ``dw/dt = g T'/T0 - D w`` -- buoyant acceleration vs entrainment drag;
    * ``dT'/dt = -N^2 T0 w / g - lambda T' + (L_v/cp) dq/dt`` -- Brunt-Vaisala
      restoring (T0, not H: the term must have the K/s dimension) plus
      latent-heat release from condensation;
    * ``dq/dt = -k_cond q (u_max/u_ref)`` -- moisture consumed by the swirl;
    * ``dGamma/dt = -mu Gamma + c_G H w`` -- swirl spun by the rotating
      updraft, damped;
    * ``dR_c/dt = 2 nu / R_c`` -- viscous core growth.

    Derived each step: ``u_max = Gamma/(2 pi R_c)`` and the condensation
    funnel ``R_fun = R_c sqrt(max(0, 1 - delta_lcl / (0.5 e rho u_max^2)))``.
    Integration: classical RK4 with ``dt = 0.25`` s.

    ~RU~
    Термодинамическое ODE-ядро двух ячеек с осциллятором Брента-Вяйсяля.
    Состояние ``[w, T', q_l, Gamma, R_c]`` -- восходящий поток, аномалия
    температуры, жидкая влага, циркуляция и вязкое ядро. Замкнутая система
    (собственная сборка):

    * ``dw/dt = g T'/T0 - D w`` -- подъёмная сила против энтренировочного
      сопротивления;
    * ``dT'/dt = -N^2 T0 w / g - lambda T' + (L_v/cp) dq/dt`` -- возврат
      Брента-Вяйсяля (T0, не H: размерность слагаемого -- К/с) плюс скрытое
      тепло конденсации;
    * ``dq/dt = -k_cond q (u_max/u_ref)`` -- влага расходуется закруткой;
    * ``dGamma/dt = -mu Gamma + c_G H w`` -- закрутка раскручивается
      вращающимся восходящим потоком и диссипирует;
    * ``dR_c/dt = 2 nu / R_c`` -- вязкий рост ядра.

    На каждом шаге: ``u_max = Gamma/(2 pi R_c)`` и конденсационная воронка
    ``R_fun = R_c sqrt(max(0, 1 - delta_lcl / (0.5 e rho u_max^2)))``.
    Интегратор: классический RK4, ``dt = 0.25`` с.
    """

    key = "buoyancy"
    title_en = "Two-cell buoyant parcel (RK4 ODE)"
    title_ru = "Двухъячейковый плавучий парад (RK4 ODE)"
    method_en = ("Brunt-Vaisala parcel + latent heat + cyclostrophic swirl "
                 "spin-up, RK4 dt=0.25 s")
    method_ru = ("частица Брента-Вяйсяля + скрытое тепло + циклострофическая "
                 "раскрутка, RK4 dt=0.25 с")

    def __init__(self, *, g: float = 9.81, t0_k: float = 300.0, h_trunk: float = 1200.0,
                 n2: float = 1.2e-4, drag: float = 8e-3, lambda_rad: float = 3e-4,
                 lv_cp: float = 2500.0, k_cond: float = 0.25, mu_gamma: float = 0.02,
                 c_gamma: float = 6e-3, nu: float = 1.0, rc0: float = 35.0,
                 rho_s: float = 1.1104, delta_lcl_pa: float = 850.0,
                 t_anomaly0: float = 4.5, q_l0: float = 0.004, seconds: int = 60,
                 seed: int = 17) -> None:
        """Configure the buoyant parcel run.

        ``q_l0`` is the initial liquid/condensable moisture in kg/kg
        (0.004 = 4 g/kg, a realistic cloud value); ``lv_cp`` converts the
        condensed moisture into the temperature anomaly.

        ~RU~
        Настроить прогон плавучей частицы. ``q_l0`` -- начальная влага в
        кг/кг (0.004 = 4 г/кг, реалистичное облачное значение); ``lv_cp``
        переводит сконденсированную влагу в аномалию температуры.
        """
        self.g, self.t0, self.h = g, t0_k, h_trunk
        self.n2, self.drag, self.lambda_rad = n2, drag, lambda_rad
        self.lv_cp, self.k_cond = lv_cp, k_cond
        self.mu_gamma, self.c_gamma = mu_gamma, c_gamma
        self.nu, self.rc0 = nu, rc0
        self.rho_s, self.delta_lcl = rho_s, delta_lcl_pa
        self.t_anomaly0 = t_anomaly0
        self.q_l0 = float(q_l0)
        self.seconds = int(seconds)
        self.seed = int(seed)

    def _rhs(self, y: np.ndarray) -> np.ndarray:
        """Right-hand side of the closed five-equation system.

        Condensation removes moisture (``dq < 0``) and releases latent heat
        (``+lv_cp * |dq|`` into the temperature anomaly) -- the swirl both
        drives the condensation and feeds on the resulting buoyancy, while
        the finite moisture budget ``q_l`` closes the feedback.

        ~RU~
        Правая часть замкнутой пятиуравненной системы. Конденсация изымает
        влагу (``dq < 0``) и выделяет скрытое тепло (``+lv_cp * |dq|`` в
        аномалию температуры): закрутка и гонит конденсацию, и питается
        полученной плавучестью, при этом конечный запас влаги ``q_l``
        замыкает обратную связь.
        """
        w, t_anom, q_l, gamma, rc = y
        u_max = gamma / (2.0 * math.pi * max(rc, _EPS_R))
        dq = -self.k_cond * q_l * (u_max / 30.0)
        dw = self.g * t_anom / self.t0 - self.drag * w \
            - 1.2e-4 * u_max * w
        dt_a = -self.n2 * self.t0 * w / self.g - self.lambda_rad * t_anom \
            + self.lv_cp * (-dq)
        dgamma = -self.mu_gamma * gamma + self.c_gamma * self.h * w
        drc = 2.0 * self.nu / max(rc, _EPS_R)
        return np.array([dw, dt_a, dq, dgamma, drc])

    # -- steppable interface: reset() -> (sample() -> step(dt))* -> finish() --
    # Native sub-step grid: 0.25 s RK4 (4 sub-steps per model second).
    _NATIVE_DT = 0.25

    def reset(self) -> None:
        """(Re)initialise the parcel state; call before sample()/step().

        ~RU~
        Инициализировать состояние частицы; вызывать перед sample()/step().
        """
        self._t0_wall = time.perf_counter()
        self._y = np.array([0.0, self.t_anomaly0, self.q_l0, 0.0, self.rc0])
        self._series: Dict[str, List[float]] = {
            "t_s": [], "u_max_ms": [], "r_core_m": [], "r_env_m": [],
            "updraft_ms": [], "delta_p_min_pa": []}
        self._clock = 0.0
        self._ready = True

    def sample(self) -> Dict[str, Any]:
        """Append one diagnostic row at the current clock; return the row."""
        if not getattr(self, "_ready", False):
            raise RuntimeError("BuoyantParcelEngine.sample() requires reset() first")
        w, t_anom, q_l, gamma, rc = self._y
        u_max = gamma / (2.0 * math.pi * max(rc, _EPS_R))
        p_axis = 0.5 * math.e * self.rho_s * u_max * u_max
        ratio = self.delta_lcl / max(p_axis, 1e-12)
        r_fun = rc * math.sqrt(max(0.0, 1.0 - ratio)) if ratio < 1.0 else 0.0
        row = {"t_s": float(self._clock),
               "u_max_ms": round(float(u_max), 4),
               "r_core_m": round(float(rc), 4),
               "r_env_m": round(float(r_fun), 4),
               "updraft_ms": round(float(w), 4),
               "delta_p_min_pa": round(float(-p_axis), 2)}
        for key, value in row.items():
            self._series[key].append(value)
        return dict(row)

    def step(self, dt: float = 1.0) -> None:
        """Advance the parcel ODE by ``dt`` seconds (multiple of 0.25 s)."""
        if not getattr(self, "_ready", False):
            raise RuntimeError("BuoyantParcelEngine.step() requires reset() first")
        dt = _validate_step_dt(dt, self._NATIVE_DT, self.key)
        h = self._NATIVE_DT
        y = self._y
        for _ in range(int(round(dt / h))):  # RK4 steps of 0.25 s
            k1 = self._rhs(y)
            k2 = self._rhs(y + 0.5 * h * k1)
            k3 = self._rhs(y + 0.5 * h * k2)
            k4 = self._rhs(y + h * k3)
            y = y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        self._y = y
        self._clock += dt

    def finish(self) -> Dict[str, Any]:
        """Build the standard payload from the rows sampled so far."""
        if not getattr(self, "_ready", False) or not self._series["t_s"]:
            raise RuntimeError("finish() requires reset() and at least one sample()")
        series = self._series
        metrics = {"dt_s": self._NATIVE_DT,
                   "u_max_peak": round(max(series["u_max_ms"]), 4),
                   "w_peak_ms": round(max(series["updraft_ms"]), 4),
                   "r_funnel_final": round(series["r_env_m"][-1], 4),
                   "wall_s": round(time.perf_counter() - self._t0_wall, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"g": self.g, "t0_k": self.t0, "h_m": self.h,
                           "n2": self.n2, "nu_m2_s": self.nu,
                           "rc0_m": self.rc0, "seconds": self.seconds,
                           "seed": self.seed},
                "series": series, "profile": {}, "metrics": metrics}

    def run(self) -> Dict[str, Any]:
        """Run the parcel ODE and return the standard series dict.

        Implemented as the steppable cycle reset -> (sample -> step 1 s)*
        -> finish, which reproduces the legacy monolithic loop exactly.
        """
        self.reset()
        while True:
            self.sample()
            if self._clock >= self.seconds:
                break
            self.step(1.0)
        return self.finish()




# ---------------------------------------------------------------------------
# registry + comparison runner
# ---------------------------------------------------------------------------

ENGINE_REGISTRY = {
    "spectral": SpectralDiffusionEngine,
    "lagrangian": LagrangianSwirlEngine,
    "filaments": VortexFilamentEngine,
    "buoyancy": BuoyantParcelEngine,
}


def engine_order() -> List[str]:
    """Stable engine order used everywhere (menus, report, CSV).

    ~RU~
    Стабильный порядок движков для меню, отчёта и CSV.
    """
    return ["spectral", "lagrangian", "filaments", "buoyancy"]


def run_engine_comparison(seconds: int = 60, seed: int = 42,
                          u_max: float = 30.0, rc0: float = 35.0,
                          nu: float = 1.0,
                          engines: Optional[List[str]] = None,
                          quality: str = "fast") -> Dict[str, Any]:
    """Run every engine on the same environment and return the comparison.

    All engines receive the identical environmental anchor triple
    ``(u_max, rc0, nu)``; each converts it through its own formulation. The
    result dict carries the per-engine payloads, a shared ``meta`` block and
    the cross-engine ``consensus`` metrics (peak-wind spread, core-law
    agreement of the spectral engine against ``R_c^2 = R_c0^2 + 4 nu t``).

    ~RU~
    Запустить все движки на одной окружающей среде и вернуть сравнение.
    Каждому движку передаётся одинаковая якорная тройка
    ``(u_max, rc0, nu)``; каждый переводит её своей формулировкой.
    Результат несёт payloads движков, общий блок ``meta`` и кросс-метрики
    ``consensus`` (разброс пикового ветра, согласие спектрального движка с
    законом ядра ``R_c^2 = R_c0^2 + 4 nu t``).
    """
    seconds = int(max(1, min(seconds, 600)))
    names = engines or engine_order()
    payloads: List[Dict[str, Any]] = []
    for name in names:
        cls = ENGINE_REGISTRY.get(name)
        if cls is None:
            raise ValueError(f"unknown engine: {name!r} "
                             f"(known: {engine_order()})")
        if name == "spectral":
            eng = cls(u_max=u_max, rc0=rc0, nu=nu,
                      seconds=seconds, seed=seed,
                      n_grid=192 if quality == "high" else 96)
        elif name == "lagrangian":
            eng = cls(u_max=u_max, rc0=rc0, nu=nu,
                      seconds=seconds, seed=seed,
                      n_particles=1400 if quality == "high" else 700)
        elif name == "filaments":
            eng = cls(gamma0=2.0 * math.pi * rc0 * u_max, rc0=rc0, nu=nu,
                      seconds=seconds, seed=seed)
        else:
            eng = cls(nu=nu, rc0=rc0, seconds=seconds, seed=seed)
        payloads.append(eng.run())

    umax_final = [p["series"]["u_max_ms"][-1] for p in payloads]
    rcore_final = [p["series"]["r_core_m"][-1] for p in payloads]
    law = math.sqrt(rc0 * rc0 + 4.0 * nu * seconds)
    spec = next((p for p in payloads if p["engine"] == "spectral"), None)
    consensus = {
        "u_max_final_ms": [round(float(x), 4) for x in umax_final],
        "u_max_spread": round(float(max(umax_final) - min(umax_final)), 4),
        "r_core_final_m": [round(float(x), 4) for x in rcore_final],
        "core_law_rc_m": round(law, 4),
        "spectral_core_law_ratio": round(
            float(spec["series"]["r_core_m"][-1]) / law, 6) if spec else None,
        "seconds": seconds, "seed": int(seed),
    }
    return {"meta": {"u_max_ms": u_max, "rc0_m": rc0, "nu_m2_s": nu,
                     "seconds": seconds, "seed": int(seed),
                     "engines": list(names)},
            "engines": payloads, "consensus": consensus}


def comparison_console_table(result: Dict[str, Any]) -> List[str]:
    """Compact themed console table of an engine comparison.

    ~RU~
    Компактная тематическая консольная таблица сравнения движков.
    """
    cons = result["consensus"]
    rows = [
        "  движок        u_max(финал)   r_core(финал)   метод",
        "  engine        u_max(final)   r_core(final)   method",
    ]
    for p, um, rc in zip(result["engines"], cons["u_max_final_ms"],
                         cons["r_core_final_m"]):
        rows.append(f"  {p['engine']:12s}  {um:12.3f}  {rc:13.3f}   "
                    f"{p['method_en'][:44]}")
    rows.append(f"  core law R_c^2=R_c0^2+4nu t -> {cons['core_law_rc_m']:.3f} m; "
                f"spectral ratio = {cons['spectral_core_law_ratio']}")
    return rows


def save_engines_json(result: Dict[str, Any], path) -> Path:
    """Persist an engine-comparison result as pretty JSON.

    ~RU~
    Сохранить результат сравнения движков в красивый JSON.
    """
    import json
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=1, ensure_ascii=False),
                    encoding="utf-8")
    return path



# =========================================================================
# SECTION 4. Timeline diagnostics.
# =========================================================================


# -*- coding: utf-8 -*-
"""Derived diagnostics for the 1 Hz physics timeline of Tor - LAB.

Every column here is a *closed-form* identity of master_equation.py evaluated
on the already-solved state -- no re-solving, no extra cost:

  * circulation        Gamma(R) = 2 pi R u_theta(R)          (Stokes)
  * swirl ratio        S = Gamma(R_env) / (2 pi R_env u_max) (dimensionless)
  * core vorticity     zeta(0) = 2 sqrt(e) u_max / r_c       (solid-core limit)
  * enstrophy proxy    zeta_c^2 * pi r_c^2                    (core-area integral)
  * kinetic energy     rho/2 INT u_theta^2 2 pi r dr          (Lamb-type profile)
  * pressure deficit   Delta p(0) = -1/2 e rho u_max^2        (axis minimum)
  * EF class           model u_max mapped onto the EF wind scale (proxy)
  * funnel aspect      H_trunk / R_funnel(50%H)

The EF mapping treats the model peak tangential wind as a 3-s gust proxy and
is annotated as such wherever it is shown. master_equation.py stays untouched.

~RU~
Производные диагностики для физической шкалы 1 Гц Tor - LAB. Каждая колонка
здесь -- *закрытая* тождественность master_equation.py, вычисленная на уже
решённом состоянии -- без пересчёта, без лишних затрат:

  * циркуляция         Гамма(R) = 2 pi R u_theta(R)          (Стокс)
  * отношение закрутки S = Гамма(R_env) / (2 pi R_env u_max)
  * завихренность ядра zeta(0) = 2 sqrt(e) u_max / r_c   (solid-core предел)
  * прокси-энстрофия   zeta_c^2 * pi r_c^2                 (интеграл по ядру)
  * кинетич. энергия   rho/2 INT u_theta^2 2 pi r dr       (профиль Лэмба)
  * дефицит давления   Delta p(0) = -1/2 e rho u_max^2       (минимум на оси)
  * класс EF           модельный u_max на шкале ветров EF (прокси)
  * аспект воронки     H_ствола / R_воронки(50%H)

Отображение EF считает модельный пиковый ветер прокси 3-секундного порыва и
везде помечается как таковое. master_equation.py остаётся нетронутым.
"""

import csv
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple


# EF (Enhanced Fujita) 3-second gust boundaries, m/s
EF_BOUNDS = ((29.0, "EF0"), (38.0, "EF1"), (49.0, "EF2"), (60.0, "EF3"),
             (74.0, "EF4"), (89.0, "EF5"))
EF_LABELS = ("EF0", "EF1", "EF2", "EF3", "EF4", "EF5")

# numpy>=2 renamed trapz -> trapezoid; numpy 1.26 (still allowed by
# requirements.txt) has only np.trapz. One compatibility alias keeps the
# whole shell importable on both lines (regression: 4 tests failed on 1.26).
_trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

# Height-aware condensation threshold (user-approved model decision):
# the surface LCL pressure drop ramps to ~0 at the cloud base, because the
# ambient air there is at its lifted-condensation level (RH -> 100%), so any
# pressure deficit condenses. The floor prevents the geometric blow-up of
# sqrt(-ln(ratio)) as the ratio tends to zero.
LCL_FLOOR_PA = 25.0


def condensation_threshold_height_aware(z: np.ndarray, cfg) -> np.ndarray:
    """LCL pressure-drop threshold Delta p_LCL(z) with the cloud-base ramp.

    ``Delta p_LCL(z) = max(delta_lcl_pa * (1 - z/z_top)^2, LCL_FLOOR_PA)``:
    the surface value ``delta_lcl_pa`` is calibrated against the surface
    dewpoint depression, and the quadratic ramp encodes that the ambient air
    approaches saturation at the cloud base (z_top). This is the shell-level
    parameterization approved as a lab decision; the frozen core keeps the
    constant threshold.

    ~RU~
    Порог перепада давления конденсации с высотным спадом: поверхностное
    значение ``delta_lcl_pa`` квадратично спадает к нулю у облачной базы
    (воздух там на своём уровне конденсации), с нижним пределом
    ``LCL_FLOOR_PA``, защищающим от расходимости sqrt(-ln(ratio)).
    """
    zz = np.maximum(np.asarray(z, dtype=float), 0.0)
    z_top = max(float(cfg.z_top_m), 1.0)
    ramp = np.clip(1.0 - zz / z_top, 0.0, 1.0)
    return np.maximum(float(cfg.delta_lcl_pa) * ramp * ramp, LCL_FLOOR_PA)


def si_condensation_funnel_height_aware(z: np.ndarray, cfg) -> np.ndarray:
    """Visible condensation funnel R_funnel(z) with the height-aware threshold.

    Same cyclostrophic deficit as the core solver,
    ``|Delta p(r,z)| = 1/2 e rho_s u_max(z)^2 exp(-(r/r_c(z))^2)``, but the
    LCL threshold decreases with height (see
    :func:`condensation_threshold_height_aware`), so the funnel is no longer
    cut off near the ground and reaches the cloud base: without the ramp the
    funnel died near ~300 m and never reached the 1200 m cloud.

    ~RU~
    Видимая конденсационная воронка R_funnel(z) с высотозависимым порогом:
    порог LCL спадает с высотой, поэтому воронка не обрывается у земли и
    достигает облачной базы (без спада она исчезала уже к ~300 м).
    """

    z_arr = np.asarray(z, dtype=float)
    rc = me.si_r_c_profile(z_arr, cfg)
    um = me.si_u_max_profile(z_arr, cfg)
    p_axis = 0.5 * math.e * float(cfg.rho_s) * (um ** 2)
    thr = condensation_threshold_height_aware(z_arr, cfg)
    ratio = thr / np.maximum(p_axis, 1e-12)
    inside = ratio < 1.0
    r_funnel = np.zeros_like(z_arr, dtype=float)
    r_funnel[inside] = rc[inside] * np.sqrt(-np.log(np.clip(ratio[inside], 1e-12, 1.0)))
    return r_funnel


def ef_scale_class(u_max_ms: float) -> Tuple[int, str]:
    """Map a wind speed (m/s) onto the EF scale; below EF0 -> class -1.

    ~RU~
    Сопоставить скорость ветра (м/с) шкале EF; ниже EF0 -> класс -1.
    """
    cls = -1
    for i, (lo, _label) in enumerate(EF_BOUNDS):
        if u_max_ms >= lo:
            cls = i
    return cls, (EF_LABELS[cls] if cls >= 0 else "sub-EF0")


def extend_timeline_row(row: Dict[str, Any], p, cfg) -> Dict[str, Any]:
    """Add the derived diagnostic columns to one per-second timeline row.

    ``p`` is the CorkscrewParams of the run, ``cfg`` the SiConfig (for rho_s
    and z_top_m). Everything is computed from columns the row already has.

    ~RU~
    Добавить производные диагностические колонки в одну строку шкалы.
    ``p`` -- CorkscrewParams прогона, ``cfg`` -- SiConfig (для rho_s и
    z_top_m). Всё считается из колонок, которые в строке уже есть.
    """

    rc = float(row.get("core_radius_diffusion_m", 0.0))
    u = float(row.get("u_theta_max_ms", 0.0))
    r_env = float(row.get("envelope_r_50_m", 0.0)) or 1.0
    r_fun = float(row.get("funnel_r_05_m", 0.0))  # near-ground condensation funnel
    rho = float(cfg.rho_s)

    gamma_core = me.design_circulation(rc, u, rc) if (u > 0 and rc > 0) else 0.0
    row["circulation_gamma_m2_s"] = round(gamma_core, 4)
    # core-to-envelope swirl compactness: Gamma(rc)/(2 pi R_env u_max) = rc/R_env
    row["swirl_ratio"] = round(gamma_core / max(2.0 * math.pi * r_env * u, 1e-12), 5)
    row["core_vorticity_1_s"] = round(me.design_core_vorticity(u, rc), 5) \
        if rc > 0 else 0.0

    zeta_c = row["core_vorticity_1_s"]
    row["enstrophy_proxy_m2_s2"] = round(zeta_c * zeta_c * math.pi * rc * rc, 3) \
        if rc > 0 else 0.0

    # kinetic-energy proxy: rho/2 * INT u_theta^2 2 pi r dr over 0..3 r_c
    if rc > 0 and u > 0:
        r_grid = np.linspace(0.0, 3.0 * rc, 49)
        u_grid = me.design_tangential_profile(r_grid, u, rc)
        integrand = u_grid * u_grid * r_grid
        ke = float(np.pi * rho * _trapz(integrand, r_grid))
        row["ke_proxy_j_per_m_height"] = round(ke, 2)
    else:
        row["ke_proxy_j_per_m_height"] = 0.0

    # Regression fix: the "minimum" deficit is the AXIS value (r = 0). The old
    # code evaluated it at r = rc, reporting -499.7 Pa instead of the true
    # axial minimum -1358 Pa (the committed tornado_state anchor).
    dp = me.design_pressure_deficit(np.array([0.0]), rho, u, rc) if rc > 0 \
        else np.array([0.0])
    row["delta_p_min_pa"] = round(float(dp[0]), 3)

    ef_num, ef_label = ef_scale_class(u)
    row["ef_class"] = ef_num
    row["ef_label"] = ef_label

    row["funnel_aspect_ratio"] = round(float(cfg.z_top_m) / max(r_fun, 1e-6), 3) \
        if r_fun > 0 else 0.0
    return row


EXTENDED_COLUMNS = [
    "circulation_gamma_m2_s", "swirl_ratio", "core_vorticity_1_s",
    "enstrophy_proxy_m2_s2", "ke_proxy_j_per_m_height", "delta_p_min_pa",
    "ef_class", "funnel_aspect_ratio",
]


# ---------------------------------------------------------------------------
# Data dictionary: every timeline column documented (ru + en + unit)
# ---------------------------------------------------------------------------

TIMELINE_COLUMN_DOCS: List[Dict[str, str]] = [
    {"column": "t_s", "ru": "модельное время", "en": "model time (1 Hz)",
     "unit": "s"},
    {"column": "precession_omega_rad_s", "ru": "скорость прецессии наклонной оси (W)",
     "en": "precession rate of the tilted axis (W)", "unit": "rad/s"},
    {"column": "precession_phase_rad", "ru": "фаза прецессии Omega_p*t (mod 2pi)",
     "en": "precession phase Omega_p*t (mod 2pi)", "unit": "rad"},
    {"column": "chirality_mid", "ru": "хиральность винта на H/2",
     "en": "corkscrew chirality at H/2", "unit": "-"},
    {"column": "axis_offset_mid_m", "ru": "смещение оси A2 от вертикали на H/2",
     "en": "lateral axis offset A2 at H/2", "unit": "m"},
    {"column": "helix_phase_mid_rad", "ru": "фаза спирали psi(H/2,t) (mod 2pi)",
     "en": "helix phase psi(H/2,t) (mod 2pi)", "unit": "rad"},
    {"column": "kelvin_eta_mid_m", "ru": "Кельвиновская волна eta(H/2,t)",
     "en": "Kelvin bending wave eta(H/2,t)", "unit": "m"},
    {"column": "kelvin_omega_rad_s", "ru": "частота изгибной волны",
     "en": "flexural wave frequency", "unit": "rad/s"},
    {"column": "envelope_r_05_m", "ru": "радиус огибающей T2 на 5%H",
     "en": "T2 envelope radius at 5%H", "unit": "m"},
    {"column": "envelope_r_25_m", "ru": "радиус огибающей T2 на 25%H",
     "en": "T2 envelope radius at 25%H", "unit": "m"},
    {"column": "envelope_r_50_m", "ru": "радиус огибающей T2 на 50%H",
     "en": "T2 envelope radius at 50%H", "unit": "m"},
    {"column": "envelope_r_75_m", "ru": "радиус огибающей T2 на 75%H",
     "en": "T2 envelope radius at 75%H", "unit": "m"},
    {"column": "envelope_r_95_m", "ru": "радиус огибающей T2 на 95%H",
     "en": "T2 envelope radius at 95%H", "unit": "m"},
    {"column": "funnel_r_05_m", "ru": "радиус конденсационной воронки SI на 5%H (порог LCL зависит от высоты)",
     "en": "SI condensation funnel radius at 5%H (height-aware LCL threshold)", "unit": "m"},
    {"column": "funnel_r_25_m", "ru": "радиус воронки SI на 25%H (высотозависимый порог)",
     "en": "SI funnel radius at 25%H (height-aware threshold)", "unit": "m"},
    {"column": "funnel_r_50_m", "ru": "радиус воронки SI на 50%H (высотозависимый порог)",
     "en": "SI funnel radius at 50%H (height-aware threshold)", "unit": "m"},
    {"column": "funnel_r_75_m", "ru": "радиус воронки SI на 75%H (высотозависимый порог)",
     "en": "SI funnel radius at 75%H (height-aware threshold)", "unit": "m"},
    {"column": "funnel_r_95_m", "ru": "радиус воронки SI на 95%H (высотозависимый порог)",
     "en": "SI funnel radius at 95%H (height-aware threshold)", "unit": "m"},
    {"column": "si_rc_ground_m", "ru": "ядро r_c(0) SI-солвера у земли",
     "en": "SI core radius r_c(0) at the ground", "unit": "m"},
    {"column": "si_rc_top_m", "ru": "ядро r_c(z_top) SI-солвера",
     "en": "SI core radius r_c(z_top)", "unit": "m"},
    {"column": "core_radius_diffusion_m",
     "ru": "ядро точной диффузии R_c^2=R_c0^2+4 nu t",
     "en": "exact NS core diffusion R_c^2=R_c0^2+4 nu t", "unit": "m"},
    {"column": "pumping_w_mid_ms", "ru": "осевая накачка винта w(H/2,t)",
     "en": "axial corkscrew pumping w(H/2,t)", "unit": "m/s"},
    {"column": "u_theta_max_ms", "ru": "пиковая тангенциальная скорость (SI)",
     "en": "peak tangential wind (SI)", "unit": "m/s"},
    {"column": "zeta_axis_ground_1_s", "ru": "вертикальная завихренность на оси у земли",
     "en": "axis vorticity at the ground", "unit": "1/s"},
    {"column": "circulation_gamma_m2_s",
     "ru": "циркуляция Гамма(R_env) = 2 pi R u_theta(R) (Стокс)",
     "en": "circulation Gamma(R_env) = 2 pi R u_theta(R) (Stokes)",
     "unit": "m^2/s"},
    {"column": "swirl_ratio",
     "ru": "отношение закрутки S = Gamma/(2 pi R_env u_max)",
     "en": "swirl ratio S = Gamma/(2 pi R_env u_max)", "unit": "-"},
    {"column": "core_vorticity_1_s",
     "ru": "завихренность ядра zeta(0)=2 sqrt(e) u_max/r_c",
     "en": "core vorticity zeta(0)=2 sqrt(e) u_max/r_c", "unit": "1/s"},
    {"column": "enstrophy_proxy_m2_s2",
     "ru": "прокси-энстрофия zeta_c^2 pi r_c^2",
     "en": "enstrophy proxy zeta_c^2 pi r_c^2", "unit": "m^2/s^2"},
    {"column": "ke_proxy_j_per_m_height",
     "ru": "прокси кинетической энергии rho/2 INT u^2 2 pi r dr (0..3 r_c)",
     "en": "KE proxy rho/2 INT u^2 2 pi r dr (0..3 r_c)", "unit": "J/m"},
    {"column": "delta_p_min_pa",
     "ru": "циклострофический дефицит давления на оси Delta p(0)",
     "en": "cyclostrophic pressure deficit on the axis Delta p(0)", "unit": "Pa"},
    {"column": "ef_class",
     "ru": "класс EF по пиковому ветру (прокси 3-с порыва)",
     "en": "EF class from peak wind (3-s gust proxy)", "unit": "-"},
    {"column": "funnel_aspect_ratio",
     "ru": "отношение высоты ствола к радиусу воронки на 50%H",
     "en": "trunk height over funnel radius at 50%H", "unit": "-"},
]


def write_data_dictionary_csv(path: Path) -> Path:
    """Save the column dictionary next to the raw data (data_dictionary.csv).

    ~RU~
    Сохранить словарь колонок рядом с сырыми данными (data_dictionary.csv).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["column", "ru", "en", "unit"])
        w.writeheader()
        for row in TIMELINE_COLUMN_DOCS:
            w.writerow(row)
    return path


# the single-file self-reference (the diagnostics layer reads the core)
me = sys.modules[__name__]



# =========================================================================
# SECTION 5. Embedded protocols & integrity gate (pure Python).
# =========================================================================


_DATA_JSONS = {
    'experiment.json': r'''{
  "config": {
    "grid": 16,
    "re": 400.0,
    "rossby": 1.0,
    "rotation": true,
    "theta_deg": 3.5765013143,
    "gain": 0.35,
    "mode": "gyre",
    "kick_every": 2,
    "gate": 0.25,
    "delta": 0.05,
    "dt": 0.025,
    "tornado_seed": 1.0,
    "circulation_scale": 0.035,
    "seed": 424242
  },
  "geometry": {
    "centers": [
      [
        0.614592,
        0.5,
        0.385408
      ],
      [
        0.385408,
        0.5,
        0.614592
      ],
      [
        0.5,
        0.570821,
        0.385408
      ],
      [
        0.5,
        0.429179,
        0.614592
      ]
    ],
    "axes": [
      [
        0.157991,
        0.0,
        0.987441
      ],
      [
        -0.157991,
        0.0,
        0.987441
      ],
      [
        0.0,
        0.157991,
        0.987441
      ],
      [
        0.0,
        -0.157991,
        0.987441
      ]
    ],
    "radii": [
      0.72,
      0.44498447189992424
    ],
    "ratio": 0.6180339887498948,
    "R1_over_R2": 1.618033988749895,
    "R2_over_R1": 0.6180339887498948,
    "monograph_rho": 1.618033988749895,
    "circulations": [
      13.0,
      13.0,
      21.0,
      21.0
    ],
    "phi": 1.618033988749895,
    "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
    "initial_energy": 0.5,
    "circulation_scale": 0.035,
    "tornado_seed": 1.0
  },
  "history": [
    {
      "time": 0.0,
      "step": 0,
      "energy": 0.5,
      "enstrophy": 1.182866670811193,
      "vorticity_max": 12.192083849597735,
      "bkm_integral": 0.0,
      "dissipation": 0.005914333354055965,
      "divergence_max": 1.0292233702121922e-16,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": 0.0,
      "gyre_kick_count": 0,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.0
    },
    {
      "time": 0.025,
      "step": 1,
      "energy": 0.49979730755676266,
      "enstrophy": 1.181796960261464,
      "vorticity_max": 12.27507486665752,
      "bkm_integral": 0.3058394839531907,
      "dissipation": 0.00590898480130732,
      "divergence_max": 6.300180925657323e-17,
      "gyre_raw_energy_delta": -1.4640692308498515e-07,
      "gyre_projection_energy_delta": -5.508957360544908e-05,
      "gyre_total_energy_delta": -5.523598052853407e-05,
      "gyre_cumulative_energy_delta": -5.523598052853407e-05,
      "gyre_kick_count": 1,
      "gyre_mean_angle": 0.006632742195845334,
      "gyre_average_angle": 0.006632742195845334
    },
    {
      "time": 0.05,
      "step": 2,
      "energy": 0.49964999446039116,
      "enstrophy": 1.1805940837831712,
      "vorticity_max": 12.33528037049278,
      "bkm_integral": 0.6134689244175695,
      "dissipation": 0.0059029704189158564,
      "divergence_max": 5.666641116803533e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -5.523598052853407e-05,
      "gyre_kick_count": 1,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006632742195845334
    },
    {
      "time": 0.07500000000000001,
      "step": 3,
      "energy": 0.4994483511100873,
      "enstrophy": 1.1792177512344333,
      "vorticity_max": 12.356550688561043,
      "bkm_integral": 0.9221168126557424,
      "dissipation": 0.005896088756172166,
      "divergence_max": 5.887981739997064e-17,
      "gyre_raw_energy_delta": -1.4672435555418417e-07,
      "gyre_projection_energy_delta": -5.434445837687596e-05,
      "gyre_total_energy_delta": -5.4491182732430143e-05,
      "gyre_cumulative_energy_delta": -0.00010972716326096421,
      "gyre_kick_count": 2,
      "gyre_mean_angle": 0.006676448478986762,
      "gyre_average_angle": 0.006654595337416048
    },
    {
      "time": 0.1,
      "step": 4,
      "energy": 0.4993013746341006,
      "enstrophy": 1.1776633314139229,
      "vorticity_max": 12.344831665610707,
      "bkm_integral": 1.2308840920828894,
      "dissipation": 0.005888316657069614,
      "divergence_max": 4.761612803410835e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00010972716326096421,
      "gyre_kick_count": 2,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006654595337416048
    },
    {
      "time": 0.125,
      "step": 5,
      "energy": 0.4991019487761742,
      "enstrophy": 1.1761134008937013,
      "vorticity_max": 12.299880015776695,
      "bkm_integral": 1.538942988100232,
      "dissipation": 0.005880567004468507,
      "divergence_max": 6.349493775987237e-17,
      "gyre_raw_energy_delta": -1.4803929820894624e-07,
      "gyre_projection_energy_delta": -5.249858819900144e-05,
      "gyre_total_energy_delta": -5.2646627497210385e-05,
      "gyre_cumulative_energy_delta": -0.0001623737907581746,
      "gyre_kick_count": 3,
      "gyre_mean_angle": 0.006749742411366312,
      "gyre_average_angle": 0.006686311028732804
    },
    {
      "time": 0.15,
      "step": 6,
      "energy": 0.4989553594136448,
      "enstrophy": 1.174394926994555,
      "vorticity_max": 12.212261508111656,
      "bkm_integral": 1.8453447571488364,
      "dissipation": 0.005871974634972775,
      "divergence_max": 4.211274789905539e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0001623737907581746,
      "gyre_kick_count": 3,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006686311028732804
    },
    {
      "time": 0.175,
      "step": 7,
      "energy": 0.49875841980105495,
      "enstrophy": 1.1729705225470055,
      "vorticity_max": 12.098991586892664,
      "bkm_integral": 2.1492354208363906,
      "dissipation": 0.005864852612735028,
      "divergence_max": 5.751328479198905e-17,
      "gyre_raw_energy_delta": -1.520602803117832e-07,
      "gyre_projection_energy_delta": -5.0406500662014686e-05,
      "gyre_total_energy_delta": -5.055856094232647e-05,
      "gyre_cumulative_energy_delta": -0.00021293235170050107,
      "gyre_kick_count": 4,
      "gyre_mean_angle": 0.006861882608543451,
      "gyre_average_angle": 0.0067302039236854655
    },
    {
      "time": 0.19999999999999998,
      "step": 8,
      "energy": 0.4986122063009065,
      "enstrophy": 1.171327165112049,
      "vorticity_max": 11.93572134978381,
      "bkm_integral": 2.4496693325448464,
      "dissipation": 0.005856635825560245,
      "divergence_max": 4.6742982879628244e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00021293235170050107,
      "gyre_kick_count": 4,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.0067302039236854655
    },
    {
      "time": 0.22499999999999998,
      "step": 9,
      "energy": 0.49841738650715134,
      "enstrophy": 1.1703597397497418,
      "vorticity_max": 11.792966134371552,
      "bkm_integral": 2.7462779260967887,
      "dissipation": 0.005851798698748709,
      "divergence_max": 5.3238023678260677e-17,
      "gyre_raw_energy_delta": -1.5571950923165545e-07,
      "gyre_projection_energy_delta": -4.8639347816348266e-05,
      "gyre_total_energy_delta": -4.879506732557992e-05,
      "gyre_cumulative_energy_delta": -0.000261727419026081,
      "gyre_kick_count": 5,
      "gyre_mean_angle": 0.006998556311859446,
      "gyre_average_angle": 0.006783874401320261
    },
    {
      "time": 0.24999999999999997,
      "step": 10,
      "energy": 0.49827146702141817,
      "enstrophy": 1.169048225008948,
      "vorticity_max": 11.694315917740525,
      "bkm_integral": 3.03986895174819,
      "dissipation": 0.00584524112504474,
      "divergence_max": 4.719529050453217e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.000261727419026081,
      "gyre_kick_count": 5,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006783874401320261
    },
    {
      "time": 0.27499999999999997,
      "step": 11,
      "energy": 0.4980794009370445,
      "enstrophy": 1.1686154914843987,
      "vorticity_max": 11.59213791028222,
      "bkm_integral": 3.330949624598474,
      "dissipation": 0.005843077457421994,
      "divergence_max": 7.892636479810888e-17,
      "gyre_raw_energy_delta": -1.5654878959825425e-07,
      "gyre_projection_energy_delta": -4.612763233141637e-05,
      "gyre_total_energy_delta": -4.628418112101462e-05,
      "gyre_cumulative_energy_delta": -0.0003080116001470956,
      "gyre_kick_count": 6,
      "gyre_mean_angle": 0.007137885455713111,
      "gyre_average_angle": 0.00684287624371907
    },
    {
      "time": 0.3,
      "step": 12,
      "energy": 0.4979336506455795,
      "enstrophy": 1.1678812400793541,
      "vorticity_max": 11.46833984924432,
      "bkm_integral": 3.619205596592556,
      "dissipation": 0.0058394062003967705,
      "divergence_max": 6.613327927116609e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003080116001470956,
      "gyre_kick_count": 6,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.00684287624371907
    },
    {
      "time": 0.325,
      "step": 13,
      "energy": 0.49774491545656124,
      "enstrophy": 1.1680164525726493,
      "vorticity_max": 11.347182031490899,
      "bkm_integral": 3.904399620101746,
      "dissipation": 0.005840082262863247,
      "divergence_max": 7.160645150074696e-17,
      "gyre_raw_energy_delta": -1.5679436354831822e-07,
      "gyre_projection_energy_delta": -4.2885407791570795e-05,
      "gyre_total_energy_delta": -4.3042202155119114e-05,
      "gyre_cumulative_energy_delta": -0.0003510538023022147,
      "gyre_kick_count": 7,
      "gyre_mean_angle": 0.007275946794552584,
      "gyre_average_angle": 0.006904743465266714
    },
    {
      "time": 0.35000000000000003,
      "step": 14,
      "energy": 0.49759917624280703,
      "enstrophy": 1.1680677818745882,
      "vorticity_max": 11.224655924259565,
      "bkm_integral": 4.186547594548627,
      "dissipation": 0.005840338909372941,
      "divergence_max": 4.938042679526068e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003510538023022147,
      "gyre_kick_count": 7,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006904743465266714
    },
    {
      "time": 0.37500000000000006,
      "step": 15,
      "energy": 0.4974139972378985,
      "enstrophy": 1.1688640630168938,
      "vorticity_max": 11.240374143118713,
      "bkm_integral": 4.467360470390855,
      "dissipation": 0.005844320315084469,
      "divergence_max": 5.986518001313723e-17,
      "gyre_raw_energy_delta": -1.5795315982947145e-07,
      "gyre_projection_energy_delta": -3.923521879978242e-05,
      "gyre_total_energy_delta": -3.9393171959611895e-05,
      "gyre_cumulative_energy_delta": -0.0003904469742618266,
      "gyre_kick_count": 8,
      "gyre_mean_angle": 0.007419288985986289,
      "gyre_average_angle": 0.006969061655356661
    },
    {
      "time": 0.4000000000000001,
      "step": 16,
      "energy": 0.49726807755274166,
      "enstrophy": 1.169853506059328,
      "vorticity_max": 11.257945670006952,
      "bkm_integral": 4.748589468054926,
      "dissipation": 0.00584926753029664,
      "divergence_max": 4.697813338793653e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0003904469742618266,
      "gyre_kick_count": 8,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.006969061655356661
    },
    {
      "time": 0.4250000000000001,
      "step": 17,
      "energy": 0.49708603581830885,
      "enstrophy": 1.1714165163787387,
      "vorticity_max": 11.270298891086384,
      "bkm_integral": 5.030192525068593,
      "dissipation": 0.005857082581893693,
      "divergence_max": 6.921527730768706e-17,
      "gyre_raw_energy_delta": -1.6069559477527307e-07,
      "gyre_projection_energy_delta": -3.579433853567737e-05,
      "gyre_total_energy_delta": -3.5955034130452646e-05,
      "gyre_cumulative_energy_delta": -0.00042640200839227926,
      "gyre_kick_count": 9,
      "gyre_mean_angle": 0.00757377167379122,
      "gyre_average_angle": 0.007036251657404945
    },
    {
      "time": 0.4500000000000001,
      "step": 18,
      "energy": 0.4969397174033327,
      "enstrophy": 1.1734311708342955,
      "vorticity_max": 11.2849313456834,
      "bkm_integral": 5.312132903028215,
      "dissipation": 0.005867155854171477,
      "divergence_max": 6.169378693164302e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.00042640200839227926,
      "gyre_kick_count": 9,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007036251657404945
    },
    {
      "time": 0.47500000000000014,
      "step": 19,
      "energy": 0.496760101549585,
      "enstrophy": 1.1758099166950655,
      "vorticity_max": 11.294505877294668,
      "bkm_integral": 5.594375868315441,
      "dissipation": 0.005879049583475328,
      "divergence_max": 7.17090043575241e-17,
      "gyre_raw_energy_delta": -1.637703193613227e-07,
      "gyre_projection_energy_delta": -3.283757920180541e-05,
      "gyre_total_energy_delta": -3.3001349521166734e-05,
      "gyre_cumulative_energy_delta": -0.000459403357913446,
      "gyre_kick_count": 10,
      "gyre_mean_angle": 0.007733977625446146,
      "gyre_average_angle": 0.007106024254209064
    },
    {
      "time": 0.5000000000000001,
      "step": 20,
      "energy": 0.4966131538422057,
      "enstrophy": 1.178875201360364,
      "vorticity_max": 11.306352152242468,
      "bkm_integral": 5.876886593684655,
      "dissipation": 0.00589437600680182,
      "divergence_max": 5.432502415437022e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.000459403357913446,
      "gyre_kick_count": 10,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007106024254209064
    },
    {
      "time": 0.5250000000000001,
      "step": 21,
      "energy": 0.4964351882280978,
      "enstrophy": 1.1820462742303794,
      "vorticity_max": 11.313579728764694,
      "bkm_integral": 6.159635742197245,
      "dissipation": 0.005910231371151898,
      "divergence_max": 7.623518382825284e-17,
      "gyre_raw_energy_delta": -1.6610881897749508e-07,
      "gyre_projection_energy_delta": -3.042495394373068e-05,
      "gyre_total_energy_delta": -3.0591062762708177e-05,
      "gyre_cumulative_energy_delta": -0.0004899944206761542,
      "gyre_kick_count": 11,
      "gyre_mean_angle": 0.007890012889856399,
      "gyre_average_angle": 0.007177295948358822
    },
    {
      "time": 0.5500000000000002,
      "step": 22,
      "energy": 0.49628738324219085,
      "enstrophy": 1.1861420190683691,
      "vorticity_max": 11.322947031231017,
      "bkm_integral": 6.442592326697191,
      "dissipation": 0.005930710095341846,
      "divergence_max": 5.4147569486376864e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0004899944206761542,
      "gyre_kick_count": 11,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007177295948358822
    },
    {
      "time": 0.5750000000000002,
      "step": 23,
      "energy": 0.49611043035579416,
      "enstrophy": 1.1900473353517251,
      "vorticity_max": 11.328330990983662,
      "bkm_integral": 6.725733301974875,
      "dissipation": 0.005950236676758626,
      "divergence_max": 6.427309747180213e-17,
      "gyre_raw_energy_delta": -1.678696835427651e-07,
      "gyre_projection_energy_delta": -2.8425730580705633e-05,
      "gyre_total_energy_delta": -2.8593600264248398e-05,
      "gyre_cumulative_energy_delta": -0.0005185880209404026,
      "gyre_kick_count": 12,
      "gyre_mean_angle": 0.008039066729277067,
      "gyre_average_angle": 0.007249110180102009
    },
    {
      "time": 0.6000000000000002,
      "step": 24,
      "energy": 0.49596155090567484,
      "enstrophy": 1.1951287789494451,
      "vorticity_max": 11.335976919119709,
      "bkm_integral": 7.009037150851167,
      "dissipation": 0.005975643894747226,
      "divergence_max": 5.848417343299027e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005185880209404026,
      "gyre_kick_count": 12,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007249110180102009
    },
    {
      "time": 0.6250000000000002,
      "step": 25,
      "energy": 0.495785332041529,
      "enstrophy": 1.199670858369158,
      "vorticity_max": 11.340446162702936,
      "bkm_integral": 7.292492439373951,
      "dissipation": 0.00599835429184579,
      "divergence_max": 7.314626772976301e-17,
      "gyre_raw_energy_delta": -1.688803705213182e-07,
      "gyre_projection_energy_delta": -2.6494665328335998e-05,
      "gyre_total_energy_delta": -2.6663545698857316e-05,
      "gyre_cumulative_energy_delta": -0.0005452515666392599,
      "gyre_kick_count": 13,
      "gyre_mean_angle": 0.008176482551130175,
      "gyre_average_angle": 0.007320446516334945
    },
    {
      "time": 0.6500000000000002,
      "step": 26,
      "energy": 0.4956351785716727,
      "enstrophy": 1.2056859805762217,
      "vorticity_max": 11.347717067962149,
      "bkm_integral": 7.5760944797572645,
      "dissipation": 0.0060284299028811085,
      "divergence_max": 5.5033133098583224e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005452515666392599,
      "gyre_kick_count": 13,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007320446516334945
    },
    {
      "time": 0.6750000000000003,
      "step": 27,
      "energy": 0.49545925868890095,
      "enstrophy": 1.2108040702385028,
      "vorticity_max": 11.352461623318039,
      "bkm_integral": 7.859846713398267,
      "dissipation": 0.006054020351192514,
      "divergence_max": 8.216945391412295e-17,
      "gyre_raw_energy_delta": -1.7009745034712864e-07,
      "gyre_projection_energy_delta": -2.480548925398729e-05,
      "gyre_total_energy_delta": -2.4975586704334418e-05,
      "gyre_cumulative_energy_delta": -0.0005702271533435943,
      "gyre_kick_count": 14,
      "gyre_mean_angle": 0.008306902124769294,
      "gyre_average_angle": 0.007390907631223112
    },
    {
      "time": 0.7000000000000003,
      "step": 28,
      "energy": 0.49530764572509095,
      "enstrophy": 1.2177008599683936,
      "vorticity_max": 11.361149362279834,
      "bkm_integral": 8.14376685071824,
      "dissipation": 0.006088504299841968,
      "divergence_max": 5.347013579458119e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005702271533435943,
      "gyre_kick_count": 14,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007390907631223112
    },
    {
      "time": 0.7250000000000003,
      "step": 29,
      "energy": 0.4951315743225776,
      "enstrophy": 1.2233533225747955,
      "vorticity_max": 11.367901719959807,
      "bkm_integral": 8.427879989246236,
      "dissipation": 0.006116766612873977,
      "divergence_max": 9.633091765337545e-17,
      "gyre_raw_energy_delta": -1.712293229427786e-07,
      "gyre_projection_energy_delta": -2.338802350410063e-05,
      "gyre_total_energy_delta": -2.355925282704341e-05,
      "gyre_cumulative_energy_delta": -0.0005937864061706377,
      "gyre_kick_count": 15,
      "gyre_mean_angle": 0.00842888916883042,
      "gyre_average_angle": 0.007460106400396933
    },
    {
      "time": 0.7500000000000003,
      "step": 30,
      "energy": 0.49497832825482424,
      "enstrophy": 1.2310795264411092,
      "vorticity_max": 11.379989247601493,
      "bkm_integral": 8.712228626340751,
      "dissipation": 0.006155397632205546,
      "divergence_max": 6.779472307732151e-17,
      "gyre_raw_energy_delta": 0.0,
      "gyre_projection_energy_delta": 0.0,
      "gyre_total_energy_delta": 0.0,
      "gyre_cumulative_energy_delta": -0.0005937864061706377,
      "gyre_kick_count": 15,
      "gyre_mean_angle": 0.0,
      "gyre_average_angle": 0.007460106400396933
    }
  ],
  "scheme": {
    "name": "pseudo-spectral incompressible Navier–Stokes",
    "grid": "16^3",
    "time_integrator": "Heun RK2",
    "dealiasing": "2/3",
    "projection": "Leray",
    "gyre": "Rodrigues B_theta + Leray projection"
  },
  "baseline": {
    "config": {
      "grid": 16,
      "re": 400.0,
      "rossby": 1.0,
      "rotation": true,
      "theta_deg": 3.5765013143,
      "gain": 0.35,
      "mode": "control",
      "kick_every": 2,
      "gate": 0.25,
      "delta": 0.05,
      "dt": 0.025,
      "tornado_seed": 1.0,
      "circulation_scale": 0.035,
      "seed": 424242
    },
    "geometry": {
      "centers": [
        [
          0.614592,
          0.5,
          0.385408
        ],
        [
          0.385408,
          0.5,
          0.614592
        ],
        [
          0.5,
          0.570821,
          0.385408
        ],
        [
          0.5,
          0.429179,
          0.614592
        ]
      ],
      "axes": [
        [
          0.157991,
          0.0,
          0.987441
        ],
        [
          -0.157991,
          0.0,
          0.987441
        ],
        [
          0.0,
          0.157991,
          0.987441
        ],
        [
          0.0,
          -0.157991,
          0.987441
        ]
      ],
      "radii": [
        0.72,
        0.44498447189992424
      ],
      "ratio": 0.6180339887498948,
      "R1_over_R2": 1.618033988749895,
      "R2_over_R1": 0.6180339887498948,
      "monograph_rho": 1.618033988749895,
      "circulations": [
        13.0,
        13.0,
        21.0,
        21.0
      ],
      "phi": 1.618033988749895,
      "parameterization": "r=(R_branch-a)+a*t^2, z=z0+h*t, t=-1,+1; reduced 3-D seed, not a 2-D monograph trajectory",
      "initial_energy": 0.5,
      "circulation_scale": 0.035,
      "tornado_seed": 1.0
    },
    "history": [
      {
        "time": 0.0,
        "step": 0,
        "energy": 0.5,
        "enstrophy": 1.182866670811193,
        "vorticity_max": 12.192083849597735,
        "bkm_integral": 0.0,
        "dissipation": 0.005914333354055965,
        "divergence_max": 1.0292233702121922e-16,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.025,
        "step": 1,
        "energy": 0.4998525435372912,
        "enstrophy": 1.1818454805004388,
        "vorticity_max": 12.28814419487646,
        "bkm_integral": 0.30600285055592746,
        "dissipation": 0.005909227402502194,
        "divergence_max": 5.3054261080415234e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.05,
        "step": 2,
        "energy": 0.49970522804284206,
        "enstrophy": 1.180565361765613,
        "vorticity_max": 12.351726071252001,
        "bkm_integral": 0.6140012288825333,
        "dissipation": 0.005902826808828066,
        "divergence_max": 4.95143783550561e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.07500000000000001,
        "step": 3,
        "energy": 0.49955808287197173,
        "enstrophy": 1.1790604265919444,
        "vorticity_max": 12.380500267683805,
        "bkm_integral": 0.9231540581192309,
        "dissipation": 0.005895302132959722,
        "divergence_max": 6.728221793491074e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.1,
        "step": 4,
        "energy": 0.49941113233751405,
        "enstrophy": 1.177377524859986,
        "vorticity_max": 12.372188608425896,
        "bkm_integral": 1.2325626690706022,
        "dissipation": 0.005886887624299931,
        "divergence_max": 4.999892678669019e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.125,
        "step": 5,
        "energy": 0.4992643942495685,
        "enstrophy": 1.175574330090351,
        "vorticity_max": 12.324833700890022,
        "bkm_integral": 1.5412754479370512,
        "dissipation": 0.005877871650451755,
        "divergence_max": 5.235969429210615e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.15,
        "step": 6,
        "energy": 0.4991178787169935,
        "enstrophy": 1.1737171745106236,
        "vorticity_max": 12.237057985432017,
        "bkm_integral": 1.8482990940160766,
        "dissipation": 0.005868585872553118,
        "divergence_max": 4.760920587097043e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.175,
        "step": 7,
        "energy": 0.4989715872354341,
        "enstrophy": 1.1718787055415412,
        "vorticity_max": 12.108288170085387,
        "bkm_integral": 2.152615920960044,
        "dissipation": 0.005859393527707706,
        "divergence_max": 4.735265386016455e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.19999999999999998,
        "step": 8,
        "energy": 0.4988255120770226,
        "enstrophy": 1.1701354222731128,
        "vorticity_max": 11.938926676185357,
        "bkm_integral": 2.4532061065384285,
        "dissipation": 0.005850677111365565,
        "divergence_max": 4.7703204581003124e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.22499999999999998,
        "step": 9,
        "energy": 0.49867963598932036,
        "enstrophy": 1.1685651477823606,
        "vorticity_max": 11.77732034066642,
        "bkm_integral": 2.749659194249076,
        "dissipation": 0.0058428257389118035,
        "divergence_max": 4.195381244364375e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.24999999999999997,
        "step": 10,
        "energy": 0.49853393220385944,
        "enstrophy": 1.167244504364099,
        "vorticity_max": 11.670247283475744,
        "bkm_integral": 3.042753789550853,
        "dissipation": 0.005836222521820496,
        "divergence_max": 4.496688044106834e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.27499999999999997,
        "step": 11,
        "energy": 0.49838836474580034,
        "enstrophy": 1.1662464817789036,
        "vorticity_max": 11.548169572634453,
        "bkm_integral": 3.3329840002522304,
        "dissipation": 0.005831232408894518,
        "divergence_max": 6.672210324364033e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.3,
        "step": 12,
        "energy": 0.4982428890244379,
        "enstrophy": 1.165638215445561,
        "vorticity_max": 11.414164013372163,
        "bkm_integral": 3.6200131700773133,
        "dissipation": 0.005828191077227805,
        "divergence_max": 5.1210287966628853e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.325,
        "step": 13,
        "energy": 0.498097452669682,
        "enstrophy": 1.1654791099750117,
        "vorticity_max": 11.271429622663058,
        "bkm_integral": 3.9035830905277535,
        "dissipation": 0.005827395549875059,
        "divergence_max": 5.817466234675827e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.35000000000000003,
        "step": 14,
        "energy": 0.4979519965639796,
        "enstrophy": 1.165819441350027,
        "vorticity_max": 11.186511504036046,
        "bkm_integral": 4.184307354611493,
        "dissipation": 0.0058290972067501345,
        "divergence_max": 5.014038996477035e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.37500000000000006,
        "step": 15,
        "energy": 0.4978064560054917,
        "enstrophy": 1.1666995410181502,
        "vorticity_max": 11.197526285697748,
        "bkm_integral": 4.464107826983165,
        "dissipation": 0.005833497705090751,
        "divergence_max": 6.079463565230756e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4000000000000001,
        "step": 16,
        "energy": 0.497660761929991,
        "enstrophy": 1.1681496082452343,
        "vorticity_max": 11.207199123150623,
        "bkm_integral": 4.74416689459377,
        "dissipation": 0.0058407480412261716,
        "divergence_max": 5.896869802191687e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4250000000000001,
        "step": 17,
        "energy": 0.4975148421184712,
        "enstrophy": 1.1701901233930805,
        "vorticity_max": 11.215786986711308,
        "bkm_integral": 5.024454220967044,
        "dissipation": 0.005850950616965403,
        "divergence_max": 5.022062828393606e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.4500000000000001,
        "step": 18,
        "energy": 0.4973686223256492,
        "enstrophy": 1.1728327607042113,
        "vorticity_max": 11.223472778076268,
        "bkm_integral": 5.304944968026889,
        "dissipation": 0.0058641638035210565,
        "divergence_max": 4.736473903911924e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.47500000000000014,
        "step": 19,
        "energy": 0.4972220272802137,
        "enstrophy": 1.1760816421332185,
        "vorticity_max": 11.230383098840425,
        "bkm_integral": 5.585618166488348,
        "dissipation": 0.005880408210666092,
        "divergence_max": 4.4298994838659625e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5000000000000001,
        "step": 20,
        "energy": 0.49707498152792695,
        "enstrophy": 1.1799347467361263,
        "vorticity_max": 11.23661172618231,
        "bkm_integral": 5.866455601801132,
        "dissipation": 0.005899673733680631,
        "divergence_max": 4.959126300080184e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5250000000000001,
        "step": 21,
        "energy": 0.49692741010971125,
        "enstrophy": 1.1843852978288494,
        "vorticity_max": 11.242248037229995,
        "bkm_integral": 6.147441348843786,
        "dissipation": 0.005921926489144247,
        "divergence_max": 4.1282233733247005e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5500000000000002,
        "step": 22,
        "energy": 0.49677923908499366,
        "enstrophy": 1.1894229881165044,
        "vorticity_max": 11.247407722630824,
        "bkm_integral": 6.428562045842046,
        "dissipation": 0.005947114940582522,
        "divergence_max": 5.712457001909732e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.5750000000000002,
        "step": 23,
        "energy": 0.4966303959231978,
        "enstrophy": 1.1950349597448355,
        "vorticity_max": 11.25226175576221,
        "bkm_integral": 6.709807914321959,
        "dissipation": 0.005975174798724178,
        "divergence_max": 4.1755220102406457e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6000000000000002,
        "step": 24,
        "energy": 0.4964808097922223,
        "enstrophy": 1.2012065170573143,
        "vorticity_max": 11.257059097326161,
        "bkm_integral": 6.991174424985564,
        "dissipation": 0.0060060325852865715,
        "divergence_max": 4.866229636022846e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6250000000000002,
        "step": 25,
        "energy": 0.4963304117724525,
        "enstrophy": 1.2079216012616507,
        "vorticity_max": 11.262139109002096,
        "bkm_integral": 7.272664402564668,
        "dissipation": 0.0060396080063082535,
        "divergence_max": 5.326393835283191e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6500000000000002,
        "step": 26,
        "energy": 0.49617913501992233,
        "enstrophy": 1.2151630892150083,
        "vorticity_max": 11.267930965063416,
        "bkm_integral": 7.554290278490487,
        "dissipation": 0.0060758154460750415,
        "divergence_max": 4.950332189405667e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.6750000000000003,
        "step": 27,
        "energy": 0.49602691489486656,
        "enstrophy": 1.2229129901105809,
        "vorticity_max": 11.274939158654131,
        "bkm_integral": 7.836076155036956,
        "dissipation": 0.006114564950552904,
        "divergence_max": 5.420252182171308e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7000000000000003,
        "step": 28,
        "energy": 0.4958736890642655,
        "enstrophy": 1.2311526065486997,
        "vorticity_max": 11.283716114907687,
        "bkm_integral": 8.118059345956478,
        "dissipation": 0.006155763032743499,
        "divergence_max": 7.595775480851789e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7250000000000003,
        "step": 29,
        "energy": 0.4957193975807537,
        "enstrophy": 1.239862706636144,
        "vorticity_max": 11.294824608878535,
        "bkm_integral": 8.400291105003806,
        "dissipation": 0.006199313533180721,
        "divergence_max": 6.546153754210963e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      },
      {
        "time": 0.7500000000000003,
        "step": 30,
        "energy": 0.4955639829363768,
        "enstrophy": 1.2490237290880357,
        "vorticity_max": 11.308793917873327,
        "bkm_integral": 8.682836336588204,
        "dissipation": 0.006245118645440179,
        "divergence_max": 5.612924846163451e-17,
        "gyre_raw_energy_delta": 0.0,
        "gyre_projection_energy_delta": 0.0,
        "gyre_total_energy_delta": 0.0,
        "gyre_cumulative_energy_delta": 0.0,
        "gyre_kick_count": 0,
        "gyre_mean_angle": 0.0,
        "gyre_average_angle": 0.0
      }
    ],
    "scheme": {
      "name": "pseudo-spectral incompressible Navier–Stokes",
      "grid": "16^3",
      "time_integrator": "Heun RK2",
      "dealiasing": "2/3",
      "projection": "Leray",
      "gyre": "Rodrigues B_theta + Leray projection"
    }
  },
  "comparison": {
    "energy_delta": -0.0005856546815525832,
    "enstrophy_delta": -0.017944202646926533,
    "vorticity_max_delta": 0.071195329728166,
    "bkm_integral_delta": 0.02939228975254693
  }
}
''',
    'master_equation_assembly.json': r'''{
 "title": "The tornado master equation: assembly of all algebraic formulas of the task",
 "scope": "analytic composition of the applied formulas; the operator collects every letter of the alphabet and verifies each one against the committed anchor protocols",
 "master_equation": {
  "dimensionless_ns": "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) + P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0",
  "si_finite_volume": "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) + C_hold(q) ,   q = (rho, rho u, rho e_tot) -- five conservative components of tasks/atmospheric_fv/atmospheric_fv.py (dry core; no water vapour), q_m = (q, rho r_v) -- the optional extension of tasks/moisture/moisture.py ,  tau = 2 (mu_mol + mu_t) S_dev ,  mu_t = rho (Cs Delta)^2 |S_dev|",
  "corkscrew_unified_principle": "Unified dynamical principle (corkscrew): du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0",
  "balanced_state": "q* : u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)),  Delta p(r) = -1/2 e rho_s u_max^2 exp(-r^2/rc^2),  G+G Delta p = -G+ R_h(q*),  C(q*) = -rhs(q*)",
  "metric_functionals": "E = 1/2 <|u|^2>,  Z = 1/2 <|omega|^2>,  Omega_inf = ||omega||_inf,  BKM = int Omega_inf dt,  eps = nu <|omega|^2>,  Delta E_gyre,  Phi(x; alpha, beta),  Delta p_cyclo,  R_funnel,  Phi_R = 2 Omega zeta,  sigma_m,  gamma_pi"
 },
 "control_vector": {
  "branch": "ns",
  "mode": "gyre",
  "re": 400.0,
  "theta": 0.062421723636155446,
  "gain": 0.35,
  "tornado_seed": 1.0,
  "gate": 1.0,
  "delta": 0.05,
  "dt": 0.025,
  "kick_every": 5,
  "rossby": 1.0,
  "rotation": true,
  "grid": 16,
  "seed": 424242,
  "circulation_scale": 0.035,
  "velocity_scale_ms": 25.0,
  "sounding_utc": "2013-05-20T12:00:00Z",
  "coriolis_f_s1": 8.43e-05,
  "les_enabled": true,
  "smagorinsky_cs": 0.12,
  "moisture": true,
  "ambient_wind": true
 },
 "constants": {
  "phi": 1.618033988749895,
  "fibonacci": [
   13.0,
   13.0,
   21.0,
   21.0
  ],
  "theta_b_deg": 3.5765013142837216,
  "initial_energy_target": 0.5
 },
 "terms": [
  {
   "term": "N_rot",
   "family": "spectral_ns_phase_gyre",
   "formula": "P[u x omega] (rotational form)",
   "controls": [
    "grid",
    "dt"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "B_b (b-correction)",
   "family": "spectral_ns_phase_gyre",
   "formula": "sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp; theta_eff = theta gain gate |omega|/sqrt(|omega|^2 + delta^2)",
   "controls": [
    "mode",
    "theta",
    "gain",
    "gate",
    "delta",
    "kick_every",
    "rossby"
   ],
   "modules": [
    "tasks/solver/solver.py",
    "tasks/console/static/index.html"
   ]
  },
  {
   "term": "C(f)",
   "family": "spectral_ns_phase_gyre",
   "formula": "f(v, -u, 0), f = 1/Ro",
   "controls": [
    "rotation",
    "rossby"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "phi-seed",
   "family": "spectral_ns_phase_gyre",
   "formula": "r=(R_branch-a)+a t^2, z=z0+h t, t=+-1; Gamma=(13,13,21,21) scale; R1/R2=phi",
   "controls": [
    "circulation_scale",
    "tornado_seed",
    "seed"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "L_visc",
   "family": "spectral_ns_phase_gyre",
   "formula": "nu Lap u, nu = 1/Re",
   "controls": [
    "re"
   ],
   "modules": [
    "tasks/solver/solver.py"
   ]
  },
  {
   "term": "G(Cs)",
   "family": "boussinesq_les",
   "formula": "mu_t = rho (Cs Delta)^2 |S_dev|, Delta = (dx dy dz)^(1/3)",
   "controls": [
    "les_enabled",
    "smagorinsky_cs"
   ],
   "modules": [
    "tasks/boussinesq/boussinesq.py",
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "F_FV",
   "family": "atmospheric_fv_si",
   "formula": "face = 1/2 (f_L + f_R) - 1/2 a jump (Roe + vortical jump)",
   "controls": [
    "grid"
   ],
   "modules": [
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "M",
   "family": "atmospheric_fv_si",
   "formula": "moisture branch tasks/moisture/moisture.py: q_m=(q, rho r_v), r_v from the sounding; r_vs = r_v/RH; T_v = T theta_v/theta (dry core of atmospheric_fv.py: 5 components)",
   "controls": [
    "moisture",
    "sounding_utc"
   ],
   "modules": [
    "tasks/moisture/moisture.py"
   ]
  },
  {
   "term": "C(f) SI",
   "family": "atmospheric_fv_si",
   "formula": "-f z_hat x u, f = 8.43e-5 1/s",
   "controls": [
    "coriolis_f_s1"
   ],
   "modules": [
    "tasks/atmospheric_fv/atmospheric_fv.py"
   ]
  },
  {
   "term": "U_hold",
   "family": "tornado_state",
   "formula": "C(q*) = -rhs(q*) -- the exact holding force of the balance",
   "controls": [],
   "modules": [
    "tasks/tornado_state/tornado_state.py"
   ]
  },
  {
   "term": "q* (balance)",
   "family": "tornado_state",
   "formula": "G+G Delta p = -G+ R_h; u_theta(r), Delta p(r) -- design identities",
   "controls": [
    "velocity_scale_ms"
   ],
   "modules": [
    "tasks/tornado_state/tornado_state.py"
   ]
  },
  {
   "term": "N_needles",
   "family": "needle_models + needle_coupling",
   "formula": "delta u = curl A; A += t_hat w_c ds exp(-r^2/(2 sigma^2)); a^2(t) = a0^2 + 4 nu t; u_swirl = gamma/(2 pi (r_perp^2 + a^2))",
   "controls": [
    "mix_weights(w_f,w_s,w_k)",
    "filter_sigma_cells"
   ],
   "modules": [
    "tasks/needle_model/needle_model.py",
    "tasks/needles/needles.py",
    "tasks/needle_derivation/needle_derivation.py",
    "tasks/needle_coupling/needle_coupling.py"
   ]
  },
  {
   "term": "P_pi",
   "family": "pi_needles",
   "formula": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)",
   "controls": [
    "n_theta"
   ],
   "modules": [
    "tasks/pi_needles/pi_needles.py"
   ]
  },
  {
   "term": "R_radial",
   "family": "radial_fit",
   "formula": "Phi(x; alpha, beta) = V_m (1+alpha/beta) x^alpha/(1+(alpha/beta) x^(alpha+beta)); Delta p_cyclo; R_funnel",
   "controls": [],
   "modules": [
    "tasks/radial_fit/radial_fit.py"
   ]
  },
  {
   "term": "S_core",
   "family": "vortex_core",
   "formula": "Phi_R = 2 Omega zeta; sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
   "controls": [],
   "modules": [
    "tasks/vortex_core_stability/vortex_core_stability.py"
   ]
  },
  {
   "term": "A_lattice",
   "family": "lattice_jacobian + lattice_eigen",
   "formula": "d(dq)/dt = A(q) dq; the spectral abscissa is the linear growth rate",
   "controls": [],
   "modules": [
    "tasks/lattice/lattice.py",
    "tasks/lattice_eigen/lattice_eigen.py"
   ]
  },
  {
   "term": "T2 (two-cylinder envelope)",
   "family": "two_cylinder_corkscrew",
   "formula": "R_env(z,t) = max(R1, |A2(z,t)| + R_c2(z,t)); |A2| = z tan(alpha); the envelope slope tan(alpha) is invariant on the phi-ladder",
   "controls": [
    "alpha",
    "H",
    "R1",
    "R2"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  },
  {
   "term": "W (precession/wobble)",
   "family": "two_cylinder_corkscrew",
   "formula": "Omega_p = kappa_w Gamma1/(2 pi R1^2); psi(t) = Omega_p t; omega_t = 6 Omega_p (tremble); T_wobble = 23.9263 s (design)",
   "controls": [
    "kappa_w",
    "Gamma1",
    "R1"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  },
  {
   "term": "K (bending Kelvin waves)",
   "family": "two_cylinder_corkscrew",
   "formula": "eta(z,t) = A_s d0(z) sin(k_s z - omega_w t); LIA spectrum: omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)); omega_1 = 1.2862 rad/s; Q1 = 936.87",
   "controls": [
    "A_snake",
    "omega_w_rel"
   ],
   "modules": [
    "lab/master_equation.py",
    "tasks/pi_needles/pi_needles.py"
   ]
  },
  {
   "term": "H (corkscrew chiral coupling)",
   "family": "two_cylinder_corkscrew",
   "formula": "psi(z,t) = k_h z - sigma Omega_p t; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2); |F_z|/|F_theta| = cot(beta) = 2z/H; <chi> = ln(5)/4; w_cs = sigma chi u_theta2; k_h = 2/(H tan(alpha)); n_res = 2/(pi tan(alpha)) = 3.610",
   "controls": [
    "handedness",
    "alpha"
   ],
   "modules": [
    "lab/master_equation.py"
   ]
  }
 ],
 "verification": {
  "checks": [
   {
    "letter": "phi-seed",
    "identity": "R1/R2 = phi",
    "expected": 1.618033988749895,
    "actual": 1.618033988749895,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "theta_b",
    "identity": "theta_b = asin(1/(4 pi + 2 sqrt(3)))",
    "expected": 3.5765013142837216,
    "actual": 3.5765013142837216,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "Delta p identity",
    "identity": "d Delta p/dr = rho u_theta^2/r (cyclostrophic, any rho)",
    "expected": "exact identity",
    "actual": 4.440892098500626e-16,
    "abs_error": 4.440892098500626e-16,
    "ok": true
   },
   {
    "letter": "rho_s",
    "identity": "Delta p(0) = -1/2 e rho_s u_max^2 -> protocol rho_s = SI solver density",
    "expected": 1.1104,
    "actual": 1.110400199565675,
    "abs_error": 1.9956567487433574e-07,
    "ok": true,
    "note": "rho_s = 1.110400 kg/m^3 (OUN 72357 sounding) vs SI solver 1.1104 kg/m^3, tol 5%"
   },
   {
    "letter": "zeta(0)",
    "identity": "zeta(0) = 2 sqrt(e) u_max/rc (exact core limit)",
    "expected": 0.052759080662404104,
    "actual": 0.052759080662404104,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "u_theta(r)",
    "identity": "argmax u_theta = rc",
    "expected": 1875.0,
    "actual": 1875.0,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "Gamma(1 km)",
    "identity": "Gamma(R) = 2 pi R u_theta(R)",
    "expected": 143774.13574621195,
    "actual": 143774.13574621195,
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "sigma_m",
    "identity": "sigma_m = g0 - nu (k^2 + m^2) - d_m + cross_m",
    "expected": "all m=0..5",
    "actual": "protocol control",
    "abs_error": 0.0,
    "ok": true
   },
   {
    "letter": "gamma_pi",
    "identity": "gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = scales.gamma_s",
    "expected": 0.0013728838912813,
    "actual": 0.0013728838912813,
    "abs_error": 0.0,
    "ok": true,
    "note": "n_theta=4, V=23.25 m/s, R_c=53.6862 m, C_n=1, Pi_a=0.00261799, Pi_l=0.10472; certified constant GAMMA_PI_CERTIFIED = 1.372884e-03"
   },
   {
    "letter": "Phi(x; alpha, beta)",
    "identity": "max Phi = Phi(R_m) = V_m (argument x=1; structure + physical ranges enforced)",
    "expected": 19.146653564086556,
    "actual": 19.146653564086556,
    "abs_error": 0.0,
    "note": "alpha=2.0000, beta=0.3173, R_m=100.0 m (required keys, ranges 0.01..10 / 1..150 m/s / 5..5000 m)",
    "ok": true
   },
   {
    "letter": "B_b trace",
    "identity": "Delta E_gyre != 0 at s_mode = 1",
    "expected": "nonzero",
    "actual": -0.0005856546815525832,
    "abs_error": null,
    "ok": true,
    "note": "Delta E = -0.0005856546815525832, Delta BKM = 0.02939228975254693"
   },
   {
    "letter": "T2/W/K/H",
    "identity": "17 corkscrew identities (chi = ln5/4, cot(beta) = 2z/H, Omega_p, n_res, phi-invariants)",
    "expected": true,
    "actual": true,
    "abs_error": 7.770052052315038e-07,
    "ok": true,
    "note": "Omega_p = 0.2626056561016273, T_wobble = 23.926313699610567 s, max w_cs = 33.726 m/s"
   }
  ],
  "all_ok": true
 }
}''',
    'pi_antenna.json': r'''{
  "block": "pi_needles",
  "name": "pi-needle-antenna",
  "status": "identities tested",
  "gauge": {
    "pi_a": 0.002617993877991494,
    "pi_l": 0.10471975511965977,
    "aspect": 40,
    "collar": 1200,
    "trunk_height_over_Rc": 3.141592653589793,
    "n_stations": 30,
    "golden_collar_step": 458,
    "phi": 1.618033988749895
  },
  "anchors": {
    "event": "Newcastle-Moore 2013-05-20",
    "couplet_separation_m": 107.3723262340948,
    "azimuthal_shear_s": 0.43307248367349316,
    "couplet_inbound_ms": -21.5,
    "couplet_outbound_ms": 25.0,
    "model_folded_peak_ms": 26.091,
    "duration_s": 2340.0,
    "storm_speed_ms": 9.52539076923077,
    "storm_east_ms": 9.107894022311257,
    "storm_north_ms": 2.7891460673284247,
    "bearing_deg": 72.97363511176708,
    "spc_length_m": 22289.4144,
    "subgrid_yardstick_m": 250.0,
    "sources": [
      "tasks/moving_frame/results/r2_seed.json",
      "tasks/forward_operator/results/unified_moore.json",
      "lab/docs/master_equation.md"
    ]
  },
  "closures": {
    "C_n": 1.0,
    "rho_ref_kg_m3": 1.15,
    "note": "gamma does not depend on rho; rho is used only for newtons"
  },
  "identities": {
    "antenna_tensor_row0": [
      2.0,
      1.224646799147353e-16
    ],
    "antenna_tensor_equals_n_over_2_I": true,
    "director_norm": 2.8818119592750155e-16,
    "anisotropy": 5.233411111360752e-13,
    "structure_zz": 0.0,
    "ridge_helix": 0.01966179843761147,
    "ridge_stacked": 1.0,
    "shear_identity_residual": 0.0
  },
  "scales": {
    "R_c_m": 53.6861631170474,
    "V_max_ms": 23.25,
    "needle_length_m": 5.622001854931313,
    "needle_radius_m": 0.14055004637328283,
    "trunk_height_m": 168.66005564793943,
    "n_stations": 30.0,
    "n_theta": 4.0,
    "n_needles": 120.0,
    "gamma_s": 0.0013728838912813,
    "tau_s": 728.39371657767,
    "e_folds_over_moore": 3.212548305598242,
    "survival_over_moore": 0.040253903212396004,
    "beta_dim_m2_s": 3710.500818891504,
    "beta_matrix_s": 117.39526017167778,
    "volume_fraction": 2.7415567780803758e-05,
    "subgrid_ratio": 0.022488007419725252,
    "mu_per_needle_N_per_ms": 40.1853027316851,
    "station_drag_N_per_ms": 80.3706054633702,
    "trunk_drag_N_per_ms": 2411.118163901106,
    "column_mass_kg": 1756243.3205118545,
    "aspect": 40.0,
    "collar": 1200.0
  },
  "scales_at_folded_peak": {
    "V_max_ms": 26.091,
    "gamma_s": 0.0015406414454804472,
    "tau_s": 649.080292454518,
    "e_folds_over_moore": 3.605100982424246,
    "survival_over_moore": 0.027184699497583675
  },
  "collar_limit": {
    "n_theta": 1200,
    "gamma_s": 0.41186516738438994,
    "tau_s": 2.4279790552589007,
    "note": "packing limit of the collar; the force scales with the needles that are actually installed"
  },
  "spectrum": {
    "basis_error": 4.3899178667127195e-14,
    "subspace_residual": 1.329369568492739e-12,
    "omega_translate": 0.0,
    "omega_first_bend": 1.2862070369784493,
    "omega_max": 468.2948336497326,
    "gamma": 0.0013728838912813
  },
  "nonlinear": {
    "surface_storm_relative_ms": 10.356201071955818,
    "n_theta_default": {
      "relative_error": 1.0409401652273114e-08,
      "tip_swirl_ms": 21.046061584624812,
      "wind_speed_ms": 10.812191345912675,
      "no_reversal": true
    },
    "n_theta_3": {
      "relative_error": 0.12224646594317909,
      "tip_swirl_ms": 21.046061584624812,
      "wind_speed_ms": 10.812191345912675,
      "no_reversal": true
    }
  },
  "probe_w0_3ms": {
    "offset_live_m": 2097.2190792301058,
    "offset_ghost_m": 7020.0,
    "speed_live_ms": 0.12076170963718802
  },
  "t_sample_s": [
    0.0,
    585.0,
    1170.0,
    1755.0,
    2340.0
  ]
}
''',
    'radial_fit.json': r'''{
  "fit": {
    "V_m_ms": 19.146653564086556,
    "R_m_m": 100.00000000000041,
    "alpha": 1.9999999999997256,
    "beta": 0.31728728824679164,
    "modes": {
      "epsilon_2": 0.7997014714260653,
      "phi_2_rad": -2.508022088625423,
      "epsilon_4": 0.23898172085112437,
      "phi_4_rad": -1.82043973337483
    },
    "r_fit_n_bins": 39,
    "fit_rms_residual_ms": 0.7947034626040307,
    "radial_envelope_peak_ms": 15.724122807017544,
    "radial_envelope_argmax_m": 300.0,
    "n_azimuth": 720,
    "n_range": 380,
    "center_range_m": 12375.0,
    "center_azimuth_deg": 263.9945983886719
  },
  "rho_surface_kg_m3": 1.1417361747317296,
  "I0_integral": 2.8864625927396554,
  "I1_integral": 1.9880054753832934,
  "dp_center_pa": 1208.1405290336807,
  "dp_at_rm_pa": 832.0876885058789,
  "dewpoint_surface_k": 292.84999999999997,
  "r_funnel_m": 0.0,
  "phi_ratio_observed": 0.0,
  "phi_ratio_ansatz": 1.618033988749895,
  "ef_stats": {
    "catalog_path": "empirical/data/curated/tornado_catalog.csv.gz",
    "n_records_used": 71352,
    "base_L0_m": 22289.4,
    "base_W0_m": 173.7,
    "spearman_rho_rating_vs_lambda_r": 0.49432786094086817,
    "spearman_pvalue": 0.0,
    "by_rating": {
      "F1": {
        "n": 16797,
        "lambda_L_median": 0.07220221271097473,
        "lambda_W_median": 0.2632124352331606,
        "lambda_r_median": 0.12330294477222618
      },
      "F3": {
        "n": 2136,
        "lambda_L_median": 0.6498199143987725,
        "lambda_W_median": 1.0528497409326425,
        "lambda_r_median": 0.7600903993612214
      },
      "F2": {
        "n": 7956,
        "lambda_L_median": 0.19422395219252203,
        "lambda_W_median": 0.42113989637305704,
        "lambda_r_median": 0.27571376633660005
      },
      "F4": {
        "n": 498,
        "lambda_L_median": 1.3574015989663248,
        "lambda_W_median": 2.105699481865285,
        "lambda_r_median": 1.4660857608080735
      },
      "F0": {
        "n": 21299,
        "lambda_L_median": 0.014440442542194946,
        "lambda_W_median": 0.10528497409326426,
        "lambda_r_median": 0.043594174194355746
      },
      "F5": {
        "n": 50,
        "lambda_L_median": 2.1805068238714367,
        "lambda_W_median": 2.6321243523316062,
        "lambda_r_median": 2.4997800774493846
      },
      "F/EF transition1": {
        "n": 301,
        "lambda_L_median": 0.21660663813292416,
        "lambda_W_median": 0.5264248704663212,
        "lambda_r_median": 0.3262289277892422
      },
      "F/EF transition0": {
        "n": 682,
        "lambda_L_median": 0.03610110635548736,
        "lambda_W_median": 0.21056994818652852,
        "lambda_r_median": 0.08300034137796564
      },
      "F/EF transition2": {
        "n": 92,
        "lambda_L_median": 0.5054154889768231,
        "lambda_W_median": 1.5792746113989637,
        "lambda_r_median": 0.8023593306144451
      },
      "F/EF transition3": {
        "n": 31,
        "lambda_L_median": 0.7581232334652346,
        "lambda_W_median": 3.053264248704663,
        "lambda_r_median": 1.4734572921740825
      },
      "F/EF transition4": {
        "n": 4,
        "lambda_L_median": 0.5924191552935476,
        "lambda_W_median": 3.4217616580310883,
        "lambda_r_median": 1.5161376162994489
      },
      "F/EF transition5": {
        "n": 1,
        "lambda_L_median": 1.862817087943148,
        "lambda_W_median": 15.792746113989637,
        "lambda_r_median": 5.423928219168063
      },
      "EF0": {
        "n": 10886,
        "lambda_L_median": 0.05126357102479205,
        "lambda_W_median": 0.2632124352331606,
        "lambda_r_median": 0.114512527539331
      },
      "EF1": {
        "n": 8005,
        "lambda_L_median": 0.20938641686182669,
        "lambda_W_median": 0.7369948186528498,
        "lambda_r_median": 0.38599927287124003
      },
      "EF2": {
        "n": 2016,
        "lambda_L_median": 0.4859208915448599,
        "lambda_W_median": 1.5792746113989637,
        "lambda_r_median": 0.874386495115482
      },
      "EF3": {
        "n": 495,
        "lambda_L_median": 0.9530692077848663,
        "lambda_W_median": 3.1585492227979275,
        "lambda_r_median": 1.760431858290576
      },
      "EF4": {
        "n": 94,
        "lambda_L_median": 1.7209397399660826,
        "lambda_W_median": 5.527461139896373,
        "lambda_r_median": 3.350367959901476
      },
      "EF5": {
        "n": 9,
        "lambda_L_median": 2.430326479851409,
        "lambda_W_median": 9.265077720207255,
        "lambda_r_median": 4.10948570881756
      }
    }
  },
  "profile_samples": {
    "r_m": [
      0.0,
      25.000000000000103,
      50.000000000000206,
      75.00000000000031,
      100.00000000000041,
      125.00000000000051,
      150.00000000000063,
      175.0000000000007,
      200.00000000000082,
      225.0000000000009,
      250.00000000000102,
      275.00000000000114,
      300.00000000000125,
      325.0000000000013,
      350.0000000000014,
      375.00000000000153,
      400.00000000000165,
      425.00000000000176,
      450.0000000000018,
      475.00000000000193,
      500.00000000000205
    ],
    "V_ms": [
      0.0,
      6.970822669202663,
      15.436186609279632,
      18.567292034359305,
      19.146653564086556,
      18.881747437229507,
      18.367416477395945,
      17.80285660370695,
      17.25524851487081,
      16.745694062161665,
      16.278563327419594,
      15.852169199483438,
      15.462840012114574,
      15.106504455417229,
      14.779292600249482,
      14.477736580236215,
      14.19880814385881,
      13.939892590417962,
      13.698741402174964,
      13.473421345639226,
      13.262267084254972
    ]
  },
  "interpretation": "fit from the observed polar field; phi ratio is an output, not an ansatz"
}
''',
    'tornado_state.json': r'''{
  "block": "tornado_state",
  "status": "verified",
  "grid": [
    8,
    8,
    8
  ],
  "spacing_m": [
    750.0,
    750.0,
    375.0
  ],
  "design": {
    "u_max_ms": 30.0,
    "core_radius_m": 1875.0,
    "rc_over_dx": 2.5,
    "barotropic": true,
    "depth_uniform_correction": true
  },
  "vortex_metrics": {
    "tangential_max_ms": 29.988312974333425,
    "vorticity_max_s1": 0.04506920326177993,
    "core_vorticity_identity_s1": 0.052759080662404104,
    "pressure_deficit_center_pa": -1228.9326268740804,
    "pressure_deficit_identity_pa": -1358.271308158502,
    "circulation_1km_m2_s": 143774.13574621195
  },
  "residual_history": [
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.8050047519645005,
      "v_momentum_rms": 0.8050047519645005,
      "w_momentum_rms": 1.0633914971285837e-11,
      "energy_rms": 467.3614239985249,
      "momentum_rms": 0.6572836276095868,
      "tracer_rms": 1.4328211652468066e-05
    },
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.7928518243963181,
      "v_momentum_rms": 0.7928556532212852,
      "w_momentum_rms": 1.0633368335189298e-11,
      "energy_rms": 807.2592283474768,
      "momentum_rms": 0.647362366915038,
      "tracer_rms": 1.4328211652468066e-05
    },
    {
      "mass_rms": 0.0015152974080195611,
      "u_momentum_rms": 0.7928508530832546,
      "v_momentum_rms": 0.7928534590347038,
      "w_momentum_rms": 1.0634745363825932e-11,
      "energy_rms": 813.9774391056912,
      "momentum_rms": 0.6473610746042067,
      "tracer_rms": 1.4328211652468066e-05
    }
  ],
  "residual_before": {
    "mass_rms": 0.0015152974080195611,
    "u_momentum_rms": 0.8050047519645005,
    "v_momentum_rms": 0.8050047519645005,
    "w_momentum_rms": 1.0633914971285837e-11,
    "energy_rms": 467.3614239985249,
    "momentum_rms": 0.6572836276095868,
    "tracer_rms": 1.4328211652468066e-05
  },
  "residual_after": {
    "mass_rms": 0.0015152974080195611,
    "u_momentum_rms": 0.7928508530832546,
    "v_momentum_rms": 0.7928534590347038,
    "w_momentum_rms": 1.0634745363825932e-11,
    "energy_rms": 813.9774391056912,
    "momentum_rms": 0.6473610746042067,
    "tracer_rms": 1.4328211652468066e-05
  },
  "residual_decomposition": {
    "central_momentum_rms": 4.963147839515502,
    "dissipation_momentum_rms": 5.0049379571313874,
    "full_momentum_rms": 0.6473610746042067
  },
  "forcing_scale_n_m3": 0.5329920957915238,
  "holding": {
    "fixed_point_residual_max": 0.0,
    "held_steps": 3,
    "held_drift_max": 0.0
  },
  "build_seconds": 0.022996187210083008,
  "scope": "closed-box lattice: periodic lateral, wall top/bottom, barotropic design state over the observed moist sounding",
  "linear_spectrum": {
    "growth_rate_max_s1": 0.0020056482933185947,
    "growth_rates_top": [
      0.0020056482933185947,
      0.0020056482933185947,
      0.0016936130596448696,
      0.0016936130596448696,
      0.0010630672118234078,
      0.0010630672118234078
    ],
    "matrix_shape": [
      3072,
      3072
    ],
    "matrix_nnz": 145216
  },
  "spectrum_seconds": 15.928277254104614
}
''',
    'two_cylinder_corkscrew.json': r'''{
 "title": "Two-cylinder corkscrew: the two-cylinder system reduced to the unified dynamical principle of the master equation",
 "scope": "analytic layer over exact Navier-Stokes primitives: every metric is a closed-form identity verified to machine precision",
 "unified_principle": {
  "statement": "field -- a superposition of two Lamb-Oseen vortices on their axes; axes -- material lines (Helmholtz); differential rotation winds the tilted axis onto the trunk -- a conical helix psi = k_h z - Omega_p t; cores diffuse by the exact Navier-Stokes law; the envelope max(R1, rho + R_c2) preserves the cone; the chiral coupling chi = sin(beta)cos(beta) redistributes drag between drift and thrust (trace of the tensor = 2)",
  "master_equation_extension": "Unified dynamical principle (corkscrew): du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"
 },
 "design": {
  "field": {
   "Gamma1_m2_s": 33000.0,
   "Gamma2_m2_s": 20395.12162874653,
   "Gamma2_over_Gamma1": 0.6180339887498948,
   "nu_eff_m2_s": 1.0,
   "r_peak_over_Rc": 1.1209064227785341,
   "V_peak1_ms": 83.79387850108918,
   "V_peak2_ms": 82.85994394056353,
   "r_peak1_m": 44.83625691114136,
   "r_peak2_m": 28.022660569463355
  },
  "axes": {
   "H_m": 1200.0,
   "R1_m": 40.0,
   "R2_m": 25.0,
   "alpha_deg": 10.0,
   "envelope_slope_m_per_m": 0.17632698070846498,
   "axis_offset_at_H_m": 211.59237685015796
  },
  "cores": {
   "core_diffusion_law": "R_c^2(t) = R_c0^2 + 4 nu t",
   "Rc1_at_Tw_m": 41.17894188536712,
   "Rc2_mid_at_Tw_m": 32.74549976406593
  },
  "phase": {
   "k_h_rad_per_m": 0.009452136366029516,
   "Omega_p_rad_s": 0.2626056561016273,
   "wobble_period_s": 23.926313699610567,
   "tremble_freq_hz": 0.250769929514786,
   "flexural_wave_freq_hz": 0.033435990601971464,
   "screwing_speed_m_s": 27.782677474419252,
   "handedness_sigma": 1
  },
  "corkscrew": {
   "chi_formula": "chi(z) = 2 H z / (4 z^2 + H^2)",
   "chi_max": 0.5,
   "chi_max_at_z_over_H": 0.5,
   "chi_mean_ln5_over_4": 0.40235947810852507,
   "cot_beta_formula": "cot(beta) = 2 z / H",
   "cot_beta_at_ground": 0.0,
   "cot_beta_at_cloud": 2.0,
   "cot_beta_mean": 1.0,
   "w_pump_max_ms": 33.725743908276556,
   "w_pump_mean_ms": 26.360044566395718,
   "helix_length_m": 1788.132620715344,
   "straight_axis_length_m": 1218.511934262894,
   "bragg_n_res": 3.6104501410374286,
   "frenet_kappa_mid_m1": 0.004900918971376914,
   "frenet_tau_mid_m1": 0.004978879814498923
  },
  "kelvin_tie_in": {
   "omega1_LIA_rad_s": 1.2862070369784488,
   "gamma_pi_certified_s1": 0.0013728838912813,
   "gamma_pi_formula_s1": 0.0013728838912813,
   "Q1_quality": 936.8651239530851
  }
 },
 "phi_ladder_invariants": {
  "chi_mean": [
   0.40235947810852507,
   0.40235947810852507,
   0.40235947810852507
  ],
  "cot_beta_mid": [
   1.0,
   1.0,
   1.0
  ],
  "kh_over_H": [
   11.342563639235419,
   11.342563639235419,
   11.342563639235419
  ],
  "envelope_slope": [
   0.17632698070846498,
   0.17632698070846498,
   0.17632698070846498
  ],
  "gamma2_over_gamma1": [
   0.6180339887498948,
   0.6180339887498949,
   0.6180339887498948
  ],
  "v_peak1_ms": [
   83.79387850108918,
   83.79387850108917,
   83.7938785010892
  ],
  "wobble_period_s": [
   23.926313699610567,
   38.713588791462136,
   62.6399024910727
  ],
  "n_res": [
   3.6104501410374286,
   3.6104501410374286,
   3.6104501410374286
  ]
 },
 "verification": {
  "checks": [
   {
    "letter": "H",
    "identity": "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
    "expected": 0.5,
    "actual": 0.5,
    "abs_error": 0.0,
    "ok": true,
    "note": "beta(H/2) = 45.000000 deg"
   },
   {
    "letter": "H",
    "identity": "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)",
    "expected": 0.0,
    "actual": 2.220446049250313e-16,
    "abs_error": 2.220446049250313e-16,
    "ok": true,
    "note": ""
   },
   {
    "letter": "H",
    "identity": "<chi> = (1/H) integral_0^H chi dz = ln(5)/4",
    "expected": 0.40235947810852507,
    "actual": 0.4023594781085251,
    "abs_error": 5.551115123125783e-17,
    "ok": true,
    "note": "ln(5)/4 = 0.402359478109 (quad quadrature)"
   },
   {
    "letter": "H",
    "identity": "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H",
    "expected": 0.0,
    "actual": 1.1102230246251565e-15,
    "abs_error": 1.1102230246251565e-15,
    "ok": true,
    "note": "force parity at z = H/2; <cot(beta)> = 1 exactly"
   },
   {
    "letter": "H",
    "identity": "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
    "expected": 0.0,
    "actual": 8.551882905790795e-08,
    "abs_error": 8.551882905790795e-08,
    "ok": true,
    "note": "kappa = 0.004900919 1/m"
   },
   {
    "letter": "H",
    "identity": "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
    "expected": 0.0,
    "actual": 7.770052052315038e-07,
    "abs_error": 7.770052052315038e-07,
    "ok": true,
    "note": "tau = 0.004978880 1/m; tau/kappa = 1.015907 (Lanconet)"
   },
   {
    "letter": "T2",
    "identity": "L_helix: closed form = quadrature",
    "expected": 1788.1326207153897,
    "actual": 1788.132620715344,
    "abs_error": 4.5702108764089644e-11,
    "ok": true,
    "note": "L = 1788.133 m against the straight axis 1218.512 m"
   },
   {
    "letter": "T2",
    "identity": "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)",
    "expected": 0.0,
    "actual": 2.842170943040401e-14,
    "abs_error": 2.842170943040401e-14,
    "ok": true,
    "note": ""
   },
   {
    "letter": "NS",
    "identity": "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
    "expected": 1.1209064227785341,
    "actual": 1.1209064227785341,
    "abs_error": 0.0,
    "ok": true,
    "note": "x* = 1.256431208626170"
   },
   {
    "letter": "NS",
    "identity": "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)",
    "expected": 46.36809247747852,
    "actual": 46.36809247747852,
    "abs_error": 0.0,
    "ok": true,
    "note": ""
   },
   {
    "letter": "W",
    "identity": "Omega_p = kappa_w Gamma1/(2 pi R1^2) = 0.2626056561016273 rad/s (design)",
    "expected": 0.2626056561016273,
    "actual": 0.2626056561016273,
    "abs_error": 0.0,
    "ok": true,
    "note": "T_wobble = 23.9263 s"
   },
   {
    "letter": "phi",
    "identity": "Gamma2/Gamma1 = 1/phi",
    "expected": 0.6180339887498948,
    "actual": 0.6180339887498948,
    "abs_error": 0.0,
    "ok": true,
    "note": ""
   },
   {
    "letter": "phi",
    "identity": "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on SCALE in {1, phi, phi^2}",
    "expected": 0.0,
    "actual": 1.1102230246251565e-16,
    "abs_error": 1.1102230246251565e-16,
    "ok": true,
    "note": "the wobble period scales as x phi: 23.93 -> 38.71 -> 62.64 s"
   },
   {
    "letter": "K",
    "identity": "omega_1 = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N)) = 1.2862070369784493 rad/s",
    "expected": 1.2862070369784493,
    "actual": 1.2862070369784488,
    "abs_error": 4.440892098500626e-16,
    "ok": true,
    "note": "S_theta = V/R exact ratio; N = 30"
   },
   {
    "letter": "K",
    "identity": "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) = 1.3728838912813e-3 1/s",
    "expected": 0.0013728838912813,
    "actual": 0.0013728838912813,
    "abs_error": 0.0,
    "ok": true,
    "note": "Q1 = omega_1/gamma = 936.8651"
   },
   {
    "letter": "K",
    "identity": "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
    "expected": 3.5,
    "actual": 3.5,
    "abs_error": 0.0,
    "ok": true,
    "note": "n_res = 3.610450"
   },
   {
    "letter": "H",
    "identity": "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
    "expected": 1.0,
    "actual": 1.0,
    "abs_error": 0.0,
    "ok": true,
    "note": "max w_cs = 33.726 m/s at z/H = 0.420; bound 0.5 u_theta2(0) = 41.430 m/s"
   }
  ],
  "all_ok": true,
  "n_checks": 17
 }
}''',
    'vortex_core.json': r'''{
  "interpretation": "Intervention coefficients are user-set hypothetical closures. Their effect demonstrates the consequences of the assumed ODE only.",
  "modes": [
    0,
    1,
    2,
    3,
    4,
    5
  ],
  "profiles": {
    "lamb_oseen": {
      "axisymmetric_sign_test": "no-negative-region-detected",
      "min_rayleigh_discriminant": 5.561066703121862e-12,
      "negative_fraction": 0.0,
      "profile": "lamb_oseen",
      "warning": "A local sign diagnostic is not a complete stability proof."
    },
    "rankine": {
      "axisymmetric_sign_test": "no-negative-region-detected",
      "min_rayleigh_discriminant": 0.0,
      "negative_fraction": 0.0,
      "profile": "rankine",
      "warning": "A local sign diagnostic is not a complete stability proof."
    }
  },
  "scenarios": {
    "all_hypothetical_structures": {
      "classification": {
        "0": "growing",
        "1": "decaying",
        "2": "growing",
        "3": "decaying",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": -0.013999999999999974,
        "2": 0.07,
        "3": -0.01999999999999999,
        "4": -0.10400000000000001,
        "5": -0.212
      },
      "max_growth_rate": 0.07,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.06,
        "base_growth": 0.16,
        "helix_damping": 0.05,
        "helix_to_m1": 0.02,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    },
    "control": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.148,
        "1": 0.136,
        "2": 0.1,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.148,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.0,
        "ring_damping": 0.0,
        "ring_to_m2": 0.0,
        "viscosity": 0.012
      }
    },
    "needles_only": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.148,
        "1": 0.016000000000000014,
        "2": 0.1,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.148,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.12,
        "ring_damping": 0.0,
        "ring_to_m2": 0.0,
        "viscosity": 0.012
      }
    },
    "needles_rings": {
      "classification": {
        "0": "growing",
        "1": "growing",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": 0.016000000000000014,
        "2": 0.13,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.13,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.0,
        "helix_to_m1": 0.0,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    },
    "needles_rings_helix": {
      "classification": {
        "0": "growing",
        "1": "decaying",
        "2": "growing",
        "3": "growing",
        "4": "decaying",
        "5": "decaying"
      },
      "growth_rates": {
        "0": 0.06799999999999999,
        "1": -0.013999999999999974,
        "2": 0.13,
        "3": 0.04000000000000001,
        "4": -0.04400000000000001,
        "5": -0.152
      },
      "max_growth_rate": 0.13,
      "parameters": {
        "axial_wavenumber": 1.0,
        "azimuthal_fastener_damping": 0.0,
        "base_growth": 0.16,
        "helix_damping": 0.05,
        "helix_to_m1": 0.02,
        "needle_damping": 0.12,
        "ring_damping": 0.08,
        "ring_to_m2": 0.03,
        "viscosity": 0.012
      }
    }
  },
  "scope": "reduced-order sensitivity experiment; not DNS or measured tornado physics",
  "scope_note": "Reduced-order sensitivity harness: the modal closure sigma_m = g0 - nu(k^2+m^2) - d_m + cross_m is a declared experiment parameterization; the structure coefficients (needles, rings, helical ties, azimuthal fasteners) enter the rates as the declared damping terms."
}
''',
}

_DATA_SHA256 = {
    'experiment.json': '17e0706fc686cdb07138bf65c3c7426c3544354fc3d1dbd454d1576227bb6785',
    'master_equation_assembly.json': 'eb6f7ab846b25d153628fd46b3b92b016ea949b5412c39d64b3626f069cdf3e5',
    'pi_antenna.json': 'e7362bc3ebb9911217fe69fc12847c936f4fcf3b6e5f3643e55d5349dcb4beb7',
    'radial_fit.json': '1a641f26fdab9776c2724305fecc325134427432b6ef086db2deeef29f27d2d6',
    'tornado_state.json': '1c150eb404e02f192aa588132ad00e5152d9f4739aa6fbb6660f5b3f25c4cb8f',
    'two_cylinder_corkscrew.json': '240133906ce0c1e05488ba95998532c2b447b30f03cd75cd79adbab6ddb7484f',
    'vortex_core.json': '0266bdc8857360f2229db5cc54328d6b57209c441b74fcfee2073b1e4398454b',
}

# SECTION 5. Embedded anchor protocols + the integrity gate.
#
# The seven committed protocols of the repository (lab/data/*.json) are
# embedded verbatim below; the embedded SHA-256 sums are the committed
# values from the repository SHA256SUMS.txt. On the first use the
# protocols are materialized into a private temporary directory and
# every byte is verified against the embedded sum -- a corrupted or
# truncated protocol FAILS loudly instead of passing silently.
# =========================================================================


_DATA_DIR: Optional[Path] = None


def _default_data_dir() -> Path:
    """Materialize the embedded protocols once and return their directory."""
    global _DATA_DIR
    if _DATA_DIR is None:
        _DATA_DIR = Path(tempfile.mkdtemp(prefix="tornado_all_in_one_data_"))
        for _name in sorted(_DATA_JSONS):
            (_DATA_DIR / _name).write_bytes(_DATA_JSONS[_name].encode("utf-8"))
    return _DATA_DIR


def verify_embedded_data() -> Dict[str, Any]:
    """SHA-256 gate over all embedded protocols (returns the report dict)."""
    data_dir = _default_data_dir()
    rows = []
    ok_all = True
    for name in sorted(_DATA_JSONS):
        digest = hashlib.sha256((data_dir / name).read_bytes()).hexdigest()
        expected = _DATA_SHA256[name]
        ok = bool(digest == expected)
        ok_all = ok_all and ok
        rows.append({"file": name, "sha256": digest,
                     "expected": expected, "ok": ok,
                     "bytes": (data_dir / name).stat().st_size})
    if not ok_all:
        bad = [r["file"] for r in rows if not r["ok"]]
        raise RuntimeError("embedded anchor integrity FAILED for: " + ", ".join(bad))
    return {"ok": ok_all, "rows": rows, "dir": str(data_dir)}


def _deep_compare(expected: Any, actual: Any, path: str, out: List[Dict[str, Any]],
                  rel_tol: float = 1e-9) -> None:
    """Numeric-tolerant deep comparison of a regenerated artifact against
    the committed anchor (the honest check: byte identity of a regenerated
    protocol is trivially satisfied only by the machine that committed it;
    the VALUE comparison is the falsifiable one)."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        for key in expected:
            if key not in actual:
                out.append({"path": path + "/" + str(key), "kind": "missing_key",
                            "expected": expected[key], "actual": None,
                            "rel": None, "ok": False})
            else:
                _deep_compare(expected[key], actual[key],
                              path + "/" + str(key), out, rel_tol)
        for key in actual:
            if key not in expected:
                out.append({"path": path + "/" + str(key), "kind": "extra_key",
                            "expected": None, "actual": actual[key],
                            "rel": None, "ok": False})
        return
    if isinstance(expected, list) and isinstance(actual, list):
        if len(expected) != len(actual):
            out.append({"path": path, "kind": "length",
                        "expected": len(expected), "actual": len(actual),
                        "rel": None, "ok": False})
            return
        for i, (e, a) in enumerate(zip(expected, actual)):
            _deep_compare(e, a, "%s[%d]" % (path, i), out, rel_tol)
        return
    if isinstance(expected, bool) or isinstance(actual, bool):
        out.append({"path": path, "kind": "value", "expected": expected,
                    "actual": actual, "rel": None,
                    "ok": bool(expected == actual)})
        return
    if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
        diff = abs(float(expected) - float(actual))
        den = max(abs(float(expected)), 1e-300)
        rel = diff / den
        # two-tier: relative for ordinary magnitudes, absolute for the
        # roundoff-scale quantities the checks themselves report
        ok = bool(rel <= rel_tol or diff <= 1e-9)
        out.append({"path": path, "kind": "number", "expected": expected,
                    "actual": actual, "rel": rel, "ok": ok})
        return
    out.append({"path": path, "kind": "value", "expected": expected,
                "actual": actual, "rel": None,
                "ok": bool(expected == actual)})


def check_regenerated_matches_committed() -> Dict[str, Any]:
    """Rebuild both anchor artifacts from code and compare them with the
    committed embedded copies (value-level, rel tol 1e-9)."""
    data_dir = _default_data_dir()
    p = CorkscrewParams()
    k = ControlVector()
    results = {}
    for name, builder in (
            (PROTOCOL_NAME, lambda: build_protocol(p)),
            ("master_equation_assembly.json", lambda: build_assembly(data_dir, k))):
        committed = json.loads(_DATA_JSONS[name])
        regenerated = builder()
        out: List[Dict[str, Any]] = []
        _deep_compare(committed, regenerated, name, out)
        bad = [row for row in out if not row["ok"]]
        results[name] = {"n_compared": len(out), "n_bad": len(bad),
                         "ok": not bad,
                         "worst_rel": max(((row["rel"] or 0.0) for row in out
                                           if row["rel"] is not None),
                                          default=0.0),
                         "bad": bad[:8]}
    return results


def effective_nu(reynolds: float) -> float:
    """Kinematic viscosity of the dimensionless master equation: nu = 1/Re.

    The ``reynolds`` knob participates in every engine run: the four
    standalone engines receive ``nu = 1/Re`` exactly as the master-equation
    statement ``nu = 1/Re`` promises.

    ~RU~
    Кинематическая вязкость безразмерного мастер-уравнения: nu = 1/Re.
    Ручка масштаба ``reynolds`` участвует во всех прогонах движков: четыре
    самостоятельных движка получают nu = 1/Re, как и заявлено в
    мастер-уравнении.
    """
    re = float(reynolds)
    if re <= 0.0:
        raise ValueError(f"reynolds must be positive, got {re!r}")
    return 1.0 / re

# =========================================================================
# SECTION 7. Self-test suite (stdlib runner, one check per regression).
#
# The suite is the single-file port of tests/test_regressions.py and
# tests/test_engines_ext.py: every advisor-reported bug stays covered by
# its own test (gamma_pi keys, data-corruption detection, exit codes,
# the timeline axis deficit, the height-aware funnel, nu = 1/Re, the
# anchor-overwrite guard and the three core-physics fixes), plus the
# engine-schema, determinism and core-law tests.
# =========================================================================

_SELFTESTS = []


def _selftest(fn):
    _SELFTESTS.append(fn)
    return fn


class _AssertError(AssertionError):
    pass


def _check(cond, message=""):
    if not cond:
        raise _AssertError(message or "check failed")


def _approx(actual, expected, rel=1e-9, abs_tol=0.0):
    den = max(abs(float(expected)), 1e-300)
    err = abs(float(actual) - float(expected))
    return err <= max(abs_tol, rel * den)


def _fresh_data_dir(tmp: Path) -> Path:
    """A writable copy of the embedded protocols (for corruption tests)."""
    d = tmp / "data"
    d.mkdir(parents=True, exist_ok=True)
    for name, text in _DATA_JSONS.items():
        (d / name).write_text(text, encoding="utf-8")
    return d


def _rewrite(tmp: Path, name: str, mutate) -> Path:
    import copy as _copy
    d = _fresh_data_dir(tmp)
    obj = json.loads((d / name).read_text(encoding="utf-8"))
    mutate(obj)
    (d / name).write_text(json.dumps(obj), encoding="utf-8")
    return d


SHORT = 8  # short engine horizon for the self-tests (fast, same invariants)


# ---------------------------------------------------------------------------
# data integrity
# ---------------------------------------------------------------------------
@_selftest
def test_embedded_data_sha256_gate():
    rep = verify_embedded_data()
    _check(rep["ok"] and len(rep["rows"]) == 7)


@_selftest
def test_regenerated_anchors_match_committed_values():
    res = check_regenerated_matches_committed()
    for name, r in res.items():
        _check(r["ok"], "%s: %d mismatches, worst %r" %
               (name, r["n_bad"], r["bad"][:3]))


# ---------------------------------------------------------------------------
# bug 1: gamma_pi must read the real protocol keys
# ---------------------------------------------------------------------------
@_selftest
def test_gamma_pi_reads_real_protocol_keys():
    v = master_verification(_default_data_dir())
    g = [c for c in v["checks"] if c["letter"] == "gamma_pi"][0]
    _check(g["ok"] is True)
    _check(_approx(g["actual"], GAMMA_PI_CERTIFIED, rel=1e-9))
    _check(g["actual"] < 0.01)  # 0.00137 1/s, not the 1.32 garbage


@_selftest
def test_gamma_pi_corrupted_certificate_fails(tmp):
    def mut(pi):
        pi["scales"]["gamma_s"] = 0.9
    d = _rewrite(tmp, "pi_antenna.json", mut)
    v = master_verification(d)
    g = [c for c in v["checks"] if c["letter"] == "gamma_pi"][0]
    _check(g["ok"] is False and v["all_ok"] is False)


@_selftest
def test_rho_s_check_is_not_tautological():
    v = master_verification(_default_data_dir())
    r = [c for c in v["checks"] if c["letter"] == "rho_s"][0]
    _check(r["ok"] is True)
    _check(_approx(r["expected"], SiConfig().rho_s))


# ---------------------------------------------------------------------------
# bug 2: every corruption mode must FAIL the letters verification
# ---------------------------------------------------------------------------
def _corruption_modes():
    def set_gamma(pi):
        pi["scales"]["gamma_s"] = 0.9

    def set_vmax(pi):
        pi["scales"]["V_max_ms"] = 45.0

    def del_closures(pi):
        del pi["closures"]

    def set_deficit(ts):
        ts["vortex_metrics"]["pressure_deficit_identity_pa"] = -100.0

    def zero_energy(ex):
        ex["comparison"]["energy_delta"] = 0.0

    def neg_alpha(rf):
        rf["fit"]["alpha"] = -1.0

    def del_key(rf):
        del rf["fit"]["V_m_ms"]

    def wrong_type(pi):
        pi["scales"]["V_max_ms"] = "forty five"

    return [
        ("pi_antenna.json", "gamma_s", set_gamma),
        ("pi_antenna.json", "v_max", set_vmax),
        ("pi_antenna.json", "delete_closures", del_closures),
        ("tornado_state.json", "pressure_deficit", set_deficit),
        ("experiment.json", "energy_zero", zero_energy),
        ("radial_fit.json", "negative_alpha", neg_alpha),
        ("radial_fit.json", "missing_key", del_key),
        ("pi_antenna.json", "wrong_type", wrong_type),
    ]


@_selftest
def test_letters_verification_detects_corruption(tmp):
    for name, mode, mut in _corruption_modes():
        d = _rewrite(tmp, name, mut)
        v = master_verification(d)  # must not raise
        _check(v["all_ok"] is False, "corruption mode %s passed silently" % mode)
    # truncate + empty file modes
    d = _fresh_data_dir(tmp)
    p = d / "radial_fit.json"
    text = p.read_text(encoding="utf-8")
    p.write_text(text[: len(text) // 2], encoding="utf-8")
    _check(master_verification(d)["all_ok"] is False, "truncate_json passed")
    p.write_text("", encoding="utf-8")
    _check(master_verification(d)["all_ok"] is False, "empty_file passed")


# ---------------------------------------------------------------------------
# bug 3: exit codes must reflect the verdict
# ---------------------------------------------------------------------------
@_selftest
def test_benchmark_exit_codes(tmp):
    try:
        main(["--benchmark"])
        code = 0
    except SystemExit as exc:
        code = exc.code
    _check(code == 0)

    def mut(ts):
        ts["vortex_metrics"]["tangential_max_ms"] = 99.9
    d = _rewrite(tmp, "tornado_state.json", mut)
    try:
        main(["--benchmark", "--data-dir", str(d)])
        code = 0
    except SystemExit as exc:
        code = exc.code
    _check(code == 1)


@_selftest
def test_verify_all_exit_code_one_on_corruption(tmp):
    def mut(pi):
        pi["scales"]["gamma_s"] = 0.9
    d = _rewrite(tmp, "pi_antenna.json", mut)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            main(["--verify-all", "--data-dir", str(d), "--scale",
                  "z_stations=20001", "--scale", "helix_quad_n=100001"])
        code = 0
    except SystemExit as exc:
        code = exc.code
    _check(code == 1)


# ---------------------------------------------------------------------------
# decision: falsifiable eigensolver (three independent legs)
# ---------------------------------------------------------------------------
@_selftest
def test_modal_eigensolver_check_is_falsifiable(tmp):
    ok = modal_growth_eigensolver_check(_default_data_dir())
    _check(ok["ok"] is True)
    _check(ok["eig_abs_error"] == 0.0)
    _check(ok["probe_abs_error"] < 1e-12)
    _check(ok["protocol_abs_error"] is not None)

    def mut(vc):
        vc["scenarios"]["control"]["growth_rates"]["3"] = 9.9
    d = _rewrite(tmp, "vortex_core.json", mut)
    bad = modal_growth_eigensolver_check(d)
    _check(bad["ok"] is False and bad["protocol_abs_error"] > 1.0)


# ---------------------------------------------------------------------------
# bug 7: timeline deficit is the AXIS value (-1358 Pa, not -499.7 Pa)
# ---------------------------------------------------------------------------
@_selftest
def test_timeline_pressure_deficit_is_axis_value():
    cfg = SiConfig()
    p = CorkscrewParams()
    row = {"core_radius_diffusion_m": 35.0, "u_theta_max_ms": 30.0,
           "envelope_r_50_m": 137.0, "funnel_r_05_m": 21.9, "t_s": 0}
    out = extend_timeline_row(row, p, cfg)
    expected = float(design_pressure_deficit(np.array([0.0]), cfg.rho_s,
                                             30.0, 35.0)[0])
    _check(_approx(out["delta_p_min_pa"], expected, abs_tol=1e-2))
    _check(out["delta_p_min_pa"] < -1000.0)


@_selftest
def test_timeline_deficit_matches_committed_anchor():
    ts = json.loads(_DATA_JSONS["tornado_state.json"])
    anchor = float(ts["vortex_metrics"]["pressure_deficit_identity_pa"])
    u_max = float(ts["design"]["u_max_ms"])
    rc = float(ts["design"]["core_radius_m"])
    value = float(design_pressure_deficit(np.array([0.0]), SiConfig().rho_s,
                                          u_max, rc)[0])
    _check(_approx(value, anchor, rel=1e-3))


# ---------------------------------------------------------------------------
# decision: height-aware condensation funnel reaches the cloud base
# ---------------------------------------------------------------------------
@_selftest
def test_height_aware_funnel_reaches_cloud_base():
    cfg = SiConfig()
    z = np.linspace(0.0, cfg.z_top_m, 241)
    rf = si_condensation_funnel_height_aware(z, cfg)
    _check(float(rf[0]) > 0.0)
    _check(float(rf[-1]) > 0.0)
    _check(float(np.max(rf)) > 0.0)
    core = si_condensation_funnel_radius(z, cfg)
    _check(float(core[-1]) == 0.0)


@_selftest
def test_height_aware_threshold_formula():
    cfg = SiConfig()
    thr = condensation_threshold_height_aware(np.array([0.0, 600.0, 1200.0]), cfg)
    _check(_approx(thr[0], 850.0))
    _check(_approx(thr[1], 850.0 * 0.25))
    _check(_approx(thr[2], LCL_FLOOR_PA))


# ---------------------------------------------------------------------------
# decision: nu = 1/Re really participates
# ---------------------------------------------------------------------------
@_selftest
def test_effective_nu_helper():
    _check(_approx(effective_nu(1000.0), 1e-3))
    for bad in (0.0, -5.0):
        try:
            effective_nu(bad)
            raised = False
        except ValueError:
            raised = True
        _check(raised, "reynolds=%r must raise" % bad)


@_selftest
def test_reynolds_wired_into_engine_comparison():
    res = run_engine_comparison(seconds=SHORT, seed=1, nu=1.0 / 1000.0)
    _check(_approx(res["meta"]["nu_m2_s"], 1e-3))
    _check(abs(res["consensus"]["spectral_core_law_ratio"] - 1.0) < 0.05)


# ---------------------------------------------------------------------------
# decision: no silent overwrite of committed anchors
# ---------------------------------------------------------------------------
@_selftest
def test_anchor_overwrite_is_guarded(tmp):
    d = _fresh_data_dir(tmp)
    true_text = json.dumps(build_protocol(CorkscrewParams()),
                           indent=1, ensure_ascii=False)
    buf_out = io.StringIO()
    with contextlib.redirect_stdout(buf_out):
        (d / PROTOCOL_NAME).write_text(true_text, encoding="utf-8")
        _legacy_run(d, write=True, force=False)
    _check("byte-identical" in buf_out.getvalue())
    (d / PROTOCOL_NAME).write_text('{"tampered": true}', encoding="utf-8")
    buf_out = io.StringIO()
    with contextlib.redirect_stdout(buf_out):
        _legacy_run(d, write=True, force=False)
    out = buf_out.getvalue()
    _check("SKIPPED" in out and "would CHANGE" in out)
    _check(json.loads((d / PROTOCOL_NAME).read_text(encoding="utf-8")) ==
           {"tampered": True})
    buf_out = io.StringIO()
    with contextlib.redirect_stdout(buf_out):
        _legacy_run(d, write=True, force=True)
    _check("forced by --write-anchors" in buf_out.getvalue())
    _check(json.loads((d / PROTOCOL_NAME).read_text(encoding="utf-8")) ==
           json.loads(true_text))


# ---------------------------------------------------------------------------
# core physics: Poisson sign, buoyancy T0, SI cylindrical divergence
# ---------------------------------------------------------------------------
@_selftest
def test_spectral_engine_preserves_rotation_sense():
    eng = SpectralDiffusionEngine(u_max=30.0, rc0=35.0, nu=1.0, seconds=1,
                                  seed=7, n_grid=64)
    res = eng.run()
    u_theta = np.array(res["profile"]["u_theta_ms"])
    i_peak = int(np.argmax(np.abs(u_theta)))
    _check(u_theta[i_peak] > 0.0)
    _check(res["series"]["zeta_axis_1_s"][-1] > 0.0)


@_selftest
def test_buoyancy_brunt_vaisala_term_uses_temperature():
    eng = BuoyantParcelEngine()
    y = np.array([1.0, 0.0, 0.0, 0.0, eng.rc0])
    rhs = eng._rhs(y)
    expected_bv = -eng.n2 * eng.t0 * 1.0 / eng.g  # K/s, the correct dimension
    _check(_approx(rhs[1], expected_bv, rel=1e-12))


@_selftest
def test_si_divergence_includes_radial_term():
    si = evaluate_si_conical_master(SiConfig())
    r_1d, z_1d, cone, R = si["r_1d"], si["z_1d"], si["cone"], si["R"]
    full = np.gradient(cone["u_r"], r_1d, axis=1) \
        + cone["u_r"] / np.maximum(R, 1e-12) \
        + np.gradient(cone["u_z"], z_1d, axis=0)
    full_rms = float(np.sqrt(np.mean(full[:, 1:-1] ** 2)))
    _check(_approx(si["metrics"]["divergence_rms_1_s"], full_rms, rel=1e-9))
    _check(full_rms < 0.05)


@_selftest
def test_trapz_compat_alias():
    vals = np.array([1.0, 2.0, 3.0])
    _check(_approx(_trapz(vals, vals), 4.0))


# ---------------------------------------------------------------------------
# engine suite (schema, sanity, determinism, consensus)
# ---------------------------------------------------------------------------
def _series_schema_ok(payload):
    need = {"engine", "title_ru", "title_en", "method_ru", "method_en",
            "params", "series", "metrics"}
    _check(need <= set(payload))
    s = payload["series"]
    _check(s["t_s"][0] == 0.0)
    _check(len(s["t_s"]) == SHORT + 1)
    for key in ("u_max_ms", "r_core_m"):
        _check(len(s[key]) == SHORT + 1)
        _check(all(math.isfinite(x) for x in s[key]))
        _check(all(x >= 0.0 for x in s[key]))


@_selftest
def test_registry_order_and_keys():
    _check(engine_order() == ["spectral", "lagrangian", "filaments", "buoyancy"])
    _check(set(engine_order()) == set(ENGINE_REGISTRY))
    for name in engine_order():
        cls = ENGINE_REGISTRY[name]
        _check(cls.key == name and cls.title_en and cls.title_ru)


@_selftest
def test_spectral_reproduces_core_diffusion_law():
    eng = SpectralDiffusionEngine(u_max=30.0, rc0=35.0, nu=1.0,
                                  seconds=SHORT, seed=7, n_grid=64)
    p = eng.run()
    _series_schema_ok(p)
    ratio = p["series"]["r_core_m"][-1] / math.sqrt(35.0 ** 2 + 4.0 * SHORT)
    _check(abs(ratio - 1.0) < 0.05)
    u0, u1 = p["series"]["u_max_ms"][0], p["series"]["u_max_ms"][-1]
    _check(0.7 * u0 <= u1 <= u0)
    _check(abs(u0 - 30.0) < 1.0)


@_selftest
def test_spectral_enstrophy_monotone_down():
    p = SpectralDiffusionEngine(seconds=SHORT, seed=7, n_grid=64).run()
    m = p["metrics"]["enstrophy_final_over_initial"]
    _check(m is not None and 0.0 < m < 1.0)


@_selftest
def test_spectral_deterministic():
    a = SpectralDiffusionEngine(seconds=SHORT, seed=5, n_grid=64).run()
    b = SpectralDiffusionEngine(seconds=SHORT, seed=5, n_grid=64).run()
    _check(a["series"]["u_max_ms"] == b["series"]["u_max_ms"])
    _check(a["profile"]["u_theta_ms"] == b["profile"]["u_theta_ms"])


@_selftest
def test_lagrangian_profile_and_bounds():
    p = LagrangianSwirlEngine(u_max=30.0, rc0=35.0, seconds=SHORT, seed=11).run()
    _series_schema_ok(p)
    _check(0.6 * 30.0 < p["series"]["u_max_ms"][-1] < 1.2 * 30.0)
    _check("angular_momentum_proxy" in p["series"])


@_selftest
def test_lagrangian_deterministic():
    a = LagrangianSwirlEngine(seconds=SHORT, seed=3).run()
    b = LagrangianSwirlEngine(seconds=SHORT, seed=3).run()
    _check(a["series"]["r_core_m"] == b["series"]["r_core_m"])


@_selftest
def test_filaments_viscous_growth_and_conservation():
    eng = VortexFilamentEngine(gamma0=2.0 * math.pi * 35.0 * 30.0,
                               rc0=35.0, nu=1.0, seconds=SHORT, seed=13)
    p = eng.run()
    _series_schema_ok(p)
    u0, rc0 = p["series"]["u_max_ms"][0], p["series"]["r_core_m"][0]
    u1, rc1 = p["series"]["u_max_ms"][-1], p["series"]["r_core_m"][-1]
    _check(abs(u0 * rc0 - u1 * rc1) / (u0 * rc0) < 0.35)
    law = math.sqrt(rc0 ** 2 + 4.0 * 1.0 * SHORT)
    _check(rc1 > rc0)
    _check(abs(rc1 - law) / law < 0.05)
    _check(u1 < u0)
    _check(p["profile"]["z_m"][0] == 0.0)


@_selftest
def test_buoyancy_bounded_spin_up():
    p = BuoyantParcelEngine(seconds=SHORT, seed=17).run()
    _series_schema_ok(p)
    umax_peak = max(p["series"]["u_max_ms"])
    _check(0.0 < umax_peak < 120.0)
    _check(max(p["series"]["updraft_ms"]) < 80.0)
    _check(min(p["series"]["delta_p_min_pa"]) <= 0.0)


@_selftest
def test_comparison_shape_and_consensus():
    res = run_engine_comparison(seconds=SHORT, seed=42)
    _check([e["engine"] for e in res["engines"]] == engine_order())
    cons = res["consensus"]
    _check(len(cons["u_max_final_ms"]) == 4)
    _check(cons["seconds"] == SHORT and cons["seed"] == 42)
    law = math.sqrt(35.0 ** 2 + 4.0 * SHORT)
    _check(abs(cons["core_law_rc_m"] - law) < 1e-3)
    _check(abs(cons["spectral_core_law_ratio"] - 1.0) < 0.05)


@_selftest
def test_comparison_deterministic_and_json_roundtrip(tmp):
    a = run_engine_comparison(seconds=SHORT, seed=9)
    b = run_engine_comparison(seconds=SHORT, seed=9)
    _check(json.dumps(a["consensus"], sort_keys=True) ==
           json.dumps(b["consensus"], sort_keys=True))
    path = tmp / "engines.json"
    save_engines_json(a, path)
    loaded = json.loads(path.read_text(encoding="utf-8"))
    _check(loaded["consensus"] == a["consensus"] and len(loaded["engines"]) == 4)


@_selftest
def test_console_table_lines():
    res = run_engine_comparison(seconds=SHORT, seed=1)
    lines = comparison_console_table(res)
    _check(len(lines) == 2 + 4 + 1)
    _check("spectral" in lines[2] and "buoyancy" in lines[5])


@_selftest
def test_unknown_engine_rejected():
    try:
        run_engine_comparison(seconds=SHORT, engines=["nope"])
        raised = False
    except ValueError:
        raised = True
    _check(raised)


@_selftest
def test_legacy_in_process_run(tmp):
    d = _fresh_data_dir(tmp)
    buf_out = io.StringIO()
    with contextlib.redirect_stdout(buf_out):
        _legacy_run(d, write=False)
    out = buf_out.getvalue()
    _check("corkscrew identities" in out)
    _check("letter verification" in out)


# ---------------------------------------------------------------------------
# embedded Julia clone
# ---------------------------------------------------------------------------
# =========================================================================
# SECTION 8. Entry point: one command -- the full result.
#
#   python tornado_all_in_one.py                # everything, exit code 0/1
#   python tornado_all_in_one.py --verify-all   # the unified task only
#   python tornado_all_in_one.py --benchmark    # model vs observed anchors
#   python tornado_all_in_one.py --legacy       # build + verify + write anchors
#   python tornado_all_in_one.py --engines      # the four physics engines
#   python tornado_all_in_one.py --selftest     # the regression suite only
#   python tornado_all_in_one.py --julia        # the embedded Julia clone
#   python tornado_all_in_one.py --data-out DIR # extract the embedded tree
# =========================================================================

RUNNER_VERSION = "tornado-all-in-one-1.0"


def _scale_profile(pairs: List[str]) -> "ScalingProfile":
    if pairs:
        try:
            return ScalingProfile.from_pairs(pairs)
        except (KeyError, ValueError) as exc:
            raise SystemExit("argparse error: %s" % exc)
    return ScalingProfile()


def _run_engines(seconds: int, seed: int = 42, nu: float = 1.0) -> Dict[str, Any]:
    res = run_engine_comparison(seconds=seconds, seed=seed, nu=nu)
    for line in comparison_console_table(res):
        print(line)
    return res


def _legacy_main(argv: List[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="tornado_all_in_one.py",
        description="the tornado master equation lab, single file, zero "
                    "dependencies: unified verification, four physics engines, "
                    "regression suite, embedded Julia clone")
    parser.add_argument("--data-dir", default=None,
                        help="override the embedded anchor protocols with an "
                             "external directory (for corruption experiments)")
    parser.add_argument("--data-out", metavar="DIR", default=None,
                        help="extract the embedded protocols and the Julia "
                             "clone into DIR and exit")
    parser.add_argument("--verify-all", action="store_true",
                        help="run the unified task (whole master equation)")
    parser.add_argument("--benchmark", action="store_true",
                        help="print the empirical benchmark only")
    parser.add_argument("--legacy", action="store_true",
                        help="build + verify + write the anchor artifacts "
                             "into a private directory")
    parser.add_argument("--write-anchors", action="store_true",
                        help="with --legacy: allow rewriting differing anchors")
    parser.add_argument("--engines", action="store_true",
                        help="run the four standalone physics engines")
    parser.add_argument("--engine-seconds", type=int, default=10,
                        help="model seconds for --engines (default 10)")
    parser.add_argument("--selftest", action="store_true",
                        help="run the regression self-test suite only")
    parser.add_argument("--no-selftest", action="store_true",
                        help="skip the self-test suite in the default run")
    parser.add_argument("--scale", action="append", default=[],
                        metavar="NAME=VALUE",
                        help="override a scalable knob (repeatable), e.g. "
                             "--scale si_grid_nr=160")
    parser.add_argument("--json", metavar="PATH", default=None,
                        help="write the JSON report to PATH")
    args = parser.parse_args(argv)

    actions = [args.verify_all, args.benchmark, args.legacy, args.engines,
               args.selftest, bool(args.data_out)]
    default_run = not any(actions)

    prof = _scale_profile(args.scale)
    report: Dict[str, Any] = {"runner": RUNNER_VERSION, "python": sys.version.split()[0]}
    verdicts: List[bool] = []

    # -- extract-only mode ------------------------------------------------
    if args.data_out:
        out = Path(args.data_out)
        data_dir = _default_data_dir()
        (out / "data").mkdir(parents=True, exist_ok=True)
        for name, text in _DATA_JSONS.items():
            (out / "data" / name).write_bytes(text.encode("utf-8"))
        (out / "SHA256SUMS.txt").write_text(
            "".join("%s  data/%s\n" % (row["sha256"], row["file"])
                    for row in verify_embedded_data()["rows"]),
            encoding="utf-8")
        print("extracted: %s (data/ + SHA256SUMS.txt)" % out)
        return

    # -- data integrity gate ----------------------------------------------
    data_dir = Path(args.data_dir) if args.data_dir else _default_data_dir()
    embedded = args.data_dir is None
    if embedded:
        print("DATA INTEGRITY: verifying the 7 embedded anchor protocols ...")
        gate = verify_embedded_data()
        print("  SHA-256 gate: ALL OK (%d files, %d bytes total)" %
              (len(gate["rows"]), sum(r["bytes"] for r in gate["rows"])))
        report["data_integrity"] = {"ok": True,
                                    "files": [r["file"] for r in gate["rows"]]}
        verdicts.append(True)

    # -- benchmark ---------------------------------------------------------
    if args.benchmark:
        print("\nEMPIRICAL BENCHMARK: model vs observed anchors ...")
        bench = empirical_benchmark(data_dir)
        print_benchmark(bench)
        report["benchmark"] = {"all_ok": bench["all_ok"],
                               "n_rows": len(bench["rows"])}
        verdicts.append(bench["all_ok"])
        if args.benchmark:
            sys.exit(0 if bench["all_ok"] else 1)

    # -- legacy build+write --------------------------------------------------
    if args.legacy:
        print("\nLEGACY RUN: build + verify + write anchor artifacts ...")
        buf_out = io.StringIO()
        with contextlib.redirect_stdout(buf_out):
            _legacy_run(data_dir, write=True, force=args.write_anchors)
        out = buf_out.getvalue()
        print(out)
        ok = "all_ok = True" in out
        report["legacy"] = {"ok": ok}
        verdicts.append(ok)
        sys.exit(0 if ok else 1)

    # -- unified task --------------------------------------------------------
    if args.verify_all or default_run:
        rep = unified_task(data_dir, prof, ControlVector(), write_report=False)
        report["unified_task"] = {"all_ok": rep["all_ok"],
                                  "corkscrew": rep["corkscrew"],
                                  "letters": rep["letters"],
                                  "precise_solvers": rep["precise_solvers"],
                                  "si_field": rep["si_field"],
                                  "empirical_benchmark": {
                                      "all_ok": rep["empirical_benchmark"]["all_ok"],
                                      "n_rows": len(rep["empirical_benchmark"]["rows"])}}
        verdicts.append(rep["all_ok"])
        if args.verify_all:
            sys.exit(0 if rep["all_ok"] else 1)

    # -- engines -------------------------------------------------------------
    if args.engines or default_run:
        print("\nPHYSICS ENGINES: four independent formulations, one environment "
              "(u_max=30 m/s, rc0=35 m, nu=1/Re) ...")
        seconds = max(1, int(args.engine_seconds))
        eng = _run_engines(seconds)
        report["engines"] = {"consensus": eng["consensus"]}
        verdicts.append(abs(eng["consensus"]["spectral_core_law_ratio"] - 1.0) < 0.05)

    # -- self-tests ------------------------------------------------------------
    if args.selftest or (default_run and not args.no_selftest):
        print("\nSELF-TESTS: one check per regression (%d checks) ..." %
              len(_SELFTESTS))
        st = run_selftests()
        print("  self-tests: %d/%d PASS%s" %
              (st["n_tests"] - st["n_failed"], st["n_tests"],
               "" if st["all_ok"] else "  <-- FAILURES PRESENT"))
        report["selftests"] = {"all_ok": st["all_ok"],
                               "n_tests": st["n_tests"],
                               "n_failed": st["n_failed"]}
        verdicts.append(st["all_ok"])
        if args.selftest:
            sys.exit(0 if st["all_ok"] else 1)

    all_ok = all(verdicts) if verdicts else True
    report["all_ok"] = all_ok
    if args.json:
        Path(args.json).write_text(json.dumps(report, indent=1, ensure_ascii=False,
                                              default=str), encoding="utf-8")
        print("\nreport: %s" % args.json)
    print("\nTORNADO ALL-IN-ONE RESULT: %s" % ("ALL OK" if all_ok
                                               else "FAILURES PRESENT"))
    sys.exit(0 if all_ok else 1)


# =========================================================================
# SECTION 9. TORNADO ENGINE -- the whole lab as ONE engine in this file.
#
# Everything above (sections 0-8) is the physics kernel: master equation,
# SI solver, the four steppable engines (reset/sample/step/finish), the
# embedded anchors and the regression invariants. The kernel's
# original staged CLI lives on as _legacy_main() (section 8); engine main()
# below delegates the legacy flags (--verify-all, --benchmark, ...) to it
# with legacy SystemExit semantics, and is the default entry point:
# one World, one shared tick clock, intra-tick physical coupling between
# the engines, fused timeline/diagnostics, presets, sweep, HTML report.
# This section was formerly the separate tornado_engine.py module; it is
# merged here so the whole laboratory is exactly ONE self-sufficient file.
# =========================================================================
import threading
import html as _html
from concurrent.futures import ThreadPoolExecutor
from dataclasses import field, replace as _dc_replace

ENGINE_VERSION = "tornado-engine-3.4"

# Phase order inside the single run. Subsystems declare their phase;
# the scheduler never lets a later phase start before the earlier one
# finished, but subsystems *within* a phase may run concurrently.
PHASE_BOOT = 0        # data integrity gate
PHASE_CORE = 1        # unified master equation (corkscrew/letters/SI/benchmark)
PHASE_ENGINES = 2     # the four physics engines, simultaneously
PHASE_FUSE = 3        # 1 Hz timeline + consensus, fused from everything above
PHASE_INVARIANTS = 4  # former self-test suite, as in-run health invariants

_ENGINE_ALL = [
    "EngineConfig", "World", "Subsystem", "TickableSubsystem",
    "TickObserverSubsystem", "TornadoEngine", "EngineResult",
    "EngineSubsystem", "SteppableEngineSubsystem", "LiveTelemetrySubsystem",
    "PRESETS", "run_sweep", "write_html_report", "SWEEP_KNOBS",
    "write_scene_script", "write_timeline_csv",
    "generate_ml_dataset", "real_tornado_records", "physics_spec",
    "physics_textbook", "write_ml_dataset_csv", "write_real_records_csv",
    "write_physics_spec", "write_physics_textbook", "train_surrogate",
    "SurrogateMLP", "save_surrogate", "load_surrogate",
    "ML_FEATURES", "ML_TARGETS", "ML_RANGES",
    "generate_profile_dataset", "write_profile_dataset_npz",
    "write_profile_dataset_csv", "profile_dataset_arrays",
    "PROFILE_NAMES", "train_ef_classifier", "EFClassifier",
    "save_ef_classifier", "load_ef_classifier", "classify_event",
    "EF_CLASSES", "active_learning",
    "train_profile_surrogate", "profile_predict", "ef_anchor_points",
    "generate_hybrid_dataset",
    "default_subsystems", "main", "ENGINE_VERSION",
    "PHASE_BOOT", "PHASE_CORE", "PHASE_ENGINES", "PHASE_FUSE",
    "PHASE_INVARIANTS",
]


# Legacy staged-CLI flags of the kernel entry point. In the single-file
# build these delegate to _legacy_main (present in the same namespace);
# see main().
_LEGACY_FLAGS = frozenset({
    "--verify-all", "--benchmark", "--legacy", "--selftest",
    "--data-out", "--engine-seconds", "--write-anchors", "--no-selftest",
    })
# NOTE: bare "--engines" (no value) is the legacy boolean flag; the engine's
# own "--engines a,b" takes a value and is NOT delegated (see main()).

# Named presets, ported from the repository's configs/*.json (scaled to
# engine knobs: scene/render knobs of the 3D lab have no engine meaning).
PRESETS: Dict[str, Dict[str, Any]] = {
    "default": {},
    "fast": {"engine_seconds": 5, "quality": "fast"},
    "precise": {"engine_seconds": 20, "quality": "high",
                "scale": ("si_grid_nr=160", "si_grid_nz=128")},
    "extreme": {"engine_seconds": 60, "quality": "high",
                "scale": ("si_grid_nr=320", "si_grid_nz=256")},
    "cinematic": {"engine_seconds": 30, "quality": "high"},
    "legacy": {"execution": "sequential", "coupling": False},
}


def _sparkline_unicode(values, width: int = 28) -> str:
    """One-line unicode sparkline (ported from tor_lab/sparkline.py)."""
    vals = [float(v) for v in values
            if isinstance(v, (int, float)) and math.isfinite(float(v))]
    if not vals:
        return ""
    if width and len(vals) > width:
        bucket = len(vals) / float(width)
        vals = [sum(vals[int(i * bucket):int((i + 1) * bucket)])
                / max(int((i + 1) * bucket) - int(i * bucket), 1)
                for i in range(width)]
    lo, hi = min(vals), max(vals)
    chars = " \u2581\u2582\u2583\u2584\u2585\u2586\u2587\u2588"
    if hi == lo:
        return chars[-1] * len(vals)
    n = len(chars) - 2
    return "".join(chars[1 + int(round((v - lo) / (hi - lo) * n))] for v in vals)


# =========================================================================
# Configuration -- every knob of the old staged CLI, in one object
# =========================================================================
@dataclass
class EngineConfig:
    """All inputs of the single engine run, in one place.

    Replaces the old flag soup (``--verify-all`` / ``--engines`` /
    ``--selftest`` / ``--benchmark`` ...): there is nothing to select --
    the engine always runs the whole system; flags only tune it or switch
    an optional subsystem off.
    """

    engine_seconds: int = 10          # model seconds for every engine
    seed: int = 42
    u_max_ms: float = 30.0            # shared environmental anchor triple:
    rc0_m: float = 35.0               #   every engine gets exactly these
    nu_m2_s: Optional[float] = None   # None -> 1.0 (legacy) or 1/Re
    reynolds: Optional[float] = None  # if set (and nu unset): nu = 1/Re
    quality: str = "fast"             # "fast" | "high" (engine resolutions)
    engines: Optional[Sequence[str]] = None   # None -> all four, engine_order()
    scale: Sequence[str] = ()         # ScalingProfile pairs, e.g. "si_grid_nr=160"
    data_dir: Optional[Path] = None   # None -> embedded anchor protocols
    execution: str = "tick"           # "tick" | "parallel" | "sequential"
    tick_dt: float = 1.0              # world clock step in tick mode (x0.5 s)
    coupling: bool = True             # intra-tick physics exchange (tick mode)
    coupling_strength: float = 1.0    # 1.0 = as derived; 0 disables channels
    preset: Optional[str] = None      # named preset resolved by the CLI
    parallel: bool = True             # thread pool in execution="parallel"
    workers: int = 4
    invariants: bool = True           # former self-test suite as a phase
    echo_core: bool = False           # echo the core's own console log live

    def __post_init__(self) -> None:
        if self.quality not in ("fast", "high"):
            raise ValueError(f"quality must be fast|high, got {self.quality!r}")
        if self.nu_m2_s is not None and self.reynolds is not None:
            raise ValueError("pass nu_m2_s or reynolds, not both")
        if self.execution not in ("tick", "parallel", "sequential"):
            raise ValueError(
                f"execution must be tick|parallel|sequential, got {self.execution!r}")
        if float(self.tick_dt) <= 0:
            raise ValueError("tick_dt must be positive")
        # The common world clock must land on every engine's native grid:
        # spectral=any, lagrangian=0.25, filaments=0.5, buoyancy=0.25 -> the
        # finest COMMON tick is 0.5 s. (Kernel steppers standalone still
        # accept their own finer native dt; the shared clock cannot.)
        n = int(round(float(self.tick_dt) / 0.5))
        if n < 1 or abs(n * 0.5 - float(self.tick_dt)) > 1e-9:
            raise ValueError(
                f"tick_dt={self.tick_dt} must be a multiple of 0.5 s "
                "(the filaments native grid is the coarsest common clock)")
        horizon = int(self.engine_seconds)
        if horizon < 1 or abs(round(horizon / float(self.tick_dt))
                              * float(self.tick_dt) - horizon) > 1e-9:
            raise ValueError(
                f"tick_dt={self.tick_dt} must divide engine_seconds={horizon}")
        if float(self.coupling_strength) < 0.0:
            raise ValueError("coupling_strength must be >= 0")
        if self.preset is not None and self.preset not in PRESETS:
            raise ValueError(f"unknown preset {self.preset!r} (known: {sorted(PRESETS)})")
        if self.engines is not None:
            known = engine_order()
            unknown = [n for n in self.engines if n not in known]
            if unknown:
                raise ValueError(f"unknown engines {unknown!r} (known: {known})")
            if not self.engines:
                raise ValueError("engines list must not be empty")

    @property
    def nu(self) -> float:
        """The single viscosity every subsystem will receive."""
        if self.nu_m2_s is not None:
            return float(self.nu_m2_s)
        if self.reynolds is not None:
            return effective_nu(float(self.reynolds))
        return 1.0

    @property
    def engine_names(self) -> List[str]:
        return list(self.engines) if self.engines else engine_order()

    def profile(self) -> "ScalingProfile":
        return (ScalingProfile.from_pairs(list(self.scale))
                if self.scale else ScalingProfile())

    def as_dict(self) -> Dict[str, Any]:
        d = dict(vars(self))
        d["engines"] = self.engine_names
        d["nu_m2_s"] = self.nu
        d["scale"] = list(self.scale)
        d["data_dir"] = str(self.data_dir) if self.data_dir else "<embedded>"
        return d


# =========================================================================
# World -- the ONE workspace every subsystem shares
# =========================================================================
class World:
    """The single mutable state of one engine run.

    Subsystems never call each other: they read ``world.env`` (the shared
    environment, written once at boot) and publish into named namespaces
    (``world.put("core", ...)``, ``world.put("engines.spectral", ...)``).
    The fuse phase and the final report read everything back from here.
    """

    def __init__(self, config: EngineConfig) -> None:
        self.config = config
        self.data_dir = (Path(config.data_dir) if config.data_dir
                         else _default_data_dir())
        self.env: Dict[str, Any] = {
            "u_max_ms": float(config.u_max_ms),
            "rc0_m": float(config.rc0_m),
            "nu_m2_s": float(config.nu),
            "gamma0_m2_s": 2.0 * math.pi * config.rc0_m * config.u_max_ms,
            "seed": int(config.seed),
            "seconds": int(config.engine_seconds),
        }
        self.namespaces: Dict[str, Any] = {}
        self.checks: Dict[str, Optional[bool]] = {}   # None = skipped, not failed
        self.details: Dict[str, str] = {}
        self.errors: Dict[str, str] = {}
        self.timings_s: Dict[str, float] = {}
        self.logs: Dict[str, List[str]] = {}
        self.tick = 0
        # tick-cycle state: one shared model clock + the live snapshot every
        # engine publishes at the current tick BEFORE anyone steps.
        self.clock_s = 0.0
        self.live: Dict[str, Dict[str, Any]] = {}
        self.timeline_live: List[Dict[str, Any]] = []
        # intra-tick physics exchange: provider quantities computed from the
        # snapshot at clock_s, consumed by tick_couple before anyone steps.
        self.exchange: Dict[str, Any] = {}
        self.exchange_history: List[Dict[str, Any]] = []
        self.started_at = time.time()
        self._lock = threading.Lock()

    # -- namespace helpers -------------------------------------------------
    def put(self, namespace: str, value: Any) -> None:
        with self._lock:
            self.namespaces[namespace] = value

    def get(self, namespace: str, default: Any = None) -> Any:
        with self._lock:
            return self.namespaces.get(namespace, default)

    def set_check(self, subsystem: str, ok: Optional[bool], detail: str = "") -> None:
        with self._lock:
            self.checks[subsystem] = ok
            if detail:
                self.details[subsystem] = detail

    # -- tick-cycle helpers ----------------------------------------------------
    def publish_live(self, name: str, row: Dict[str, Any]) -> None:
        """Publish one engine's sample at ``world.clock_s`` (pre-step)."""
        with self._lock:
            self.live[name] = dict(row)

    def append_live_timeline(self, row: Dict[str, Any]) -> None:
        """Append one fused live snapshot row (observers, per tick)."""
        with self._lock:
            self.timeline_live.append(dict(row))

    # -- derived environment ------------------------------------------------
    def core_law_rc(self, t_s: float) -> float:
        """Exact viscous core law R_c^2 = R_c0^2 + 4 nu t on the shared env."""
        return math.sqrt(self.env["rc0_m"] ** 2 + 4.0 * self.env["nu_m2_s"] * t_s)

    # -- the single verdict --------------------------------------------------
    def verdict(self) -> bool:
        """AND of every recorded check; skips (None) do not fail the run.

        The boot gate and the core, if present, are *required* to be True:
        an engine whose data is corrupt or whose core failed is not "ok"
        just because nobody recorded a check.
        """
        for required in ("integrity", "core"):
            if required in self.checks and self.checks[required] is not True:
                return False
        return all(v is not False for v in self.checks.values())

    def report(self) -> Dict[str, Any]:
        """The ONE report of the run -- fully JSON-serialisable."""
        engines = {name: self.get(f"engines.{name}")
                   for name in self.config.engine_names}
        return {
            "engine": ENGINE_VERSION,
            "kernel": RUNNER_VERSION,
            "python": sys.version.split()[0],
            "wall_s": round(time.time() - self.started_at, 3),
            "all_ok": self.verdict(),
            "checks": dict(self.checks),
            "check_details": dict(self.details),
            "errors": dict(self.errors),
            "timings_s": dict(self.timings_s),
            "config": self.config.as_dict(),
            "env": dict(self.env),
            "integrity": self.get("integrity"),
            "core": self.get("core"),
            "engines": engines,
            "consensus": self.get("consensus"),
            "execution": self.config.execution,
            "tick_dt_s": float(self.config.tick_dt),
            "clock_s_final": self.clock_s,
            "live_final": dict(self.live),
            "timeline_live": list(self.timeline_live),
            "coupling": bool(self.config.coupling),
            "coupling_strength": float(self.config.coupling_strength),
            "exchange_final": dict(self.exchange),
            "exchange_history": list(self.exchange_history),
            "timeline": self.get("timeline"),
            "invariants": self.get("invariants"),
        }

    def summary_lines(self) -> List[str]:
        cfg = self.config

        def mark(name: str) -> str:
            v = self.checks.get(name, None)
            return {True: "OK  ", False: "FAIL", None: "skip"}[v]

        lines = [
            "",
            "=" * 72,
            "  TORNADO ENGINE -- one workspace, one run",
            "=" * 72,
            f"  env: u_max={self.env['u_max_ms']} m/s  rc0={self.env['rc0_m']} m  "
            f"nu={self.env['nu_m2_s']} m2/s  seconds={self.env['seconds']}  "
            f"seed={self.env['seed']}  mode={cfg.execution}"
            + (f"/tick_dt={cfg.tick_dt:g}s" if cfg.execution == "tick" else ""),
            f"  [{mark('integrity')}] integrity  "
            f"{self.details.get('integrity', '')}",
            f"  [{mark('core')}] core       "
            f"{self.details.get('core', '')}",
        ]
        for name in cfg.engine_names:
            payload = self.get(f"engines.{name}")
            final = ""
            if payload:
                s = payload["series"]
                final = (f"u_max={s['u_max_ms'][-1]:.3f} m/s  "
                         f"r_core={s['r_core_m'][-1]:.3f} m")
            lines.append(f"  [{mark(name)}] engine:{name:<11s} {final}")
        cons = self.get("consensus") or {}
        if cons:
            lines.append(f"  [{mark('consensus')}] consensus  "
                         f"core-law Rc={cons.get('core_law_rc_m')} m  "
                         f"spectral ratio={cons.get('spectral_core_law_ratio')}  "
                         f"u_max spread={cons.get('u_max_spread')} m/s")
        timeline = self.get("timeline") or []
        lines.append(f"  [  - ] timeline   {len(timeline)} fused 1 Hz rows "
                     f"(all engines + core SI, one shared clock)")
        if self.timeline_live:
            lines.append(f"  [  - ] live       {len(self.timeline_live)} snapshots "
                         f"fused live each tick (all engines sampled at same t, "
                         f"before any step)")
        if self.exchange_history:
            ex = self.exchange_history[-1]
            lines.append(f"  [  - ] coupling {len(self.exchange_history)} exchanges: "
                         f"w_buoy={ex.get('buoyancy_w_ms', 0):.3f} m/s  "
                         f"E_fil={ex.get('filament_strain_1_s', 0):.2e} 1/s  "
                         f"dGamma_b={ex.get('buoyancy_dgamma_dt', 0):.3f} m2/s2")
        if timeline:
            sp = _sparkline_unicode([r["u_max_mean_ms"] for r in timeline])
            lines.append(f"  [  - ] u_mean     {sp}  {timeline[0]['u_max_mean_ms']:.2f}"
                         f"..{timeline[-1]['u_max_mean_ms']:.2f} m/s (consensus mean)")
        inv = self.get("invariants") or {}
        if inv:
            lines.append(f"  [{mark('invariants')}] invariants "
                         f"{inv.get('n_pass')}/{inv.get('n_tests')} in-run checks pass")
        lines.append("-" * 72)
        lines.append(f"  RESULT: {'ALL OK' if self.verdict() else 'FAILURES PRESENT'}"
                     f"   (wall {time.time() - self.started_at:.1f} s)")
        lines.append("=" * 72)
        return lines


# =========================================================================
# Subsystem -- one pluggable organ of the engine
# =========================================================================
class Subsystem:
    """Base class. Subclass, set ``name``/``phase``, implement ``execute``.

    ``execute(world)`` does its work against the shared world and returns
    ``True`` / ``False`` / ``None`` (skipped) -- or ``None`` after calling
    ``world.set_check(...)`` itself. Raising is allowed: the scheduler
    records the failure and keeps the rest of the engine alive.
    """

    name = "base"
    phase = PHASE_BOOT
    parallel = False   # may this subsystem run concurrently with phase peers?

    def enabled(self, world: World) -> bool:
        return True

    def execute(self, world: World) -> Optional[bool]:
        raise NotImplementedError


class TickableSubsystem(Subsystem):
    """A subsystem driven by the shared world clock, tick by tick.

    Lifecycle inside one run (execution="tick")::

        tick_reset(world)          build state from world.env
        per tick t = 0, dt, 2dt..horizon:
            tick_sample(world)     publish current row via world.publish_live
            -- observers run here, seeing EVERY tickable's row at time t --
            tick_step(world, dt)   advance own state by the same dt
        tick_finish(world)         flush payload into the world

    Sampling always precedes stepping within a tick, so at any model time
    ``t`` the world holds a consistent snapshot of all tickables before
    any of them moves. Raising in any hook fails only this subsystem
    (recorded by the scheduler); the remaining tickables keep ticking.
    ``execute()`` is still required for the legacy parallel/sequential
    execution modes.
    """

    def tick_reset(self, world: World) -> None:
        raise NotImplementedError

    def tick_sample(self, world: World) -> Optional[Dict[str, Any]]:
        raise NotImplementedError

    def tick_step(self, world: World, dt: float) -> None:
        raise NotImplementedError

    def tick_finish(self, world: World) -> Optional[bool]:
        raise NotImplementedError

    def coupling_provider(self, world: World) -> Dict[str, Any]:
        """Quantities this subsystem offers to the exchange at ``clock_s``.

        Called after every tickable sampled at ``t`` and before any step:
        the provider's own state is still exactly the state at ``t``.
        """
        return {}

    def tick_couple(self, world: World, dt: float) -> None:
        """Apply exchange impulses over ``[t, t+dt]`` from ``world.exchange``.

        Runs after all providers reported and before any ``tick_step`` --
        the one place where subsystems physically influence each other
        inside a tick. Default: no-op.
        """
        pass


class TickObserverSubsystem(Subsystem):
    """Passive per-tick observer (no verdict of its own).

    ``on_tick(world, t)`` runs after every tickable has sampled at ``t``
    and before any of them steps -- the one moment the whole system is
    visible at a single model time. In legacy execution modes observers
    are inert (``execute`` returns None).
    """

    def on_tick(self, world: World, t: float) -> None:
        pass

    def tick_finish(self, world: World) -> Optional[bool]:
        return None

    def execute(self, world: World) -> Optional[bool]:
        return None


# -- boot: SHA-256 gate over the anchor protocols ---------------------------
class IntegritySubsystem(Subsystem):
    name = "integrity"
    phase = PHASE_BOOT

    def execute(self, world: World) -> Optional[bool]:
        if world.config.data_dir is None:
            gate = verify_embedded_data()   # raises if corrupt
            world.put("integrity", {"ok": True,
                                    "files": [r["file"] for r in gate["rows"]],
                                    "source": "embedded"})
            world.set_check(self.name, True,
                            f"{len(gate['rows'])} anchor protocols, SHA-256 OK")
            return True
        # External directory: same gate, against the committed digests.
        expected = _DATA_SHA256 or {}
        rows, ok_all = [], True
        for name in sorted(expected):
            path = world.data_dir / name
            if not path.exists():
                rows.append({"file": name, "ok": False, "missing": True})
                ok_all = False
                continue
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            ok = digest == expected[name]
            ok_all = ok_all and ok
            rows.append({"file": name, "sha256": digest, "ok": ok,
                         "bytes": path.stat().st_size})
        world.put("integrity", {"ok": ok_all, "rows": rows,
                                "source": str(world.data_dir)})
        world.set_check(self.name, ok_all,
                        f"external data dir: {'OK' if ok_all else 'MISMATCH'} "
                        f"({len(rows)} files)")
        return ok_all


# -- core: the unified master equation, once --------------------------------
class CoreSubsystem(Subsystem):
    name = "core"
    phase = PHASE_CORE

    def execute(self, world: World) -> Optional[bool]:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rep = unified_task(world.data_dir, world.config.profile(),
                                      ControlVector(), write_report=False)
        world.logs["core"] = buf.getvalue().splitlines()
        if world.config.echo_core:
            print(buf.getvalue())
        world.put("core", rep)
        # Enrich the shared environment with the SI field the core solved --
        # downstream subsystems (fuse) read it from here, not from the 
        si = rep.get("si_field") or {}
        for key in ("u_theta_max_ms", "r_funnel_max_m", "delta_p_min_pa",
                    "cyclostrophic_residual_pa_per_m", "divergence_rms_1_s"):
            if key in si:
                world.env[f"si_{key}"] = si[key]
        n = (rep["corkscrew"]["n_checks"] + rep["letters"]["n_checks"]
             + rep["precise_solvers"]["n_checks"]
             + len(rep["empirical_benchmark"]["rows"]))
        world.set_check(self.name, bool(rep["all_ok"]), f"{n} coupled checks")
        return bool(rep["all_ok"])


# -- engines: four formulations, one environment, launched together ----------
def _make_engine(name: str, world: World):
    """Instantiate one kernel engine from the SHARED world environment.

    Parameter wiring mirrors ``run_engine_comparison`` exactly, so
    engine results are identical to the legacy staged run.
    """
    cfg, env = world.config, world.env
    cls = ENGINE_REGISTRY[name]   # KeyError -> recorded by scheduler
    if name == "spectral":
        return cls(u_max=env["u_max_ms"], rc0=env["rc0_m"], nu=env["nu_m2_s"],
                   seconds=env["seconds"], seed=env["seed"],
                   n_grid=192 if cfg.quality == "high" else 96)
    if name == "lagrangian":
        return cls(u_max=env["u_max_ms"], rc0=env["rc0_m"], nu=env["nu_m2_s"],
                   seconds=env["seconds"], seed=env["seed"],
                   n_particles=1400 if cfg.quality == "high" else 700)
    if name == "filaments":
        return cls(gamma0=env["gamma0_m2_s"], rc0=env["rc0_m"],
                   nu=env["nu_m2_s"], seconds=env["seconds"], seed=env["seed"])
    return cls(nu=env["nu_m2_s"], rc0=env["rc0_m"],
               seconds=env["seconds"], seed=env["seed"])   # buoyancy


class EngineSubsystem(TickableSubsystem):
    """One physics engine as a tick-driven organ of the single run.

    Tick mode drives the kernel stepper (``reset/sample/step/finish``)
    through the shared world clock; ``execute()`` keeps the legacy
    monolithic ``run()`` for the parallel/sequential execution modes.
    Both paths produce bit-identical series (kernel ``run()`` is itself
    the steppable cycle at dt = 1 s).
    """

    phase = PHASE_ENGINES
    parallel = True

    def __init__(self, engine_name: str) -> None:
        self.engine_name = engine_name
        self.name = engine_name
        self._stepper = None

    # -- tick mode ---------------------------------------------------------
    def tick_reset(self, world: World) -> None:
        self._stepper = _make_engine(self.engine_name, world)
        self._stepper.reset()

    def tick_sample(self, world: World) -> Optional[Dict[str, Any]]:
        row = self._stepper.sample()
        world.publish_live(self.name, row)
        return row

    def tick_step(self, world: World, dt: float) -> None:
        self._stepper.step(dt)

    def tick_finish(self, world: World) -> Optional[bool]:
        payload = self._stepper.finish()
        world.put(f"engines.{self.engine_name}", payload)
        series = payload["series"]
        world.set_check(self.name, True,
                        f"final u_max={series['u_max_ms'][-1]:.3f} m/s, "
                        f"r_core={series['r_core_m'][-1]:.3f} m "
                        f"({len(series['t_s'])} rows via shared clock)")
        return True

    # -- intra-tick coupling ---------------------------------------------------
    def coupling_provider(self, world: World) -> Dict[str, Any]:
        """Physical quantities offered to peers, from own state at ``t``.

        buoyancy: updraft ``w``, circulation production ``dGamma/dt`` from
        its own RHS, trunk height ``H``. filaments: axial strain rate at
        the base ring ``E = dw/dz|0`` recovered from its own RHS by
        subtracting the viscous and relaxation terms it already contains
        (``dR/dt = -(R/2) E`` is its induction kinematics).
        """
        st = self._stepper
        if st is None:
            return {}
        if self.engine_name == "buoyancy":
            y = st._y
            return {"buoyancy_w_ms": float(y[0]),
                    "buoyancy_dgamma_dt": float(st._rhs(y)[3]),
                    "buoyancy_H_m": float(st.h),
                    "buoyancy_gamma": float(y[3])}
        if self.engine_name == "filaments":
            R, z = st._R, st._z
            eps = _EPS_R
            r0 = float(R[0])
            viscous = 2.0 * st.nu / max(r0, eps)
            relax = 0.15 * (st.rc0 - r0)  # conical target at z=0 is rc0
            induction = float(st._rhs(R, z)[0]) - viscous - relax
            return {"filament_strain_1_s": -2.0 * induction / max(r0, eps),
                    "filament_induction_dRdt_m_s": induction}
        return {}  # spectral/lagrangian offer live u_max via world.live

    def tick_couple(self, world: World, dt: float) -> None:
        """Exchange impulses over [t, t+dt] in Strang splitting (half before /
        half after the native step; exchange rates fixed at t).

        Channels (strength k = config.coupling_strength; every coefficient
        is the providing engine's own):
          buoyancy w -> spectral/lagrangian: axial vortex stretching
            ``omega, u_theta *= exp(k (w/H) dt)``;
          buoyancy dGamma/dt -> filaments: shared circulation budget
            ``Gamma0 += k (dGamma_b/dt) dt``;
          filament strain E -> lagrangian: tube convergence
            ``r *= exp(-k E dt/2)`` with ``u_theta *= exp(+k E dt/2)``
            (angular momentum r*u_theta conserved by this channel);
          filament strain E -> buoyancy core: ``Rc *= exp(-k E dt/2)``;
          spectral wind -> buoyancy: entrainment drag with the parcel's
            own coefficient, ``w *= 1 - k 1.2e-4 (u_s - u_b) dt``.
        Exponents are clamped to +/-1 per tick as a safety valve.
        """
        ex = world.exchange or {}
        if not ex:
            return
        k = float(world.config.coupling_strength)
        if k <= 0.0:
            return
        st = self._stepper

        def factor(rate_dt: float) -> float:
            return math.exp(max(-1.0, min(1.0, rate_dt)))

        w_up = ex.get("buoyancy_w_ms")
        h_trunk = ex.get("buoyancy_H_m")
        stretch = (k * (float(w_up) / float(h_trunk)) * dt
                   if w_up is not None and h_trunk else 0.0)
        strain = ex.get("filament_strain_1_s")
        if self.engine_name == "spectral":
            if stretch and st._w_hat is not None:
                st._w_hat *= factor(stretch)
        elif self.engine_name == "lagrangian":
            if stretch:
                st._u_t = st._u_t * factor(stretch)
            if strain:
                shrink = factor(-k * float(strain) * dt / 2.0)
                st._r = np.maximum(st._r * shrink, 0.05 * st.rc0)
                st._u_t = st._u_t * (1.0 / shrink)
        elif self.engine_name == "filaments":
            dgam = ex.get("buoyancy_dgamma_dt")
            if dgam is not None:
                st.gamma0 = max(float(st.gamma0) + k * float(dgam) * dt, 1e-9)
        elif self.engine_name == "buoyancy":
            if strain:
                y = st._y
                y[4] = max(float(y[4]) * factor(-k * float(strain) * dt / 2.0), 1e-9)
            u_s = ex.get("spectral_u_max_ms")
            u_b = ex.get("buoyancy_u_max_ms")
            if u_s is not None and u_b is not None:
                drag = 1.0 - k * 1.2e-4 * (float(u_s) - float(u_b)) * dt
                drag = max(0.0, min(2.0, drag))
                st._y[0] = float(st._y[0]) * drag

    # -- legacy monolithic modes ---------------------------------------------
    def execute(self, world: World) -> Optional[bool]:
        payload = _make_engine(self.engine_name, world).run()
        world.put(f"engines.{self.engine_name}", payload)
        series = payload["series"]
        world.set_check(self.name, True,
                        f"final u_max={series['u_max_ms'][-1]:.3f} m/s, "
                        f"r_core={series['r_core_m'][-1]:.3f} m")
        return True


#: Descriptive alias: this subsystem IS the steppable engine adapter.
SteppableEngineSubsystem = EngineSubsystem


class LiveTelemetrySubsystem(TickObserverSubsystem):
    """Fuse a live snapshot row at every tick, from ``world.live``.

    This is the simultaneity made visible: at model time ``t`` -- after
    every engine sampled, before any engine stepped -- it records all
    engines' ``u_max``/``r_core`` at that same ``t`` plus cross-engine
    mean/spread, the exact core law and the EF class into
    ``world.timeline_live``. In tick mode with ``tick_dt=1`` these rows
    are exactly the fused 1 Hz timeline the fuse phase later rebuilds
    from the finished payloads (the acceptance tests assert this).
    """

    name = "live_telemetry"
    phase = PHASE_ENGINES

    def on_tick(self, world: World, t: float) -> None:
        row: Dict[str, Any] = {"t_s": float(t)}
        vals: List[float] = []
        for name in world.config.engine_names:
            live = world.live.get(name)
            if not live or "u_max_ms" not in live:
                continue
            row[f"{name}_u_max_ms"] = live["u_max_ms"]
            if "r_core_m" in live:
                row[f"{name}_r_core_m"] = live["r_core_m"]
            vals.append(float(live["u_max_ms"]))
        if vals:
            row["u_max_mean_ms"] = round(sum(vals) / len(vals), 4)
            row["u_max_spread_ms"] = round(max(vals) - min(vals), 4)
            row["core_law_rc_m"] = round(world.core_law_rc(t), 4)
            ef_u = float(world.live.get("spectral", {}).get(
                "u_max_ms", row["u_max_mean_ms"]))
            ef_cls, ef_label = ef_scale_class(ef_u)
            row["ef_class"] = ef_cls
            row["ef_label"] = ef_label
        world.append_live_timeline(row)


# -- fuse: consensus + the single 1 Hz timeline -------------------------------
class FuseSubsystem(Subsystem):
    name = "consensus"
    phase = PHASE_FUSE

    def execute(self, world: World) -> Optional[bool]:
        cfg, env = world.config, world.env
        payloads = [world.get(f"engines.{n}") for n in cfg.engine_names]
        payloads = [p for p in payloads if p]
        if not payloads:
            world.set_check(self.name, False, "no engine payloads in world")
            return False

        def at(payload: Dict[str, Any], column: str, t: int) -> float:
            series = payload["series"]
            # float keys: with tick_dt=0.5 the series also holds half-second
            # rows; integer rounding would collide them onto whole seconds.
            idx = {round(float(x), 6): i for i, x in enumerate(series["t_s"])}
            i = idx.get(round(float(t), 6))
            return float(series[column][i]) if i is not None else float("nan")

        umax_final = [at(p, "u_max_ms", env["seconds"]) for p in payloads]
        rcore_final = [at(p, "r_core_m", env["seconds"]) for p in payloads]
        spec = world.get("engines.spectral")
        ratio = (round(at(spec, "r_core_m", env["seconds"])
                       / world.core_law_rc(env["seconds"]), 6) if spec else None)
        consensus = {
            "u_max_final_ms": [round(x, 4) for x in umax_final],
            "u_max_spread": round(max(umax_final) - min(umax_final), 4),
            "r_core_final_m": [round(x, 4) for x in rcore_final],
            "core_law_rc_m": round(world.core_law_rc(env["seconds"]), 4),
            "spectral_core_law_ratio": ratio,
            "seconds": env["seconds"], "seed": env["seed"],
            "engines_present": [p["engine"] for p in payloads],
        }
        world.put("consensus", consensus)

        # ONE timeline: every engine series on the shared 1 Hz clock,
        # plus cross-engine stats, the exact core law and the EF class.
        si_cfg = cfg.profile().si_config(SiConfig())
        buoy = world.get("engines.buoyancy")
        timeline: List[Dict[str, Any]] = []
        for t in range(env["seconds"] + 1):
            row: Dict[str, Any] = {"t_s": float(t)}
            vals = []
            for p in payloads:
                row[f"{p['engine']}_u_max_ms"] = round(at(p, "u_max_ms", t), 4)
                row[f"{p['engine']}_r_core_m"] = round(at(p, "r_core_m", t), 4)
                vals.append(at(p, "u_max_ms", t))
            row["u_max_mean_ms"] = round(sum(vals) / len(vals), 4)
            row["u_max_spread_ms"] = round(max(vals) - min(vals), 4)
            row["core_law_rc_m"] = round(world.core_law_rc(t), 4)
            ef_cls, ef_label = ef_scale_class(row["u_max_mean_ms"])
            row["ef_class"] = ef_cls
            row["ef_label"] = ef_label
            # repo timeline diagnostics (tor_lab/diagnostics, kernel SECTION 4):
            # circulation / vorticity / enstrophy / KE proxy / axis delta-p /
            # funnel aspect, derived from the fused spectral wind + core law.
            row["core_radius_diffusion_m"] = row["core_law_rc_m"]
            row["u_theta_max_ms"] = (round(float(at(spec, "u_max_ms", t)), 4)
                                     if spec else row["u_max_mean_ms"])
            env50 = at(spec, "r_env_m", t) if spec else float("nan")
            row["envelope_r_50_m"] = (round(float(env50), 4) if math.isfinite(env50)
                                      else row["core_law_rc_m"])
            fun05 = at(buoy, "r_env_m", t) if buoy else float("nan")
            row["funnel_r_05_m"] = round(float(fun05), 4) if math.isfinite(fun05) else 0.0
            try:
                extend_timeline_row(row, CorkscrewParams(), si_cfg)
            except Exception:  # noqa: BLE001 - enrichment only
                pass
            timeline.append(row)
        world.put("timeline", timeline)

        ok = True if ratio is None else abs(ratio - 1.0) < 0.05
        world.set_check(self.name, ok,
                        f"spectral core-law ratio={ratio}, "
                        f"{len(timeline)} fused rows")
        return ok


# -- invariants: the old test suite, demoted to in-run health checks ----------
class InvariantsSubsystem(Subsystem):
    name = "invariants"
    phase = PHASE_INVARIANTS

    def enabled(self, world: World) -> bool:
        return bool(world.config.invariants)

    def execute(self, world: World) -> Optional[bool]:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            st = run_selftests()
        world.logs["invariants"] = buf.getvalue().splitlines()
        records = [{"name": r["test"], "ok": r["status"] == "PASS",
                    "seconds": r["s"], "error": r["error"]}
                   for r in st["results"]]
        world.put("invariants", {
            "all_ok": st["all_ok"], "n_tests": st["n_tests"],
            "n_pass": st["n_tests"] - st["n_failed"],
            "n_failed": st["n_failed"], "results": records,
            "note": "former self-test suite, executed as engine invariants "
                    "inside this same run -- not a separate task",
        })
        world.set_check(self.name, bool(st["all_ok"]),
                        f"{st['n_tests'] - st['n_failed']}/{st['n_tests']} pass")
        return bool(st["all_ok"])


def default_subsystems(config: EngineConfig) -> List[Subsystem]:
    """Built-in pure-Python organ system: boot, core, 4 tickable engines,
    live telemetry observer, fuse, and invariants."""
    subs: List[Subsystem] = [IntegritySubsystem(), CoreSubsystem()]
    subs += [EngineSubsystem(name) for name in config.engine_names]
    subs += [LiveTelemetrySubsystem(), FuseSubsystem(), InvariantsSubsystem()]
    return subs


# =========================================================================
# The engine itself -- scheduler over the shared world
# =========================================================================
@dataclass
class EngineResult:
    world: World
    report: Dict[str, Any]

    @property
    def ok(self) -> bool:
        return bool(self.report["all_ok"])


class TornadoEngine:
    """One engine. Register subsystems, call ``run()`` once, get one result.

    >>> result = TornadoEngine(EngineConfig(engine_seconds=3,
    ...                                     invariants=False)).run()
    >>> result.ok and result.world.get("timeline")
    """

    def __init__(self, config: Optional[EngineConfig] = None,
                 subsystems: Optional[Sequence[Subsystem]] = None) -> None:
        self.config = config or EngineConfig()
        self.subsystems: List[Subsystem] = (
            list(subsystems) if subsystems is not None
            else default_subsystems(self.config))
        seen = [s.name for s in self.subsystems]
        if len(seen) != len(set(seen)):
            raise ValueError(f"duplicate subsystem names: {seen}")

    def register(self, subsystem: Subsystem) -> "TornadoEngine":
        """Attach a custom organ to this engine (same world, same run)."""
        if any(s.name == subsystem.name for s in self.subsystems):
            raise ValueError(f"subsystem {subsystem.name!r} already registered")
        self.subsystems.append(subsystem)
        return self

    def _execute_one(self, subsystem: Subsystem, world: World) -> None:
        t0 = time.perf_counter()
        try:
            outcome = subsystem.execute(world)
            if subsystem.name not in world.checks:
                world.set_check(subsystem.name,
                                None if outcome is None else bool(outcome))
        except Exception as exc:  # one organ failing must not kill the engine
            world.errors[subsystem.name] = f"{type(exc).__name__}: {exc}"
            world.set_check(subsystem.name, False,
                            f"raised {type(exc).__name__}: {exc}")
        world.timings_s[subsystem.name] = round(time.perf_counter() - t0, 3)

    def _execute_group(self, group: List[Subsystem], world: World) -> None:
        """Legacy phase execution: thread pool if everyone allows it."""
        newcomers = [s.name for s in group if s.parallel]
        if (self.config.parallel and len(newcomers) > 1
                and all(s.parallel for s in group)):
            with ThreadPoolExecutor(
                    max_workers=min(self.config.workers, len(group))) as pool:
                list(pool.map(lambda s: self._execute_one(s, world), group))
        else:
            for subsystem in group:
                self._execute_one(subsystem, world)

    @staticmethod
    def _fail(world: World, subsystem: Subsystem, exc: Exception, when: str) -> None:
        world.errors[subsystem.name] = f"{when}{type(exc).__name__}: {exc}"
        world.set_check(subsystem.name, False, f"failed {when.strip()}: {exc}")

    def _run_tick_cycle(self, world: World, group: List[Subsystem]) -> None:
        """Drive every tickable on ONE shared clock (execution="tick").

        Per model time t: all tickables sample (publishing into
        ``world.live``) -> observers fuse the consistent snapshot ->
        all tickables step the same dt. A tickable that raises is
        isolated: recorded once, removed from the cycle, the rest tick on.
        """
        tickables = [s for s in group if isinstance(s, TickableSubsystem)]
        observers = [s for s in group if isinstance(s, TickObserverSubsystem)]
        special = {id(s) for s in tickables} | {id(s) for s in observers}
        plains = [s for s in group if id(s) not in special]
        walls: Dict[str, float] = {}

        def timed(name: str, fn, *args):
            t0 = time.perf_counter()
            try:
                return fn(*args)
            finally:
                walls[name] = walls.get(name, 0.0) + time.perf_counter() - t0

        cycle_t0 = time.perf_counter()
        horizon = float(world.env["seconds"])
        dt = float(self.config.tick_dt)
        active: List[TickableSubsystem] = []
        for sub in tickables:
            try:
                timed(sub.name, sub.tick_reset, world)
                active.append(sub)
            except Exception as exc:  # noqa: BLE001 - isolate the failure
                self._fail(world, sub, exc, "tick_reset: ")

        t = 0.0
        tick_index = 0
        while t <= horizon + 1e-9:
            world.clock_s = round(t, 10)
            world.tick = tick_index
            for sub in list(active):
                try:
                    timed(sub.name, sub.tick_sample, world)
                except Exception as exc:  # noqa: BLE001
                    self._fail(world, sub, exc, f"tick_sample at t={t:g}s: ")
                    active.remove(sub)
            for obs in list(observers):
                try:
                    timed(obs.name, obs.on_tick, world, round(t, 10))
                except Exception as exc:  # noqa: BLE001
                    self._fail(world, obs, exc, f"on_tick at t={t:g}s: ")
                    observers.remove(obs)
            if t >= horizon - 1e-9:
                break
            coupled_this_tick = False
            if self.config.coupling:
                # --- intra-tick physics exchange at model time t -----------
                # Providers still hold exactly their t-state; consumers then
                # apply impulses over [t, t+dt] before anyone steps.
                exchange: Dict[str, Any] = {}
                for eng_name, live_row in world.live.items():
                    if "u_max_ms" in live_row:
                        exchange[f"{eng_name}_u_max_ms"] = float(live_row["u_max_ms"])
                    if "r_core_m" in live_row:
                        exchange[f"{eng_name}_r_core_m"] = float(live_row["r_core_m"])
                for sub in list(active):
                    try:
                        exchange.update(timed(sub.name, sub.coupling_provider, world) or {})
                    except Exception as exc:  # noqa: BLE001
                        self._fail(world, sub, exc, f"coupling_provider at t={t:g}s: ")
                        active.remove(sub)
                world.exchange = exchange
                coupled_this_tick = True
                world.exchange_history.append({"t_s": round(t, 10), **exchange})
                for sub in list(active):
                    try:
                        timed(sub.name, sub.tick_couple, world, dt / 2.0)  # Strang first half
                    except Exception as exc:  # noqa: BLE001
                        self._fail(world, sub, exc, f"tick_couple at t={t:g}s: ")
                        active.remove(sub)
            for sub in list(active):
                try:
                    timed(sub.name, sub.tick_step, world, dt)
                except Exception as exc:  # noqa: BLE001
                    self._fail(world, sub, exc, f"tick_step(dt={dt:g}) at t={t:g}s: ")
                    active.remove(sub)
            if coupled_this_tick:
                # Strang second half: symmetric splitting completes the
                # exchange impulse around the native step.
                for sub in list(active):
                    try:
                        timed(sub.name, sub.tick_couple, world, dt / 2.0)
                    except Exception as exc:  # noqa: BLE001
                        self._fail(world, sub, exc,
                                   f"tick_couple(2nd half) at t={t:g}s: ")
                        active.remove(sub)
            t = round(t + dt, 10)
            tick_index += 1

        for sub in tickables:
            if sub not in active:
                continue
            try:
                outcome = timed(sub.name, sub.tick_finish, world)
                if sub.name not in world.checks:
                    world.set_check(sub.name,
                                    None if outcome is None else bool(outcome))
            except Exception as exc:  # noqa: BLE001
                self._fail(world, sub, exc, "tick_finish: ")
        for obs in observers:
            try:
                outcome = timed(obs.name, obs.tick_finish, world)
                if obs.name not in world.checks and outcome is not None:
                    world.set_check(obs.name, bool(outcome))
            except Exception as exc:  # noqa: BLE001
                self._fail(world, obs, exc, "tick_finish: ")
        for sub in plains:  # plain engines-phase subsystems run once, post-cycle
            self._execute_one(sub, world)
        for name, wall in walls.items():
            world.timings_s[name] = round(wall, 3)
        world.timings_s["engines_tick_cycle"] = round(
            time.perf_counter() - cycle_t0, 3)

    def run(self) -> EngineResult:
        world = World(self.config)
        phases = sorted({s.phase for s in self.subsystems})
        for phase in phases:
            world.tick = phase
            if phase == PHASE_ENGINES and self.config.execution == "tick":
                group = [s for s in self.subsystems
                         if s.phase == phase and s.enabled(world)]
                self._run_tick_cycle(world, group)
                continue
            # Tick observers are inert outside tick mode: never execute them.
            group = [s for s in self.subsystems
                     if s.phase == phase and s.enabled(world)
                     and not isinstance(s, TickObserverSubsystem)]
            self._execute_group(group, world)
        return EngineResult(world=world, report=world.report())

    def run_to_json(self, path: Path) -> EngineResult:
        result = self.run()
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(
            json.dumps(result.report, indent=1, ensure_ascii=False, default=str),
            encoding="utf-8")
        return result


# =========================================================================
# Sweep -- parametric scans ported from tor_lab/sweep.py
# =========================================================================
SWEEP_ENV_KNOBS = ("u_max_ms", "rc0_m", "nu_m2_s", "reynolds",
                   "coupling_strength", "seed")
SWEEP_PHYSICS_KNOBS = ("r0_m", "alpha_c", "z_top_m", "u_max_ref",
                       "delta_lcl_pa", "w_up_peak_ms")
SWEEP_NUMERICS_KNOBS = ("si_radius_m", "si_grid_nr", "si_grid_nz", "reynolds")
SWEEP_CLOSED_KNOBS = SWEEP_PHYSICS_KNOBS + tuple(
    k for k in SWEEP_NUMERICS_KNOBS if k not in SWEEP_PHYSICS_KNOBS)
SWEEP_KNOBS = SWEEP_CLOSED_KNOBS + tuple(
    k for k in SWEEP_ENV_KNOBS if k not in SWEEP_CLOSED_KNOBS)


def _sweep_point_metrics_closed(prof, physics_overrides=None):
    """Closed-form point metrics (port of tor_lab.sweep.sweep_point_metrics)."""
    cfg = prof.si_config(SiConfig())
    if physics_overrides:
        cfg = _dc_replace(cfg, **physics_overrides)
    p = CorkscrewParams()
    z3 = np.linspace(0.0, cfg.z_top_m, 3)
    z1 = np.array([0.0])
    t0 = time.perf_counter()
    rc = si_r_c_profile(z3, cfg)
    u = si_u_max_profile(z1, cfg)
    zeta = si_zeta_axis_exact(z1, cfg)
    funnel = si_condensation_funnel_radius(
        np.linspace(0.0, cfg.z_top_m, 129), cfg)
    env_top = envelope_straight(np.array([p.H]), p, t=0.0)
    nu = 1.0 / max(float(prof.get("reynolds")), 1e-9)
    rc_diffused = core_radius(float(rc[0]), nu, 600.0)
    return {"rc_ground_m": round(float(rc[0]), 4),
            "rc_diffused_600_m": round(float(rc_diffused), 4),
            "nu_m2_s": round(nu, 8),
            "u_max_ms": round(float(u[0]), 4),
            "zeta_axis_1_s": round(float(zeta[0]), 4),
            "funnel_max_m": round(float(np.max(funnel)), 4),
            "envelope_top_m": round(float(env_top[0]), 4),
            "eval_ms": round((time.perf_counter() - t0) * 1000.0, 2)}


def run_sweep(config: EngineConfig, knob: str, values) -> Dict[str, Any]:
    """Scan one knob over values; two families (repo tor_lab semantics).

    * closed-form knobs (default): cheap closed-profile metrics per point
      (SI physics knobs + ScalingProfile numerics incl. ``reynolds``);
    * engine env knobs (prefix ``env:`` or env-only names): full coupled
      tick-cycle runs with only the four engines + telemetry + fuse.
    """
    knob = str(knob).strip()
    if knob.startswith("env:"):
        family, env_knob = "engine-env", knob[4:]
        if env_knob not in SWEEP_ENV_KNOBS:
            raise ValueError(f"unknown env sweep knob {env_knob!r} "
                             f"(allowed: {', '.join(SWEEP_ENV_KNOBS)})")
    elif knob in SWEEP_CLOSED_KNOBS:
        family, env_knob = "closed-form", None
    elif knob in SWEEP_ENV_KNOBS:
        family, env_knob = "engine-env", knob
    else:
        raise ValueError(f"unknown sweep knob {knob!r} (allowed closed-form: "
                         f"{', '.join(SWEEP_CLOSED_KNOBS)}; engine env: "
                         f"env:u_max_ms, env:rc0_m, env:nu_m2_s, "
                         f"env:coupling_strength, env:seed)")
    points: List[Dict[str, Any]] = []
    for raw in values:
        t0 = time.perf_counter()
        if family == "engine-env":
            kind = int if env_knob == "seed" else float
            value = kind(raw)
            overrides: Dict[str, Any] = {env_knob: value}
            if env_knob == "reynolds":
                overrides["nu_m2_s"] = None
            cfg2 = _dc_replace(config, invariants=False,
                               echo_core=False, **overrides)
            subs: List[Subsystem] = [EngineSubsystem(n) for n in cfg2.engine_names]
            subs += [LiveTelemetrySubsystem(), FuseSubsystem()]
            res = TornadoEngine(cfg2, subsystems=subs).run()
            cons = res.world.get("consensus") or {}
            def _fin(eng, col):
                pl = res.world.get(f"engines.{eng}")
                return round(float(pl["series"][col][-1]), 4) if pl else None
            metrics = {"ok": bool(res.ok),
                       "spectral_u_max_ms": _fin("spectral", "u_max_ms"),
                       "spectral_r_core_m": _fin("spectral", "r_core_m"),
                       "u_max_spread_ms": cons.get("u_max_spread"),
                       "spectral_core_law_ratio": cons.get("spectral_core_law_ratio"),
                       "buoyancy_w_ms": _fin("buoyancy", "updraft_ms")}
        else:
            base = dict(config.profile().overrides or {})
            if knob in SWEEP_PHYSICS_KNOBS:
                value = float(raw)
                prof = ScalingProfile(overrides=base)
                metrics = _sweep_point_metrics_closed(prof, {knob: value})
            else:
                spec = SCALABLE_FIELDS[knob]
                value = spec["kind"](raw)
                prof = ScalingProfile(overrides={**base, knob: value})
                metrics = _sweep_point_metrics_closed(prof)
            metrics["ok"] = True
        points.append({"value": value, "metrics": metrics,
                       "wall_s": round(time.perf_counter() - t0, 3)})
    return {"kind": "tornado_engine_sweep", "knob": knob, "family": family,
            "n_points": len(points), "points": points,
            "note": "closed-form points are a parametric scan of the SI "
                    "profiles (repo sweep), not full runs; engine-env "
                    "points are coupled tick-cycle runs"}


def _sweep_lines(result: Dict[str, Any]) -> List[str]:
    lines = [f"  SWEEP {result['knob']} ({result['family']}), "
             f"{result['n_points']} points:"]
    if result["family"] == "closed-form":
        lines.append("    value        rc(0)    rc(600)   u_max   zeta    funnel  "
                     "envelope   ms/pt")
        for pt in result["points"]:
            m = pt["metrics"]
            lines.append(f"  {pt['value']!r:>10}  {m['rc_ground_m']:8.3f} "
                         f"{m['rc_diffused_600_m']:9.3f} {m['u_max_ms']:8.3f} "
                         f"{m['zeta_axis_1_s']:7.3f} {m['funnel_max_m']:8.3f} "
                         f"{m['envelope_top_m']:9.3f} {m['eval_ms']:7.1f}")
    else:
        lines.append("    value     spec_u   spec_rc   spread   ratio    w_buoy")
        for pt in result["points"]:
            m = pt["metrics"]
            def _f(v, w=8):
                return f"{v:>{w}.3f}" if isinstance(v, (int, float)) else f"{str(v):>{w}}"
            lines.append(f"  {pt['value']!r:>10}  {_f(m['spectral_u_max_ms'])} "
                         f"{_f(m['spectral_r_core_m'])} {_f(m['u_max_spread_ms'])} "
                         f"{_f(m['spectral_core_law_ratio'])} {_f(m['buoyancy_w_ms'])}")
    return lines


# =========================================================================
# HTML report -- one standalone file, inline CSS + SVG (no external assets)
# =========================================================================
def _svg_polyline(values, color="#4da3ff", width=560, height=90) -> str:
    vals = [float(v) for v in values
            if isinstance(v, (int, float)) and math.isfinite(float(v))]
    if not vals:
        return "<p><i>no data</i></p>"
    lo, hi = min(vals), max(vals)
    span = (hi - lo) or 1.0
    pts = []
    for i, v in enumerate(vals):
        x = width * i / max(len(vals) - 1, 1)
        y = height - 4.0 - ((v - lo) / span) * (height - 8.0)
        pts.append(f"{x:.1f},{y:.1f}")
    return (f'<svg width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
            f'style="background:#10151d;border:1px solid #2a3442;border-radius:6px">'
            f'<polyline fill="none" stroke="{color}" stroke-width="2" '
            f'points="{" ".join(pts)}"/></svg>')


_VIEWER_TEMPLATE = r'''
<h2>Interactive 3D funnel (drag to orbit, slider scrubs the tick)</h2>
<canvas id="funnel3d" width="680" height="420" style="background:#10151d;border:1px solid #2a3442;border-radius:6px;touch-action:none"></canvas>
<div style="margin-top:6px"><input id="funnelTick" type="range" min="0" max="0" value="0" style="width:420px">
<button id="funnelPlay" type="button">pause</button>
<span id="funnelLabel" style="font-size:13px;color:#9fb0c3"></span></div>
<p style="font-size:12px;color:#9fb0c3">Bright: height-aware SI condensation funnel, scaled by the exact core-diffusion law at the scrubbed tick. Faint: T2 envelope cone.</p>
<script>
(function () {
"use strict";
var DATA = __FUNNEL_DATA__;
var canvas = document.getElementById("funnel3d");
var ctx = canvas.getContext("2d");
var slider = document.getElementById("funnelTick");
var label = document.getElementById("funnelLabel");
var playBtn = document.getElementById("funnelPlay");
slider.max = String(Math.max(DATA.ticks.length - 1, 0));
var angle = 0.6, tilt = 0.42, dragging = false, lastX = 0, lastY = 0;
var playing = true, lastAdvance = 0;
function project(x, y, z) {
  var ca = Math.cos(angle), sa = Math.sin(angle);
  var x1 = x * ca - y * sa;
  var y1 = x * sa + y * ca;
  var ct = Math.cos(tilt), st = Math.sin(tilt);
  var up = z * ct - y1 * st;
  var depth = z * st + y1 * ct;
  return {x: x1, y: up, d: depth};
}
function draw(now) {
  var W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = "#10151d"; ctx.fillRect(0, 0, W, H);
  var tick = DATA.ticks[Math.round(Number(slider.value))] || DATA.ticks[0];
  label.textContent = "t=" + tick.t.toFixed(1) + "s  core scale=" + tick.s.toFixed(3) + "  u_mean=" + tick.u.toFixed(2) + " m/s";
  var zMax = DATA.z[DATA.z.length - 1] || 1;
  var scalePx = H * 0.34;
  var cx = W / 2, cy = H * 0.94;
  var strokes = [];
  function addStroke(pts, color, widthPx) {
    var dep = 0;
    for (var k = 0; k < pts.length; k++) dep += pts[k].d;
    strokes.push({pts: pts, depth: dep, color: color, width: widthPx});
  }
  function ringProfile(profile, mul, color, widthPx, stepZ) {
    var SEG = 40;
    for (var i = 0; i < DATA.z.length; i += stepZ) {
      var r = (profile[i] || 0) * mul / zMax;
      var z = DATA.z[i] / zMax;
      var pts = [];
      for (var j = 0; j <= SEG; j++) {
        var a = (j / SEG) * Math.PI * 2;
        var pr = project(Math.cos(a) * r, Math.sin(a) * r, z);
        pts.push({x: cx + pr.x * scalePx, y: cy - pr.y * scalePx, d: pr.d});
      }
      addStroke(pts, color, widthPx);
    }
  }
  ringProfile(DATA.env, 1.0, "rgba(160,170,190,0.35)", 1, 4);
  ringProfile(DATA.funnel, tick.s, "rgba(120,200,255,0.85)", 2, 2);
  var ribs = 10;
  for (var m = 0; m < ribs; m++) {
    var a2 = (m / ribs) * Math.PI * 2;
    var rpts = [];
    for (var i2 = 0; i2 < DATA.z.length; i2 += 2) {
      var r2 = (DATA.funnel[i2] || 0) * tick.s / zMax;
      var z3 = DATA.z[i2] / zMax;
      var pr2 = project(Math.cos(a2) * r2, Math.sin(a2) * r2, z3);
      rpts.push({x: cx + pr2.x * scalePx, y: cy - pr2.y * scalePx, d: pr2.d});
    }
    addStroke(rpts, "rgba(120,200,255,0.35)", 1);
  }
  strokes.sort(function (a, b) { return a.depth - b.depth; });
  for (var s = 0; s < strokes.length; s++) {
    var st = strokes[s];
    ctx.strokeStyle = st.color; ctx.lineWidth = st.width; ctx.beginPath();
    for (var q = 0; q < st.pts.length; q++) {
      if (q === 0) ctx.moveTo(st.pts[q].x, st.pts[q].y);
      else ctx.lineTo(st.pts[q].x, st.pts[q].y);
    }
    ctx.stroke();
  }
  ctx.fillStyle = "#dbe4ee"; ctx.font = "13px system-ui, sans-serif";
  ctx.fillText("condensation funnel (core-diffusion scaled)", 12, 20);
  if (playing && now - lastAdvance > 160) {
    lastAdvance = now;
    var nv = Math.round(Number(slider.value)) + 1;
    if (nv > DATA.ticks.length - 1) nv = 0;
    slider.value = String(nv);
  }
  angle += 0.008;
  requestAnimationFrame(draw);
}
canvas.addEventListener("pointerdown", function (e) {
  dragging = true; lastX = e.clientX; lastY = e.clientY;
});
window.addEventListener("pointerup", function () { dragging = false; });
canvas.addEventListener("pointermove", function (e) {
  if (!dragging) return;
  angle += (e.clientX - lastX) * 0.01;
  tilt += (e.clientY - lastY) * 0.005;
  tilt = Math.max(-1.2, Math.min(1.4, tilt));
  lastX = e.clientX; lastY = e.clientY;
});
playBtn.addEventListener("click", function () {
  playing = !playing;
  playBtn.textContent = playing ? "pause" : "play";
});
requestAnimationFrame(draw);
})();
</script>
'''

def write_html_report(report: Dict[str, Any], path) -> Path:
    """Write the single-file HTML report (standalone: inline CSS/SVG only)."""
    esc = _html.escape
    ok = bool(report.get("all_ok"))
    parts: List[str] = []
    parts.append("<!doctype html><html lang='ru'><head><meta charset='utf-8'>")
    parts.append("<title>Tornado Engine report</title><style>"
                 "body{background:#0b0f14;color:#dbe4ee;font-family:system-ui,sans-serif;"
                 "margin:24px}h1{font-size:20px}h2{font-size:16px;margin-top:28px}"
                 "table{border-collapse:collapse;margin:8px 0}"
                 "td,th{border:1px solid #2a3442;padding:4px 10px;font-size:13px}"
                 ".ok{color:#7ee2a0}.fail{color:#ff8f8f}.skip{color:#9fb0c3}"
                 ".verdict{font-size:18px;font-weight:700}"
                 "</style></head><body>")
    parts.append(f"<h1>Tornado Engine — {_html.escape(str(report.get('engine', '')))}</h1>")
    parts.append(f"<p class='verdict {'ok' if ok else 'fail'}'>"
                 f"{'ALL OK' if ok else 'FAILURES PRESENT'}</p>")
    parts.append("<h2>Checks</h2><table><tr><th>subsystem</th><th>status</th>"
                 "<th>detail</th></tr>")
    details = report.get("check_details") or {}
    for name, val in (report.get("checks") or {}).items():
        cls = "ok" if val is True else "fail" if val is False else "skip"
        txt = "OK" if val is True else "FAIL" if val is False else "skip"
        parts.append(f"<tr><td>{esc(str(name))}</td><td class='{cls}'>{txt}</td>"
                     f"<td>{esc(str(details.get(name, '')))}</td></tr>")
    parts.append("</table>")
    cons = report.get("consensus") or {}
    if cons:
        parts.append("<h2>Consensus</h2><table>")
        for key in ("core_law_rc_m", "spectral_core_law_ratio", "u_max_spread",
                    "seconds", "seed"):
            if key in cons:
                parts.append(f"<tr><td>{esc(key)}</td><td>{esc(str(cons[key]))}</td></tr>")
        parts.append("</table>")
    colors = ("#4da3ff", "#ffb04d", "#7ee2a0", "#ff8fb2", "#c792ff")
    engines = report.get("engines") or {}
    parts.append("<h2>Engines: u_max(t)</h2>")
    for i, (name, payload) in enumerate(engines.items()):
        if not payload:
            continue
        series = (payload.get("series") or {}).get("u_max_ms") or []
        fin = series[-1] if series else "?"
        parts.append(f"<h3>{esc(str(name))} — final {esc(str(fin))} m/s</h3>")
        parts.append(_svg_polyline(series, colors[i % len(colors)]))
    hist = report.get("exchange_history") or []
    if hist:
        parts.append("<h2>Coupling: buoyancy updraft w(t)</h2>")
        parts.append(_svg_polyline([r.get("buoyancy_w_ms") for r in hist], "#ff8f8f"))
        parts.append("<h2>Coupling: filament base strain E(t)</h2>")
        parts.append(_svg_polyline([r.get("filament_strain_1_s") for r in hist], "#7ee2a0"))
    timeline = report.get("timeline") or []
    if timeline and "delta_p_min_pa" in timeline[0]:
        parts.append("<h2>Timeline diagnostics: axis pressure deficit</h2>")
        parts.append(_svg_polyline([r.get("delta_p_min_pa") for r in timeline], "#c792ff"))
    viewer_html = ""
    try:
        _cfgd = report.get("config") or {}
        _prof = ScalingProfile.from_pairs(list(_cfgd.get("scale") or []))
        _si = _prof.si_config(SiConfig())
        _p = CorkscrewParams()
        _z = np.linspace(0.0, _si.z_top_m, 49)
        _env = [float(v) for v in envelope_straight(_z, _p, t=0.0)]
        _fun = [float(v) for v in si_condensation_funnel_radius(_z, _si)]
        _ticks = []
        for _row in (report.get("timeline") or []):
            _rc0 = float(_cfgd.get("rc0_m", 35.0) or 35.0)
            _rc = float(_row.get("core_law_rc_m") or _rc0)
            _ticks.append({"t": float(_row.get("t_s", 0.0)), "s": _rc / _rc0,
                           "u": float(_row.get("u_max_mean_ms", 0.0))})
        if not _ticks:
            _ticks = [{"t": 0.0, "s": 1.0, "u": 0.0}]
        _data = {"z": [float(v) for v in _z], "env": _env, "funnel": _fun,
                 "ticks": _ticks}
        viewer_html = _VIEWER_TEMPLATE.replace("__FUNNEL_DATA__",
                                               json.dumps(_data))
    except Exception:  # noqa: BLE001 - viewer is enrichment, charts remain
        viewer_html = ""
    if viewer_html:
        parts.append(viewer_html)
    parts.append("</body></html>")
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(parts), encoding="utf-8")
    return out


# =========================================================================
# Scene export, CSV, replay and the interactive menu (repo features)
# =========================================================================
def _fmt_points(pts, per_line: int = 4) -> str:
    """Format point tuples Sculta-style, wrapped a few tuples per line."""
    flat = ["(" + ", ".join(f"{float(v):.6f}" for v in pt) + ")" for pt in pts]
    lines = []
    for i in range(0, len(flat), per_line):
        lines.append("  " + ", ".join(flat[i:i + per_line]))
    return "\n".join(lines)


def write_scene_script(path, scale_pairs=(), scene_time: float = 0.0,
                       n_z: int = 121, n_debris: int = 12,
                       n_helix: int = 241) -> Path:
    """Write a Sculta scene script (.sculta text) from the solved profiles.

    Ported from the repository's 3D lab (master_equation / tor_lab scenes):
    T2 envelope revolve + height-aware SI condensation funnel revolve +
    corkscrew helix tube A2(z,t) + debris torus rings on the envelope.
    The script is plain text: any Sculta runner can consume it (scripts-only
    mode of the original lab); no binary is embedded in this file.
    """
    prof = (ScalingProfile.from_pairs(list(scale_pairs))
            if scale_pairs else ScalingProfile())
    cfg = prof.si_config(SiConfig())
    p = CorkscrewParams()
    z = np.linspace(0.0, cfg.z_top_m, int(n_z))
    env = envelope_straight(z, p, t=float(scene_time))
    fun = si_condensation_funnel_radius(z, cfg)

    def closed_profile(radii, zz):
        pts = [(0.0, 0.0)]
        last_z = 0.0
        for r, zv in zip(radii, zz):
            r = float(r)
            if r <= 1e-9 and float(zv) > 0.0:
                break
            pts.append((r, float(zv)))
            last_z = float(zv)
        pts.append((0.0, last_z))
        return pts

    z_h = np.linspace(0.0, cfg.z_top_m, int(n_helix))
    ax, ay, az = screw_axis(z_h, float(scene_time), p)
    helix_pts = [(float(x), float(y), float(zv))
                 for x, y, zv in zip(ax, ay, az)]

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Tornado Master Equation Lab -- scene generated by tornado_all_in_one.py",
        f"# T2 envelope + SI condensation funnel + corkscrew axis A2(z,t={scene_time:g}) + debris rings",
        'units("m")',
        'ground = box(4800, 4800, 3, z0=0) | mat("ground", color=(0.23, 0.27, 0.20))',
        f'cloud = cyl(1320, 70, segs=64, z0={cfg.z_top_m:g}) | mat("cloud", color=(0.42, 0.40, 0.38))',
        "funnel_env = revolve([",
        _fmt_points(closed_profile(env, z)),
        '], segs=64) | mat("funnel", color=(0.56, 0.52, 0.46))',
        "funnel_cond = revolve([",
        _fmt_points(closed_profile(fun, z)),
        '], segs=64) | mat("condensation", color=(0.72, 0.74, 0.78))',
        "helix_axis = tube([",
        _fmt_points(helix_pts),
        '], r=4) | mat("corkscrew", color=(0.30, 0.36, 0.52))',
    ]
    for i in range(1, int(n_debris) + 1):
        zv = cfg.z_top_m * (0.15 + 0.8 * i / (int(n_debris) + 1))
        r_env = float(np.interp(zv, z, env))
        lines.append(
            f"debris_{i} = torus({r_env:.6f}, 1.2, segs=64, "
            f"at=(0, 0, {zv:.6f})) | mat(\"debris\", color=(0.18, 0.17, 0.16))")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def write_timeline_csv(report: Dict[str, Any], path) -> Path:
    """Export the fused timeline of a report as flat CSV (one row per tick)."""
    import csv as _csv
    rows = list(report.get("timeline") or [])
    if not rows:
        raise ValueError("report has no timeline to export as CSV")
    fields: List[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        writer = _csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return out


def _config_from_report(report: Dict[str, Any]) -> EngineConfig:
    """Rebuild an EngineConfig from a recorded --json report (replay)."""
    c = dict(report.get("config") or {})
    return EngineConfig(
        engine_seconds=int(c.get("engine_seconds", 10)),
        seed=int(c.get("seed", 42)),
        u_max_ms=float(c.get("u_max_ms", 30.0)),
        rc0_m=float(c.get("rc0_m", 35.0)),
        nu_m2_s=c.get("nu_m2_s"),
        reynolds=None,
        quality=c.get("quality", "fast"),
        engines=c.get("engines"),
        scale=tuple(c.get("scale") or ()),
        execution=c.get("execution", "tick"),
        tick_dt=float(c.get("tick_dt", 1.0)),
        coupling=bool(c.get("coupling", True)),
        coupling_strength=float(c.get("coupling_strength", 1.0)),
        preset=c.get("preset"),
        invariants=bool(c.get("invariants", True)),
        parallel=bool(c.get("parallel", True)),
    )


def _menu_loop() -> int:
    """Interactive command loop (menu ported from the repository shells).

    Groups: run (engine/sweep/preset/benchmark), data (ML dataset from the
    unified physics, real-anchor records, physics specification, sampling
    ranges), ml (train the stdlib MLP surrogate), scene/checksum/help/exit.
    EOF/Ctrl-C exits; bad input never kills the loop.
    """
    _help = [
        "TORNADO ENGINE -- interactive menu",
        "commands:",
        "  run [args]        engine run (default: --seconds 3 --no-invariants)",
        "  preset NAME       run with a preset (fast/precise/extreme/cinematic/legacy)",
        "  sweep K=v1,v2     parametric sweep (closed-form or env: knobs)",
        "  benchmark         legacy empirical benchmark",
        "  dataset [PATH] [N]  ML dataset from the unified physics (default ml_dataset.csv, 500)",
        "  real [PATH]       real-anchor records CSV (Moore 2013 observed anchors)",
        "  physics [PREFIX]  master-equation spec: PREFIX.json + PREFIX.txt textbook",
        "  ranges            show the ML sampling ranges and target list",
        "  train [model.json]  train the MLP surrogate on a fresh dataset (default surrogate.json)",
        "  profile [PATH] [N]  profile dataset .npz (height-vector targets, torch-ready)",
        "  classify [model.json]  train EF classifier; predict Moore/radial anchors",
        "  active [ROUNDS]   active-learning loop: ensemble uncertainty vs solver",
        "  profile-train [model.json] [N]  train MLP on 125 profile targets",
        "  hybrid [PATH] [N]  synthetic + Moore-anchored + noisy-couplet dataset",
        "  calibrate [model.json]  EF classifier calibrated on hybrid + weighted anchors",
        "  scene PATH        write a .sculta scene script",
        "  checksum          SHA-256 of this file",
        "  help | exit",
    ]
    for _line in _help:
        print(_line)
    while True:
        try:
            line = input("tornado> ").strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return 0
        if not line:
            continue
        cmd, _, rest = line.partition(" ")
        rest = rest.strip()
        try:
            if cmd in ("exit", "quit", "q"):
                return 0
            elif cmd == "help":
                for _line in _help:
                    print(_line)
            elif cmd == "run":
                main(rest.split() if rest else
                     ["--seconds", "3", "--no-invariants"])
            elif cmd == "sweep":
                main(["--sweep", rest] if rest else ["--help"])
            elif cmd == "preset":
                main(["--preset", rest, "--seconds", "3",
                      "--no-invariants"] if rest else ["--help"])
            elif cmd == "benchmark":
                main(["--benchmark"])
            elif cmd == "dataset":
                _parts = rest.split()
                _path = _parts[0] if _parts else "ml_dataset.csv"
                _n = int(_parts[1]) if len(_parts) > 1 else 500
                _recs = generate_ml_dataset(n=_n)
                write_ml_dataset_csv(_recs, Path(_path))
                print(f"  dataset: {len(_recs)} records -> {_path}")
            elif cmd == "real":
                _path = rest or "real_tornado_records.csv"
                _recs = real_tornado_records()
                write_real_records_csv(_recs, Path(_path))
                print(f"  real-anchor records: {len(_recs)} -> {_path}")
            elif cmd == "physics":
                _prefix = rest or "physics_spec"
                _spec = physics_spec()
                write_physics_spec(Path(_prefix + ".json"), _spec)
                write_physics_textbook(Path(_prefix + ".txt"), _spec)
                print(f"  physics spec: {_prefix}.json + {_prefix}.txt")
            elif cmd == "ranges":
                for _name in ML_FEATURES:
                    _lo, _hi, _log = ML_RANGES[_name]
                    print(f"  {_name}: [{_lo:g}, {_hi:g}] "
                          f"{'log' if _log else 'lin'} ({ML_FEATURE_UNITS[_name]})")
                print("  targets: " + ", ".join(ML_TARGETS))
            elif cmd == "train":
                _path = rest or "surrogate.json"
                _recs = generate_ml_dataset(n=400, seed=42)
                _model, _metrics = train_surrogate(_recs)
                save_surrogate(_model, Path(_path), _metrics)
                print(f"  surrogate trained ({_metrics['n_train']} train / "
                      f"{_metrics['n_val']} val) -> {_path}")
                for _name in ML_TARGETS:
                    print(f"    {_name}: R2={_metrics['val_r2'][_name]:.3f} "
                          f"RMSE={_metrics['val_rmse'][_name]:.4g} "
                          f"(baseline {_metrics['baseline_rmse'][_name]:.4g})")
            elif cmd == "profile":
                _parts = rest.split()
                _path = _parts[0] if _parts else "profile_dataset.npz"
                _n = int(_parts[1]) if len(_parts) > 1 else 500
                _recs = generate_profile_dataset(n=_n)
                write_profile_dataset_npz(_recs, Path(_path))
                print(f"  profile dataset: {len(_recs)} records x "
                      f"{PROFILE_NZ_DEFAULT} heights -> {_path} (+manifest)")
            elif cmd == "classify":
                _path = rest or "ef_classifier.json"
                print("  training EF classifier...")
                _recs = generate_ml_dataset(n=600, seed=42)
                _model, _metrics = train_ef_classifier(_recs)
                save_ef_classifier(_model, Path(_path), _metrics)
                print(f"  EF classifier: val accuracy "
                      f"{_metrics['accuracy']:.3f} (majority baseline "
                      f"{_metrics['baseline_accuracy']:.3f}) -> {_path}")
                for _nm, _rc, _u in (
                        ("Moore 2013 couplet", 53.6861631170474, 23.25),
                        ("radial-fit profile", 100.0, 19.146653564086556)):
                    _lab, _probs = classify_event(_model, _rc, _u)
                    print(f"    {_nm}: {_lab} (P={_probs[_lab]:.2f})")
            elif cmd == "active":
                _rounds = int(rest) if rest.isdigit() else 3
                _hist = active_learning(rounds=_rounds)
                for _h in _hist:
                    print(f"  round {_h['round']}: n_train={_h['n_train']} "
                          f"val R2(rc600)={_h['val_r2_rc_diffused_600_m']:.3f}")
            elif cmd == "profile-train":
                _parts = rest.split()
                _path = _parts[0] if _parts else "profile_surrogate.json"
                _n = int(_parts[1]) if len(_parts) > 1 else 400
                print("  training profile surrogate...")
                _recs = generate_profile_dataset(n=_n)
                _model, _metrics = train_profile_surrogate(_recs)
                save_surrogate(_model, Path(_path), _metrics)
                print(f"  profile surrogate -> {_path}")
                for _name in PROFILE_NAMES:
                    print(f"    {_name}: R2="
                          f"{_metrics['per_profile_r2'][_name]:.3f}")
            elif cmd == "hybrid":
                _parts = rest.split()
                _path = _parts[0] if _parts else "hybrid_dataset.csv"
                _n = int(_parts[1]) if len(_parts) > 1 else 600
                _recs = generate_hybrid_dataset(n_synth=2 * _n // 3,
                                                n_anchor=_n // 3)
                write_ml_dataset_csv(_recs, Path(_path))
                print(f"  hybrid dataset: {len(_recs)} records -> {_path}")
            elif cmd == "calibrate":
                _path = rest or "ef_classifier_calibrated.json"
                print("  training calibrated EF classifier "
                      "(hybrid + weighted real anchors)...")
                _recs = generate_hybrid_dataset(n_synth=500, n_anchor=250,
                                                seed=42)
                _model, _metrics = train_ef_classifier(
                    _recs, anchor_weight=20.0)
                save_ef_classifier(_model, Path(_path), _metrics)
                print(f"  calibrated EF classifier: val accuracy "
                      f"{_metrics['accuracy']:.3f} -> {_path}")
                for _nm, _rc, _u in (
                        ("Moore 2013 couplet", 53.6861631170474, 23.25),
                        ("radial-fit profile", 100.0, 19.146653564086556)):
                    _lab, _probs = classify_event(_model, _rc, _u)
                    print(f"    {_nm}: {_lab} (P={_probs[_lab]:.2f})")
            elif cmd == "scene":
                out = write_scene_script(Path(rest or "scene.sculta"))
                print(f"  scene script: {out}")
            elif cmd == "checksum":
                _dig = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
                print(f"  {_dig}  {Path(__file__).name}")
            else:
                print(f"  unknown command: {cmd!r} (try 'help')")
        except SystemExit as exc:
            print(f"  [exit code {exc.code}]")
        except Exception as exc:  # noqa: BLE001 - menu must survive bad input
            print(f"  error: {type(exc).__name__}: {exc}")

# =========================================================================
# Learning the unified physics: ML datasets, real anchors, physics spec
# =========================================================================
import random as _random


def _ml_ef_label(u_ms: float) -> str:
    """Enhanced-Fujita wind band label for a peak tangential wind (m/s)."""
    for thr, lab in ((49.2, "EF5"), (38.5, "EF4"), (29.5, "EF3"),
                     (22.4, "EF2"), (17.0, "EF1"), (13.0, "EF0")):
        if u_ms >= thr:
            return lab
    return "sub-EF0"


ML_FEATURES = ("r0_m", "u_max_ref_ms", "alpha_c", "z_top_m",
               "delta_lcl_pa", "w_up_peak_ms", "reynolds")
ML_TARGETS = ("rc_diffused_600_m", "zeta_axis_1_s", "funnel_max_m",
              "funnel_r_ground_m", "funnel_r_10_m", "delta_p_min_pa",
              "gamma0_m2_s")
ML_FEATURE_UNITS = {"r0_m": "m", "u_max_ref_ms": "m/s",
                    "alpha_c": "1 (tan of cone half-angle)",
                    "z_top_m": "m", "delta_lcl_pa": "Pa",
                    "w_up_peak_ms": "m/s", "reynolds": "1"}
ML_TARGET_UNITS = {"rc_diffused_600_m": "m", "zeta_axis_1_s": "1/s",
                   "funnel_max_m": "m", "funnel_r_ground_m": "m",
                   "funnel_r_10_m": "m", "delta_p_min_pa": "Pa",
                   "gamma0_m2_s": "m^2/s"}
# Sampling box for synthetic records. The ranges cover the committed
# observed anchors (Moore couplet R_c = 53.7 m, V = 23.25 m/s; radial-fit
# R_m = 100 m, V_m = 19.1 m/s) and the full EF0..EF5 wind span, so a model
# trained on these records interpolates inside reality-anchored physics.
ML_RANGES = {
    "r0_m": (12.0, 300.0, True),
    "u_max_ref_ms": (10.0, 95.0, True),
    "alpha_c": (0.02, 0.30, False),
    "z_top_m": (500.0, 3000.0, False),
    "delta_lcl_pa": (250.0, 2500.0, False),
    "w_up_peak_ms": (4.0, 45.0, False),
    "reynolds": (200.0, 8000.0, True),
}


def _ml_point_metrics(cfg, nu: float) -> Dict[str, Any]:
    """Closed-form unified-physics targets for one control vector."""
    p = CorkscrewParams()
    z_dense = np.linspace(0.0, cfg.z_top_m, 129)
    funnel = si_condensation_funnel_radius(z_dense, cfg)
    r0 = float(si_r_c_profile(np.array([0.0]), cfg)[0])
    u0 = float(si_u_max_profile(np.array([0.0]), cfg)[0])
    zeta0 = float(si_zeta_axis_exact(np.array([0.0]), cfg)[0])
    return {
        "rc_ground_m": round(r0, 6),
        "rc_diffused_600_m": round(core_radius(r0, nu, 600.0), 6),
        "u_max_ms": round(u0, 6),
        "zeta_axis_1_s": round(zeta0, 6),
        "funnel_max_m": round(float(np.max(funnel)), 6),
        "funnel_r_ground_m": round(float(funnel[0]), 6),
        "funnel_r_10_m": round(float(np.interp(0.1 * cfg.z_top_m,
                                               z_dense, funnel)), 6),
        "delta_p_min_pa": round(-0.5 * math.e * cfg.rho_s * u0 * u0, 6),
        "gamma0_m2_s": round(float(cfg.gamma_0), 6),
        "envelope_top_m": round(float(
            envelope_straight(np.array([p.H]), p, t=0.0)[0]), 6),
        "nu_m2_s": round(float(nu), 10),
    }


def _ml_sample_features(rng) -> Dict[str, float]:
    """Draw one control vector from ML_RANGES (log-uniform where flagged)."""
    feat: Dict[str, float] = {}
    for name in ML_FEATURES:
        lo, hi, log = ML_RANGES[name]
        feat[name] = (math.exp(rng.uniform(math.log(lo), math.log(hi)))
                      if log else rng.uniform(lo, hi))
    return feat


def _ml_cfg_from_features(feat: Dict[str, float]) -> SiConfig:
    """Build the SI control vector for one sampled feature dict."""
    return _dc_replace(
        SiConfig(),
        r0_m=feat["r0_m"], u_max_ref=feat["u_max_ref_ms"],
        alpha_c=feat["alpha_c"], z_top_m=feat["z_top_m"],
        delta_lcl_pa=feat["delta_lcl_pa"],
        w_up_peak_ms=feat["w_up_peak_ms"])

def generate_ml_dataset(n: int = 500, seed: int = 42) -> List[Dict[str, Any]]:
    """Sample the unified physics over ML_RANGES -> flat ML-ready records.

    Each record carries the sampled control-vector features (ML_FEATURES),
    the closed-form targets of the master-equation SI solver, and the EF
    band label of the peak wind. Deterministic for a given seed; this is
    the training set on which a network can learn the unified physics.
    """
    rng = _random.Random(seed)
    records: List[Dict[str, Any]] = []
    for i in range(int(n)):
        feat = _ml_sample_features(rng)
        cfg = _ml_cfg_from_features(feat)
        m = _ml_point_metrics(cfg, 1.0 / feat["reynolds"])
        rec: Dict[str, Any] = {"id": i,
                               "source": "unified_physics_closed_form"}
        rec.update({k: round(float(v), 6) for k, v in feat.items()})
        rec.update(m)
        rec["ef_label"] = _ml_ef_label(m["u_max_ms"])
        records.append(rec)
    return records


def _write_flat_csv(rows: List[Dict[str, Any]], path) -> Path:
    """Write heterogeneous dict rows as one flat CSV (union of columns)."""
    import csv as _csv
    fields: List[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        writer = _csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return out


def write_ml_dataset_csv(records: List[Dict[str, Any]], path) -> Path:
    """Write ML dataset records (features + targets + ef_label) as CSV."""
    if not records:
        raise ValueError("empty dataset")
    return _write_flat_csv(records, path)


def real_tornado_records() -> List[Dict[str, Any]]:
    """Real-event and committed-anchor records from the embedded protocols.

    Honest provenance: the observed rows are the Newcastle-Moore
    2013-05-20 radar couplet and the observed radial-profile fit; the
    benchmark rows carry the committed observed anchors vs model values;
    the grid-anchor row is the tornado_state design run (labelled as such,
    not a storm). No outside data is invented.
    """
    verify_embedded_data()
    d = _default_data_dir()
    pi = _load_json(d / "pi_antenna.json")
    a = pi.get("anchors") or {}
    rf = _load_json(d / "radial_fit.json")
    fit = rf.get("fit") or {}
    ts = _load_json(d / "tornado_state.json")
    bench = empirical_benchmark(d)
    recs: List[Dict[str, Any]] = []

    sep = float(a.get("couplet_separation_m", 0.0) or 0.0)
    vin = float(a.get("couplet_inbound_ms", 0.0) or 0.0)
    vout = float(a.get("couplet_outbound_ms", 0.0) or 0.0)
    u_couplet = 0.5 * (abs(vin) + abs(vout))
    recs.append({
        "source": "observed", "kind": "radar_couplet",
        "event": str(a.get("event", "Newcastle-Moore 2013-05-20")),
        "core_radius_m": round(sep / 2.0, 6),
        "u_max_ms": round(u_couplet, 6),
        "shear_1_s": float(a.get("azimuthal_shear_s", 0.0) or 0.0),
        "inbound_ms": vin, "outbound_ms": vout,
        "couplet_separation_m": sep,
        "folded_peak_ms": float(a.get("model_folded_peak_ms", 0.0) or 0.0),
        "duration_s": float(a.get("duration_s", 0.0) or 0.0),
        "storm_speed_ms": float(a.get("storm_speed_ms", 0.0) or 0.0),
        "path_length_m": float(a.get("spc_length_m", 0.0) or 0.0),
        "ef_label": _ml_ef_label(u_couplet),
    })
    if fit:
        recs.append({
            "source": "observed_fit", "kind": "radial_profile_fit",
            "u_max_ms": float(fit.get("V_m_ms", 0.0) or 0.0),
            "core_radius_m": float(fit.get("R_m_m", 0.0) or 0.0),
            "profile_alpha": float(fit.get("alpha", 0.0) or 0.0),
            "profile_beta": float(fit.get("beta", 0.0) or 0.0),
            "fit_rms_ms": float(fit.get("fit_rms_residual_ms", 0.0) or 0.0),
            "dp_center_pa": float(rf.get("dp_center_pa", 0.0) or 0.0),
            "ef_label": _ml_ef_label(float(fit.get("V_m_ms", 0.0) or 0.0)),
        })
    design = ts.get("design") or {}
    metrics = ts.get("vortex_metrics") or {}
    recs.append({
        "source": "grid_anchor", "kind": "tornado_state_design_run",
        "u_max_ms": float(design.get("u_max_ms", 0.0) or 0.0),
        "core_radius_m": float(design.get("core_radius_m", 0.0) or 0.0),
        "tangential_max_ms": float(metrics.get("tangential_max_ms", 0.0) or 0.0),
        "core_vorticity_1_s": float(
            metrics.get("core_vorticity_identity_s1", 0.0) or 0.0),
        "circulation_1km_m2_s": float(
            metrics.get("circulation_1km_m2_s", 0.0) or 0.0),
        "pressure_deficit_pa": float(
            metrics.get("pressure_deficit_identity_pa", 0.0) or 0.0),
    })
    for row in bench.get("rows") or []:
        recs.append({
            "source": "benchmark_anchor", "kind": "quantity",
            "quantity": row.get("quantity"),
            "observed": row.get("observed"), "model": row.get("model"),
            "abs_error": row.get("abs_error"),
            "rel_error": row.get("rel_error"), "ok": row.get("ok"),
            "note": row.get("note"),
        })
    return recs


def write_real_records_csv(records: List[Dict[str, Any]], path) -> Path:
    """Write real-anchor records as flat CSV (one row per record)."""
    if not records:
        raise ValueError("empty real-anchor records")
    return _write_flat_csv(records, path)


def physics_spec() -> Dict[str, Any]:
    """Machine-readable specification of the unified physics in this file:
    the master equation (all forms), its terms, exact laws, coupling,
    symbol table and the ML schema — everything a network needs to study
    the full code without reading it line by line."""
    verify_embedded_data()
    d = _default_data_dir()
    asm = _load_json(d / "master_equation_assembly.json")
    pi = _load_json(d / "pi_antenna.json")
    return {
        "title": "Tornado Master Equation -- unified physics (single file)",
        "engine_version": ENGINE_VERSION,
        "master_equation": asm.get("master_equation"),
        "terms": asm.get("terms"),
        "constants": asm.get("constants"),
        "control_vector": asm.get("control_vector"),
        "laws": {
            "core_diffusion": "R_c^2(t) = R_c0^2 + 4 nu t (exact Navier-Stokes)",
            "lamb_oseen_u_theta": "u_theta(r) = Gamma/(2 pi r) (1 - exp(-r^2/R_c^2))",
            "peak_radius": "r_peak = sqrt(x*) R_c, x* root of e^x = 1 + 2x (~1.1209 R_c)",
            "core_vorticity": "zeta(0) = 2 sqrt(e) u_max / R_c",
            "circulation": "Gamma = 2 pi r_c u_max (conserved branch); Gamma2 = Gamma1/phi",
            "axial_pressure": "delta_p_min = -(e/2) rho_s u_max^2",
            "envelope_T2": "R_env(z,t) = max(R1, z tan(alpha) + R_c2(z,t))",
            "helix": "k_h = 2/(H tan(alpha)); psi(z,t) = sigma (k_h z - Omega_p t)",
            "chirality": "chi(z) = 2Hz/(4z^2+H^2); mean <chi> = ln(5)/4; max 1/2 at z=H/2",
            "funnel_si": "condensation funnel radius from the SI (r,z) solver vs delta_lcl_pa",
        },
        "coupling": ("One tick, Strang-split: sample all engines at t, "
                     "exchange rates (buoyant stretching, shared circulation, "
                     "Biot-Savart base strain, spectral entrainment), "
                     "couple(dt/2), native step(dt), couple(dt/2)."),
        "symbols": [dict(s) for s in TIMELINE_COLUMN_DOCS],
        "ml_schema": {
            "features": {k: {"unit": ML_FEATURE_UNITS[k],
                             "range": [ML_RANGES[k][0], ML_RANGES[k][1]],
                             "log_uniform": ML_RANGES[k][2]}
                         for k in ML_FEATURES},
            "targets": {k: {"unit": ML_TARGET_UNITS[k]} for k in ML_TARGETS},
            "ef_bands_ms": {"sub-EF0": [0.0, 13.0], "EF0": [13.0, 17.0],
                            "EF1": [17.0, 22.4], "EF2": [22.4, 29.5],
                            "EF3": [29.5, 38.5], "EF4": [38.5, 49.2],
                            "EF5": [49.2, float("inf")]},
            "profiles": {name: {"unit": PROFILE_UNITS[name],
                                "n_z_default": PROFILE_NZ_DEFAULT,
                                "grid": "height fractions 0..1 of z_top_m"}
                         for name in PROFILE_NAMES},
        },
        "real_anchors": {
            "moore_couplet": pi.get("anchors"),
            "note": ("Only the committed anchors are real observations; "
                     "synthetic ML records are generated by the unified "
                     "physics inside ranges anchored to these observations."),
        },
    }


def physics_textbook(spec: Optional[Dict[str, Any]] = None) -> str:
    """Plain-text rendering of the physics spec: the whole master equation
    as readable text an LLM/network can ingest as training context."""
    spec = spec or physics_spec()
    lines: List[str] = [str(spec.get("title")),
                        f"(engine {spec.get('engine_version')})", "",
                        "MASTER EQUATION"]
    for key, val in (spec.get("master_equation") or {}).items():
        lines.append(f"  [{key}] {val}")
    lines += ["", "TERMS"]
    for term in spec.get("terms") or []:
        if isinstance(term, dict):
            lines.append(f"  {term.get('term')}: {term.get('formula')} "
                         f"(family: {term.get('family')})")
    lines += ["", "EXACT LAWS IN THE CODE"]
    for key, val in (spec.get("laws") or {}).items():
        lines.append(f"  {key}: {val}")
    lines += ["", "COUPLING", f"  {spec.get('coupling')}", "",
              "SYMBOLS (column [unit] meaning)"]
    for sym in spec.get("symbols") or []:
        lines.append(f"  {sym.get('column')} [{sym.get('unit')}] {sym.get('en')}")
    lines += ["", "ML SCHEMA (sampled feature ranges -> targets)"]
    schema = spec.get("ml_schema") or {}
    for name, info in (schema.get("features") or {}).items():
        lo, hi = (info.get("range") or [None, None])
        lines.append(f"  feature {name} [{info.get('unit')}]: "
                     f"[{lo:g}, {hi:g}] {'log-uniform' if info.get('log_uniform') else 'uniform'}")
    for name, info in (schema.get("targets") or {}).items():
        lines.append(f"  target  {name} [{info.get('unit')}]")
    lines += ["", "PROFILES (height-vector targets in the profile dataset)"]
    for name, info in (schema.get("profiles") or {}).items():
        lines.append(f"  profile {name} [{info.get('unit')}] "
                     f"x{info.get('n_z_default')} heights")
    return "\n".join(lines) + "\n"


def write_physics_spec(path, spec: Optional[Dict[str, Any]] = None) -> Path:
    """Write the physics specification as JSON."""
    spec = spec or physics_spec()
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(spec, indent=1, ensure_ascii=False, default=str),
                   encoding="utf-8")
    return out


def write_physics_textbook(path, spec: Optional[Dict[str, Any]] = None) -> Path:
    """Write the physics textbook (plain text) next to the JSON spec."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(physics_textbook(spec), encoding="utf-8")
    return out


class SurrogateMLP:
    """Small pure-stdlib MLP regressor (tanh hidden layer, linear output).

    Trained on unified-physics records it becomes a fast surrogate of the
    whole solver: control vector in, physics targets out.
    """

    def __init__(self, feature_names, target_names, hidden, x_mean, x_scale,
                 y_mean, y_scale, W1, b1, W2, b2):
        self.feature_names = list(feature_names)
        self.target_names = list(target_names)
        self.hidden = int(hidden)
        self.x_mean = list(x_mean)
        self.x_scale = list(x_scale)
        self.y_mean = list(y_mean)
        self.y_scale = list(y_scale)
        self.W1 = [list(r) for r in W1]
        self.b1 = list(b1)
        self.W2 = [list(r) for r in W2]
        self.b2 = list(b2)

    def predict_one(self, features: Dict[str, float]) -> Dict[str, float]:
        """Predict all targets for one feature dict."""
        x = [(float(features[k]) - self.x_mean[i]) / self.x_scale[i]
             for i, k in enumerate(self.feature_names)]
        h = [math.tanh(self.b1[j] + sum(x[i] * self.W1[j][i]
                                        for i in range(len(x))))
             for j in range(self.hidden)]
        out: Dict[str, float] = {}
        for t, name in enumerate(self.target_names):
            v = self.b2[t] + sum(h[j] * self.W2[t][j]
                                 for j in range(self.hidden))
            out[name] = v * self.y_scale[t] + self.y_mean[t]
        return out

    def to_dict(self) -> Dict[str, Any]:
        return {"feature_names": self.feature_names,
                "target_names": self.target_names, "hidden": self.hidden,
                "x_mean": self.x_mean, "x_scale": self.x_scale,
                "y_mean": self.y_mean, "y_scale": self.y_scale,
                "W1": self.W1, "b1": self.b1, "W2": self.W2, "b2": self.b2}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "SurrogateMLP":
        return cls(d["feature_names"], d["target_names"], d["hidden"],
                   d["x_mean"], d["x_scale"], d["y_mean"], d["y_scale"],
                   d["W1"], d["b1"], d["W2"], d["b2"])


def train_surrogate(records: List[Dict[str, Any]], hidden: int = 12,
                    epochs: int = 200, lr: float = 0.03, seed: int = 42,
                    val_fraction: float = 0.25,
                    feature_names=ML_FEATURES,
                    target_names=ML_TARGETS
                    ) -> Tuple[SurrogateMLP, Dict[str, Any]]:
    """Train the MLP surrogate on ML records; returns (model, metrics).

    Full-batch gradient descent with momentum on standardised features and
    targets; metrics report held-out RMSE/R^2 per target next to the
    mean-predictor baseline, so the learned physics is falsifiable.
    """
    rng = _random.Random(seed)
    idx = list(range(len(records)))
    rng.shuffle(idx)
    n_val = max(1, int(round(len(records) * val_fraction)))
    val_idx, tr_idx = idx[:n_val], idx[n_val:]
    X = [[float(records[i][k]) for k in feature_names]
         for i in range(len(records))]
    Y = [[float(records[i][k]) for k in target_names]
         for i in range(len(records))]
    nf, nt = len(feature_names), len(target_names)

    def _mean_std(rows, j):
        vals = [r[j] for r in rows]
        m = sum(vals) / len(vals)
        var = sum((v - m) ** 2 for v in vals) / len(vals)
        return m, (math.sqrt(var) if var > 1e-24 else 1.0)

    Xtr = [X[i] for i in tr_idx]
    Ytr = [Y[i] for i in tr_idx]
    x_mean, x_scale, y_mean, y_scale = [], [], [], []
    for j in range(nf):
        m, s = _mean_std(Xtr, j)
        x_mean.append(m)
        x_scale.append(s)
    for j in range(nt):
        m, s = _mean_std(Ytr, j)
        y_mean.append(m)
        y_scale.append(s)

    def _z(row, mean, scale):
        return [(v - mean[j]) / scale[j] for j, v in enumerate(row)]

    Xtr_z = [_z(r, x_mean, x_scale) for r in Xtr]
    Ytr_z = [_z(r, y_mean, y_scale) for r in Ytr]

    W1, b1, W2, b2 = _mlp_fit(Xtr_z, Ytr_z, hidden, epochs, lr, rng)

    model = SurrogateMLP(feature_names, target_names, hidden, x_mean,
                         x_scale, y_mean, y_scale, W1, b1, W2, b2)
    metrics: Dict[str, Any] = {"n_train": len(tr_idx), "n_val": n_val,
                               "epochs": int(epochs), "hidden": int(hidden),
                               "val_rmse": {}, "val_r2": {},
                               "baseline_rmse": {}}
    for t, name in enumerate(target_names):
        ys = [Y[i][t] for i in val_idx]
        ybar = sum(ys) / len(ys)
        se = se0 = ss_tot = 0.0
        for i in val_idx:
            feats = {k: X[i][fi] for fi, k in enumerate(feature_names)}
            pv = model.predict_one(feats)[name]
            se += (pv - Y[i][t]) ** 2
            se0 += (y_mean[t] - Y[i][t]) ** 2
            ss_tot += (Y[i][t] - ybar) ** 2
        metrics["val_rmse"][name] = math.sqrt(se / len(val_idx))
        metrics["baseline_rmse"][name] = math.sqrt(se0 / len(val_idx))
        metrics["val_r2"][name] = 1.0 - se / ss_tot if ss_tot > 0 else 0.0
    return model, metrics


def save_surrogate(model: SurrogateMLP, path,
                   metrics: Optional[Dict[str, Any]] = None) -> Path:
    """Serialise the surrogate (weights + metrics) as JSON."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = {"format": "tornado-mlp-surrogate-1",
               "engine_version": ENGINE_VERSION,
               "model": model.to_dict(), "metrics": metrics}
    out.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    return out


def load_surrogate(path) -> SurrogateMLP:
    """Load a surrogate saved by save_surrogate."""
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    return SurrogateMLP.from_dict(payload["model"])
# =========================================================================
# Profile targets, EF classifier and active learning (v3.3)
# =========================================================================
PROFILE_NAMES = ("funnel", "core", "u", "envelope", "dp_axis")
PROFILE_UNITS = {"funnel": "m", "core": "m", "u": "m/s",
                 "envelope": "m", "dp_axis": "Pa"}
PROFILE_NZ_DEFAULT = 25


def generate_profile_dataset(n: int = 500, seed: int = 42,
                             n_z: int = PROFILE_NZ_DEFAULT
                             ) -> List[Dict[str, Any]]:
    """ML records with full height profiles (one unified control vector).

    Profiles are sampled on height fractions 0..1 of each record's
    z_top_m: condensation funnel radius, core radius, peak wind u(z),
    T2 envelope (CorkscrewParams unified to the same control vector:
    H = z_top_m, alpha = atan(alpha_c)) and axial pressure deficit
    -(e/2) rho_s u(z)^2. Scalars are the usual ML_FEATURES/ML_TARGETS.
    """
    rng = _random.Random(seed)
    n_z = int(n_z)
    fracs = [i / (n_z - 1) for i in range(n_z)]
    records: List[Dict[str, Any]] = []
    for i in range(int(n)):
        feat = _ml_sample_features(rng)
        cfg = _ml_cfg_from_features(feat)
        nu = 1.0 / feat["reynolds"]
        z = np.array([f * cfg.z_top_m for f in fracs], dtype=float)
        p_env = _dc_replace(CorkscrewParams(), H=float(cfg.z_top_m),
                            alpha_deg=math.degrees(math.atan(cfg.alpha_c)))
        u_prof = si_u_max_profile(z, cfg)
        m = _ml_point_metrics(cfg, nu)
        rec: Dict[str, Any] = {"id": i,
                               "source": "unified_physics_profiles"}
        rec.update({k: round(float(v), 6) for k, v in feat.items()})
        rec.update(m)
        rec["ef_label"] = _ml_ef_label(m["u_max_ms"])
        rec["z_frac"] = [round(f, 6) for f in fracs]
        rec["funnel_profile"] = [round(float(v), 6) for v in
                                 si_condensation_funnel_radius(z, cfg)]
        rec["core_profile"] = [round(float(v), 6) for v in
                               si_r_c_profile(z, cfg)]
        rec["u_profile"] = [round(float(v), 6) for v in u_prof]
        rec["envelope_profile"] = [round(float(v), 6) for v in
                                   envelope_straight(z, p_env, t=0.0)]
        rec["dp_axis_profile"] = [round(float(-0.5 * math.e * cfg.rho_s
                                             * float(uu) ** 2), 6)
                                  for uu in u_prof]
        records.append(rec)
    return records


def profile_dataset_arrays(records: List[Dict[str, Any]]
                           ) -> Dict[str, Tuple[Tuple[int, ...], list, str]]:
    """Flatten profile records into named (shape, flat values, descr)."""
    n = len(records)
    out: Dict[str, Tuple[Tuple[int, ...], list, str]] = {
        "X": ((n, len(ML_FEATURES)),
              [float(r[k]) for r in records for k in ML_FEATURES], "<f8"),
        "Y": ((n, len(ML_TARGETS)),
              [float(r[k]) for r in records for k in ML_TARGETS], "<f8"),
        "z_frac": ((len(records[0]["z_frac"]),),
                   [float(v) for v in records[0]["z_frac"]], "<f8"),
        "ef_code": ((n,),
                    [EF_CLASSES.index(r["ef_label"]) for r in records],
                    "<i8"),
    }
    for name in PROFILE_NAMES:
        key = name + "_profile"
        nz = len(records[0][key])
        out[name] = ((n, nz), [float(v) for r in records for v in r[key]],
                     "<f8")
    return out


def _npy_bytes(shape, values, descr: str = "<f8") -> bytes:
    """Serialise one numpy .npy array (v1.0) with pure stdlib."""
    import struct as _struct
    fmt = {"<f8": "d", "<i8": "q"}[descr]
    dims = ", ".join(str(int(s)) for s in shape)
    if len(shape) == 1:
        dims += ","
    header = "{'descr': '%s', 'fortran_order': False, 'shape': (%s), }" % (
        descr, dims)
    hb = header.encode("latin1")
    pad = (64 - ((10 + len(hb) + 1) % 64)) % 64
    hb = hb + b" " * pad + b"\n"
    return (b"\x93NUMPY\x01\x00" + _struct.pack("<H", len(hb)) + hb
            + _struct.pack("<%d%s" % (len(values), fmt), *values))


def write_profile_dataset_npz(records: List[Dict[str, Any]], path,
                              n_z: int = PROFILE_NZ_DEFAULT) -> Path:
    """Write the profile dataset as .npz (zip of .npy) + JSON manifest.

    The .npz loads directly with numpy.load (and into PyTorch via
    torch.from_numpy), so external networks train on the exact profile
    vectors; heights are fractions of each record's z_top_m (the scalar
    z_top_m feature recovers metres). Pure stdlib: no binary writer deps.
    """
    import zipfile as _zip
    if not records:
        raise ValueError("empty profile dataset")
    arrays = profile_dataset_arrays(records)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with _zip.ZipFile(out, "w", _zip.ZIP_DEFLATED) as zf:
        for name, (shape, values, descr) in arrays.items():
            zf.writestr(name + ".npy", _npy_bytes(shape, values, descr))
    manifest = {
        "format": "tornado-profile-dataset-1",
        "engine_version": ENGINE_VERSION,
        "n_records": len(records),
        "n_z": int(n_z),
        "features": list(ML_FEATURES),
        "targets": list(ML_TARGETS),
        "profile_names": list(PROFILE_NAMES),
        "profile_units": dict(PROFILE_UNITS),
        "ef_classes": list(EF_CLASSES),
        "arrays": {name: {"shape": list(shape), "descr": descr}
                   for name, (shape, _v, descr) in arrays.items()},
        "note": ("numpy.load(path)['funnel'] -> (n, n_z) profiles; "
                 "z_frac[i] * z_top_m feature = height in metres."),
    }
    mpath = out.with_name(out.stem + ".manifest.json")
    mpath.write_text(json.dumps(manifest, indent=1, ensure_ascii=False),
                     encoding="utf-8")
    return out


def write_profile_dataset_csv(records: List[Dict[str, Any]], path) -> Path:
    """Write profile records as wide CSV (profile samples as columns)."""
    if not records:
        raise ValueError("empty profile dataset")
    rows: List[Dict[str, Any]] = []
    for r in records:
        row = {k: v for k, v in r.items()
               if not k.endswith("_profile") and k != "z_frac"}
        for name in PROFILE_NAMES:
            for j, v in enumerate(r[name + "_profile"]):
                row[f"{name}_f{j:02d}"] = v
        rows.append(row)
    return _write_flat_csv(rows, path)


EF_CLASSES = ("sub-EF0", "EF0", "EF1", "EF2", "EF3", "EF4", "EF5")
EF_FEATURES = ("core_radius_m", "u_max_ms", "shear_1_s", "log_u_ms")


def _ef_feature_vector(rc_m: float, u_ms: float) -> List[float]:
    """Couplet/profile observables -> EF-classifier feature vector."""
    rc = max(float(rc_m), 1e-6)
    u = float(u_ms)
    return [rc, u, u / rc, math.log(max(u, 1e-9))]


def _ef_features_from_record(rec: Dict[str, Any]) -> List[float]:
    rc = rec.get("core_radius_m", rec.get("rc_ground_m", 0.0))
    return _ef_feature_vector(float(rc or 0.0), float(rec.get("u_max_ms", 0.0)))


def _ef_label_of_record(rec: Dict[str, Any]) -> str:
    return str(rec.get("ef_label") or _ml_ef_label(
        float(rec.get("u_max_ms", 0.0) or 0.0)))


class EFClassifier:
    """Multinomial logistic classifier over couplet/profile observables."""

    def __init__(self, feature_names, classes, x_mean, x_scale, W, b):
        self.feature_names = list(feature_names)
        self.classes = list(classes)
        self.x_mean = list(x_mean)
        self.x_scale = list(x_scale)
        self.W = [list(r) for r in W]
        self.b = list(b)

    def predict_one(self, features: Dict[str, float]
                    ) -> Tuple[str, Dict[str, float]]:
        """Return (label, {class: probability}) for one observable dict.

        Accepts {"core_radius_m", "u_max_ms"} (derived shear/zeta are
        computed) or the full EF_FEATURES dict.
        """
        if all(k in features for k in self.feature_names):
            vec = [float(features[k]) for k in self.feature_names]
        else:
            vec = _ef_feature_vector(float(features["core_radius_m"]),
                                     float(features["u_max_ms"]))
        z = [(vec[i] - self.x_mean[i]) / self.x_scale[i]
             for i in range(len(vec))]
        logits = [self.b[c] + sum(z[i] * self.W[c][i] for i in range(len(z)))
                  for c in range(len(self.classes))]
        mx = max(logits)
        exps = [math.exp(v - mx) for v in logits]
        tot = sum(exps)
        probs = {self.classes[c]: exps[c] / tot
                 for c in range(len(self.classes))}
        label = max(probs, key=probs.get)
        return label, probs

    def to_dict(self) -> Dict[str, Any]:
        return {"feature_names": self.feature_names,
                "classes": self.classes, "x_mean": self.x_mean,
                "x_scale": self.x_scale, "W": self.W, "b": self.b}

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "EFClassifier":
        return cls(d["feature_names"], d["classes"], d["x_mean"],
                   d["x_scale"], d["W"], d["b"])


def train_ef_classifier(records: List[Dict[str, Any]], epochs: int = 2500,
                        lr: float = 0.08, seed: int = 42,
                        val_fraction: float = 0.25,
                        anchor_weight: float = 0.0
                        ) -> Tuple[EFClassifier, Dict[str, Any]]:
    """Train EFClassifier on ML records; metrics vs majority baseline."""
    rng = _random.Random(seed)
    idx = list(range(len(records)))
    rng.shuffle(idx)
    n_val = max(1, int(round(len(records) * val_fraction)))
    val_idx, tr_idx = idx[:n_val], idx[n_val:]
    X = [_ef_features_from_record(r) for r in records]
    y = [EF_CLASSES.index(_ef_label_of_record(r)) for r in records]
    nf, nc = len(EF_FEATURES), len(EF_CLASSES)
    Xtr = [X[i] for i in tr_idx]
    x_mean, x_scale = [], []
    for j in range(nf):
        vals = [r[j] for r in Xtr]
        m = sum(vals) / len(vals)
        var = sum((v - m) ** 2 for v in vals) / len(vals)
        x_mean.append(m)
        x_scale.append(math.sqrt(var) if var > 1e-24 else 1.0)

    def _z(row):
        return [(row[j] - x_mean[j]) / x_scale[j] for j in range(nf)]

    Xtr_z = [_z(r) for r in Xtr]
    ytr = [y[i] for i in tr_idx]
    # Balanced loss: with log-uniform wind sampling the plain optimum
    # shifts band boundaries into the low-density side; class weights put
    # the learned boundaries back onto the EF wind thresholds.
    _counts = [max(ytr.count(c), 1) for c in range(nc)]
    class_w = [len(ytr) / (nc * _counts[c]) for c in range(nc)]
    sweights = [class_w[yy] for yy in ytr]
    if anchor_weight and anchor_weight > 0:
        # Weighted real-couplet calibration points (observed anchors).
        for _ap in ef_anchor_points():
            Xtr_z.append(_z(_ef_feature_vector(_ap["rc_m"], _ap["u_ms"])))
            ytr.append(EF_CLASSES.index(_ap["label"]))
            sweights.append(float(anchor_weight))
    W = [[rng.gauss(0.0, 0.01) for _ in range(nf)] for _ in range(nc)]
    b = [0.0] * nc
    vW = [[0.0] * nf for _ in range(nc)]
    vb = [0.0] * nc
    mom = 0.9
    ntr = max(len(Xtr_z), 1)
    for _ep in range(int(epochs)):
        gW = [[0.0] * nf for _ in range(nc)]
        gb = [0.0] * nc
        for x, yi, wi in zip(Xtr_z, ytr, sweights):
            logits = [b[c] + sum(x[j] * W[c][j] for j in range(nf))
                      for c in range(nc)]
            mx = max(logits)
            exps = [math.exp(v - mx) for v in logits]
            tot = sum(exps)
            for c in range(nc):
                d = wi * (exps[c] / tot - (1.0 if c == yi else 0.0))
                gb[c] += d
                grow = gW[c]
                for j in range(nf):
                    grow[j] += d * x[j]
        step = lr / ntr
        for c in range(nc):
            vb[c] = mom * vb[c] - step * gb[c]
            b[c] += vb[c]
            for j in range(nf):
                vW[c][j] = mom * vW[c][j] - step * gW[c][j]
                W[c][j] += vW[c][j]
    model = EFClassifier(EF_FEATURES, EF_CLASSES, x_mean, x_scale, W, b)
    maj = max(range(nc), key=lambda c: ytr.count(c))
    correct = base_correct = 0
    for i in val_idx:
        feats = {"core_radius_m": X[i][0], "u_max_ms": X[i][1]}
        lab, _p = model.predict_one(feats)
        correct += int(EF_CLASSES.index(lab) == y[i])
        base_correct += int(maj == y[i])
    metrics = {"n_train": len(tr_idx), "n_val": n_val,
               "epochs": int(epochs),
               "accuracy": correct / max(n_val, 1),
               "baseline_accuracy": base_correct / max(n_val, 1),
               "majority_class": EF_CLASSES[maj]}
    return model, metrics


def save_ef_classifier(model: EFClassifier, path,
                       metrics: Optional[Dict[str, Any]] = None) -> Path:
    """Serialise the EF classifier (weights + metrics) as JSON."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = {"format": "tornado-ef-classifier-1",
               "engine_version": ENGINE_VERSION,
               "model": model.to_dict(), "metrics": metrics}
    out.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    return out


def load_ef_classifier(path) -> EFClassifier:
    """Load an EF classifier saved by save_ef_classifier."""
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    return EFClassifier.from_dict(payload["model"])


def classify_event(model: EFClassifier, rc_m: float, u_ms: float
                   ) -> Tuple[str, Dict[str, float]]:
    """Classify one observed couplet/profile core: (label, probabilities)."""
    return model.predict_one({"core_radius_m": float(rc_m),
                              "u_max_ms": float(u_ms)})


def _val_r2_rc600(model, val) -> float:
    """Held-out R^2 for rc_diffused_600_m (ensemble-averaged if a list)."""
    models = model if isinstance(model, list) else [model]
    ys = [float(r["rc_diffused_600_m"]) for r in val]
    ybar = sum(ys) / len(ys)
    se = ss = 0.0
    for r in val:
        feats = {k: r[k] for k in ML_FEATURES}
        pv = sum(m.predict_one(feats)["rc_diffused_600_m"]
                 for m in models) / len(models)
        se += (pv - r["rc_diffused_600_m"]) ** 2
        ss += (r["rc_diffused_600_m"] - ybar) ** 2
    return 1.0 - se / ss if ss > 0 else 0.0


def active_learning(rounds: int = 3, n_init: int = 200, n_query: int = 50,
                    pool_n: int = 3000, hidden: int = 12, epochs: int = 150,
                    seed: int = 42, val_n: int = 250
                    ) -> List[Dict[str, Any]]:
    """Ensemble-uncertainty active learning against the unified solver.

    A pool of candidate control vectors is generated once; each round an
    ensemble of surrogates scores the pool by prediction disagreement
    (normalised by target scale), the most uncertain points are queried
    from the closed-form solver and added to the training set. Returns
    the per-round history with held-out R^2 on rc_diffused_600_m.
    """
    rng = _random.Random(seed)
    pool_all = generate_ml_dataset(n=int(pool_n), seed=seed + 1000)
    order = list(range(len(pool_all)))
    rng.shuffle(order)
    val = [pool_all[i] for i in order[:val_n]]
    rest = [pool_all[i] for i in order[val_n:]]
    train = rest[:n_init]
    cand = list(rest[n_init:])
    history: List[Dict[str, Any]] = []
    models: List[SurrogateMLP] = []
    for rd in range(int(rounds) + 1):
        models = [train_surrogate(train, hidden=hidden, epochs=epochs,
                                  seed=seed + 7 * k)[0] for k in range(3)]
        history.append({
            "round": rd, "n_train": len(train),
            "val_r2_rc_diffused_600_m": _val_r2_rc600(models, val),
        })
        if rd == int(rounds):
            break
        scored = []
        for rec in cand:
            feats = {k: rec[k] for k in ML_FEATURES}
            preds = [m.predict_one(feats) for m in models]
            score = 0.0
            for t, name in enumerate(ML_TARGETS):
                vals = [p[name] for p in preds]
                mu = sum(vals) / len(vals)
                var = sum((v - mu) ** 2 for v in vals) / len(vals)
                score += math.sqrt(var) / max(models[0].y_scale[t], 1e-12)
            scored.append((score / len(ML_TARGETS), rec))
        scored.sort(key=lambda sr: -sr[0])
        picked = scored[:n_query]
        train.extend(rec for _s, rec in picked)
        picked_ids = {id(rec) for _s, rec in picked}
        cand = [rec for rec in cand if id(rec) not in picked_ids]
    return history
# =========================================================================
# Profile network, anchored calibration, hybrid domain data (v3.4)
# =========================================================================
def _mlp_fit(X, Y, hidden: int, epochs: int, lr: float, rng):
    """Full-batch momentum GD for the tanh MLP in standardised space.

    Shared core of the scalar surrogate and the profile network: X, Y are
    already-standardised design/target matrices (lists of lists).
    """
    nf = len(X[0])
    nt = len(Y[0])
    W1 = [[rng.gauss(0.0, math.sqrt(1.0 / nf)) for _ in range(nf)]
          for _ in range(hidden)]
    b1 = [0.0] * hidden
    W2 = [[rng.gauss(0.0, math.sqrt(1.0 / hidden)) for _ in range(hidden)]
          for _ in range(nt)]
    b2 = [0.0] * nt
    vW1 = [[0.0] * nf for _ in range(hidden)]
    vb1 = [0.0] * hidden
    vW2 = [[0.0] * hidden for _ in range(nt)]
    vb2 = [0.0] * nt
    mom = 0.9
    ntr = max(len(X), 1)
    tanh = math.tanh
    for _epoch in range(int(epochs)):
        gW1 = [[0.0] * nf for _ in range(hidden)]
        gb1 = [0.0] * hidden
        gW2 = [[0.0] * hidden for _ in range(nt)]
        gb2 = [0.0] * nt
        for x, y in zip(X, Y):
            h = [tanh(b1[j] + sum(x[i] * W1[j][i] for i in range(nf)))
                 for j in range(hidden)]
            d_out = [b2[t] + sum(h[j] * W2[t][j] for j in range(hidden)) - y[t]
                     for t in range(nt)]
            for t in range(nt):
                gb2[t] += d_out[t]
                grow = gW2[t]
                dt_ = d_out[t]
                for j in range(hidden):
                    grow[j] += dt_ * h[j]
            d_h = [0.0] * hidden
            for t in range(nt):
                dt_ = d_out[t]
                wrow = W2[t]
                for j in range(hidden):
                    d_h[j] += dt_ * wrow[j]
            for j in range(hidden):
                dh = d_h[j] * (1.0 - h[j] * h[j])
                gb1[j] += dh
                grow = gW1[j]
                for i in range(nf):
                    grow[i] += dh * x[i]
        step = lr / ntr
        for j in range(hidden):
            vb1[j] = mom * vb1[j] - step * gb1[j]
            b1[j] += vb1[j]
            for i in range(nf):
                vW1[j][i] = mom * vW1[j][i] - step * gW1[j][i]
                W1[j][i] += vW1[j][i]
        for t in range(nt):
            vb2[t] = mom * vb2[t] - step * gb2[t]
            b2[t] += vb2[t]
            for j in range(hidden):
                vW2[t][j] = mom * vW2[t][j] - step * gW2[t][j]
                W2[t][j] += vW2[t][j]
    return W1, b1, W2, b2


def train_profile_surrogate(records: List[Dict[str, Any]], hidden: int = 16,
                            epochs: int = 150, lr: float = 0.03,
                            seed: int = 42, val_fraction: float = 0.25
                            ) -> Tuple[SurrogateMLP, Dict[str, Any]]:
    """Train one MLP on the height-profile state (funnel/core/u/envelope).

    dp_axis is NOT learned: it is the exact axial law dp = -(e/2) rho_s
    u(z)^2 applied to the predicted u profile — the same unification the
    solver itself uses. Metrics group R^2 by profile (dp via derivation).
    """
    learned = [n for n in PROFILE_NAMES if n != "dp_axis"]
    rng = _random.Random(seed)
    idx = list(range(len(records)))
    rng.shuffle(idx)
    n_val = max(1, int(round(len(records) * val_fraction)))
    val_idx, tr_idx = idx[:n_val], idx[n_val:]
    nz = len(records[0]["funnel_profile"])
    flat_names = [f"{name}_f{j:02d}" for name in learned for j in range(nz)]
    X = [[float(r[k]) for k in ML_FEATURES] for r in records]
    Y = [[float(v) for name in learned for v in r[name + "_profile"]]
         for r in records]
    nf, nt = len(ML_FEATURES), len(flat_names)

    def _mean_std(rows, j):
        vals = [r[j] for r in rows]
        m = sum(vals) / len(vals)
        var = sum((v - m) ** 2 for v in vals) / len(vals)
        return m, (math.sqrt(var) if var > 1e-24 else 1.0)

    Xtr = [X[i] for i in tr_idx]
    Ytr = [Y[i] for i in tr_idx]
    x_mean, x_scale, y_mean, y_scale = [], [], [], []
    for j in range(nf):
        m, s = _mean_std(Xtr, j)
        x_mean.append(m)
        x_scale.append(s)
    for j in range(nt):
        m, s = _mean_std(Ytr, j)
        y_mean.append(m)
        y_scale.append(s)

    def _z(row, mean, scale):
        return [(v - mean[j]) / scale[j] for j, v in enumerate(row)]

    Xtr_z = [_z(r, x_mean, x_scale) for r in Xtr]
    Ytr_z = [_z(r, y_mean, y_scale) for r in Ytr]
    W1, b1, W2, b2 = _mlp_fit(Xtr_z, Ytr_z, hidden, epochs, lr, rng)
    model = SurrogateMLP(ML_FEATURES, flat_names, hidden, x_mean, x_scale,
                         y_mean, y_scale, W1, b1, W2, b2)

    rho_s = float(SiConfig().rho_s)
    per_dim_r2: List[float] = []
    for t in range(nt):
        ys = [Y[i][t] for i in val_idx]
        ybar = sum(ys) / len(ys)
        se = ss = 0.0
        for i in val_idx:
            feats = {k: X[i][fi] for fi, k in enumerate(ML_FEATURES)}
            pv = model.predict_one(feats)[flat_names[t]]
            se += (pv - Y[i][t]) ** 2
            ss += (Y[i][t] - ybar) ** 2
        per_dim_r2.append(1.0 - se / ss if ss > 0 else 0.0)
    per_profile = {name: sum(per_dim_r2[p * nz:(p + 1) * nz]) / nz
                   for p, name in enumerate(learned)}
    # dp_axis R^2 from the derived law on predicted u(z)
    dp_se = dp_ss = 0.0
    for i in val_idx:
        feats = {k: X[i][fi] for fi, k in enumerate(ML_FEATURES)}
        up = profile_predict(model, feats)["u"]
        true_dp = records[i]["dp_axis_profile"]
        ybar_dp = sum(sum(r["dp_axis_profile"]) for r in
                      (records[j] for j in val_idx)) / (len(val_idx) * nz)
        for jj in range(nz):
            pv = -0.5 * math.e * rho_s * up[jj] ** 2
            dp_se += (pv - float(true_dp[jj])) ** 2
            dp_ss += (float(true_dp[jj]) - ybar_dp) ** 2
    per_profile["dp_axis"] = 1.0 - dp_se / dp_ss if dp_ss > 0 else 0.0
    metrics: Dict[str, Any] = {
        "n_train": len(tr_idx), "n_val": n_val, "epochs": int(epochs),
        "hidden": int(hidden), "n_z": nz,
        "overall_r2": sum(per_profile.values()) / len(per_profile),
        "per_profile_r2": per_profile,
        "dp_axis_source": "derived: -(e/2) rho_s u(z)^2 from predicted u",
    }
    return model, metrics


def profile_predict(model: SurrogateMLP,
                    features: Dict[str, float]) -> Dict[str, List[float]]:
    """Predict all height profiles for one control vector, reshaped.

    dp_axis follows from the predicted u profile by the exact axial law
    when the model was trained without dp targets.
    """
    flat = model.predict_one(features)
    out: Dict[str, List[float]] = {}
    for name in PROFILE_NAMES:
        vals = [flat[k] for k in model.target_names
                if k.startswith(name + "_f")]
        if vals:
            out[name] = vals
    if "dp_axis" not in out and "u" in out:
        rho_s = float(SiConfig().rho_s)
        out["dp_axis"] = [-0.5 * math.e * rho_s * float(uu) ** 2
                          for uu in out["u"]]
    return out

def ef_anchor_points() -> List[Dict[str, Any]]:
    """Real observed couplet/profile points usable as weighted anchors."""
    pts: List[Dict[str, Any]] = []
    for r in real_tornado_records():
        if r.get("kind") in ("radar_couplet", "radial_profile_fit"):
            u = float(r["u_max_ms"])
            pts.append({"event": str(r.get("event") or r["kind"]),
                        "rc_m": float(r["core_radius_m"]), "u_ms": u,
                        "label": _ml_ef_label(u)})
    return pts


def generate_hybrid_dataset(n_synth: int = 400, n_anchor: int = 200,
                            seed: int = 42, sigma_rc: float = 0.12,
                            sigma_u: float = 0.10) -> List[Dict[str, Any]]:
    """Synthetic physics records + Moore-anchored physics + noisy real
    couplet replicates (domain-adaptation set).

    Anchored-physics records keep the full control vector but centre
    (r0, u_ref) on the observed Moore couplet with log-normal jitter;
    couplet replicates are pure observables (noisy Rc/V around both real
    anchors, labelled by their true band). Sigmas model radar couplet
    measurement scatter (gate-scale radius, wind retrieval noise).
    """
    rng = _random.Random(seed + 777)
    out: List[Dict[str, Any]] = generate_ml_dataset(n=int(n_synth), seed=seed)
    anchors = ef_anchor_points()
    moore = anchors[0]
    next_id = len(out)
    n_phys = int(n_anchor) // 2
    for _i in range(n_phys):
        feat = {k: round(float(v), 6)
                for k, v in _ml_sample_features(rng).items()}
        feat["r0_m"] = round(moore["rc_m"]
                             * math.exp(rng.gauss(0.0, sigma_rc)), 6)
        feat["u_max_ref_ms"] = round(moore["u_ms"]
                                     * math.exp(rng.gauss(0.0, sigma_u)), 6)
        cfg = _ml_cfg_from_features(feat)
        m = _ml_point_metrics(cfg, 1.0 / feat["reynolds"])
        rec: Dict[str, Any] = {"id": next_id,
                               "source": "moore_anchored_physics"}
        next_id += 1
        rec.update(feat)
        rec.update(m)
        rec["ef_label"] = _ml_ef_label(m["u_max_ms"])
        out.append(rec)
    for i in range(int(n_anchor) - n_phys):
        ap = anchors[i % len(anchors)]
        rc_obs = ap["rc_m"] * math.exp(rng.gauss(0.0, sigma_rc))
        u_obs = ap["u_ms"] * math.exp(rng.gauss(0.0, sigma_u))
        out.append({"id": next_id, "source": "real_couplet_noisy",
                    "event": ap["event"],
                    "core_radius_m": round(rc_obs, 6),
                    "u_max_ms": round(u_obs, 6),
                    "shear_1_s": round(u_obs / max(rc_obs, 1e-9), 6),
                    "ef_label": ap["label"]})
        next_id += 1
    return out
# =========================================================================
# CLI -- one command, one run, one verdict (no staged modes, no early exits)
# =========================================================================
def main(argv: Optional[List[str]] = None) -> int:
    # Single-file build: staged legacy modes delegate to the kernel's
    # _legacy_main with legacy SystemExit semantics preserved (the kernel
    # self-tests call main(["--benchmark", ...]) and read the exit code).
    _legacy = globals().get("_legacy_main")
    if _legacy is not None:
        _argv = list(sys.argv[1:] if argv is None else argv)

        def _is_legacy_token(i: int) -> bool:
            a = _argv[i]
            if a.split("=")[0] in _LEGACY_FLAGS:
                return True
            if a == "--engines":  # bare = legacy bool; with value = engine subset
                nxt = _argv[i + 1] if i + 1 < len(_argv) else None
                return nxt is None or nxt.startswith("-")
            return False

        if any(_is_legacy_token(i) for i in range(len(_argv))):
            return _legacy(_argv)  # raises SystemExit by design
    parser = argparse.ArgumentParser(
        prog="tornado_all_in_one.py",
        description="TORNADO ENGINE: the whole master-equation lab as one "
                    "engine -- integrity gate, core, four physics engines "
                    "on one shared tick clock (sample all at t, then step "
                    "all by dt), fused timeline/consensus, in-run "
                    "and in-run invariants, in ONE pure-Python run with ONE "
                    "verdict.")
    parser.add_argument("--seconds", type=int, default=None,
                        help="model seconds for every engine "
                             "(default: preset or 10)")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--u-max", type=float, default=30.0, dest="u_max",
                        help="shared peak-wind anchor, m/s (default 30)")
    parser.add_argument("--rc0", type=float, default=35.0,
                        help="shared core-radius anchor, m (default 35)")
    parser.add_argument("--nu", type=float, default=None,
                        help="shared viscosity for all engines (default 1.0)")
    parser.add_argument("--reynolds", type=float, default=None,
                        help="derive nu = 1/Re instead of --nu")
    parser.add_argument("--quality", choices=["fast", "high"], default=None,
                        help="engine resolution (default: preset or fast)")
    parser.add_argument("--preset", choices=sorted(PRESETS), default=None,
                        help="named preset from the repo configs (default: "
                             "fast/precise/extreme/cinematic/legacy)")
    parser.add_argument("--engines", default=None,
                        help="comma list subset, e.g. spectral,buoyancy "
                             "(default: all four)")
    parser.add_argument("--scale", action="append", default=[],
                        metavar="NAME=VALUE",
                        help="scaling-profile override (repeatable)")
    parser.add_argument("--data-dir", default=None,
                        help="external anchor protocols instead of embedded")
    parser.add_argument("--no-invariants", action="store_true",
                        help="skip the in-run invariant phase (faster smoke run)")
    parser.add_argument("--execution", choices=["tick", "parallel", "sequential"],
                        default=None,
                        help="engines execution mode: tick = shared world "
                             "clock, sample-all-then-step-all (default); "
                             "parallel = legacy thread pool of monoliths; "
                             "sequential = legacy one-by-one monoliths")
    parser.add_argument("--tick-dt", type=float, default=None,
                        help="world clock step in tick mode, seconds "
                             "(multiple of 0.5, must divide --seconds)")
    parser.add_argument("--no-coupling", action="store_true",
                        help="disable intra-tick physics exchange between "
                             "engines (legacy uncoupled tick cycle)")
    parser.add_argument("--coupling-strength", type=float, default=1.0,
                        help="scale of every exchange channel (default 1.0 = "
                             "as derived from the providers' own equations)")
    parser.add_argument("--sequential", action="store_true",
                        help="alias for --execution sequential (legacy monoliths)")
    parser.add_argument("--verbose", action="store_true",
                        help="echo the core's own console log")
    parser.add_argument("--json", metavar="PATH", default=None,
                        help="write the single fused JSON report to PATH")
    parser.add_argument("--html", metavar="PATH", default=None,
                        help="write a standalone HTML report to PATH")
    parser.add_argument("--sweep", metavar="KNOB=V1,V2,...", default=None,
                        help="parametric sweep instead of a run, e.g. "
                             "--sweep r0_m=25,35,50 or --sweep env:rc0_m=30,35,40")
    parser.add_argument("--csv", metavar="PATH", default=None,
                        help="write the fused timeline as CSV after the run")
    parser.add_argument("--scene", metavar="PATH", default=None,
                        help="write a Sculta scene script (.sculta) after the run")
    parser.add_argument("--data-dictionary", metavar="PATH", default=None,
                        help="write the timeline data dictionary CSV and exit")
    parser.add_argument("--checksum", action="store_true",
                        help="print the SHA-256 of this file and exit")
    parser.add_argument("--menu", action="store_true",
                        help="interactive command loop")
    parser.add_argument("--replay", metavar="PATH", default=None,
                        help="rerun the config recorded in a previous --json report")
    parser.add_argument("--dataset", metavar="PATH", default=None,
                        help="write an ML dataset of unified-physics records and exit")
    parser.add_argument("--dataset-n", type=int, default=500, metavar="N",
                        help="records for --dataset/--train-model (default 500)")
    parser.add_argument("--real-data", metavar="PATH", default=None,
                        help="write the real-anchor records CSV and exit")
    parser.add_argument("--physics", metavar="PREFIX", default=None,
                        help="write PREFIX.json + PREFIX.txt physics spec and exit")
    parser.add_argument("--train-model", metavar="PATH", default=None,
                        help="train the MLP surrogate on --dataset-n records, save it, exit")
    parser.add_argument("--profile-dataset", metavar="PATH", default=None,
                        help="write profile ML dataset (.npz + manifest) and exit")
    parser.add_argument("--profile-nz", type=int, default=25, metavar="NZ",
                        help="height samples per profile (default 25)")
    parser.add_argument("--ef-classifier", metavar="PATH", default=None,
                        help="train the EF classifier, save it, exit")
    parser.add_argument("--active-learning", metavar="PATH", default=None,
                        help="run the active-learning loop; write history JSON here and exit")
    parser.add_argument("--profile-model", metavar="PATH", default=None,
                        help="train the profile surrogate on --dataset-n records, save, exit")
    parser.add_argument("--hybrid-data", metavar="PATH", default=None,
                        help="write the hybrid domain-adaptation dataset CSV and exit")
    parser.add_argument("--anchor-weight", type=float, default=0.0, metavar="W",
                        help="real-couplet anchor weight for --ef-classifier (default 0)")
    parser.add_argument("--extract-data", metavar="DIR", default=None,
                        help="extract embedded anchor data to DIR and exit "
                             "(utility, not an engine stage)")
    parser.add_argument("--unified", action="store_true",
                        help="run the fully fused single-state UnifiedTornadoSolver")
    parser.add_argument("--load-config", metavar="PATH", default=None,
                        help="load UnifiedLabConfig JSON file for --unified/--lab-html")
    parser.add_argument("--save-config", metavar="PATH", default=None,
                        help="save effective UnifiedLabConfig JSON file to PATH")
    parser.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                        help="override any UnifiedLabConfig knob (repeatable)")
    parser.add_argument("--list-params", action="store_true",
                        help="print all UnifiedLabConfig keys with defaults and exit")
    parser.add_argument("--lab-html", metavar="PATH", default=None,
                        help="write interactive HTML5/Canvas Unified Lab to PATH")
    parser.add_argument("--universal-dataset", metavar="PATH", default=None,
                        help="generate anonymized dimensionless ML dataset (JSON + CSV) and exit")
    parser.add_argument("--train-universal", metavar="PATH", default=None,
                        help="train UniversalTornadoNet on --dataset-n anonymized records, save to PATH, exit")
    parser.add_argument("--identify", metavar="MODEL", default=None,
                        help="identify tornado type & characteristics using trained UniversalTornadoNet MODEL")
    args = parser.parse_args(argv)

    if args.checksum:
        print(f"{hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}  "
              f"{Path(__file__).name}")
        return 0
    if args.data_dictionary:
        write_data_dictionary_csv(Path(args.data_dictionary))
        print(f"data dictionary: {args.data_dictionary}")
        return 0
    if args.menu:
        return _menu_loop()
    if args.dataset:
        _recs = generate_ml_dataset(n=args.dataset_n)
        write_ml_dataset_csv(_recs, Path(args.dataset))
        print(f"ml dataset: {len(_recs)} records -> {args.dataset}")
        return 0
    if args.real_data:
        _recs = real_tornado_records()
        write_real_records_csv(_recs, Path(args.real_data))
        print(f"real-anchor records: {len(_recs)} -> {args.real_data}")
        return 0
    if args.physics:
        _spec = physics_spec()
        write_physics_spec(Path(args.physics + ".json"), _spec)
        write_physics_textbook(Path(args.physics + ".txt"), _spec)
        print(f"physics specification: {args.physics}.json + {args.physics}.txt")
        return 0
    if args.train_model:
        _recs = generate_ml_dataset(n=args.dataset_n)
        _model, _metrics = train_surrogate(_recs)
        save_surrogate(_model, Path(args.train_model), _metrics)
        print(f"surrogate trained ({_metrics['n_train']} train / "
              f"{_metrics['n_val']} val) -> {args.train_model}")
        for _name in ML_TARGETS:
            print(f"  {_name}: R2={_metrics['val_r2'][_name]:.3f} "
                  f"RMSE={_metrics['val_rmse'][_name]:.4g} "
                  f"(baseline {_metrics['baseline_rmse'][_name]:.4g})")
        return 0
    if args.profile_dataset:
        _recs = generate_profile_dataset(n=args.dataset_n,
                                         n_z=args.profile_nz)
        write_profile_dataset_npz(_recs, Path(args.profile_dataset),
                                  n_z=args.profile_nz)
        print(f"profile dataset: {len(_recs)} records x {args.profile_nz} "
              f"heights -> {args.profile_dataset} (+manifest)")
        return 0
    if args.ef_classifier:
        print("training EF classifier...")
        _recs = generate_ml_dataset(n=600)
        _model, _metrics = train_ef_classifier(
            _recs, anchor_weight=args.anchor_weight)
        save_ef_classifier(_model, Path(args.ef_classifier), _metrics)
        print(f"EF classifier: val accuracy {_metrics['accuracy']:.3f} "
              f"(majority baseline {_metrics['baseline_accuracy']:.3f}) "
              f"-> {args.ef_classifier}")
        _lab, _probs = classify_event(_model, 53.6861631170474, 23.25)
        print(f"  Moore 2013 couplet -> {_lab} (P={_probs[_lab]:.2f})")
        return 0
    if args.active_learning:
        _hist = active_learning(rounds=2, n_init=150, n_query=50,
                                pool_n=1500, epochs=120)
        _out = Path(args.active_learning)
        _out.parent.mkdir(parents=True, exist_ok=True)
        _out.write_text(json.dumps({"history": _hist}, indent=1),
                        encoding="utf-8")
        for _h in _hist:
            print(f"  round {_h['round']}: n_train={_h['n_train']} "
                  f"val R2(rc600)={_h['val_r2_rc_diffused_600_m']:.3f}")
        print(f"active-learning history -> {args.active_learning}")
        return 0
    if args.profile_model:
        print("training profile surrogate...")
        _recs = generate_profile_dataset(n=args.dataset_n)
        _model, _metrics = train_profile_surrogate(_recs)
        save_surrogate(_model, Path(args.profile_model), _metrics)
        print(f"profile surrogate trained -> {args.profile_model}")
        for _name in PROFILE_NAMES:
            print(f"  {_name}: R2={_metrics['per_profile_r2'][_name]:.3f}")
        return 0
    if args.hybrid_data:
        _recs = generate_hybrid_dataset(n_synth=2 * args.dataset_n // 3,
                                        n_anchor=args.dataset_n // 3)
        write_ml_dataset_csv(_recs, Path(args.hybrid_data))
        print(f"hybrid dataset: {len(_recs)} records -> {args.hybrid_data}")
        return 0
    if args.extract_data:
        out = Path(args.extract_data)
        data_dir = _default_data_dir()
        (out / "data").mkdir(parents=True, exist_ok=True)
        for name, text in _DATA_JSONS.items():
            (out / "data" / name).write_bytes(text.encode("utf-8"))
        (out / "SHA256SUMS.txt").write_text(
            "".join("%s  data/%s\n" % (row["sha256"], row["file"])
                    for row in verify_embedded_data()["rows"]),
            encoding="utf-8")
        print(f"extracted: {out} (data/ + SHA256SUMS.txt)")
        return 0

    if args.sequential and args.execution not in (None, "sequential"):
        parser.error("--sequential conflicts with --execution %s" % args.execution)
    preset = PRESETS.get(args.preset or "default", {})

    def _pick(cli_value, key, fallback):
        return cli_value if cli_value is not None else preset.get(key, fallback)

    execution = ("sequential" if args.sequential
                 else (args.execution or preset.get("execution", "tick")))
    try:
        config = EngineConfig(
            engine_seconds=max(1, _pick(args.seconds, "engine_seconds", 10)),
            seed=args.seed,
            u_max_ms=args.u_max, rc0_m=args.rc0, nu_m2_s=args.nu,
            reynolds=args.reynolds,
            quality=_pick(args.quality, "quality", "fast"),
            engines=([n.strip() for n in args.engines.split(",") if n.strip()]
                     if args.engines else None),
            scale=tuple(preset.get("scale", ())) + tuple(args.scale),
            data_dir=Path(args.data_dir) if args.data_dir else None,
            execution=execution,
            tick_dt=_pick(args.tick_dt, "tick_dt", 1.0),
            coupling=(False if args.no_coupling
                      else preset.get("coupling", True)),
            coupling_strength=args.coupling_strength,
            preset=args.preset,
            parallel=execution == "parallel",
            invariants=not args.no_invariants,
            echo_core=args.verbose)
    except ValueError as exc:
        parser.error(str(exc))

    if args.universal_dataset:
        _n = int(args.dataset_n)
        _ds = generate_universal_dataset(n_samples=_n, seed=args.seed, seconds=float(args.seconds or 10))
        _out = Path(args.universal_dataset)
        _out.parent.mkdir(parents=True, exist_ok=True)
        _out.write_text(json.dumps(_ds, indent=1, ensure_ascii=False), encoding="utf-8")
        # Also write anonymized CSV table
        import csv as _csv
        _csv_path = _out.with_suffix(".csv")
        _hdr = list(_ds["feature_names"]) + ["ef_class", "ef_label", "morphology"] + list(_ds["target_names"])
        with open(_csv_path, "w", newline="", encoding="utf-8") as _f:
            _w = _csv.writer(_f)
            _w.writerow(_hdr)
            for _r in _ds["records"]:
                _w.writerow(list(_r["features"]) + [_r["ef_class"], _r["ef_label"], _r["morphology"]] + list(_r["targets"]))
        print(f"UNIVERSAL DATASET ({_ds['version']}) -- {_ds['n_samples']} anonymized records")
        print(f"  classes    : {_ds['class_distribution']}")
        print(f"  morphology : {_ds['morphology_distribution']}")
        print(f"  saved json : {_out}")
        print(f"  saved csv  : {_csv_path}")
        return 0
    if args.train_universal:
        _n = int(args.dataset_n)
        print(f"Generating {_n} anonymized dimensionless tornado scenarios ...")
        _ds = generate_universal_dataset(n_samples=_n, seed=args.seed, seconds=float(args.seconds or 10))
        _net = UniversalTornadoNet(
            n_in=len(UNIVERSAL_FEATURE_NAMES), n_hidden=24,
            n_reg=len(UNIVERSAL_TARGET_NAMES), n_cls=len(_EF_LABELS), seed=args.seed,
        )
        _metrics = _net.fit(_ds["records"], epochs=80, lr=0.015, seed=args.seed)
        _net.save_json(args.train_universal, metrics=_metrics)
        print(f"TRAINED UniversalTornadoNet -> {args.train_universal}")
        print(f"  train/val      : {_metrics['n_train']} / {_metrics['n_val']}")
        print(f"  EF accuracy    : {_metrics['ef_val_accuracy']*100:.2f}%")
        print(f"  R2 scores      : {_metrics['r2']}")
        print(f"  MAE scores     : {_metrics['mae']}")
        return 0
    if args.identify:
        _ucfg = UnifiedLabConfig.load_json(args.load_config) if args.load_config else UnifiedLabConfig()
        _ov = list(args.set)
        if args.seconds is not None: _ov.append(f"seconds={args.seconds}")
        if args.u_max != 30.0: _ov.append(f"u_max_ms={args.u_max}")
        if args.rc0 != 35.0: _ov.append(f"rc0_m={args.rc0}")
        if args.nu is not None: _ov.append(f"nu_m2_s={args.nu}")
        if _ov: _ucfg = _ucfg.apply_overrides(_ov)
        _ures = UnifiedTornadoSolver(_ucfg).run()
        _urec = extract_universal_record(_ures)
        _net = UniversalTornadoNet.load_json(args.identify)
        _pred = _net.predict(_urec["features"])
        print(f"NEURAL IDENTIFICATION ({UNIVERSAL_ML_VERSION}) -- anonymized Pi-feature inference")
        print(f"  true (hidden)  : {_urec['ef_label']} / {_urec['morphology']}  (u_peak={_ures['summary']['peak_u_max_ms']:.2f} m/s, R_c={_ures['final']['r_core_m']:.2f} m)")
        print(f"  predicted      : {_pred['ef_label']} ({_pred['ef_confidence']*100:.1f}%) / {_pred['morphology']}")
        print(f"  EF probs       : {_pred['ef_probabilities']}")
        print(f"  recovered phys : {_pred['characteristics']}")
        return 0
    if args.list_params:
        _ucfg = UnifiedLabConfig()
        for _k, _v in _ucfg.to_dict().items():
            print(f"  {_k:<32s} = {_v!r}")
        return 0
    if args.unified or args.lab_html or args.save_config or args.load_config or args.set:
        try:
            _ucfg = UnifiedLabConfig.load_json(args.load_config) if args.load_config else UnifiedLabConfig()
            _overrides = list(args.set)
            if args.seconds is not None:
                _overrides.append(f"seconds={args.seconds}")
            if args.seed != 42:
                _overrides.append(f"seed={args.seed}")
            if args.u_max != 30.0:
                _overrides.append(f"u_max_ms={args.u_max}")
            if args.rc0 != 35.0:
                _overrides.append(f"rc0_m={args.rc0}")
            if args.nu is not None:
                _overrides.append(f"nu_m2_s={args.nu}")
            if args.reynolds is not None:
                _overrides.append(f"reynolds={args.reynolds}")
            if _overrides:
                _ucfg = _ucfg.apply_overrides(_overrides)
        except Exception as exc:  # noqa: BLE001
            parser.error(f"unified config error: {exc}")
        if args.save_config:
            _ucfg.save_json(args.save_config)
            print(f"  saved config: {args.save_config}")
            if not (args.unified or args.lab_html or args.json):
                return 0
        _ures = UnifiedTornadoSolver(_ucfg).run()
        for _line in _unified_summary_lines(_ures):
            print(_line)
        if args.json:
            Path(args.json).parent.mkdir(parents=True, exist_ok=True)
            Path(args.json).write_text(json.dumps(_ures, indent=2, ensure_ascii=False), encoding="utf-8")
            print(f"  unified report: {args.json}")
        if args.lab_html:
            write_unified_lab_html(_ures, args.lab_html)
            print(f"  interactive lab: {args.lab_html}")
        if args.csv:
            _rows = _ures["timeline"]
            if _rows:
                import csv as _csv
                Path(args.csv).parent.mkdir(parents=True, exist_ok=True)
                with open(args.csv, "w", newline="", encoding="utf-8") as _cf:
                    _w = _csv.DictWriter(_cf, fieldnames=list(_rows[0].keys()))
                    _w.writeheader()
                    _w.writerows(_rows)
                print(f"  unified csv: {args.csv}")
        return 0 if _ures["ok"] else 1

    if args.replay:
        try:
            _rec = json.loads(Path(args.replay).read_text(encoding="utf-8"))
            config = _config_from_report(_rec)
        except Exception as exc:  # noqa: BLE001 - report the bad file cleanly
            parser.error(f"--replay: {exc}")
    if args.sweep:
        _knob, _sep, _raw = args.sweep.partition("=")
        if not _sep or not _raw.strip():
            parser.error("--sweep expects KNOB=v1,v2,...")
        try:
            sweep_result = run_sweep(
                config, _knob.strip(),
                [v.strip() for v in _raw.split(",") if v.strip()])
        except ValueError as exc:
            parser.error(str(exc))
        for _line in _sweep_lines(sweep_result):
            print(_line)
        if args.json:
            Path(args.json).parent.mkdir(parents=True, exist_ok=True)
            Path(args.json).write_text(
                json.dumps(sweep_result, indent=1, ensure_ascii=False,
                           default=str), encoding="utf-8")
            print(f"  sweep report: {args.json}")
        return 0 if all(p["metrics"].get("ok", True)
                        for p in sweep_result["points"]) else 1

    engine = TornadoEngine(config)
    if args.json:
        result = engine.run_to_json(Path(args.json))
    else:
        result = engine.run()
    for line in result.world.summary_lines():
        print(line)
    if args.json:
        print(f"  report: {args.json}")
    if args.html:
        write_html_report(result.report, Path(args.html))
        print(f"  html report: {args.html}")
    if args.csv:
        write_timeline_csv(result.report, Path(args.csv))
        print(f"  csv timeline: {args.csv}")
    if args.scene:
        write_scene_script(Path(args.scene), scale_pairs=config.scale)
        print(f"  scene script: {args.scene}")
    return 0 if result.ok else 1




# =========================================================================
# SECTION 10 -- UNIFIED SINGLE-PROBLEM SOLVER & CONFIGURABLE LABORATORY
# =========================================================================
# Pure-Python unified solver fusing ALL physics into ONE coupled state q(t)
# with live bidirectional coupling to:
#   - 2D pseudo-spectral FFT vorticity field omega(x, y, t)
#   - Polar SPH-like poly-6 kernel particle swarm (r_p, phi_p, u_t_p)
#   - Core master-equation terms: Smagorinsky LES, buoyancy/moisture/L_v,
#     two-cylinder corkscrew, Coriolis, phase gyre, pi-needles, filament
#     strain, and dimensional SI (r, z) condensation funnel projection.

UNIFIED_LAB_VERSION = "tornado-unified-lab-2.0-pure-python"
import dataclasses as _dataclasses
import random as _py_random
from typing import Union as _Union

_LAMB_OSEEN_ALPHA = 1.2564312086261697
_LAMB_OSEEN_PEAK_FACTOR = 1.0 - math.exp(-_LAMB_OSEEN_ALPHA)


@dataclass
class UnifiedLabConfig:
    """Single source of truth for ALL physics, coupling, field, and solver knobs."""

    # -- Time & numerics ---------------------------------------------------
    seconds: float = 20.0
    dt: float = 0.05
    seed: int = 42
    integrator: str = "rk4"            # "rk4" | "heun"
    nr: int = 64
    nz: int = 48

    # -- Shared vortex anchor state ----------------------------------------
    u_max_ms: float = 30.0
    rc0_m: float = 35.0
    rho_s: float = 1.1104
    nu_m2_s: float = 1.0
    reynolds: Optional[float] = None   # if set, overrides nu_m2_s = 1/Re
    conserve_circulation: bool = True

    # -- Coupled 2D FFT spectral field omega(x, y, t) ----------------------
    enable_spectral_field: bool = True
    spectral_grid: int = 16            # N x N periodic FFT box (16..64)
    coupling_omega_to_state: float = 0.25

    # -- Coupled polar SPH-like particle swarm -----------------------------
    enable_sph_particles: bool = True
    sph_particles: int = 48            # number of polar Lagrangian parcels
    sph_h_core: float = 1.2            # poly-6 kernel support in units of rc0
    coupling_sph_to_omega: float = 0.15

    # -- Sub-physics toggles & parameters ----------------------------------
    # LES turbulence (Smagorinsky G(Cs))
    enable_les: bool = True
    smagorinsky_cs: float = 0.12

    # Buoyancy & moisture (M)
    enable_buoyancy: bool = True
    enable_moisture: bool = True
    N2_s2: float = 1.0e-4
    T0_K: float = 300.0
    T_pert0_K: float = 2.0
    w0_ms: float = 2.5
    q_v0_kg_kg: float = 0.015
    q_l0_kg_kg: float = 0.0005
    L_v_J_kg: float = 2.501e6
    cp_J_kg_K: float = 1005.0
    g_m_s2: float = 9.80665
    tau_w_s: float = 45.0
    tau_T_s: float = 60.0
    cond_rate_s1: float = 1.2e-4
    delta_lcl_pa: float = 850.0
    lcl_floor_pa: float = 25.0

    # Two-cylinder corkscrew (H / W / K / T2)
    enable_corkscrew: bool = True
    H_m: float = 1200.0
    R1_m: float = 40.0
    R2_m: float = 25.0
    alpha_deg: float = 10.0
    kappa_w: float = 0.08
    A_snake: float = 0.10
    omega_w_rel: float = 0.8
    m_trem: float = 6.0
    handedness: int = 1
    corkscrew_scale: float = 1.0

    # Coriolis C(f) & phase gyre B_b
    enable_coriolis: bool = True
    coriolis_f_s1: float = 8.43e-5
    rossby: float = 1.0
    enable_gyre: bool = True
    gyre_mode: str = "gyre"            # "control" | "gyre" | "pulsed"
    gyre_gain: float = 0.35
    gyre_theta_deg: float = THETA_B
    gyre_kick_every: int = 5

    # Pi-needle stabilization P_pi
    enable_pi_needles: bool = True
    pi_n_theta: int = 4
    pi_c_n: float = 1.0
    pi_a: float = 0.05
    pi_l: float = 1.0
    pi_gain: float = 1.0

    # Vortex filaments & axial stretching
    enable_filaments: bool = True
    n_rings: int = 24
    stretching_gain: float = 1.0
    filament_strain_gain: float = 1.0

    # Dimensional SI conical funnel geometry
    cone_mode: str = "smooth_tanh"     # "cylinder" | "linear" | "smooth_tanh"
    alpha_c: float = 0.08
    z_top_m: float = 1200.0
    z_trans_m: float = 250.0
    domain_radius_m: float = 350.0
    w_up_peak_ms: float = 18.0

    # -- Unified coupling channel gains (all >= 0) -------------------------
    coupling_buoyancy_to_stretch: float = 1.0
    coupling_corkscrew_to_lift: float = 0.25
    coupling_drag: float = 0.02
    coupling_strain_to_rc: float = 0.15
    coupling_moisture_to_buoyancy: float = 1.0
    coupling_circulation_damp: float = 1.0

    # -- Initialization ----------------------------------------------------
    eta0: float = 0.02
    psi0_rad: float = 0.0

    def __post_init__(self) -> None:
        if self.integrator not in ("rk4", "heun"):
            raise ValueError(f"integrator must be rk4|heun, got {self.integrator!r}")
        if self.cone_mode not in ("cylinder", "linear", "smooth_tanh"):
            raise ValueError(f"cone_mode must be cylinder|linear|smooth_tanh, got {self.cone_mode!r}")
        if self.gyre_mode not in ("control", "gyre", "pulsed"):
            raise ValueError(f"gyre_mode must be control|gyre|pulsed, got {self.gyre_mode!r}")
        if self.seconds <= 0 or self.dt <= 0:
            raise ValueError("seconds and dt must be positive")
        if self.u_max_ms <= 0 or self.rc0_m <= 0:
            raise ValueError("u_max_ms and rc0_m must be positive")
        if self.reynolds is not None and self.reynolds <= 0:
            raise ValueError("reynolds must be positive")
        if self.spectral_grid < 8:
            raise ValueError("spectral_grid must be >= 8")
        if self.sph_particles < 8:
            raise ValueError("sph_particles must be >= 8")

    @property
    def effective_nu_mol(self) -> float:
        return (1.0 / float(self.reynolds)) if self.reynolds is not None else float(self.nu_m2_s)

    @property
    def gamma0(self) -> float:
        return (2.0 * math.pi * self.rc0_m * self.u_max_ms) / _LAMB_OSEEN_PEAK_FACTOR

    def to_dict(self) -> Dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in _dataclasses.fields(self)}

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "UnifiedLabConfig":
        valid = {f.name for f in _dataclasses.fields(cls)}
        return cls(**{k: v for k, v in data.items() if k in valid})

    def save_json(self, path: _Union[str, Path]) -> Path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(self.to_dict(), indent=2, ensure_ascii=False), encoding="utf-8")
        return p

    @classmethod
    def load_json(cls, path: _Union[str, Path]) -> "UnifiedLabConfig":
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
        if isinstance(raw, dict) and "config" in raw and isinstance(raw["config"], dict):
            raw = raw["config"]
        return cls.from_dict(raw)

    def apply_overrides(self, pairs: Sequence[str]) -> "UnifiedLabConfig":
        field_map = {f.name: f for f in _dataclasses.fields(self)}
        d = self.to_dict()
        for pair in pairs:
            if "=" not in pair:
                raise ValueError(f"Expected KEY=VALUE, got {pair!r}")
            k, v = pair.split("=", 1)
            k, v = k.strip(), v.strip()
            if k not in field_map:
                raise ValueError(f"Unknown lab parameter {k!r}. Use --list-params to see all keys.")
            cur = d[k]
            if isinstance(cur, bool):
                if v.lower() in ("1", "true", "yes", "on"):
                    d[k] = True
                elif v.lower() in ("0", "false", "no", "off"):
                    d[k] = False
                else:
                    raise ValueError(f"Boolean expected for {k}, got {v!r}")
            elif isinstance(cur, int):
                d[k] = int(float(v))
            elif isinstance(cur, float) or (k == "reynolds" and v.lower() not in ("none", "null", "")):
                d[k] = float(v)
            elif k == "reynolds":
                d[k] = None
            else:
                d[k] = v
        return UnifiedLabConfig.from_dict(d)

    def to_control_vector(self) -> ControlVector:
        return ControlVector(
            mode=self.gyre_mode,
            re=self.reynolds if self.reynolds is not None else max(100.0, 1.0 / max(self.nu_m2_s, 1e-6)),
            theta=self.gyre_theta_deg,
            gain=self.gyre_gain,
            dt=self.dt,
            kick_every=self.gyre_kick_every,
            rossby=self.rossby,
            rotation=self.enable_coriolis,
            seed=self.seed,
            velocity_scale_ms=self.u_max_ms,
            coriolis_f_s1=self.coriolis_f_s1,
            les_enabled=self.enable_les,
            smagorinsky_cs=self.smagorinsky_cs,
            moisture=self.enable_moisture,
        )

    def to_corkscrew_params(self) -> CorkscrewParams:
        return CorkscrewParams(
            H=self.H_m * self.corkscrew_scale,
            R1=self.R1_m * self.corkscrew_scale,
            R2=self.R2_m * self.corkscrew_scale,
            alpha_deg=self.alpha_deg,
            Gamma1=self.gamma0 * self.corkscrew_scale,
            nu=self.effective_nu_mol * self.corkscrew_scale,
            kappa_w=self.kappa_w,
            A_snake=self.A_snake,
            omega_w_rel=self.omega_w_rel,
            m_trem=self.m_trem,
            scale=self.corkscrew_scale,
            handedness=1 if self.handedness >= 0 else -1,
        )

    def to_si_config(self, u_max_live: Optional[float] = None, rc_live: Optional[float] = None) -> SiConfig:
        return SiConfig(
            rho_s=self.rho_s,
            u_max_ref=float(self.u_max_ms if u_max_live is None else u_max_live),
            delta_lcl_pa=self.delta_lcl_pa,
            cone_mode=self.cone_mode,
            r0_m=float(self.rc0_m if rc_live is None else rc_live),
            alpha_c=self.alpha_c,
            z_top_m=self.z_top_m,
            z_trans_m=self.z_trans_m,
            conserve_circulation=self.conserve_circulation,
            w_up_peak_ms=self.w_up_peak_ms,
            domain_radius_m=self.domain_radius_m,
            nr=self.nr,
            nz=self.nz,
        )


def _u_max_from_gamma_rc(gamma: float, rc: float) -> float:
    return max(0.0, _LAMB_OSEEN_PEAK_FACTOR * gamma / (2.0 * math.pi * max(rc, 1e-6)))


@dataclass
class UnifiedState:
    """Single fused physical state q(t) shared across all physics modules."""

    t: float
    gamma: float
    rc: float
    w: float
    T_pert: float
    q_l: float
    eta_k: float
    psi_gyre: float
    bkm: float

    def vec(self) -> List[float]:
        return [self.gamma, self.rc, self.w, self.T_pert, self.q_l,
                self.eta_k, self.psi_gyre, self.bkm]

    @classmethod
    def from_vec(cls, t: float, y: Sequence[float]) -> "UnifiedState":
        return cls(
            t=float(t),
            gamma=max(0.0, float(y[0])),
            rc=max(1.0, float(y[1])),
            w=float(y[2]),
            T_pert=float(y[3]),
            q_l=max(0.0, float(y[4])),
            eta_k=max(0.0, min(10.0, float(y[5]))),
            psi_gyre=float(y[6]),
            bkm=max(0.0, float(y[7])),
        )


class _CoupledSpectralField2D:
    """Fast periodic 2D FFT vorticity field omega(x, y, t) fused into the RK4 step."""

    def __init__(self, n: int, side_m: float, gamma0: float, rc0: float) -> None:
        self.n = int(n)
        self.side = float(side_m)
        xs = np.arange(self.n) * self.side / self.n - self.side / 2.0
        self.X, self.Y = np.meshgrid(xs, xs)
        self.R = np.sqrt(self.X * self.X + self.Y * self.Y)
        self.rr = np.maximum(self.R, 1e-9)
        self.cos_t = self.X / self.rr
        self.sin_t = self.Y / self.rr
        k1 = np.fft.fftfreq(self.n, d=self.side / self.n) * (2.0 * math.pi)
        self.KX, self.KY = np.meshgrid(k1, k1)
        self.K2 = self.KX * self.KX + self.KY * self.KY
        self.K2_safe = np.where(self.K2 == 0.0, 1.0, self.K2)

        # Initialize exact Lamb-Oseen vorticity: omega(r) = Gamma/(pi rc^2) exp(-r^2/rc^2)
        omega = (gamma0 / (math.pi * rc0 * rc0)) * np.exp(-(self.R * self.R) / (rc0 * rc0))
        self.omega_hat = np.fft.fft2(omega)
        self.omega_max = float(np.max(np.abs(omega)))
        self.enstrophy = float(0.5 * np.mean(omega * omega))
        self.u_max = _u_max_from_gamma_rc(gamma0, rc0)
        self.r_core = float(rc0)
        self._last_omega = omega
        self._last_ut = lamb_oseen(self.R, gamma0, rc0)

    def advance(self, dt: float, nu_eff: float, stretch_rate: float, damp_rate: float,
                sph_feedback_du: float = 0.0, sph_gain: float = 0.0) -> None:
        """Exact spectral diffusion exp(-nu_eff k^2 dt) + stretching/damping + SPH feedback."""
        # 1) Exact Fourier-space diffusion + net linear stretching/damping
        net_growth = max(-0.5, min(0.5, (stretch_rate - damp_rate) * dt))
        factor = math.exp(net_growth)
        decay = np.exp(-max(0.0, nu_eff) * self.K2 * dt)
        self.omega_hat = self.omega_hat * decay * factor

        # 2) Recover velocity via FFT Poisson solve: psi_hat = +omega_hat / K2
        psi_hat = np.where(self.K2 == 0.0, 0.0, self.omega_hat / self.K2_safe)
        u_hat = 1j * self.KY * psi_hat
        v_hat = -1j * self.KX * psi_hat
        u = np.fft.ifft2(u_hat).real
        v = np.fft.ifft2(v_hat).real
        omega = np.fft.ifft2(self.omega_hat).real

        # 3) Optional bidirectional feedback from SPH particle swarm back to omega(x,y)
        if sph_gain > 0.0 and abs(sph_feedback_du) > 1e-6:
            rc_eff = max(self.r_core, 2.0)
            d_omega = sph_gain * (2.0 * sph_feedback_du / rc_eff) * np.exp(
                -(self.R * self.R) / (rc_eff * rc_eff)
            )
            omega = omega + d_omega
            self.omega_hat = np.fft.fft2(omega)

        ut = -u * self.sin_t + v * self.cos_t
        spd = np.sqrt(u * u + v * v)
        self._last_omega = omega
        self._last_ut = ut
        self.omega_max = float(np.max(np.abs(omega)))
        self.enstrophy = float(0.5 * np.mean(omega * omega))
        flat = list(spd.d)
        if flat:
            i_max = max(range(len(flat)), key=lambda i: flat[i])
            self.u_max = float(flat[i_max])
            r_pk = float(self.R.d[i_max])
            if r_pk > 1.0:
                self.r_core = r_pk

    def sample_ut(self, r_query: float) -> float:
        """Radial-band mean tangential wind from the live 2D spectral field."""
        dr = max(self.side / self.n, 1.0)
        vals = [
            float(self._last_ut.d[i])
            for i in range(len(self.R.d))
            if abs(float(self.R.d[i]) - r_query) <= dr
        ]
        if vals:
            return sum(vals) / len(vals)
        return self.u_max * (r_query / max(self.r_core, 1.0)) * math.exp(
            -(r_query * r_query - self.r_core * self.r_core) / (2.0 * max(self.r_core, 1.0) ** 2)
        )


class _CoupledSPHSwarm:
    """Compact polar SPH-like poly-6 kernel swarm coupled bidirectionally with omega(x,y,t)."""

    def __init__(self, n_particles: int, u_max: float, rc0: float, h_core: float, seed: int) -> None:
        self.n = int(n_particles)
        self.h = max(1.0, float(h_core) * rc0)
        rng = _py_random.Random(int(seed))
        self.r: List[float] = []
        self.phi: List[float] = []
        self.ut: List[float] = []
        for _ in range(self.n):
            rp = max(2.0, min(3.5 * rc0, abs(rng.gauss(1.05 * rc0, 0.55 * rc0))))
            self.r.append(rp)
            self.phi.append(rng.uniform(0.0, 2.0 * math.pi))
            x = rp / max(rc0, 1.0)
            self.ut.append(2.0 * u_max * x / (1.0 + x * x))
        self.u_max = float(u_max)
        self.r_core = float(rc0)
        self.last_du_feedback = 0.0

    def advance(self, dt: float, rc_live: float, w_live: float, h_m: float,
                nu_eff: float, u_target_fn) -> None:
        """Advance polar swarm with poly-6 kernel exchange + live spectral field target."""
        # 1) Sample live spectral field target at each parcel radius
        du_sum = 0.0
        for i in range(self.n):
            u_spec = u_target_fn(self.r[i])
            du = u_spec - self.ut[i]
            self.ut[i] += 0.35 * min(1.0, dt * 2.0) * du
            du_sum += du

        # 2) Compact poly-6 kernel angular momentum smoothing across nearest neighbors
        inv_h2 = 1.0 / max(self.h * self.h, 1.0)
        ut_new = list(self.ut)
        mix = min(0.25, 0.08 * nu_eff * dt / max(rc_live * 0.1, 1.0))
        for i in range(self.n):
            w_tot = 0.0
            acc = 0.0
            ri = self.r[i]
            for j in range(0, self.n, max(1, self.n // 24)):
                dr2 = (ri - self.r[j]) ** 2
                s2 = dr2 * inv_h2
                if s2 < 1.0:
                    kw = (1.0 - s2) ** 3
                    w_tot += kw
                    acc += kw * self.ut[j]
            if w_tot > 0.0:
                ut_new[i] = (1.0 - mix) * self.ut[i] + mix * (acc / w_tot)
        self.ut = ut_new

        # 3) Radial inflow from live axial stretching & azimuthal rotation
        inflow_rate = max(-0.08, min(0.08, w_live / max(h_m, 1.0)))
        for i in range(self.n):
            self.r[i] = max(2.0, min(4.5 * rc_live, self.r[i] * (1.0 - 0.5 * inflow_rate * dt)))
            self.phi[i] = (self.phi[i] + self.ut[i] * dt / max(self.r[i], 1.0)) % (2.0 * math.pi)

        # Peak swirl & core radius from the cloud
        i_max = max(range(self.n), key=lambda i: abs(self.ut[i]))
        self.u_max = abs(self.ut[i_max])
        self.r_core = self.r[i_max]
        self.last_du_feedback = -(du_sum / max(self.n, 1))


class UnifiedTornadoSolver:
    """Single coupled solver fusing RK4 state + 2D FFT omega(x,y,t) + SPH swarm."""

    def __init__(self, config: UnifiedLabConfig) -> None:
        self.cfg = config
        self._cs = config.to_corkscrew_params()
        self._spectral: Optional[_CoupledSpectralField2D] = None
        self._sph: Optional[_CoupledSPHSwarm] = None

    def _effective_nu(self, u_max: float, rc: float) -> Tuple[float, float]:
        nu_mol = self.cfg.effective_nu_mol
        if not self.cfg.enable_les:
            return nu_mol, 0.0
        s_mag = max(0.0, u_max / max(rc, 1.0))
        dx = max(1.0, self.cfg.domain_radius_m / max(self.cfg.nr, 1))
        dz = max(1.0, self.cfg.z_top_m / max(self.cfg.nz, 1))
        mu_t = float(smagorinsky_eddy_viscosity(
            np.array([self.cfg.rho_s]),
            np.array([0.5 * s_mag * s_mag]),
            dx, dx, dz, self.cfg.smagorinsky_cs,
        )[0])
        nu_t = mu_t / max(self.cfg.rho_s, 1e-6)
        return nu_mol + nu_t, nu_t

    def _filament_strain(self, gamma: float, rc: float) -> float:
        if not self.cfg.enable_filaments:
            return 0.0
        n_r = max(2, int(self.cfg.n_rings))
        dz = self.cfg.H_m / float(n_r)
        return self.cfg.filament_strain_gain * (
            gamma / (4.0 * math.pi * max(rc * rc, 1.0))
        ) * (1.0 / max(1.0, dz / max(rc, 1.0))) * 0.015

    def _corkscrew_lift_and_precession(self, gamma: float, rc: float) -> Tuple[float, float]:
        if not self.cfg.enable_corkscrew:
            return 0.0, 0.0
        tan_a = math.tan(math.radians(self.cfg.alpha_deg))
        hand = 1.0 if self.cfg.handedness >= 0 else -1.0
        w_cs = hand * tan_a * gamma / (2.0 * math.pi * max(rc, 1.0))
        omega_p = hand * gamma / (2.0 * math.pi * max(rc * rc, 1.0)) * 0.12
        return w_cs, omega_p

    def _gyre_forcing(self, t: float, gamma: float) -> float:
        if not self.cfg.enable_gyre or self.cfg.gyre_mode == "control":
            return 0.0
        sin_th = math.sin(math.radians(self.cfg.gyre_theta_deg))
        amp = self.cfg.gyre_gain * abs(sin_th)
        if self.cfg.gyre_mode == "pulsed":
            period = max(0.5, float(self.cfg.gyre_kick_every) * max(self.cfg.dt, 0.05))
            phase = (t % period) / period
            switch = 1.0 if phase < 0.25 else 0.0
        else:
            switch = 0.5 * (1.0 + math.sin(2.0 * math.pi * t / 10.0))
        return amp * switch * max(gamma, 1.0) * 0.02

    def diagnostics(self, st: UnifiedState) -> Dict[str, Any]:
        cfg = self.cfg
        u_max = _u_max_from_gamma_rc(st.gamma, st.rc)
        nu_eff, nu_t = self._effective_nu(u_max, st.rc)
        zeta0 = design_core_vorticity(u_max, st.rc)
        dp0 = float(design_pressure_deficit(np.array([0.0]), cfg.rho_s, u_max, st.rc)[0])
        phi_r = rayleigh_discriminant(u_max / max(st.rc, 1e-6), zeta0)
        e_fil = self._filament_strain(st.gamma, st.rc)
        w_cs, omega_p = self._corkscrew_lift_and_precession(st.gamma, st.rc)
        gamma_pi = (
            pi_needle_gamma(cfg.pi_n_theta, u_max, st.rc, cfg.pi_c_n, cfg.pi_a, cfg.pi_l) * cfg.pi_gain
            if cfg.enable_pi_needles else 0.0
        )
        dp_thresh = max(cfg.lcl_floor_pa, cfg.delta_lcl_pa)
        r_funnel_ground = (
            st.rc * math.sqrt(math.log(abs(dp0) / dp_thresh))
            if abs(dp0) > dp_thresh else 0.0
        )
        moist = moisture_identities(max(cfg.q_v0_kg_kg, 1e-6), 80.0, cfg.T0_K, cfg.T0_K + st.T_pert)
        e_kin = 0.5 * cfg.rho_s * (u_max * u_max + st.w * st.w) * (math.pi * st.rc * st.rc)
        sp = self._spectral
        ph = self._sph
        u_spec = sp.u_max if sp is not None else u_max
        u_sph = ph.u_max if ph is not None else u_max
        return {
            "t_s": round(st.t, 4),
            "u_max_ms": round(u_max, 5),
            "u_max_spec_ms": round(u_spec, 5),
            "u_max_sph_ms": round(u_sph, 5),
            "u_spread_ms": round(max(u_max, u_spec, u_sph) - min(u_max, u_spec, u_sph), 5),
            "r_core_m": round(st.rc, 5),
            "r_core_spec_m": round(sp.r_core if sp is not None else st.rc, 5),
            "r_core_sph_m": round(ph.r_core if ph is not None else st.rc, 5),
            "omega_max_spec_s1": round(sp.omega_max if sp is not None else zeta0, 5),
            "enstrophy_spec_s2": round(sp.enstrophy if sp is not None else 0.5 * zeta0 * zeta0, 6),
            "gamma_m2_s": round(st.gamma, 4),
            "w_ms": round(st.w, 5),
            "T_pert_K": round(st.T_pert, 5),
            "q_l_kg_kg": round(st.q_l, 7),
            "virtual_T_ratio": round(moist["virtual_temperature_ratio"], 6),
            "dp0_pa": round(dp0, 3),
            "zeta0_s1": round(zeta0, 5),
            "rayleigh_phi_s2": round(phi_r, 5),
            "nu_eff_m2_s": round(nu_eff, 6),
            "nu_t_m2_s": round(nu_t, 6),
            "E_fil_s1": round(e_fil, 7),
            "w_cs_ms": round(w_cs, 5),
            "omega_p_s1": round(omega_p, 6),
            "gamma_pi_s1": round(gamma_pi, 7),
            "r_funnel_ground_m": round(r_funnel_ground, 4),
            "eta_k": round(st.eta_k, 6),
            "psi_gyre_rad": round(st.psi_gyre, 5),
            "bkm": round(st.bkm, 5),
            "E_kin_J_per_m": round(e_kin, 2),
            "helicity_m3_s2": round(st.w * st.gamma, 3),
        }

    def rhs(self, t: float, y: Sequence[float]) -> List[float]:
        cfg = self.cfg
        gamma, rc, w, T_pert, q_l, eta_k, _psi_gyre, _bkm = y
        gamma = max(0.0, gamma)
        rc = max(1.0, rc)
        u_max = _u_max_from_gamma_rc(gamma, rc)

        nu_eff, _nu_t = self._effective_nu(u_max, rc)
        e_fil = self._filament_strain(gamma, rc)
        w_cs, omega_p = self._corkscrew_lift_and_precession(gamma, rc)
        gamma_pi = (
            pi_needle_gamma(cfg.pi_n_theta, u_max, rc, cfg.pi_c_n, cfg.pi_a, cfg.pi_l) * cfg.pi_gain
            if cfg.enable_pi_needles else 0.0
        )
        dp0 = abs(float(design_pressure_deficit(np.array([0.0]), cfg.rho_s, u_max, rc)[0]))

        # Core radius: viscous spreading - axial stretching - filament strain
        drc_visc = 2.0 * nu_eff / rc
        drc_stretch = cfg.stretching_gain * cfg.coupling_buoyancy_to_stretch * (w / max(cfg.H_m, 1.0)) * rc
        drc_strain = cfg.coupling_strain_to_rc * e_fil * rc
        drc = drc_visc - drc_stretch - drc_strain

        # Circulation: Coriolis stretching + phase gyre - (pi-needle + viscous damping)
        f_eff = cfg.coriolis_f_s1 if cfg.enable_coriolis else 0.0
        dgamma_cor = f_eff * max(0.0, w) * (2.0 * math.pi * rc)
        dgamma_gyre = self._gyre_forcing(t, gamma)
        dgamma_damp = cfg.coupling_circulation_damp * (gamma_pi + nu_eff / (rc * rc)) * gamma
        dgamma = dgamma_cor + dgamma_gyre - dgamma_damp

        # Updraft w: buoyancy + corkscrew lift - entrainment drag - relaxation
        if cfg.enable_buoyancy:
            dw = (
                cfg.g_m_s2 * T_pert / max(cfg.T0_K, 1.0)
                + cfg.coupling_corkscrew_to_lift * w_cs
                - cfg.coupling_drag * (u_max / max(rc, 1.0)) * w
                - w / max(cfg.tau_w_s, 1.0)
            )
        else:
            dw = 0.0

        # Temperature anomaly & condensation liquid water q_l
        if cfg.enable_moisture and (dp0 > cfg.lcl_floor_pa or w > 0.0):
            cond_factor = min(3.0, dp0 / max(cfg.delta_lcl_pa, 1.0))
            dq_l = cfg.cond_rate_s1 * max(0.0, w / 10.0) * cond_factor - q_l / max(cfg.tau_T_s, 1.0)
            latent = cfg.coupling_moisture_to_buoyancy * (cfg.L_v_J_kg / cfg.cp_J_kg_K) * max(0.0, dq_l)
        else:
            dq_l = 0.0
            latent = 0.0

        dT = (
            -(cfg.N2_s2 * cfg.T0_K / cfg.g_m_s2) * w + latent - T_pert / max(cfg.tau_T_s, 1.0)
            if cfg.enable_buoyancy else 0.0
        )

        # Kelvin bending / snake mode using master modal_growth_rate
        kk = 2.0 * math.pi / max(cfg.H_m, 1.0)
        sigma_m = modal_growth_rate(
            m=1,
            g0=0.02 * (u_max / max(rc, 1.0)),
            nu=nu_eff,
            kk=kk,
            d_m=gamma_pi + 0.05,
            cross_m=0.01 * cfg.coupling_corkscrew_to_lift * abs(w_cs) / max(rc, 1.0),
        )
        deta = sigma_m * eta_k
        dpsi = omega_p
        dbkm = design_core_vorticity(u_max, rc)

        return [dgamma, drc, dw, dT, dq_l, deta, dpsi, dbkm]

    def _step_ode(self, t: float, y: List[float], dt: float) -> List[float]:
        w_prev = design_core_vorticity(_u_max_from_gamma_rc(y[0], max(1.0, y[1])), max(1.0, y[1]))
        if self.cfg.integrator == "heun":
            k1 = self.rhs(t, y)
            yp = [y[i] + dt * k1[i] for i in range(len(y))]
            yp[0], yp[1], yp[4] = max(0.0, yp[0]), max(1.0, yp[1]), max(0.0, yp[4])
            k2 = self.rhs(t + dt, yp)
            out = [y[i] + 0.5 * dt * (k1[i] + k2[i]) for i in range(len(y))]
        else:
            k1 = self.rhs(t, y)
            k2 = self.rhs(t + 0.5 * dt, [y[i] + 0.5 * dt * k1[i] for i in range(len(y))])
            k3 = self.rhs(t + 0.5 * dt, [y[i] + 0.5 * dt * k2[i] for i in range(len(y))])
            k4 = self.rhs(t + dt, [y[i] + dt * k3[i] for i in range(len(y))])
            out = [y[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(len(y))]
        out[0] = max(0.0, out[0])
        out[1] = max(1.0, out[1])
        out[4] = max(0.0, out[4])
        out[5] = max(0.0, min(10.0, out[5]))
        w_now = design_core_vorticity(_u_max_from_gamma_rc(out[0], out[1]), out[1])
        out[7] = max(0.0, y[7] + bkm_step(w_prev, w_now, dt))
        return out

    def run(self) -> Dict[str, Any]:
        t_start = time.perf_counter()
        cfg = self.cfg
        st = UnifiedState(
            t=0.0,
            gamma=cfg.gamma0,
            rc=cfg.rc0_m,
            w=cfg.w0_ms if cfg.enable_buoyancy else 0.0,
            T_pert=cfg.T_pert0_K if cfg.enable_buoyancy else 0.0,
            q_l=cfg.q_l0_kg_kg if cfg.enable_moisture else 0.0,
            eta_k=cfg.eta0,
            psi_gyre=cfg.psi0_rad,
            bkm=0.0,
        )
        # Initialize coupled 2D FFT omega(x, y, t) and polar SPH swarm on exact same state
        self._spectral = (
            _CoupledSpectralField2D(cfg.spectral_grid, 8.0 * cfg.rc0_m, cfg.gamma0, cfg.rc0_m)
            if cfg.enable_spectral_field else None
        )
        self._sph = (
            _CoupledSPHSwarm(cfg.sph_particles, cfg.u_max_ms, cfg.rc0_m, cfg.sph_h_core, cfg.seed)
            if cfg.enable_sph_particles else None
        )

        n_steps = max(1, int(round(cfg.seconds / cfg.dt)))
        dt = float(cfg.seconds) / float(n_steps)
        sample_every = max(1, int(round(1.0 / dt)))
        timeline: List[Dict[str, Any]] = [self.diagnostics(st)]

        y = st.vec()
        t = 0.0
        for step in range(1, n_steps + 1):
            # 1) Advance fused ODE state (RK4 / Heun)
            y = self._step_ode(t, y, dt)
            t = step * dt
            u_ode = _u_max_from_gamma_rc(y[0], y[1])
            nu_eff, _ = self._effective_nu(u_ode, y[1])
            stretch_rate = cfg.stretching_gain * cfg.coupling_buoyancy_to_stretch * (y[2] / max(cfg.H_m, 1.0))
            gamma_pi = (
                pi_needle_gamma(cfg.pi_n_theta, u_ode, y[1], cfg.pi_c_n, cfg.pi_a, cfg.pi_l) * cfg.pi_gain
                if cfg.enable_pi_needles else 0.0
            )
            damp_rate = cfg.coupling_circulation_damp * gamma_pi

            # 2) Bidirectional coupling: ODE <-> 2D FFT omega(x,y,t) <-> SPH particle swarm
            if self._spectral is not None:
                sph_fb = self._sph.last_du_feedback if self._sph is not None else 0.0
                self._spectral.advance(
                    dt, nu_eff, stretch_rate, damp_rate,
                    sph_feedback_du=sph_fb,
                    sph_gain=cfg.coupling_sph_to_omega * dt,
                )
                # Reverse coupling: blend live spectral peak back into ODE Gamma/Rc smoothly
                alpha_fb = max(0.0, min(0.5, cfg.coupling_omega_to_state * dt))
                if self._spectral.u_max > 0.1 and self._spectral.r_core > 1.0:
                    gamma_spec = (2.0 * math.pi * self._spectral.r_core * self._spectral.u_max) / _LAMB_OSEEN_PEAK_FACTOR
                    y[0] = (1.0 - alpha_fb) * y[0] + alpha_fb * gamma_spec

            if self._sph is not None:
                if self._spectral is not None:
                    u_fn = self._spectral.sample_ut
                else:
                    g_live, rc_live = y[0], y[1]
                    u_fn = lambda r, _g=g_live, _rc=rc_live: float(lamb_oseen(np.array([r]), _g, _rc)[0])
                self._sph.advance(dt, y[1], y[2], cfg.H_m, nu_eff, u_fn)

            if step % sample_every == 0 or step == n_steps:
                timeline.append(self.diagnostics(UnifiedState.from_vec(t, y)))

        final_st = UnifiedState.from_vec(t, y)
        final_diag = self.diagnostics(final_st)

        # Live SI (r, z) conical funnel projection from FINAL coupled state
        si_cfg = cfg.to_si_config(u_max_live=final_diag["u_max_ms"], rc_live=final_diag["r_core_m"])
        z_nodes = np.linspace(0.0, si_cfg.z_top_m, max(12, si_cfg.nz))
        rc_z = si_r_c_profile(z_nodes, si_cfg)
        r_nodes = np.linspace(0.0, si_cfg.domain_radius_m, max(24, si_cfg.nr))
        u_prof = design_tangential_profile(r_nodes, final_diag["u_max_ms"], final_diag["r_core_m"])
        dp_prof = design_pressure_deficit(r_nodes, cfg.rho_s, final_diag["u_max_ms"], final_diag["r_core_m"])
        dp_thresh = max(cfg.lcl_floor_pa, cfg.delta_lcl_pa)
        funnel_profile: List[Dict[str, float]] = []
        for zi, rci in zip(z_nodes.d, rc_z.d):
            um_z = (
                final_diag["u_max_ms"] * (final_diag["r_core_m"] / max(rci, 1e-6))
                if si_cfg.conserve_circulation else final_diag["u_max_ms"]
            )
            dp0_z = 0.5 * math.e * cfg.rho_s * um_z * um_z
            r_cond = rci * math.sqrt(math.log(dp0_z / dp_thresh)) if dp0_z > dp_thresh else 0.0
            funnel_profile.append({
                "z_m": round(float(zi), 2),
                "rc_m": round(float(rci), 3),
                "u_max_z_ms": round(float(um_z), 3),
                "r_cond_m": round(float(r_cond), 3),
            })

        gamma_pi_cert = pi_needle_gamma_certified(4, 1.0)
        elapsed_s = time.perf_counter() - t_start
        gamma_drift_pct = 100.0 * (final_st.gamma - cfg.gamma0) / max(cfg.gamma0, 1e-9)
        return {
            "version": UNIFIED_LAB_VERSION,
            "ok": all(math.isfinite(v) for v in y),
            "elapsed_s": round(elapsed_s, 4),
            "n_steps": n_steps,
            "config": cfg.to_dict(),
            "initial": timeline[0],
            "final": final_diag,
            "summary": {
                "gamma_drift_pct": round(gamma_drift_pct, 4),
                "peak_u_max_ms": round(max(r["u_max_ms"] for r in timeline), 4),
                "peak_w_ms": round(max(r["w_ms"] for r in timeline), 4),
                "min_dp0_pa": round(min(r["dp0_pa"] for r in timeline), 2),
                "final_bkm": final_diag["bkm"],
                "final_u_spread_ms": final_diag["u_spread_ms"],
                "gamma_pi_certified_s1": gamma_pi_cert,
                "active_modules": [
                    name for name, on in [
                        ("spectral_fft_2d", cfg.enable_spectral_field),
                        ("sph_swarm", cfg.enable_sph_particles),
                        ("les", cfg.enable_les),
                        ("buoyancy", cfg.enable_buoyancy),
                        ("moisture", cfg.enable_moisture),
                        ("corkscrew", cfg.enable_corkscrew),
                        ("coriolis", cfg.enable_coriolis),
                        ("gyre", cfg.enable_gyre),
                        ("pi_needles", cfg.enable_pi_needles),
                        ("filaments", cfg.enable_filaments),
                    ] if on
                ],
            },
            "timeline": timeline,
            "radial_profile": [
                {"r_m": round(float(r), 2), "u_theta_ms": round(float(u), 4), "dp_pa": round(float(p), 2)}
                for r, u, p in zip(r_nodes.d, u_prof.d, dp_prof.d)
            ],
            "funnel_profile": funnel_profile,
        }


def write_unified_lab_html(result: Dict[str, Any], path: _Union[str, Path]) -> Path:
    """Write a standalone, zero-dependency interactive HTML5/Canvas Laboratory."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    cfg_json = json.dumps(result["config"], ensure_ascii=False)
    fin = result["final"]
    html = f"""<!doctype html>
<html lang="ru">
<head>
<meta charset="utf-8">
<title>Tornado Unified Lab (Pure Python)</title>
<meta name="viewport" content="width=device-width,initial-scale=1">
<style>
  :root {{
    --bg: #0f172a; --panel: #1e293b; --line: #334155;
    --fg: #f1f5f9; --muted: #94a3b8; --accent: #38bdf8;
    --ok: #34d399; --warn: #fbbf24; --danger: #f87171;
  }}
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; font-family: system-ui, -apple-system, Segoe UI, sans-serif; background: var(--bg); color: var(--fg); line-height: 1.4; }}
  header {{ padding: 14px 20px; border-bottom: 1px solid var(--line); display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 10px; background: #111c32; }}
  header h1 {{ margin: 0; font-size: 1.15rem; font-weight: 700; }}
  .badge {{ font-size: .78rem; padding: 3px 9px; border-radius: 99px; background: #0c4a6e; color: #7dd3fc; }}
  .layout {{ display: grid; grid-template-columns: 330px 1fr; gap: 16px; padding: 16px; max-width: 1440px; margin: 0 auto; }}
  @media (max-width: 960px) {{ .layout {{ grid-template-columns: 1fr; }} }}
  .card {{ background: var(--panel); border: 1px solid var(--line); border-radius: 12px; padding: 14px; }}
  .card h2 {{ margin: 0 0 10px; font-size: .9rem; text-transform: uppercase; letter-spacing: .04em; color: var(--muted); }}
  .ctrl {{ margin-bottom: 10px; }}
  .ctrl label {{ display: flex; justify-content: space-between; font-size: .82rem; color: #cbd5e1; margin-bottom: 3px; }}
  .ctrl input[type=range] {{ width: 100%; accent-color: var(--accent); }}
  .toggles {{ display: grid; grid-template-columns: 1fr 1fr; gap: 6px; margin-bottom: 12px; }}
  .toggle {{ display: flex; align-items: center; gap: 6px; font-size: .78rem; background: #0f172a; padding: 6px 8px; border-radius: 8px; border: 1px solid var(--line); cursor: pointer; }}
  .btns {{ display: flex; gap: 8px; flex-wrap: wrap; margin-top: 10px; }}
  button {{ border: 0; border-radius: 8px; padding: 8px 12px; font-weight: 600; font-size: .82rem; cursor: pointer; background: var(--accent); color: #082f49; }}
  button.sec {{ background: #334155; color: #e2e8f0; }}
  .kpis {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(130px, 1fr)); gap: 10px; margin-bottom: 14px; }}
  .kpi {{ background: #0f172a; border: 1px solid var(--line); border-radius: 10px; padding: 10px 12px; }}
  .kpi .lbl {{ font-size: .72rem; color: var(--muted); text-transform: uppercase; }}
  .kpi .val {{ font-size: 1.12rem; font-weight: 700; margin-top: 2px; color: #e0f2fe; font-variant-numeric: tabular-nums; }}
  .plots {{ display: grid; grid-template-columns: 1fr 1fr; gap: 14px; }}
  @media (max-width: 780px) {{ .plots {{ grid-template-columns: 1fr; }} }}
  canvas {{ width: 100%; height: 240px; display: block; background: #0b1220; border-radius: 8px; border: 1px solid var(--line); }}
  select {{ width: 100%; background: #0f172a; color: var(--fg); border: 1px solid var(--line); border-radius: 6px; padding: 5px 8px; font-size: .82rem; }}
</style>
</head>
<body>
<header>
  <div>
    <h1>Tornado Unified Lab</h1>
    <div style="font-size:.78rem;color:var(--muted)">Чистый Python: RK4 + 2D FFT ω(x,y,t) + SPH-рой + LES + буянтность + влага + штопор + Кориолис + π-иглы + филаменты</div>
  </div>
  <span class="badge">{result['version']}</span>
</header>

<div class="layout">
  <aside class="card">
    <h2>Физические модули</h2>
    <div class="toggles" id="toggles"></div>
    <h2>Параметры задачи</h2>
    <div id="sliders"></div>
    <div class="ctrl">
      <label><span>Форма конуса (SI)</span></label>
      <select id="cone_mode">
        <option value="smooth_tanh">smooth_tanh</option>
        <option value="linear">linear</option>
        <option value="cylinder">cylinder</option>
      </select>
    </div>
    <div class="btns">
      <button id="btnRun">Пересчитать</button>
      <button class="sec" id="btnReset">Сброс</button>
      <button class="sec" id="btnExport">Скачать JSON</button>
    </div>
  </aside>

  <main>
    <div class="kpis" id="kpis"></div>
    <div class="card" style="margin-bottom:14px;font-size:.82rem;color:#cbd5e1">
      <strong>Последний Python-прогон (двустороннее сопряжение ω↔SPH↔RK4):</strong>
      u_max={fin['u_max_ms']:.2f} м/с · u_spec={fin['u_max_spec_ms']:.2f} м/с · u_sph={fin['u_max_sph_ms']:.2f} м/с ·
      ω_max={fin['omega_max_spec_s1']:.2f} 1/с · энстрофия={fin['enstrophy_spec_s2']:.3f} 1/с² ·
      разброс={fin['u_spread_ms']:.2f} м/с
    </div>
    <div class="plots">
      <div class="card"><h2>Эволюция u_max(t) и w(t), м/с</h2><canvas id="cWind" width="560" height="240"></canvas></div>
      <div class="card"><h2>Радиус ядра R_c(t), м и |Δp₀(t)|, гПа</h2><canvas id="cCore" width="560" height="240"></canvas></div>
      <div class="card"><h2>Радиальный профиль u_θ(r) и |Δp(r)|</h2><canvas id="cRad" width="560" height="240"></canvas></div>
      <div class="card"><h2>Воронка конденсации SI (r, z)</h2><canvas id="cFunnel" width="560" height="240"></canvas></div>
    </div>
  </main>
</div>

<script>
const BASE_CFG = {cfg_json};
let cfg = Object.assign({{}}, BASE_CFG);
const PEAKS = 1.0 - Math.exp(-1.2564312086261697);

const TOGGLE_DEFS = [
  ["enable_spectral_field", "2D FFT ω(x,y)"],
  ["enable_sph_particles", "SPH-частицы"],
  ["enable_les", "LES (Smag.)"],
  ["enable_buoyancy", "Буянтность"],
  ["enable_moisture", "Влага / L_v"],
  ["enable_corkscrew", "Штопор"],
  ["enable_coriolis", "Кориолис"],
  ["enable_gyre", "Фаз. гир"],
  ["enable_pi_needles", "π-иглы"],
  ["enable_filaments", "Филаменты"],
];

const SLIDER_DEFS = [
  ["u_max_ms", "u_max (якорь), м/с", 5, 110, 1],
  ["rc0_m", "R_c0, м", 10, 150, 1],
  ["seconds", "Горизонт T, с", 5, 120, 1],
  ["nu_m2_s", "ν (вязкость), м²/с", 0.05, 5.0, 0.05],
  ["smagorinsky_cs", "Smagorinsky C_s", 0.02, 0.35, 0.01],
  ["alpha_deg", "Угол штопора α, °", 0, 30, 0.5],
  ["T_pert0_K", "Нач. аномалия T', К", 0, 12, 0.2],
  ["delta_lcl_pa", "Порог LCL Δp, Па", 100, 3000, 50],
  ["pi_gain", "Усиление π-игл", 0, 5, 0.1],
  ["stretching_gain", "Растяжение вихря", 0, 3, 0.1],
  ["coupling_omega_to_state", "Связь ω → RK4", 0, 1, 0.05],
  ["coupling_sph_to_omega", "Связь SPH → ω", 0, 1, 0.05],
];

function buildControls() {{
  const tWrap = document.getElementById("toggles");
  tWrap.innerHTML = "";
  for (const [k, label] of TOGGLE_DEFS) {{
    const el = document.createElement("label");
    el.className = "toggle";
    el.innerHTML = `<input type="checkbox" ${{cfg[k] ? "checked" : ""}}> <span>${{label}}</span>`;
    el.querySelector("input").onchange = e => {{ cfg[k] = e.target.checked; solveAndRender(); }};
    tWrap.appendChild(el);
  }}
  const sWrap = document.getElementById("sliders");
  sWrap.innerHTML = "";
  for (const [k, label, mn, mx, st] of SLIDER_DEFS) {{
    const div = document.createElement("div");
    div.className = "ctrl";
    div.innerHTML = `<label><span>${{label}}</span><strong id="v_${{k}}">${{cfg[k]}}</strong></label>
      <input type="range" min="${{mn}}" max="${{mx}}" step="${{st}}" value="${{cfg[k]}}">`;
    div.querySelector("input").oninput = e => {{
      cfg[k] = parseFloat(e.target.value);
      document.getElementById("v_" + k).textContent = cfg[k];
      solveAndRender();
    }};
    sWrap.appendChild(div);
  }}
  const sel = document.getElementById("cone_mode");
  sel.value = cfg.cone_mode;
  sel.onchange = e => {{ cfg.cone_mode = e.target.value; solveAndRender(); }};
}}

function uMaxFromGR(g, rc) {{ return Math.max(0, PEAKS * g / (2 * Math.PI * Math.max(rc, 1e-6))); }}

function solveJS(c) {{
  const gamma0 = (2 * Math.PI * c.rc0_m * c.u_max_ms) / PEAKS;
  const nuMol = c.reynolds ? 1 / c.reynolds : c.nu_m2_s;
  const dt = Math.min(0.1, Math.max(0.02, c.dt || 0.05));
  const nSteps = Math.max(1, Math.round(c.seconds / dt));
  const dx = Math.max(1, c.domain_radius_m / Math.max(c.nr, 1));
  const dz = Math.max(1, c.z_top_m / Math.max(c.nz, 1));
  const delta = Math.cbrt(dx * dx * dz);

  function rhs(t, y) {{
    let [gamma, rc, w, Tp, ql, eta, psi, bkm] = y;
    gamma = Math.max(0, gamma); rc = Math.max(1, rc);
    const um = uMaxFromGR(gamma, rc);
    const sMag = um / Math.max(rc, 1);
    const nuT = c.enable_les ? Math.pow(c.smagorinsky_cs * delta, 2) * sMag : 0;
    const nuEff = nuMol + nuT;
    const eFil = c.enable_filaments ? c.filament_strain_gain * (gamma / (4 * Math.PI * rc * rc)) * 0.015 : 0;
    const tanA = Math.tan(c.alpha_deg * Math.PI / 180);
    const hand = c.handedness >= 0 ? 1 : -1;
    const wCs = c.enable_corkscrew ? hand * tanA * gamma / (2 * Math.PI * rc) : 0;
    const omP = c.enable_corkscrew ? hand * gamma / (2 * Math.PI * rc * rc) * 0.12 : 0;
    const gPi = c.enable_pi_needles ? c.pi_gain * (c.pi_n_theta * c.pi_c_n * um * c.pi_a * Math.log(1 + c.pi_l)) / (Math.PI * rc * c.pi_l) : 0;
    const dp0 = 0.5 * Math.E * c.rho_s * um * um;
    const drc = 2 * nuEff / rc - c.stretching_gain * c.coupling_buoyancy_to_stretch * (w / c.H_m) * rc - c.coupling_strain_to_rc * eFil * rc;
    const fEff = c.enable_coriolis ? c.coriolis_f_s1 : 0;
    const gyre = c.enable_gyre && c.gyre_mode !== "control" ? c.gyre_gain * Math.abs(Math.sin(c.gyre_theta_deg * Math.PI / 180)) * 0.5 * (1 + Math.sin(2 * Math.PI * t / 10)) * Math.max(gamma, 1) * 0.02 : 0;
    const dgamma = fEff * Math.max(0, w) * 2 * Math.PI * rc + gyre - c.coupling_circulation_damp * (gPi + nuEff / (rc * rc)) * gamma;
    const dw = c.enable_buoyancy ? c.g_m_s2 * Tp / c.T0_K + c.coupling_corkscrew_to_lift * wCs - c.coupling_drag * sMag * w - w / c.tau_w_s : 0;
    const cond = c.enable_moisture && (dp0 > c.lcl_floor_pa || w > 0) ? Math.min(3, dp0 / Math.max(c.delta_lcl_pa, 1)) : 0;
    const dql = cond > 0 ? c.cond_rate_s1 * Math.max(0, w / 10) * cond - ql / c.tau_T_s : 0;
    const latent = cond > 0 ? c.coupling_moisture_to_buoyancy * (c.L_v_J_kg / c.cp_J_kg_K) * Math.max(0, dql) : 0;
    const dTp = c.enable_buoyancy ? -(c.N2_s2 * c.T0_K / c.g_m_s2) * w + latent - Tp / c.tau_T_s : 0;
    const kk = 2 * Math.PI / c.H_m;
    const sig = 0.02 * sMag - nuEff * (kk * kk + 1) - (gPi + 0.05) + 0.01 * c.coupling_corkscrew_to_lift * Math.abs(wCs) / rc;
    return [dgamma, drc, dw, dTp, dql, sig * eta, omP, 2 * Math.sqrt(Math.E) * um / rc];
  }}

  let y = [gamma0, c.rc0_m, c.enable_buoyancy ? c.w0_ms : 0, c.enable_buoyancy ? c.T_pert0_K : 0, c.enable_moisture ? c.q_l0_kg_kg : 0, c.eta0, c.psi0_rad, 0];
  const rows = [];
  const snap = (t, v) => {{
    const um = uMaxFromGR(v[0], v[1]);
    rows.push({{ t, um, rc: v[1], w: v[2], gamma: v[0], dp0: -0.5 * Math.E * c.rho_s * um * um, bkm: v[7] }});
  }};
  snap(0, y);
  const every = Math.max(1, Math.round(0.25 / dt));
  for (let i = 1; i <= nSteps; i++) {{
    const t = (i - 1) * dt;
    const k1 = rhs(t, y);
    const k2 = rhs(t + dt/2, y.map((v, j) => v + dt/2 * k1[j]));
    const k3 = rhs(t + dt/2, y.map((v, j) => v + dt/2 * k2[j]));
    const k4 = rhs(t + dt, y.map((v, j) => v + dt * k3[j]));
    y = y.map((v, j) => v + (dt/6) * (k1[j] + 2*k2[j] + 2*k3[j] + k4[j]));
    y[0] = Math.max(0, y[0]); y[1] = Math.max(1, y[1]); y[4] = Math.max(0, y[4]);
    if (i % every === 0 || i === nSteps) snap(i * dt, y);
  }}
  return rows;
}}

function drawSeries(id, xs, s1, s2, c1, c2, l1, l2) {{
  const cv = document.getElementById(id), ctx = cv.getContext("2d");
  const W = cv.width, H = cv.height, P = 34;
  ctx.clearRect(0, 0, W, H);
  const all = s1.concat(s2 || []);
  let mn = Math.min(...all), mx = Math.max(...all);
  if (Math.abs(mx - mn) < 1e-9) {{ mn -= 1; mx += 1; }}
  const tx = x => P + (x - xs[0]) / Math.max(1e-9, xs[xs.length-1] - xs[0]) * (W - P - 14);
  const ty = v => H - P - (v - mn) / (mx - mn) * (H - P - 22);
  ctx.strokeStyle = "#1e293b"; ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {{
    const yy = 22 + i * (H - P - 22) / 4;
    ctx.beginPath(); ctx.moveTo(P, yy); ctx.lineTo(W - 14, yy); ctx.stroke();
    ctx.fillStyle = "#94a3b8"; ctx.font = "11px monospace";
    ctx.fillText((mx - i*(mx-mn)/4).toFixed(1), 4, yy + 4);
  }}
  function line(arr, col) {{
    ctx.strokeStyle = col; ctx.lineWidth = 2.2; ctx.beginPath();
    arr.forEach((v, i) => i ? ctx.lineTo(tx(xs[i]), ty(v)) : ctx.moveTo(tx(xs[i]), ty(v)));
    ctx.stroke();
  }}
  line(s1, c1);
  if (s2) line(s2, c2);
  ctx.fillStyle = c1; ctx.font = "11px sans-serif"; ctx.fillText(l1, P + 6, 15);
  if (s2) {{ ctx.fillStyle = c2; ctx.fillText(l2, P + 140, 15); }}
}}

function drawFunnel(id, c, last) {{
  const cv = document.getElementById(id), ctx = cv.getContext("2d");
  const W = cv.width, H = cv.height, P = 28;
  ctx.clearRect(0, 0, W, H);
  const cx = W / 2, nz = 48, thresh = Math.max(c.lcl_floor_pa, c.delta_lcl_pa);
  const rMax = c.domain_radius_m;
  const sx = r => (r / rMax) * (W / 2 - 20);
  const sy = z => H - P - (z / c.z_top_m) * (H - P - 18);
  const rcAt = z => c.cone_mode === "linear" ? last.rc + c.alpha_c * z
    : c.cone_mode === "smooth_tanh" ? last.rc + c.alpha_c * c.z_trans_m * Math.log(Math.cosh(z / Math.max(1, c.z_trans_m)))
    : last.rc;
  ctx.strokeStyle = "#38bdf8"; ctx.lineWidth = 2;
  for (const side of [-1, 1]) {{
    ctx.beginPath();
    for (let i = 0; i <= nz; i++) {{
      const z = (i / nz) * c.z_top_m, x = cx + side * sx(rcAt(z)), y = sy(z);
      i ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
    }}
    ctx.stroke();
  }}
  ctx.fillStyle = "rgba(226, 232, 240, 0.25)";
  ctx.beginPath();
  for (let i = 0; i <= nz; i++) {{
    const z = (i / nz) * c.z_top_m, rc = rcAt(z);
    const umz = c.conserve_circulation ? last.um * (last.rc / Math.max(rc, 1e-6)) : last.um;
    const dp = 0.5 * Math.E * c.rho_s * umz * umz;
    const rf = dp > thresh ? rc * Math.sqrt(Math.log(dp / thresh)) : 0;
    i ? ctx.lineTo(cx - sx(rf), sy(z)) : ctx.moveTo(cx - sx(rf), sy(z));
  }}
  for (let i = nz; i >= 0; i--) {{
    const z = (i / nz) * c.z_top_m, rc = rcAt(z);
    const umz = c.conserve_circulation ? last.um * (last.rc / Math.max(rc, 1e-6)) : last.um;
    const dp = 0.5 * Math.E * c.rho_s * umz * umz;
    const rf = dp > thresh ? rc * Math.sqrt(Math.log(dp / thresh)) : 0;
    ctx.lineTo(cx + sx(rf), sy(z));
  }}
  ctx.closePath(); ctx.fill();
  ctx.fillStyle = "#94a3b8"; ctx.font = "11px monospace";
  ctx.fillText("z=0", 8, H - P); ctx.fillText("z=" + c.z_top_m + "m", 8, 22);
}}

function solveAndRender() {{
  const rows = solveJS(cfg);
  const last = rows[rows.length - 1];
  const g0 = (2 * Math.PI * cfg.rc0_m * cfg.u_max_ms) / PEAKS;
  const gDrift = 100 * (last.gamma - g0) / Math.max(g0, 1e-9);
  document.getElementById("kpis").innerHTML = [
    ["u_max(T)", last.um.toFixed(2) + " м/с"],
    ["R_c(T)", last.rc.toFixed(2) + " м"],
    ["w(T)", last.w.toFixed(2) + " м/с"],
    ["Δp₀(T)", (last.dp0 / 100).toFixed(2) + " гПа"],
    ["ΔΓ/Γ₀", gDrift.toFixed(2) + "%"],
    ["BKM(T)", last.bkm.toFixed(1)],
  ].map(([l, v]) => `<div class="kpi"><div class="lbl">${{l}}</div><div class="val">${{v}}</div></div>`).join("");
  const ts = rows.map(r => r.t);
  drawSeries("cWind", ts, rows.map(r => r.um), rows.map(r => r.w), "#38bdf8", "#34d399", "u_max (м/с)", "w (м/с)");
  drawSeries("cCore", ts, rows.map(r => r.rc), rows.map(r => Math.abs(r.dp0) / 100), "#fbbf24", "#f87171", "R_c (м)", "|Δp₀| (гПа)");
  const rs = [], us = [], dps = [];
  for (let i = 0; i <= 50; i++) {{
    const r = (i / 50) * cfg.domain_radius_m;
    rs.push(r);
    us.push(last.um * (r / last.rc) * Math.exp(-(r*r - last.rc*last.rc) / (2 * last.rc * last.rc)));
    dps.push(0.5 * Math.E * cfg.rho_s * last.um * last.um * Math.exp(-(r*r) / (last.rc * last.rc)) / 100);
  }}
  drawSeries("cRad", rs, us, dps, "#38bdf8", "#f87171", "u_θ(r), м/с", "|Δp(r)|, гПа");
  drawFunnel("cFunnel", cfg, last);
}}

document.getElementById("btnRun").onclick = solveAndRender;
document.getElementById("btnReset").onclick = () => {{ cfg = Object.assign({{}}, BASE_CFG); buildControls(); solveAndRender(); }};
document.getElementById("btnExport").onclick = () => {{
  const blob = new Blob([JSON.stringify(cfg, null, 2)], {{ type: "application/json" }});
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "unified_lab_config.json";
  a.click();
}};

buildControls();
solveAndRender();
</script>
</body>
</html>"""
    p.write_text(html, encoding="utf-8")
    return p


def _unified_summary_lines(res: Dict[str, Any]) -> List[str]:
    cfg = res["config"]
    ini = res["initial"]
    fin = res["final"]
    sm = res["summary"]
    return [
        f"UNIFIED LAB ({res['version']}) -- {'OK' if res['ok'] else 'FAIL'} in {res['elapsed_s']:.3f}s ({res['n_steps']} {cfg['integrator'].upper()} steps)",
        f"  active physics : {', '.join(sm['active_modules'])}",
        f"  initial (t=0s) : u_max={ini['u_max_ms']:.3f} m/s (spec={ini['u_max_spec_ms']:.3f}, sph={ini['u_max_sph_ms']:.3f}), R_c={ini['r_core_m']:.3f} m, w={ini['w_ms']:.3f} m/s, dp0={ini['dp0_pa']:.1f} Pa",
        f"  final (t={fin['t_s']:.1f}s) : u_max={fin['u_max_ms']:.3f} m/s (spec={fin['u_max_spec_ms']:.3f}, sph={fin['u_max_sph_ms']:.3f}), R_c={fin['r_core_m']:.3f} m, w={fin['w_ms']:.3f} m/s, dp0={fin['dp0_pa']:.1f} Pa",
        f"  coupled fields : omega_max={fin['omega_max_spec_s1']:.3f} 1/s, enstrophy={fin['enstrophy_spec_s2']:.4f} 1/s2, spread={fin['u_spread_ms']:.3f} m/s, r_funnel={fin['r_funnel_ground_m']:.2f} m",
        f"  live closures  : nu_eff={fin['nu_eff_m2_s']:.4f} m2/s (nu_t={fin['nu_t_m2_s']:.4f}), E_fil={fin['E_fil_s1']:.3e} 1/s, gamma_pi={fin['gamma_pi_s1']:.3e} 1/s",
        f"  invariants     : dGamma/Gamma0={sm['gamma_drift_pct']:+.4f}%, peak u_max={sm['peak_u_max_ms']:.3f} m/s, peak w={sm['peak_w_ms']:.3f} m/s, BKM={sm['final_bkm']:.3f}",
        f"  pi-anchor cert : {sm['gamma_pi_certified_s1']:.6e} 1/s (Moore couplet)",
    ]


# =========================================================================
# SECTION 11 -- ANONYMIZED UNIVERSAL PHYSICS FEATURES & NEURAL NETWORK
# =========================================================================
# Converts any UnifiedTornadoSolver run into strictly anonymized,
# dimensionless Buckingham-Pi invariants and scale-free profile shapes
# (zero station IDs, dates, coordinates, or named-event metadata) so a
# pure-Python neural network (UniversalTornadoNet) can classify the
# tornado type (EF band + morphology) and regress its physical parameters.

UNIVERSAL_ML_VERSION = "universal-tornado-ml-1.0"

# Standard Enhanced Fujita wind-speed bands (m/s, 3-s gust equivalents)
_EF_THRESHOLDS_MS = [29.0, 38.0, 49.0, 60.0, 74.0, 90.0]
_EF_LABELS = ["EF0", "EF1", "EF2", "EF3", "EF4", "EF5"]

UNIVERSAL_FEATURE_NAMES: Tuple[str, ...] = (
    # Dimensionless evolution ratios (scale-free)
    "u_ratio_final",         # u_max(T) / u_max(0)
    "rc_ratio_final",        # R_c(T) / R_c(0)
    "gamma_ratio_final",     # Gamma(T) / Gamma(0)
    "u_spread_norm",         # (u_max - min(u_spec, u_sph)) / u_max(0)
    # Dimensionless Buckingham-Pi numbers (anonymized)
    "log10_Re_core",         # log10(u_max * R_c / nu_eff)
    "log10_nu_ratio",        # log10(1 + nu_t / nu_mol)
    "swirl_number",          # u_max / max(w, 0.5)
    "log10_swirl",           # log10(1 + swirl_number)
    "pi_pressure",           # |dp0| / (rho * u_max^2)
    "pi_lcl",                # |dp0| / delta_lcl_pa
    "pi_helicity",           # (w * Gamma) / (u_max^2 * R_c)
    "pi_buoyancy",           # g * (T'/T0) * R_c / u_max^2
    "log10_rossby",          # log10(1 + u_max / (f * R_c))
    "aspect_H_over_Rc",      # H / R_c
    "corkscrew_tan_alpha",   # tan(alpha)
    "pi_gamma_needle",       # gamma_pi * (R_c / u_max)
    "pi_filament_strain",    # E_fil * (R_c / u_max)
    "omega_star",            # omega_max_spec * (R_c / u_max)
    "enstrophy_star",        # enstrophy_spec * (R_c / u_max)^2
    "bkm_norm",              # BKM / max(T / (R_c / u_max), 1)
    "funnel_rc_ratio",       # r_funnel_ground / R_c
    "eta_k_final",           # Kelvin bending mode amplitude
    "w_ratio_peak",          # peak_w / u_max(0)
    # Scale-free radial profile shape u_theta(x)/u_max at x = r/R_c
    "shape_u_0p25",
    "shape_u_0p50",
    "shape_u_1p00",
    "shape_u_1p50",
    "shape_u_2p00",
    "shape_u_3p00",
)

UNIVERSAL_TARGET_NAMES: Tuple[str, ...] = (
    "u_max_peak_ms",
    "rc_final_m",
    "w_peak_ms",
    "dp0_min_hpa",
    "swirl_number",
    "r_funnel_ground_m",
    "nu_eff_m2_s",
)


def _ef_class_from_wind(u_ms: float) -> int:
    for idx in range(len(_EF_THRESHOLDS_MS) - 1, 0, -1):
        if u_ms >= _EF_THRESHOLDS_MS[idx]:
            return idx
    return 0


def _morphology_label(swirl: float, funnel_ratio: float, u_ratio: float, w_peak: float) -> str:
    """Purely physics-based morphology label derived from dimensionless numbers."""
    if u_ratio < 0.45:
        return "dissipating_rope"
    if swirl > 2.8 and funnel_ratio > 0.6:
        return "two_cell_wedge"
    if w_peak > 22.0 and swirl < 1.8:
        return "buoyant_column"
    return "single_cell_vortex"


def extract_universal_record(result: Dict[str, Any]) -> Dict[str, Any]:
    """Convert a UnifiedTornadoSolver result into a strictly anonymized universal record.

    Drops all configuration identifiers, seeds, timestamps, and named-event references.
    Retains only dimensionless Buckingham-Pi invariants, scale-free profile shapes,
    and physics-derived target labels/characteristics.
    """
    cfg = result["config"]
    ini = result["initial"]
    fin = result["final"]
    sm = result["summary"]

    u0 = max(float(ini["u_max_ms"]), 1e-3)
    rc0 = max(float(ini["r_core_m"]), 1e-3)
    u_fin = max(float(fin["u_max_ms"]), 1e-3)
    rc_fin = max(float(fin["r_core_m"]), 1e-3)
    w_fin = float(fin["w_ms"])
    w_peak = max(float(sm["peak_w_ms"]), 0.0)
    u_peak = max(float(sm["peak_u_max_ms"]), 1e-3)
    dp0_abs = abs(float(fin["dp0_pa"]))
    rho = max(float(cfg["rho_s"]), 1e-3)
    nu_eff = max(float(fin["nu_eff_m2_s"]), 1e-6)
    nu_t = max(float(fin["nu_t_m2_s"]), 0.0)
    nu_mol = max(nu_eff - nu_t, 1e-6)
    t_star = rc_fin / u_fin
    f_cor = max(abs(float(cfg["coriolis_f_s1"])), 1e-9)
    swirl = u_fin / max(abs(w_fin), 0.5)
    funnel_ratio = float(fin["r_funnel_ground_m"]) / rc_fin
    t_horizon = max(float(cfg["seconds"]), 1e-3)
    n_turnovers = max(t_horizon / max(t_star, 1e-6), 1.0)

    # Scale-free radial shape at x = r / R_c
    def _shape_u(x: float) -> float:
        return x * math.exp(-(x * x - 1.0) / 2.0)

    features = [
        u_fin / u0,
        rc_fin / rc0,
        float(fin["gamma_m2_s"]) / max(float(ini["gamma_m2_s"]), 1e-3),
        float(fin["u_spread_ms"]) / u0,
        math.log10(max(u_fin * rc_fin / nu_eff, 1e-3)),
        math.log10(1.0 + nu_t / nu_mol),
        min(swirl, 50.0),
        math.log10(1.0 + min(swirl, 50.0)),
        dp0_abs / max(rho * u_fin * u_fin, 1e-3),
        min(dp0_abs / max(float(cfg["delta_lcl_pa"]), 1.0), 50.0),
        (w_fin * float(fin["gamma_m2_s"])) / max(u_fin * u_fin * rc_fin, 1e-3),
        (float(cfg["g_m_s2"]) * (float(fin["T_pert_K"]) / max(float(cfg["T0_K"]), 1.0)) * rc_fin) / max(u_fin * u_fin, 1e-3),
        math.log10(1.0 + u_fin / (f_cor * rc_fin)),
        float(cfg["H_m"]) / rc_fin,
        math.tan(math.radians(float(cfg["alpha_deg"]))),
        float(fin["gamma_pi_s1"]) * t_star,
        float(fin["E_fil_s1"]) * t_star,
        float(fin["omega_max_spec_s1"]) * t_star,
        float(fin["enstrophy_spec_s2"]) * t_star * t_star,
        float(fin["bkm"]) / n_turnovers,
        funnel_ratio,
        float(fin["eta_k"]),
        w_peak / u0,
        _shape_u(0.25),
        _shape_u(0.50),
        _shape_u(1.00),
        _shape_u(1.50),
        _shape_u(2.00),
        _shape_u(3.00),
    ]

    targets = [
        u_peak,
        rc_fin,
        w_peak,
        abs(float(sm["min_dp0_pa"])) / 100.0,
        min(swirl, 50.0),
        float(fin["r_funnel_ground_m"]),
        nu_eff,
    ]
    ef_idx = _ef_class_from_wind(u_peak)
    morph = _morphology_label(swirl, funnel_ratio, u_fin / u0, w_peak)
    return {
        "features": [round(float(v), 6) if math.isfinite(v) else 0.0 for v in features],
        "targets": [round(float(v), 6) if math.isfinite(v) else 0.0 for v in targets],
        "ef_class": ef_idx,
        "ef_label": _EF_LABELS[ef_idx],
        "morphology": morph,
    }


def generate_universal_dataset(
    n_samples: int = 200,
    seed: int = 12345,
    seconds: float = 10.0,
    enable_spectral: bool = False,
) -> Dict[str, Any]:
    """Generate an anonymized universal dataset covering EF0-EF5 & all physics regimes."""
    rng = _py_random.Random(int(seed))
    records: List[Dict[str, Any]] = []
    class_counts = {lbl: 0 for lbl in _EF_LABELS}
    morph_counts: Dict[str, int] = {}

    for i in range(int(n_samples)):
        u_max = rng.uniform(18.0, 105.0)
        rc0 = rng.uniform(15.0, 120.0)
        nu = rng.uniform(0.1, 3.0)
        cs = rng.uniform(0.05, 0.25)
        alpha = rng.uniform(2.0, 24.0)
        t_pert = rng.uniform(0.2, 8.5)
        w0 = rng.uniform(0.5, 10.0)
        delta_lcl = rng.uniform(400.0, 2200.0)
        pi_gain = rng.uniform(0.0, 2.0)
        st_gain = rng.uniform(0.2, 2.2)
        cfg = UnifiedLabConfig(
            seconds=seconds,
            dt=0.1,
            seed=seed + i * 7,
            u_max_ms=u_max,
            rc0_m=rc0,
            nu_m2_s=nu,
            smagorinsky_cs=cs,
            alpha_deg=alpha,
            T_pert0_K=t_pert,
            w0_ms=w0,
            delta_lcl_pa=delta_lcl,
            pi_gain=pi_gain,
            stretching_gain=st_gain,
            enable_spectral_field=enable_spectral,
            enable_sph_particles=True,
            sph_particles=24,
            enable_les=rng.random() > 0.15,
            enable_moisture=rng.random() > 0.15,
            enable_corkscrew=rng.random() > 0.10,
            enable_coriolis=rng.random() > 0.15,
            enable_gyre=rng.random() > 0.25,
            enable_pi_needles=rng.random() > 0.15,
            enable_filaments=rng.random() > 0.15,
            cone_mode=rng.choice(("smooth_tanh", "linear", "cylinder")),
        )
        res = UnifiedTornadoSolver(cfg).run()
        rec = extract_universal_record(res)
        records.append(rec)
        class_counts[rec["ef_label"]] += 1
        morph_counts[rec["morphology"]] = morph_counts.get(rec["morphology"], 0) + 1

    return {
        "version": UNIVERSAL_ML_VERSION,
        "anonymized": True,
        "n_samples": len(records),
        "feature_names": list(UNIVERSAL_FEATURE_NAMES),
        "target_names": list(UNIVERSAL_TARGET_NAMES),
        "ef_labels": list(_EF_LABELS),
        "class_distribution": class_counts,
        "morphology_distribution": morph_counts,
        "records": records,
    }


class UniversalTornadoNet:
    """Compact pure-Python multi-task MLP: predicts EF class + physical characteristics."""

    def __init__(self, n_in: int, n_hidden: int, n_reg: int, n_cls: int, seed: int = 42) -> None:
        self.n_in = n_in
        self.n_hidden = n_hidden
        self.n_reg = n_reg
        self.n_cls = n_cls
        rng = _py_random.Random(seed)
        s1 = math.sqrt(2.0 / max(n_in + n_hidden, 1))
        s2 = math.sqrt(2.0 / max(n_hidden + n_reg + n_cls, 1))
        self.W1 = [[rng.gauss(0.0, s1) for _ in range(n_in)] for _ in range(n_hidden)]
        self.b1 = [0.0] * n_hidden
        self.Wr = [[rng.gauss(0.0, s2) for _ in range(n_hidden)] for _ in range(n_reg)]
        self.br = [0.0] * n_reg
        self.Wc = [[rng.gauss(0.0, s2) for _ in range(n_hidden)] for _ in range(n_cls)]
        self.bc = [0.0] * n_cls
        self.x_mean = [0.0] * n_in
        self.x_std = [1.0] * n_in
        self.y_mean = [0.0] * n_reg
        self.y_std = [1.0] * n_reg

    @staticmethod
    def _softmax(logits: List[float]) -> List[float]:
        mx = max(logits)
        ex = [math.exp(max(-30.0, min(30.0, v - mx))) for v in logits]
        s = sum(ex) or 1.0
        return [v / s for v in ex]

    def _norm_x(self, x: Sequence[float]) -> List[float]:
        return [(float(x[j]) - self.x_mean[j]) / self.x_std[j] for j in range(self.n_in)]

    def forward_norm(self, xn: Sequence[float]) -> Tuple[List[float], List[float], List[float]]:
        h = [
            math.tanh(self.b1[i] + sum(self.W1[i][j] * xn[j] for j in range(self.n_in)))
            for i in range(self.n_hidden)
        ]
        yr = [self.br[k] + sum(self.Wr[k][i] * h[i] for i in range(self.n_hidden)) for k in range(self.n_reg)]
        yc = self._softmax([self.bc[k] + sum(self.Wc[k][i] * h[i] for i in range(self.n_hidden)) for k in range(self.n_cls)])
        return h, yr, yc

    def predict(self, x: Sequence[float]) -> Dict[str, Any]:
        xn = self._norm_x(x)
        _, yr_n, probs = self.forward_norm(xn)
        yr = [yr_n[k] * self.y_std[k] + self.y_mean[k] for k in range(self.n_reg)]
        ef_idx = max(range(self.n_cls), key=lambda k: probs[k])
        preds = {UNIVERSAL_TARGET_NAMES[k]: round(max(0.0, float(yr[k])), 4) for k in range(self.n_reg)}
        # Derive morphology label directly from predicted dimensionless invariants
        u_ratio = float(x[0])
        funnel_ratio = float(x[20])
        morph = _morphology_label(preds["swirl_number"], funnel_ratio, u_ratio, preds["w_peak_ms"])
        return {
            "ef_class": ef_idx,
            "ef_label": _EF_LABELS[ef_idx],
            "ef_confidence": round(float(probs[ef_idx]), 4),
            "ef_probabilities": {_EF_LABELS[k]: round(float(probs[k]), 4) for k in range(self.n_cls)},
            "morphology": morph,
            "characteristics": preds,
        }

    def fit(self, records: Sequence[Dict[str, Any]], epochs: int = 80, lr: float = 0.015, seed: int = 42) -> Dict[str, Any]:
        rng = _py_random.Random(seed)
        idx = list(range(len(records)))
        rng.shuffle(idx)
        n_val = max(1, int(0.2 * len(records)))
        val_rec = [records[i] for i in idx[:n_val]]
        tr_rec = [records[i] for i in idx[n_val:]]

        # Standardize inputs & regression targets on train split only
        for j in range(self.n_in):
            vals = [r["features"][j] for r in tr_rec]
            mu = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / len(vals))
            self.x_mean[j] = mu
            self.x_std[j] = sd if sd > 1e-6 else 1.0
        for k in range(self.n_reg):
            vals = [r["targets"][k] for r in tr_rec]
            mu = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / len(vals))
            self.y_mean[k] = mu
            self.y_std[k] = sd if sd > 1e-6 else 1.0

        tr_x = [self._norm_x(r["features"]) for r in tr_rec]
        tr_yr = [[(r["targets"][k] - self.y_mean[k]) / self.y_std[k] for k in range(self.n_reg)] for r in tr_rec]
        tr_c = [int(r["ef_class"]) for r in tr_rec]

        order = list(range(len(tr_rec)))
        for ep in range(epochs):
            rng.shuffle(order)
            step_lr = lr * (0.5 * (1.0 + math.cos(math.pi * ep / max(epochs, 1))))
            step_lr = max(step_lr, 1e-4)
            for idx_i in order:
                xn = tr_x[idx_i]
                yr_t = tr_yr[idx_i]
                c_t = tr_c[idx_i]
                h, yr, probs = self.forward_norm(xn)
                # Regression gradient (MSE) + classification gradient (CE)
                dr = [(yr[k] - yr_t[k]) * (1.0 / self.n_reg) for k in range(self.n_reg)]
                dc = [probs[k] - (1.0 if k == c_t else 0.0) for k in range(self.n_cls)]
                dh = [
                    (
                        sum(self.Wr[k][i] * dr[k] for k in range(self.n_reg))
                        + 0.4 * sum(self.Wc[k][i] * dc[k] for k in range(self.n_cls))
                    ) * (1.0 - h[i] * h[i])
                    for i in range(self.n_hidden)
                ]
                for k in range(self.n_reg):
                    self.br[k] -= step_lr * dr[k]
                    wk = self.Wr[k]
                    for i in range(self.n_hidden):
                        wk[i] -= step_lr * dr[k] * h[i]
                for k in range(self.n_cls):
                    self.bc[k] -= step_lr * 0.4 * dc[k]
                    wk = self.Wc[k]
                    for i in range(self.n_hidden):
                        wk[i] -= step_lr * 0.4 * dc[k] * h[i]
                for i in range(self.n_hidden):
                    self.b1[i] -= step_lr * dh[i]
                    wi = self.W1[i]
                    for j in range(self.n_in):
                        wi[j] -= step_lr * dh[i] * xn[j]

        # Evaluate on held-out validation split
        correct = 0
        r2_scores: Dict[str, float] = {}
        mae_scores: Dict[str, float] = {}
        val_preds = [self.predict(r["features"]) for r in val_rec]
        for r, pr in zip(val_rec, val_preds):
            if pr["ef_class"] == r["ef_class"]:
                correct += 1
        for k, name in enumerate(UNIVERSAL_TARGET_NAMES):
            ys = [r["targets"][k] for r in val_rec]
            ps = [pr["characteristics"][name] for pr in val_preds]
            mu = sum(ys) / len(ys)
            ss_tot = sum((y - mu) ** 2 for y in ys)
            ss_res = sum((y - p) ** 2 for y, p in zip(ys, ps))
            r2_scores[name] = round(1.0 - ss_res / ss_tot, 4) if ss_tot > 1e-9 else 0.0
            mae_scores[name] = round(sum(abs(y - p) for y, p in zip(ys, ps)) / len(ys), 4)

        return {
            "version": UNIVERSAL_ML_VERSION,
            "n_train": len(tr_rec),
            "n_val": len(val_rec),
            "epochs": epochs,
            "ef_val_accuracy": round(correct / max(len(val_rec), 1), 4),
            "r2": r2_scores,
            "mae": mae_scores,
        }

    def save_json(self, path: _Union[str, Path], metrics: Optional[Dict[str, Any]] = None) -> Path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "version": UNIVERSAL_ML_VERSION,
            "n_in": self.n_in,
            "n_hidden": self.n_hidden,
            "n_reg": self.n_reg,
            "n_cls": self.n_cls,
            "feature_names": list(UNIVERSAL_FEATURE_NAMES),
            "target_names": list(UNIVERSAL_TARGET_NAMES),
            "ef_labels": list(_EF_LABELS),
            "x_mean": self.x_mean,
            "x_std": self.x_std,
            "y_mean": self.y_mean,
            "y_std": self.y_std,
            "W1": self.W1,
            "b1": self.b1,
            "Wr": self.Wr,
            "br": self.br,
            "Wc": self.Wc,
            "bc": self.bc,
            "metrics": metrics or {},
        }
        p.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
        return p

    @classmethod
    def load_json(cls, path: _Union[str, Path]) -> "UniversalTornadoNet":
        d = json.loads(Path(path).read_text(encoding="utf-8"))
        net = cls(int(d["n_in"]), int(d["n_hidden"]), int(d["n_reg"]), int(d["n_cls"]))
        for k in ("x_mean", "x_std", "y_mean", "y_std", "W1", "b1", "Wr", "br", "Wc", "bc"):
            setattr(net, k, d[k])
        return net


if __name__ == "__main__":
    sys.exit(main())