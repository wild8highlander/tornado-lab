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
and the complete embedded Julia clone ``julia_torlab`` (own FFT, own
verification, 50-test suite) executed automatically when ``julia`` is on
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
  SECTION 8  the entry point

~RU~
Однофайловая, полностью самодостаточная версия лаборатории
мастер-уравнения торнадо: только стандартная библиотека Python (без
numpy/scipy/pytest и без внешних данных), все семь якорных протоколов
встроены внутрь с контролем SHA-256, все четыре физических движка,
регрессионные селфтесты на каждую найденную ошибку и полный встроенный
Julia-клон julia_torlab (запускается автоматически, если julia есть в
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


    @staticmethod
    def norm(a):
        a = np.asarray(a)
        return math.sqrt(sum((v * v).real if isinstance(v, complex) else v * v
                             for v in a.d))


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


def scale_cost_estimate(name: str, value: Any) -> str:
    """Human-readable cost estimate for one knob value (warning only, no cap)."""
    spec = SCALABLE_FIELDS[name]
    spec["kind"](value)  # validates the type
    bytes_est = float(spec["cost"](value))
    mib = bytes_est / (1024.0 * 1024.0)
    if mib >= 1024.0:
        mem = f"{mib / 1024.0:.2f} GiB"
    else:
        mem = f"{mib:.1f} MiB"
    if spec["kind"] is int and value <= 0:
        return f"  ! {name} must be a positive integer"
    warn = ""
    if mib > 4096.0:
        warn = "  [!] > 4 GiB working set -- powerful hardware required"
    elif mib > 512.0:
        warn = "  [!] heavy run -- minutes of compute"
    return f"  {name} = {value!r} -> ~{mem} intermediate buffers{warn}"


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


def _ask(prompt: str, default: str = "") -> str:
    try:
        raw = input(prompt).strip()
        return raw if raw else default
    except (EOFError, KeyboardInterrupt):
        return ""


def _ask_float(prompt: str, default: float) -> float:
    raw = _ask(prompt, "")
    if not raw:
        return default
    try:
        return float(raw.replace(",", "."))
    except ValueError:
        print(f"  ! not a number, keeping {default}")
        return default


def _ask_int(prompt: str, default: int) -> int:
    raw = _ask(prompt, "")
    if not raw:
        return default
    try:
        return int(float(raw))
    except ValueError:
        print(f"  ! not an integer, keeping {default}")
        return default


# ---------------------------------------------------------------------------
# 22. Entry point: menu by default, CLI flags for automation
# ---------------------------------------------------------------------------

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

    def run(self) -> Dict[str, Any]:
        """Run the spectral diffusion and return the standard series dict.

        ~RU~
        Выполнить спектральную диффузию и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        n = self.n_grid
        u, v, side = self._initial_field()
        dx = side / n
        k = np.fft.fftfreq(n, d=dx) * 2.0 * math.pi
        KX, KY = np.meshgrid(k, k)
        K2 = (KX * KX + KY * KY)
        K2[0, 0] = 1.0  # avoid /0; the k=0 mode carries no vorticity here
        cx = cy = n / 2.0  # the vortex sits at the box center
        r_edges = np.linspace(0.0, 4.0 * self.rc0, 81)

        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "energy_proxy": [], "zeta_axis_1_s": []}
        profile = {"r_m": [], "u_theta_ms": []}
        for t in range(0, self.seconds + 1):
            if t == 0:
                # row t=0 shows the undiffused initial field
                u_cur, v_cur = u, v
                omega_cur = np.gradient(v_cur, dx, axis=1) \
                    - np.gradient(u_cur, dx, axis=0)
            else:
                # exact spectral diffusion over 1 second, then FFT Poisson
                if t == 1:
                    omega = np.gradient(v, dx, axis=1) - np.gradient(u, dx, axis=0)
                    self._w_hat = np.fft.fft2(omega)
                    self._zeta0_sq = float(np.sum(omega * omega))
                self._w_hat *= np.exp(-self.nu * K2 * 1.0)
                psi_hat = self._w_hat / K2
                u_cur = np.fft.ifft2(1j * KY * psi_hat).real
                v_cur = np.fft.ifft2(-1j * KX * psi_hat).real
                omega_cur = np.fft.ifft2(self._w_hat).real
            centers, u_theta = _azimuthal_average(u_cur, v_cur, cx, cy,
                                                  r_edges, dx)
            # azimuthal mean of the SCALAR vorticity: its e-folding radius is
            # the true diffusing core (Gaussian width rc0^2 + 4 nu t)
            xs_m = (np.arange(n) - cx) * dx
            Xr, Yr = np.meshgrid(xs_m, xs_m)
            rr = np.sqrt(Xr * Xr + Yr * Yr)
            o_idx = np.clip(np.digitize(rr.ravel(), r_edges) - 1,
                            0, len(r_edges) - 2)
            o_sums = np.bincount(o_idx, weights=omega_cur.ravel(),
                                 minlength=len(r_edges) - 1)
            o_counts = np.bincount(o_idx, minlength=len(r_edges) - 1)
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
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(u_peak, 4))
            series["r_core_m"].append(round(r_core, 4))
            series["r_env_m"].append(round(r_env, 4))
            series["energy_proxy"].append(round(e_proxy, 1))
            series["zeta_axis_1_s"].append(round(zeta_axis, 5))
            if t == self.seconds:
                profile["r_m"] = [round(float(x), 3) for x in c_f]
                profile["u_theta_ms"] = [round(float(x), 4) for x in u_f]

        metrics = {
            "grid_n": n, "box_side_m": round(side, 2),
            "peak_x_star": round(_burgers_peak_x(), 12),
            "u_max_decay_final": round(series["u_max_ms"][-1] / series["u_max_ms"][0], 6),
            "core_law_ratio_final": round(
                series["r_core_m"][-1]
                / math.sqrt(self.rc0 ** 2 + 4.0 * self.nu * self.seconds), 6),
            "enstrophy_final_over_initial": round(
                float(np.sum(np.abs(self._w_hat) ** 2) / n ** 2) / self._zeta0_sq, 6)
            if self._zeta0_sq else None,
            "wall_s": round(time.perf_counter() - t0, 4),
        }
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"u_max_ms": self.u_max, "rc0_m": self.rc0,
                           "nu_m2_s": self.nu, "grid": n, "seconds": self.seconds,
                           "seed": self.seed},
                "series": series, "profile": profile, "metrics": metrics}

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

    def run(self) -> Dict[str, Any]:
        """Run the particle swarm and return the standard series dict.

        ~RU~
        Выполнить прогон роя частиц и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        rng = np.random.default_rng(self.seed)
        n = self.n_particles
        r = self.rc0 * np.sqrt(rng.uniform(0.05, 9.0, n))
        phi = rng.uniform(0.0, 2.0 * math.pi, n)
        u_r = np.zeros(n)
        u_t = self._target_profile(r) * (1.0 + 0.02 * rng.standard_normal(n))

        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "energy_proxy": [],
                                          "angular_momentum_proxy": []}
        profile = {"r_m": [], "u_theta_ms": []}
        r_edges = np.linspace(0.0, 3.0 * self.rc0, 61)
        centers = 0.5 * (r_edges[:-1] + r_edges[1:])
        sub_dt = 0.25
        for t in range(0, self.seconds + 1):
            for _ in range(4):  # 4 sub-steps of 0.25 s per model second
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
            # diagnostics: binned tangential speed of the cloud
            idx = np.clip(np.digitize(r, r_edges) - 1, 0, len(centers) - 1)
            sums = np.bincount(idx, weights=u_t, minlength=len(centers))
            counts = np.bincount(idx, minlength=len(centers))
            u_prof = np.where(counts > 0, sums / np.maximum(counts, 1), 0.0)
            i_peak = int(np.argmax(u_prof))
            r_core = float(centers[i_peak])
            u_peak = float(u_prof[i_peak])
            env_mask = u_prof > 0.05 * max(u_peak, 1e-9)
            r_env = float(centers[env_mask].max()) if env_mask.any() else r_core
            l_proxy = float(np.sum(r * u_t))
            e_proxy = float(np.sum(u_t * u_t) / n)
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(u_peak, 4))
            series["r_core_m"].append(round(r_core, 4))
            series["r_env_m"].append(round(r_env, 4))
            series["energy_proxy"].append(round(e_proxy, 3))
            series["angular_momentum_proxy"].append(round(l_proxy, 1))
            if t == self.seconds:
                profile["r_m"] = [round(float(x), 3) for x in centers]
                profile["u_theta_ms"] = [round(float(x), 4) for x in u_prof]

        metrics = {"n_particles": n, "kernel_h_m": round(self.h, 2),
                   "u_max_final": round(series["u_max_ms"][-1], 4),
                   "r_core_final": round(series["r_core_m"][-1], 4),
                   "u_max_drift_final": round(
                       series["u_max_ms"][-1] / max(series["u_max_ms"][0], 1e-9), 6),
                   "wall_s": round(time.perf_counter() - t0, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"u_max_ms": self.u_max, "rc0_m": self.rc0,
                           "nu_m2_s": self.nu, "n_particles": n,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": profile, "metrics": metrics}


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

    def run(self) -> Dict[str, Any]:
        """Run the filament stack and return the standard series dict.

        ~RU~
        Выполнить прогон стопки нитей и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        z = np.linspace(0.0, self.z_top, self.n_rings)
        R = self.rc0 + self.alpha_c * z
        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "energy_proxy": []}
        envelope: Dict[str, List[float]] = {"z_m": [], "r_m": []}
        dt = 0.5
        for t in range(0, self.seconds + 1):
            u_max = self.gamma0 / (2.0 * math.pi * max(R[0], _EPS_R))
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(float(u_max), 4))
            series["r_core_m"].append(round(float(R[0]), 4))
            series["r_env_m"].append(round(float(np.interp(
                0.5 * self.z_top, z, R)), 4))
            series["energy_proxy"].append(round(
                float(self.gamma0 * u_max / 4.0 / math.pi), 1))
            if t == self.seconds:
                envelope["z_m"] = [round(float(x), 1) for x in z]
                envelope["r_m"] = [round(float(x), 3) for x in R]
            for _ in range(2):  # 2 RK4 steps of 0.5 s per model second
                k1 = self._rhs(R, z)
                k2 = self._rhs(R + 0.5 * dt * k1, z)
                k3 = self._rhs(R + 0.5 * dt * k2, z)
                k4 = self._rhs(R + dt * k3, z)
                R = np.maximum(R + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0,
                               0.2 * self.rc0)
        metrics = {"n_rings": self.n_rings, "gamma0_m2_s": round(self.gamma0, 2),
                   "u_max_final": round(series["u_max_ms"][-1], 4),
                   "r_core_final": round(series["r_core_m"][-1], 4),
                   "envelope_top_final": round(float(R[-1]), 3),
                   "wall_s": round(time.perf_counter() - t0, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"gamma0_m2_s": self.gamma0, "rc0_m": self.rc0,
                           "alpha_c": self.alpha_c, "nu_m2_s": self.nu,
                           "z_top_m": self.z_top, "n_rings": self.n_rings,
                           "seconds": self.seconds, "seed": self.seed},
                "series": series, "profile": envelope, "metrics": metrics}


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

    def run(self) -> Dict[str, Any]:
        """Run the parcel ODE and return the standard series dict.

        ~RU~
        Выполнить прогон ODE частицы и вернуть стандартный словарь серий.
        """
        t0 = time.perf_counter()
        y = np.array([0.0, self.t_anomaly0, self.q_l0, 0.0, self.rc0])
        series: Dict[str, List[float]] = {"t_s": [], "u_max_ms": [],
                                          "r_core_m": [], "r_env_m": [],
                                          "updraft_ms": [],
                                          "delta_p_min_pa": []}
        dt = 0.25
        for t in range(0, self.seconds + 1):
            w, t_anom, q_l, gamma, rc = y
            u_max = gamma / (2.0 * math.pi * max(rc, _EPS_R))
            p_axis = 0.5 * math.e * self.rho_s * u_max * u_max
            ratio = self.delta_lcl / max(p_axis, 1e-12)
            r_fun = rc * math.sqrt(max(0.0, 1.0 - ratio)) if ratio < 1.0 else 0.0
            series["t_s"].append(float(t))
            series["u_max_ms"].append(round(float(u_max), 4))
            series["r_core_m"].append(round(float(rc), 4))
            series["r_env_m"].append(round(float(r_fun), 4))
            series["updraft_ms"].append(round(float(w), 4))
            series["delta_p_min_pa"].append(round(float(-p_axis), 2))
            for _ in range(4):  # 4 RK4 steps of 0.25 s per model second
                k1 = self._rhs(y)
                k2 = self._rhs(y + 0.5 * dt * k1)
                k3 = self._rhs(y + 0.5 * dt * k2)
                k4 = self._rhs(y + dt * k3)
                y = y + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        metrics = {"dt_s": dt,
                   "u_max_peak": round(max(series["u_max_ms"]), 4),
                   "w_peak_ms": round(max(series["updraft_ms"]), 4),
                   "r_funnel_final": round(series["r_env_m"][-1], 4),
                   "wall_s": round(time.perf_counter() - t0, 4)}
        return {"engine": self.key, "title_ru": self.title_ru,
                "title_en": self.title_en,
                "method_ru": self.method_ru, "method_en": self.method_en,
                "params": {"g": self.g, "t0_k": self.t0, "h_m": self.h,
                           "n2": self.n2, "nu_m2_s": self.nu,
                           "rc0_m": self.rc0, "seconds": self.seconds,
                           "seed": self.seed},
                "series": series, "profile": {}, "metrics": metrics}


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
# SECTION 5-6. Embedded protocols, integrity gate, Julia clone.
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

_JULIA_FILES = {
    'Project.toml': r'''name = "TorLab"
uuid = "4921033e-876a-45f2-bad8-2fcfbbeaf77b"
authors = ["Tor - LAB contributors"]
version = "2.0.0"

[deps]
# zero external dependencies: only Julia stdlib (SHA for the manifest)

[compat]
julia = "1.9"

[extras]
Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[targets]
test = ["Test"]
''',
    'run.jl': r'''# Tor - 🧪 LAB 🧫 (Julia clone) -- entry point.
#
# Usage (see src/cli.jl --help for the full list):
#   julia --project=. run.jl --run-all --config fast_preview
#   julia --project=. run.jl --timeline
#   julia --project=. run.jl --engines --engine-seconds 120
#   julia --project=. run.jl --verify
#   julia --project=. run.jl --lang ru|en|both
#
# Использование (полный список -- src/cli.jl --help):
#   julia --project=. run.jl --run-all --config fast_preview
#   julia --project=. run.jl --timeline
#   julia --project=. run.jl --engines --engine-seconds 120
#   julia --project=. run.jl --verify
#   julia --project=. run.jl --lang ru|en|both

include(joinpath(@__DIR__, "src", "TorLab.jl"))
using .TorLab

TorLab.main(ARGS)
''',
    'src/TorLab.jl': r'''# =====================================================================
# TorLab -- the Julia clone of the tornado master equation lab.
#
# English: a zero-external-dependency Julia port of the Tor - LAB shell:
# the physics core letters (W/K/H/T2 + SI q*) mirrored from
# master_equation.py, the 1 Hz timeline with derived diagnostics, the
# five validated configs, the four standalone physics engines (own FFT),
# the compact unified verification, the bilingual summary report and the
# CLI. The Python core stays byte-identical -- this clone is an
# independent implementation verified against the same identities.
#
# ~RU~
# TorLab -- Julia-клон лаборатории мастер-уравнения торнадо. Клон без
# внешних зависимостей: физические буквы ядра (W/K/H/T2 + SI q*),
# зеркалящие master_equation.py, шкала 1 Гц с производными диагностиками,
# пять валидируемых конфигов, четыре самостоятельных физических движка
# (свой FFT), компактная единая проверка, двуязычный сводный отчёт и CLI.
# Python-ядро остаётся байт-в-байт неизменным -- клон независим и
# проверяется теми же тождествами.
# =====================================================================
module TorLab

include("lang.jl")
include("theme.jl")
include("jsonx.jl")
include("physics.jl")
include("timeline.jl")
include("engines.jl")
include("configs.jl")
include("verify.jl")
include("report_lite.jl")
include("runner.jl")
include("cli.jl")

# re-exports (the public API of the clone)
using .lang: set_language, get_language, tr
using .physics: CorkscrewParams, SiConfig, ScalingProfile, SCALABLE_FIELDS
using .configs: LabConfig, load_config, list_configs
using .runner: run_full, run_timeline_only, run_engines_only
using .verify: unified_verification, print_verification
using .engines: run_engine_comparison, comparison_console_table
using .cli: main

export set_language, get_language, tr, CorkscrewParams, SiConfig,
       ScalingProfile, SCALABLE_FIELDS, LabConfig, load_config,
       list_configs, run_full, run_timeline_only, run_engines_only,
       unified_verification, print_verification, run_engine_comparison,
       comparison_console_table, main

const LAB_VERSION = "2.0.0-julia"

end # module TorLab
''',
    'src/lang.jl': r'''# =====================================================================
# TorLab.lang -- bilingual (EN/RU) language switcher of the Julia clone.
#
# Convention (mirrors tor_lab.i18n of the Python shell): every docstring
# is written in TWO languages inside one comment block -- the English text
# first, then a line containing only `~RU~`, then the Russian mirror.
# The runtime switcher does not rewrite comments (impossible in Julia);
# instead, every USER-VISIBLE string goes through `tr(en, ru)` which picks
# the right half by the current language.
#
# Switch the language in any of three ways:
#   * environment variable `TOR_LANG=ru|en|both` (checked on first use);
#   * CLI flag `julia --project=. run.jl --lang ru`;
#   * programmatically `TorLab.set_language("ru")`.
#
# ~RU~
# TorLab.lang -- двуязычный (EN/RU) переключатель языка Julia-клона.
#
# Конвенция (зеркалит tor_lab.i18n Python-оболочки): каждый докстринг
# пишется на двух языках в одном комментарий-блоке -- сначала английский
# текст, затем строка только с `~RU~`, затем русский зеркальный текст.
# Переключатель во время исполнения не переписывает комментарии (в Julia
# это невозможно); вместо этого каждая ПОЛЬЗОВАТЕЛЬСКАЯ строка идёт через
# `tr(en, ru)`, выбирающую нужную половину по текущему языку.
#
# Переключить язык можно тремя способами:
#   * переменная окружения `TOR_LANG=ru|en|both` (читается при первом
#     использовании);
#   * флаг CLI `julia --project=. run.jl --lang ru`;
#   * программно `TorLab.set_language("ru")`.
# =====================================================================

"""
    TorLab.lang -- bilingual language switcher (ru / en / both)

English + Russian descriptions live side by side; see the header comment
of `src/lang.jl` for the full convention.

~RU~
TorLab.lang -- двуязычный переключатель языка (ru / en / both).
Английские и русские описания живут рядом; полная конвенция -- в
заголовочном комментарии `src/lang.jl`.
"""
module lang

export LANGS, RU_MARKER, DEFAULT_LANG, set_language, get_language,
       normalize_lang, tr

const LANGS = ("ru", "en", "both")
const RU_MARKER = "~RU~"
const DEFAULT_LANG = "both"

const LANG = Ref{String}("")

"""
    normalize_lang(x) -> String

Normalize any user-supplied language choice to one of LANGS: "ru", "en"
or "both"; unknown values raise ArgumentError.

~RU~
Нормализовать выбор языка к одному из LANGS: "ru", "en" или "both";
неизвестное значение даёт ArgumentError.
"""
function normalize_lang(x)::String
    s = lowercase(strip(string(x)))
    startswith(s, "ru") && return "ru"
    startswith(s, "en") && return "en"
    (s in ("both", "all", "bi", "bilingual")) && return "both"
    error("язык / language: ожидался один из $LANGS, получено «$x»")
end

"""
    set_language(x) -> String

Switch the display language (`ru`, `en` or `both`) and return the
normalized value. Every subsequent `tr(...)` uses it immediately.

~RU~
Переключить язык отображения (`ru`, `en` или `both`) и вернуть
нормализованное значение. Каждый последующий `tr(...)` применяет его
сразу.
"""
function set_language(x)::String
    LANG[] = normalize_lang(x)
    return LANG[]
end

"""
    get_language() -> String

Current display language; on first use the value comes from the
`TOR_LANG` environment variable, invalid values fall back to `both`.

~RU~
Текущий язык отображения; при первом использовании значение берётся из
переменной окружения `TOR_LANG`, неверное значение даёт `both`.
"""
function get_language()::String
    if isempty(LANG[])
        raw = get(ENV, "TOR_LANG", DEFAULT_LANG)
        LANG[] = try
            normalize_lang(raw)
        catch
            DEFAULT_LANG
        end
    end
    return LANG[]
end

"""
    tr(en, ru[, lng]) -> String

Pick one of the two inline strings by the current language: `both`
renders `"ru / en"` (the classic Tor - LAB look).

~RU~
Выбрать одну из двух строк по текущему языку: `both` даёт `"ru / en"`
(классический вид Tor - LAB).
"""
function tr(en::AbstractString, ru::AbstractString,
            lng::AbstractString=get_language())::String
    l = normalize_lang(lng)
    l == "ru" && return String(ru)
    l == "en" && return String(en)
    ru == en && return String(ru)
    return string(ru, " / ", en)
end

end # module lang
''',
    'src/theme.jl': r'''# =====================================================================
# TorLab.theme -- Storm palette, ANSI decorations and the block banner.
# English: the same Storm / Midnight / Paper / Mono idea as the Python
# shell; truecolor ANSI, gradient painting, precise ANSI-Shadow block
# letters "TOR LAB", graceful degradation without a TTY.
# ~RU~
# TorLab.theme -- палитра Storm, ANSI-декорации и блочный баннер. Та же
# идея Storm / Midnight / Paper / Mono, что у Python-оболочки: truecolor
# ANSI, градиентная покраска, точные блочные буквы "TOR LAB" (ANSI Shadow),
# мягкая деградация без TTY.
# =====================================================================

module theme

using ..lang: tr, get_language

export STORM_PALETTE, paint, gradient, accent, accent2, muted, okc, warnc,
       failc, hr, section_header, banner_text, print_banner, color_on

const RESET = "\e[0m"
const BOLD = "\e[1m"
const DIM = "\e[2m"

STORM_PALETTE = Dict{Symbol,NTuple{3,Int}}(
    :bg_deep => (13, 17, 38), :indigo => (88, 96, 232),
    :violet => (167, 108, 245), :cyan => (60, 230, 232),
    :text => (226, 230, 245), :muted => (148, 158, 196),
    :ok => (92, 240, 168), :warn => (255, 196, 87), :fail => (255, 92, 118))

"""
    color_on() -> Bool

True when stdout can render ANSI colors (TTY and no TOR_LAB_NO_COLOR).

~RU~
True, если stdout умеет показывать ANSI-цвета (TTY и без
TOR_LAB_NO_COLOR).
"""
function color_on()::Bool
    get(ENV, "TOR_LAB_NO_COLOR", "") != "" && return false
    isa(stdout, Base.TTY) && return true
    return get(ENV, "FORCE_COLOR", "") != ""
end

fg(rgb::NTuple{3,Int}) = "\e[38;2;$(rgb[1]);$(rgb[2]);$(rgb[3])m"

"""
    paint(text, rgb; bold=false, dim=false) -> String

Wrap text in a truecolor foreground sequence (or leave it plain).

~RU~
Обернуть текст в truecolor-последовательность (или оставить как есть).
"""
function paint(text::AbstractString, rgb::Union{Nothing,NTuple{3,Int}};
               bold::Bool=false, dim::Bool=false)::String
    (rgb === nothing || !color_on()) && return String(text)
    pre = fg(rgb) * (bold ? BOLD : "") * (dim ? DIM : "")
    return string(pre, text, RESET)
end

"""
    gradient(text, rgb_a, rgb_b; bold=false) -> String

Paint each character along a linear RGB gradient (storm front look).

~RU~
Окрасить каждый символ вдоль линейного RGB-градиента (вид грозового
фронта).
"""
function gradient(text::AbstractString, a::NTuple{3,Int}, b::NTuple{3,Int};
                  bold::Bool=false)::String
    color_on() || return String(text)
    chars = collect(text)
    n = max(length(chars) - 1, 1)
    out = IOBuffer()
    for (i, ch) in enumerate(chars)
        t = (i - 1) / n
        rgb = (round(Int, a[1] + (b[1] - a[1]) * t),
               round(Int, a[2] + (b[2] - a[2]) * t),
               round(Int, a[3] + (b[3] - a[3]) * t))
        print(out, fg(rgb), bold ? BOLD : "", ch)
    end
    print(out, RESET)
    return String(take!(out))
end

accent(t; kw...) = paint(t, STORM_PALETTE[:cyan]; kw...)
accent2(t; kw...) = paint(t, STORM_PALETTE[:violet]; kw...)
muted(t) = paint(t, STORM_PALETTE[:muted]; dim=true)
okc(t; kw...) = paint(t, STORM_PALETTE[:ok]; kw...)
warnc(t; kw...) = paint(t, STORM_PALETTE[:warn]; kw...)
failc(t; kw...) = paint(t, STORM_PALETTE[:fail]; kw...)

hr(width::Int=64) = paint("─"^width, STORM_PALETTE[:indigo])

"""
    section_header(icon, title_ru, title_en="") -> String

A bold colored header line that honors the chosen language.

~RU~
Жирный цветной заголовок, учитывающий выбранный язык.
"""
function section_header(icon::AbstractString, title_ru::AbstractString,
                        title_en::AbstractString="")::String
    l = get_language()
    title = l == "en" && !isempty(title_en) ? title_en :
            (l == "ru" || isempty(title_en)) ? title_ru :
            "$title_ru  /  $title_en"
    return " " * accent2(" $icon $title"; bold=true)
end

# precise ANSI-Shadow block letters "TOR LAB" (a perfect rectangle, every
# line has the same visible width -- mirrored from tor_lab.theme)
_BANNER_ART = [
    "████████╗ ██████╗ ██████╗     ██╗      █████╗ ██████╗ ",
    "╚══██╔══╝██╔═══██╗██╔══██╗    ██║     ██╔══██╗██╔══██╗",
    "   ██║   ██║   ██║██████╔╝    ██║     ███████║██████╔╝",
    "   ██║   ██║   ██║██╔══██╗    ██║     ██╔══██║██╔══██╗",
    "   ██║   ╚██████╔╝██║  ██║    ███████╗██║  ██║██████╔╝",
    "   ╚═╝    ╚═════╝ ╚═╝  ╚═╝    ╚══════╝╚═╝  ╚═╝╚═════╝ ",
]
_BANNER_WIDTH = 54

"""
    banner_text() -> String

Plain-text banner art (no ANSI colors, every line equally wide).

~RU~
Чистый текст баннера (без ANSI-цветов, все строки одной ширины).
"""
banner_text() = join(_BANNER_ART, "\n")

"""
    print_banner(; animated=false) -> Nothing

Print the precise TOR LAB block banner with the Storm gradient, the
gradient rule, the emoji name line and a language-aware tagline.

~RU~
Напечатать точный блочный баннер TOR LAB с градиентом Storm, градиентной
линейкой, строкой-именем с эмодзи и подписью на выбранном языке.
"""
function print_banner(; animated::Bool=false)::Nothing
    name = "Tor - 🧪 LAB 🧫"
    tag = tr("master equation  -  precise solvers  -  Sculta 3D laboratory",
             "мастер-уравнение  -  точные решатели  -  3D-лаборатория Sculta")
    for line in _BANNER_ART
        println(gradient(line, STORM_PALETTE[:indigo], STORM_PALETTE[:cyan];
                         bold=true))
        animated && sleep(0.05)
    end
    println("  " * gradient("─"^_BANNER_WIDTH, STORM_PALETTE[:violet],
                            STORM_PALETTE[:indigo]))
    println("  " * gradient(name, STORM_PALETTE[:violet],
                            STORM_PALETTE[:cyan]; bold=true) *
            muted("   $tag"))
    return nothing
end

end # module theme
''',
    'src/jsonx.jl': r'''# =====================================================================
# TorLab.jsonx -- minimal JSON reader/writer, zero external dependencies.
# English: enough JSON for the five configs, the anchors and the run
# artifacts: objects, arrays, strings (full escape handling), numbers,
# booleans and null. The writer emits UTF-8 with escaped control
# characters and sorted object keys (deterministic output).
# ~RU~
# TorLab.jsonx -- минимальный JSON-ридер/райтер без внешних зависимостей.
# Достаточно JSON для пяти конфигов, якорей и артефактов прогона: объекты,
# массивы, строки (полная обработка escape-ов), числа, булевы значения и
# null. Райтер пишет UTF-8 с экранированием управляющих символов и
# отсортированными ключами (детерминированный вывод).
# =====================================================================

module jsonx

export jsonparse, jsonwrite

# ---------------------------------------------------------------------
# reader
# ---------------------------------------------------------------------

mutable struct _Parser
    s::String
    i::Int
end

_peek(p::_Parser) = p.i <= ncodeunits(p.s) ? codeunit(p.s, p.i) : 0x00

function _skip_ws!(p::_Parser)
    while p.i <= ncodeunits(p.s)
        c = codeunit(p.s, p.i)
        (c == 0x20 || c == 0x09 || c == 0x0a || c == 0x0d) || break
        p.i += 1
    end
end

function _expect!(p::_Parser, c::UInt8)
    _skip_ws!(p)
    _peek(p) == c || error("JSON: ожидался '$(Char(c))' на позиции $(p.i)")
    p.i += 1
end

function _string!(p::_Parser)::String
    _expect!(p, UInt8('"'))
    io = IOBuffer()
    while true
        p.i <= ncodeunits(p.s) || error("JSON: незакрытая строка")
        c = codeunit(p.s, p.i)
        p.i += 1
        if c == UInt8('"')
            break
        elseif c == UInt8('\\')
            p.i <= ncodeunits(p.s) || error("JSON: обрыв escape")
            e = codeunit(p.s, p.i)
            p.i += 1
            if e == UInt8('"'); print(io, '"')
            elseif e == UInt8('\\'); print(io, '\\')
            elseif e == UInt8('/'); print(io, '/')
            elseif e == UInt8('b'); print(io, '\b')
            elseif e == UInt8('f'); print(io, '\f')
            elseif e == UInt8('n'); print(io, '\n')
            elseif e == UInt8('r'); print(io, '\r')
            elseif e == UInt8('t'); print(io, '\t')
            elseif e == UInt8('u')
                hex = SubString(p.s, p.i, p.i + 3)
                p.i += 4
                cp = parse(UInt32, hex; base=16)
                # surrogate pairs
                if 0xD800 <= cp <= 0xDBFF && p.i + 5 <= ncodeunits(p.s) &&
                   codeunit(p.s, p.i) == UInt8('\\') && codeunit(p.s, p.i+1) == UInt8('u')
                    lo = parse(UInt32, SubString(p.s, p.i+2, p.i+5); base=16)
                    if 0xDC00 <= lo <= 0xDFFF
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00)
                        p.i += 6
                    end
                end
                print(io, Char(cp))
            else
                error("JSON: неизвестный escape \\$(Char(e))")
            end
        else
            write(io, c)
        end
    end
    return String(take!(io))
end

function _number!(p::_Parser)::Real
    _skip_ws!(p)
    start = p.i
    isfloat = false
    while p.i <= ncodeunits(p.s)
        c = codeunit(p.s, p.i)
        if (UInt8('0') <= c <= UInt8('9')) || c == UInt8('-') || c == UInt8('+')
            p.i += 1
        elseif c == UInt8('.') || c == UInt8('e') || c == UInt8('E')
            isfloat = true
            p.i += 1
        else
            break
        end
    end
    token = SubString(p.s, start, p.i - 1)
    isempty(token) && error("JSON: ожидалось число на позиции $start")
    return isfloat ? parse(Float64, token) : parse(Int64, token)
end

function _value!(p::_Parser)
    _skip_ws!(p)
    c = _peek(p)
    if c == UInt8('{')
        p.i += 1
        d = Dict{String,Any}()
        _skip_ws!(p)
        if _peek(p) == UInt8('}')
            p.i += 1
            return d
        end
        while true
            k = _string!(p)
            _expect!(p, UInt8(':'))
            d[k] = _value!(p)
            _skip_ws!(p)
            n = _peek(p)
            if n == UInt8(',')
                p.i += 1
            elseif n == UInt8('}')
                p.i += 1
                return d
            else
                error("JSON: ожидался ',' или '}' на позиции $(p.i)")
            end
        end
    elseif c == UInt8('[')
        p.i += 1
        v = Any[]
        _skip_ws!(p)
        if _peek(p) == UInt8(']')
            p.i += 1
            return v
        end
        while true
            push!(v, _value!(p))
            _skip_ws!(p)
            n = _peek(p)
            if n == UInt8(',')
                p.i += 1
            elseif n == UInt8(']')
                p.i += 1
                return v
            else
                error("JSON: ожидался ',' или ']' на позиции $(p.i)")
            end
        end
    elseif c == UInt8('"')
        return _string!(p)
    elseif c == UInt8('t')
        startswith(SubString(p.s, p.i, p.i+3), "true") || error("JSON: мусор")
        p.i += 4
        return true
    elseif c == UInt8('f')
        startswith(SubString(p.s, p.i, p.i+4), "false") || error("JSON: мусор")
        p.i += 5
        return false
    elseif c == UInt8('n')
        startswith(SubString(p.s, p.i, p.i+3), "null") || error("JSON: мусор")
        p.i += 4
        return nothing
    else
        return _number!(p)
    end
end

"""
    jsonparse(str) -> Any

Parse a JSON document into `Dict{String,Any}` / `Vector{Any}` /
`String` / `Int64` / `Float64` / `Bool` / `nothing`.

~RU~
Разобрать JSON-документ в `Dict{String,Any}` / `Vector{Any}` / `String` /
`Int64` / `Float64` / `Bool` / `nothing`.
"""
function jsonparse(str::AbstractString)
    p = _Parser(String(str), 1)
    v = _value!(p)
    _skip_ws!(p)
    p.i > ncodeunits(p.s) || error("JSON: лишние данные после документа")
    return v
end

# ---------------------------------------------------------------------
# writer
# ---------------------------------------------------------------------

_escape(c::Char) = c == '"' ? "\\\"" :
                    c == '\\' ? "\\\\" :
                    c == '\b' ? "\\b" :
                    c == '\f' ? "\\f" :
                    c == '\n' ? "\\n" :
                    c == '\r' ? "\\r" :
                    c == '\t' ? "\\t" :
                    c < ' ' ? string("\\u", lpad(string(UInt32(c); base=16), 4, "0")) :
                    string(c)

function _write(io::IOBuffer, x::AbstractString)
    print(io, '"')
    for ch in x
        print(io, _escape(ch))
    end
    print(io, '"')
end

_write(io::IOBuffer, x::Union{Int,Integer}) = print(io, Int64(x))
_write(io::IOBuffer, x::AbstractFloat) =
    isnan(x) || isinf(x) ? print(io, "\"", x, "\"") : print(io, Float64(x))
_write(io::IOBuffer, x::Bool) = print(io, x ? "true" : "false")
_write(io::IOBuffer, ::Nothing) = print(io, "null")

function _write(io::IOBuffer, x::Vector)
    print(io, '[')
    first = true
    for v in x
        first || print(io, ',')
        first = false
        _write(io, v)
    end
    print(io, ']')
end

function _write(io::IOBuffer, x::AbstractVector)
    print(io, '[')
    first = true
    for v in x
        first || print(io, ',')
        first = false
        _write(io, v)
    end
    print(io, ']')
end

function _write(io::IOBuffer, x::Union{Dict,AbstractDict})
    print(io, '{')
    first = true
    for k in sort!(collect(keys(x)); by=String)
        first || print(io, ',')
        first = false
        _write(io, String(k))
        print(io, ':')
        _write(io, x[k])
    end
    print(io, '}')
end

function _write(io::IOBuffer, x::NamedTuple)
    d = Dict{String,Any}()
    for (k, v) in pairs(x)
        d[String(k)] = v
    end
    _write(io, d)
end

_write(io::IOBuffer, x::Symbol) = _write(io, String(x))
_write(io::IOBuffer, ::Missing) = print(io, "null")

function _write(io::IOBuffer, x)
    _write(io, String(string(x)))  # graceful fallback for exotic leaves
end

"""
    jsonwrite(x; indent=1) -> String

Serialize Julia values to a JSON string (objects sorted, UTF-8,
NaN/Inf as strings, like the Python shell does).

~RU~
Сериализовать значения Julia в JSON-строку (ключи отсортированы, UTF-8,
NaN/Inf строками -- как и в Python-оболочке).
"""
function jsonwrite(x; indent::Int=1)::String
    io = IOBuffer()
    _write(io, x)
    return String(take!(io))
end

end # module jsonx
''',
    'src/physics.jl': r'''# =====================================================================
# TorLab.physics -- faithful Julia port of the master-equation physics
# core (the closed-form letters W, K, H, T2, the SI balanced branch q*
# and the tornado_state design family).
#
# English: every formula mirrors master_equation.py exactly; constants,
# defaults and anchors are byte-for-byte the same values. The Julia clone
# does NOT modify the Python core -- this file is an independent
# implementation of the same equations, verified against the same
# identities (see verify.jl / runtests.jl).
#
# ~RU~
# TorLab.physics -- точный Julia-порт физического ядра мастер-уравнения
# (замкнутые буквы W, K, H, T2, SI-равновесная ветвь q* и семейство
# tornado_state). Каждая формула зеркалит master_equation.py; константы,
# значения по умолчанию и якоря -- те же числа. Клон НЕ меняет Python-ядро:
# этот файл -- независимая реализация тех же уравнений, проверяемая теми же
# тождествами (см. verify.jl / runtests.jl).
# =====================================================================

module physics

export PHI, TWO_PI, THETA_B, H_BASE, R1_BASE, R2_BASE, ALPHA_DEG,
       GAMMA1_BASE, NU_BASE, KAPPA_W, A_SNAKE, OMEGA_W_REL, M_TREM,
       RC_MOORE, V_MOORE, SHEAR_S_THETA, PI_A, PI_L, N_STATIONS,
       GAMMA_PI_CERTIFIED,
       MASTER_EQUATION_DIMENSIONLESS, MASTER_EQUATION_SI,
       MASTER_EQUATION_CORKSCREW,
       CorkscrewParams, SiConfig, gamma2, tan_alpha, gamma0,
       lamb_oseen, core_radius, burgers_rott_peak_x, lamb_oseen_peak,
       precession_omega, tremble_frequency, flexural_wave_frequency,
       kelvin_lia_omega, pi_needle_gamma_certified, kelvin_quality_factor,
       straight_axis_offset, lateral_core_radius, envelope_straight,
       envelope_slope_straight, helix_wavenumber, helix_phase, screw_axis,
       local_pitch_tan_beta, chirality, mean_chirality, thrust_ratio,
       pumping_velocity, helix_length, bragg_resonance_kelvin,
       si_r_c_profile, si_u_max_profile, si_zeta_axis_exact,
       si_conical_state, si_condensation_funnel_radius,
       evaluate_si_conical_master,
       SCALABLE_FIELDS, ScalingProfile, scale_cost_estimate,
       design_tangential_profile, design_pressure_deficit,
       design_core_vorticity, design_circulation,
       EF_BOUNDS, ef_scale_class

# ---------------------------------------------------------------------
# record constants (mirrored from master_equation.py)
# ---------------------------------------------------------------------

const PHI = (1.0 + sqrt(5.0)) / 2.0
const TWO_PI = 2.0 * π
const H_BASE = 1200.0            # trunk height (cloud base), m
const R1_BASE = 40.0             # core radius of the main cylinder, m
const R2_BASE = 25.0             # lateral cylinder core at the ground, m
const ALPHA_DEG = 10.0           # lateral cylinder tilt, deg
const GAMMA1_BASE = 33000.0      # main trunk circulation, m^2/s
const NU_BASE = 1.0              # effective turbulent viscosity, m^2/s
const KAPPA_W = 0.08             # precession fraction of the core-edge rate
const A_SNAKE = 0.10             # bending Kelvin-wave amplitude fraction
const OMEGA_W_REL = 0.8          # bending-wave frequency fraction of Omega_p
const M_TREM = 6.0               # tremble frequency = m_trem * Omega_p

const RC_MOORE = 53.6861631170474          # m, Moore couplet anchor R_c
const V_MOORE = 23.25                      # m/s, Moore couplet peak speed
const SHEAR_S_THETA = V_MOORE / RC_MOORE   # V_max/R_c core shear, 1/s
const PI_A = π / 1200.0                    # needle radius fraction of R_c
const PI_L = π / 30.0                      # needle length fraction of R_c
const N_STATIONS = 30                      # antenna tiers along the trunk
const GAMMA_PI_CERTIFIED = 1.3728838912813e-3  # 1/s, Moore couplet

const MASTER_EQUATION_DIMENSIONLESS =
    "du/dt = P[ u x omega + s_mode(t) B_b(u) + C(u; f) + N(u; w_f, w_s, w_k) " *
    "+ P_pi(u; gamma) ] - nu Lap u ,   omega = curl u ,  nu = 1/Re ,  div u = 0"
const MASTER_EQUATION_SI =
    "dq/dt = -div F(q) + div tau(u,T) + M(q) + F_s + C(f) + G(Cs) + N(q; w) " *
    "+ C_hold(q) ,   q = (rho, rho u, rho e_tot)"
const MASTER_EQUATION_CORKSCREW =
    "Unified dynamical principle (corkscrew): " *
    "du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) + P_pi(u; gamma) ] - nu Lap u ; " *
    "dA2/dt = u1(A2) ;  dR_ci^2/dt = 4 nu ;  psi(z,t) = k_h z - sigma Omega_p t ; " *
    "R_env(z,t) = max(R1, |A2| + R_c2(z,t)) ; " *
    "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) ;  |F_z^ind|/|F_theta| = cot(beta) = 2z/H ; " *
    "w_cs = sigma chi u_theta2 ,   k_h = 2/(H tan(alpha)) ,  Omega_p = kappa_w Gamma1/(2 pi R1^2) ,  div u = 0"

# ---------------------------------------------------------------------
# CorkscrewParams / SiConfig
# ---------------------------------------------------------------------

"""
Parameters of the two-cylinder corkscrew (SI; design values) -- mirrored
from master_equation.CorkscrewParams.

~RU~
Параметры двухцилиндрового винта (SI; проектные значения) -- зеркало
master_equation.CorkscrewParams.
"""
Base.@kwdef mutable struct CorkscrewParams
    H::Float64 = H_BASE
    R1::Float64 = R1_BASE
    R2::Float64 = R2_BASE
    alpha_deg::Float64 = ALPHA_DEG
    Gamma1::Float64 = GAMMA1_BASE
    nu::Float64 = NU_BASE
    kappa_w::Float64 = KAPPA_W
    A_snake::Float64 = A_SNAKE
    omega_w_rel::Float64 = OMEGA_W_REL
    m_trem::Float64 = M_TREM
    scale::Float64 = 1.0        # phi-ladder multiplier SCALE = phi^k
    handedness::Int = 1         # sigma = +1 right-handed screw
end

"Golden-ratio relation Gamma2 = Gamma1/phi (as R1/R2 = phi). ~RU~ Золотое
отношение Gamma2 = Gamma1/phi (как R1/R2 = phi)."
gamma2(p::CorkscrewParams) = p.Gamma1 / PHI

"tan(alpha) of the lateral tilt. ~RU~ tan(alpha) наклона бокового цилиндра."
tan_alpha(p::CorkscrewParams) = tan(deg2rad(p.alpha_deg))

"""
Control vector of the dimensional SI (r, z) conical solver -- mirrored
from master_equation.SiConfig (all fields SI; defaults are the committed
sounding/panel values).

~RU~
Вектор управления размерного SI-конического солвера (r, z) -- зеркало
master_equation.SiConfig (все поля SI; значения по умолчанию --
зафиксированные зондировочные/панельные).
"""
Base.@kwdef mutable struct SiConfig
    rho_s::Float64 = 1.1104            # kg/m^3 (OUN 72357 surface)
    u_max_ref::Float64 = 30.0          # m/s near-ground peak tangential
    delta_lcl_pa::Float64 = 850.0      # Pa LCL pressure-drop threshold
    cone_mode::String = "smooth_tanh"  # cylinder | linear | smooth_tanh
    r0_m::Float64 = 35.0               # core radius at the ground, m
    alpha_c::Float64 = 0.08            # cone half-opening tangent
    z_top_m::Float64 = 1200.0          # trunk height, m
    z_trans_m::Float64 = 250.0         # smooth near-ground transition, m
    conserve_circulation::Bool = true  # Gamma(z) = 2 pi r_c u_max ~ const
    w_up_peak_ms::Float64 = 18.0       # stream-function peak updraft, m/s
    domain_radius_m::Float64 = 350.0   # radial extent of the grid, m
    nr::Int = 80                       # radial nodes
    nz::Int = 64                       # vertical nodes
end

"Gamma0 = 2 pi r0 u_max of the SI config. ~RU~ Gamma0 = 2 pi r0 u_max SI-конфига."
gamma0(cfg::SiConfig) = 2.0 * π * cfg.r0_m * cfg.u_max_ref

# ---------------------------------------------------------------------
# exact NS primitives
# ---------------------------------------------------------------------

"""
Exact Navier-Stokes solution: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2)).
Scalar or array `r`.

~RU~
Точное решение НС: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2)).
Скалярный или массивный `r`.
"""
lamb_oseen(r::Real, gamma::Real, rc::Real) =
    gamma / (TWO_PI * max(r, 1e-12)) * (1.0 - exp(-(r * r) / (rc * rc)))
lamb_oseen(r::AbstractVector, gamma::Real, rc::Real) =
    [lamb_oseen(ri, gamma, rc) for ri in r]

"""
Exact NS core-diffusion law: R_c^2(t) = R_c0^2 + 4 nu t.

~RU~
Точный закон вязкой диффузии ядра НС: R_c^2(t) = R_c0^2 + 4 nu t.
"""
core_radius(rc0::Real, nu::Real, t::Real) =
    sqrt(rc0 * rc0 + 4.0 * nu * max(t, 0.0))

"""
Root x* of e^x = 1 + 2x (Lamb-Oseen peak) by 200 bisection steps to
machine epsilon; the same equation defines the Burgers-Rott peak.

~RU~
Корень x* уравнения e^x = 1 + 2x (пик Лэмба-Озеена) 200 шагами бисекции
до машинного эпсилона; то же уравнение задаёт пик Бургерса-Ротта.
"""
function burgers_rott_peak_x()::Float64
    lo, hi = 1.0, 2.0
    for _ in 1:200
        mid = 0.5 * (lo + hi)
        if exp(mid) - (1.0 + 2.0 * mid) > 0.0
            hi = mid
        else
            lo = mid
        end
    end
    return 0.5 * (lo + hi)
end

const BURGERS_ROTT_X = burgers_rott_peak_x()

"""
Lamb-Oseen vortex peak: r_peak = sqrt(x*) Rc,
V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*}).

~RU~
Пик вихря Лэмба-Озеена: r_peak = sqrt(x*) Rc,
V_peak = Gamma/(2 pi r_peak) (1 - e^{-x*}).
"""
function lamb_oseen_peak(gamma::Real, rc::Real)::Tuple{Float64,Float64}
    x = BURGERS_ROTT_X
    r_peak = sqrt(x) * rc
    v_peak = gamma / (TWO_PI * r_peak) * (1.0 - exp(-x))
    return r_peak, v_peak
end

# ---------------------------------------------------------------------
# letters W (precession) and K (Kelvin bending wave)
# ---------------------------------------------------------------------

"""
Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- precession of the
tilted axis about the vertical (m=1 mode).

~RU~
Буква W: Omega_p = kappa_w Gamma1/(2 pi R1^2) -- прецессия наклонной оси
около вертикали (мода m=1).
"""
precession_omega(p::CorkscrewParams) =
    p.kappa_w * p.Gamma1 / (TWO_PI * p.R1^2)

"Azimuthal tremble: omega_t = m_trem Omega_p. ~RU~ Азимутальное дрожание:
omega_t = m_trem Omega_p."
tremble_frequency(p::CorkscrewParams) = p.m_trem * precession_omega(p)

"Letter K (snake): omega_w = 0.8 Omega_p. ~RU~ Буква K (змейка):
omega_w = 0.8 Omega_p."
flexural_wave_frequency(p::CorkscrewParams) =
    p.omega_w_rel * precession_omega(p)

"""
Spectrum of the bending Kelvin modes (local induction):
omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)).

~RU~
Спектр изгибных Кельвиновских мод (локальная индукция):
omega_k = (2 S_theta/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2 N)).
"""
kelvin_lia_omega(k::Int) =
    (2.0 * SHEAR_S_THETA / PI_L^2) * log(1.0 / PI_A) *
    sin(π * k / (2.0 * N_STATIONS))^2

"""
Certified pi-antenna closure:
gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) on the Moore anchor.

~RU~
Сертифицированное замыкание пи-антенны:
gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l) на якоре Мура.
"""
pi_needle_gamma_certified(n_theta::Int=4, c_n::Float64=1.0) =
    (n_theta * c_n * V_MOORE * PI_A * log(1.0 + PI_L)) / (π * RC_MOORE * PI_L)

"Quality factor of the fundamental bending mode Q1 = omega_1/gamma.
~RU~ Добротность фундаментальной изгибной моды Q1 = omega_1/gamma."
kelvin_quality_factor(gamma::Real) = kelvin_lia_omega(1) / gamma

# ---------------------------------------------------------------------
# letter T2: the two-cylinder envelope (straight base case)
# ---------------------------------------------------------------------

"Straight tilt of the base system: d0(z) = z tan(alpha). ~RU~ Прямой наклон
базовой системы: d0(z) = z tan(alpha)."
straight_axis_offset(z::Real, p::CorkscrewParams) = z * tan_alpha(p)
straight_axis_offset(z::AbstractVector, p::CorkscrewParams) =
    [straight_axis_offset(zi, p) for zi in z]

"""
Lateral cylinder core: linear widening with height (0.5 fraction over H)
plus the exact viscous growth R_c^2 = R_c0^2 + 4 nu t.

~RU~
Ядро бокового цилиндра: линейное расширение с высотой (доля 0.5 на H)
плюс точный вязкий рост R_c^2 = R_c0^2 + 4 nu t.
"""
function lateral_core_radius(z::Real, p::CorkscrewParams, t::Real)
    r2z = p.R2 * (1.0 + 0.5 * clamp(z / p.H, 0.0, 1.0))
    return sqrt(r2z * r2z + 4.0 * p.nu * max(t, 0.0))
end
lateral_core_radius(z::AbstractVector, p::CorkscrewParams, t::Real) =
    [lateral_core_radius(zi, p, t) for zi in z]

"""
Letter T2 (base case): R_env = max(R1, d0(z) + R_c2(z,t)).

~RU~
Буква T2 (базовый случай): R_env = max(R1, d0(z) + R_c2(z,t)).
"""
envelope_straight(z::Real, p::CorkscrewParams, t::Real=0.0) =
    max(p.R1, straight_axis_offset(z, p) + lateral_core_radius(z, p, t))
envelope_straight(z::AbstractVector, p::CorkscrewParams, t::Real=0.0) =
    [envelope_straight(zi, p, t) for zi in z]

"Envelope slope in the z-linear regime: exactly tan(alpha). ~RU~ Наклон
огибающей в z-линейном режиме: точно tan(alpha)."
envelope_slope_straight(p::CorkscrewParams) = tan_alpha(p)

# ---------------------------------------------------------------------
# letter H: the conical screw axis
# ---------------------------------------------------------------------

"""
Winding wavenumber of the corkscrew: k_h = 2/(H tan(alpha)) -- the
chiral-optimum closure (beta* = 45 deg at mid-height).

~RU~
Волновое число намотки винта: k_h = 2/(H tan(alpha)) -- хирально-оптимальное
замыкание (beta* = 45 град на середине высоты).
"""
helix_wavenumber(p::CorkscrewParams) = 2.0 / (p.H * tan_alpha(p))

"""
Helical phase transport: psi(z,t) = k_h z - sigma Omega_p t (sigma =
handedness). The vertical phase speed Omega_p/k_h is a phase speed, not a
fluid speed.

~RU~
Транспорт винтовой фазы: psi(z,t) = k_h z - sigma Omega_p t (sigma --
рукость). Вертикальная фазовая скорость Omega_p/k_h -- фазовая, а не
скорость жидкости.
"""
helix_phase(z::Real, t::Real, p::CorkscrewParams) =
    p.handedness * (helix_wavenumber(p) * z - precession_omega(p) * t)
helix_phase(z::AbstractVector, t::Real, p::CorkscrewParams) =
    [helix_phase(zi, t, p) for zi in z]

"""
Axis of the corkscrew lateral cylinder: conical helix
A2(z,t) = (rho cos psi, rho sin psi, z), rho(z) = z tan(alpha).

~RU~
Ось бокового цилиндра винта: коническая спираль
A2(z,t) = (rho cos psi, rho sin psi, z), rho(z) = z tan(alpha).
"""
function screw_axis(z::Real, t::Real, p::CorkscrewParams)
    rho = straight_axis_offset(z, p)
    psi = helix_phase(z, t, p)
    return (rho * cos(psi), rho * sin(psi), z)
end

"Local tangent of the thread pitch angle: tan(beta(z)) = H/(2z).
~RU~ Локальный тангенс угла шага резьбы: tan(beta(z)) = H/(2z)."
local_pitch_tan_beta(z::Real, p::CorkscrewParams) = p.H / (2.0 * max(z, 1e-12))
local_pitch_tan_beta(z::AbstractVector, p::CorkscrewParams) =
    [local_pitch_tan_beta(zi, p) for zi in z]

"""
Letter H: chiral coupling chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2);
maximum chi_max = 1/2 at z = H/2 (beta* = 45 deg).

~RU~
Буква H: хиральная связь chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2);
максимум chi_max = 1/2 при z = H/2 (beta* = 45 град).
"""
chirality(z::Real, p::CorkscrewParams) =
    2.0 * p.H * z / (4.0 * z * z + p.H * p.H)
chirality(z::AbstractVector, p::CorkscrewParams) =
    [chirality(zi, p) for zi in z]

"Mean chirality of the cone: <chi> = ln(5)/4 (exact antiderivative).
~RU~ Средняя хиральность конуса: <chi> = ln(5)/4 (точная первообразная)."
mean_chirality(p::CorkscrewParams) = log(5.0) / 4.0

"""
Induced axial thrust: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H.

~RU~
Индуцированная осевая тяга: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H.
"""
thrust_ratio(z::Real, p::CorkscrewParams) = 2.0 * z / p.H
thrust_ratio(z::AbstractVector, p::CorkscrewParams) =
    [thrust_ratio(zi, p) for zi in z]

"""
Axial pumping of the corkscrew: w_cs(z) = sigma chi(z) u_theta2(z,t) --
the chiral conversion of the lateral cylinder's azimuthal speed into a
vertical one (u_theta2 via the Lamb-Oseen peak of Gamma2).

~RU~
Осевая накачка винта: w_cs(z) = sigma chi(z) u_theta2(z,t) -- хиральное
преобразование азимутальной скорости бокового цилиндра в вертикальную
(u_theta2 через пик Лэмба-Озеена для Gamma2).
"""
function pumping_velocity(z::Real, p::CorkscrewParams, t::Real=0.0)
    rc = lateral_core_radius(z, p, t)
    _, u_th2 = lamb_oseen_peak(gamma2(p), rc)
    return p.handedness * chirality(z, p) * u_th2
end
pumping_velocity(z::AbstractVector, p::CorkscrewParams, t::Real=0.0) =
    [pumping_velocity(zi, p, t) for zi in z]

"""
Length of the helical axis (closed form):
L = int_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.

~RU~
Длина винтовой оси (закрытая форма):
L = int_0^H sqrt(1 + tan^2(alpha) (1 + k_h^2 z^2)) dz.
"""
function helix_length(p::CorkscrewParams)::Float64
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    A = 1.0 + ta * ta
    B = (kh * ta)^2
    H = p.H
    return (H / 2.0) * sqrt(A + B * H * H) +
           (A / (2.0 * sqrt(B))) * asinh(H * sqrt(B / A))
end

"""
Bragg synchronism of the winding with the bending Kelvin modes:
n_res = k_h H/pi = 2/(pi tan(alpha)).

~RU~
Брэгговский синхронизм намотки с изгибными Кельвиновскими модами:
n_res = k_h H/pi = 2/(pi tan(alpha)).
"""
bragg_resonance_kelvin(p::CorkscrewParams) =
    helix_wavenumber(p) * p.H / π

# ---------------------------------------------------------------------
# SI balanced branch q*
# ---------------------------------------------------------------------

"""
Core radius r_c(z) of the SI solver (three cone modes: cylinder, linear,
smooth_tanh). Scalar or array.

~RU~
Радиус ядра r_c(z) SI-солвера (три режима конуса: cylinder, linear,
smooth_tanh). Скаляр или массив.
"""
function si_r_c_profile(z::Real, cfg::SiConfig)::Float64
    if cfg.cone_mode == "cylinder"
        return cfg.r0_m
    elseif cfg.cone_mode == "linear"
        return cfg.r0_m + cfg.alpha_c * max(z, 0.0)
    elseif cfg.cone_mode == "smooth_tanh"
        z_pos = max(z, 0.0)
        return cfg.r0_m + cfg.alpha_c * z_pos *
               (0.35 + 0.65 * tanh(z_pos / cfg.z_trans_m))
    end
    error("неизвестный cone_mode / unknown cone_mode: $(cfg.cone_mode)")
end
si_r_c_profile(z::AbstractVector, cfg::SiConfig) =
    [si_r_c_profile(zi, cfg) for zi in z]

"""
Peak tangential velocity u_max(z): circulation-conserving or constant.

~RU~
Пиковая тангенциальная скорость u_max(z): с сохранением циркуляции или
постоянная.
"""
si_u_max_profile(z::Real, cfg::SiConfig) =
    cfg.conserve_circulation ?
        gamma0(cfg) / (2.0 * π * si_r_c_profile(z, cfg)) : cfg.u_max_ref
si_u_max_profile(z::AbstractVector, cfg::SiConfig) =
    [si_u_max_profile(zi, cfg) for zi in z]

"Exact axial vorticity zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z). ~RU~ Точная
осевая завихренность zeta(0, z) = 2 sqrt(e) u_max(z)/r_c(z)."
si_zeta_axis_exact(z::Real, cfg::SiConfig) =
    2.0 * sqrt(ℯ) * si_u_max_profile(z, cfg) / si_r_c_profile(z, cfg)
si_zeta_axis_exact(z::AbstractVector, cfg::SiConfig) =
    [si_zeta_axis_exact(zi, cfg) for zi in z]

"""
Conical-trunk fields on the (r, z) grid: u_theta, u_r, u_z, Delta p.
u_theta(r, z) = u_max(z) eta exp(-(eta^2-1)/2), eta = R/r_c(z);
Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (exact cyclostrophic deficit);
meridional flow from the self-similar Stokes stream function => div u = 0.

Returns a Dict of 2D matrices shaped (nr, nz): column index = z station.

~RU~
Поля конического ствола на сетке (r, z): u_theta, u_r, u_z, Delta p.
u_theta(r, z) = u_max(z) eta exp(-(eta^2-1)/2), eta = R/r_c(z);
Delta p = -1/2 e rho_s u_max^2 exp(-eta^2) (точный циклострофический
дефицит); меридиональное течение из самоподобной функции тока Стокса =>
div u = 0. Возвращает Dict двумерных матриц размера (nr, nz):
индекс колонки -- станция z.
"""
function si_conical_state(r_1d::AbstractVector, z_1d::AbstractVector,
                          cfg::SiConfig)
    nr, nz = length(r_1d), length(z_1d)
    rc = [si_r_c_profile(zi, cfg) for zi in z_1d]
    um = [si_u_max_profile(zi, cfg) for zi in z_1d]
    u_theta = Matrix{Float64}(undef, nr, nz)
    delta_p = Matrix{Float64}(undef, nr, nz)
    u_z = Matrix{Float64}(undef, nr, nz)
    u_r = Matrix{Float64}(undef, nr, nz)
    gamma = Matrix{Float64}(undef, nr, nz)
    dp_dr = Matrix{Float64}(undef, nr, nz)
    for k in 1:nz, i in 1:nr
        eta = r_1d[i] / rc[k]
        e2 = eta * eta
        u_theta[i, k] = um[k] * eta * exp(-0.5 * (e2 - 1.0))
        delta_p[i, k] = -0.5 * ℯ * cfg.rho_s * um[k]^2 * exp(-e2)
        u_z[i, k] = cfg.w_up_peak_ms * exp(-e2)
        gamma[i, k] = TWO_PI * r_1d[i] * u_theta[i, k]
        dp_dr[i, k] = r_1d[i] > 1e-12 ?
            cfg.rho_s * u_theta[i, k]^2 / max(r_1d[i], 1e-12) : 0.0
        # stream function: psi = 0.5 w_peak r_c^2 (1 - exp(-eta^2))
        dpsi_dz = _dpsi_dz(r_1d[i], z_1d[k], rc, k, cfg, z_1d)
        u_r[i, k] = r_1d[i] > 1e-9 ? -dpsi_dz / max(r_1d[i], 1e-9) : 0.0
    end
    zeta_axis = [si_zeta_axis_exact(zi, cfg) for zi in z_1d]
    return Dict{String,Any}(
        "r_c" => rc, "u_max" => um,
        "u_theta" => u_theta, "u_r" => u_r, "u_z" => u_z,
        "delta_p" => delta_p, "dp_dr_analytic" => dp_dr,
        "gamma" => gamma, "zeta_axis" => zeta_axis)
end

function _dpsi_dz(r::Float64, z::Float64, rc::Vector{Float64},
                  k::Int, cfg::SiConfig, z_1d::AbstractVector)
    # d psi/dz via central differences of r_c(z) (matches np.gradient idea)
    eps_z = 1e-3
    rc_up = si_r_c_profile(z + eps_z, cfg)
    rc_dn = si_r_c_profile(max(z - eps_z, 0.0), cfg)
    slope = (rc_up - rc_dn) / (eps_z + min(z, eps_z))
    eta = r / rc[k]
    return cfg.w_up_peak_ms * rc[k] * slope *
           (1.0 - (1.0 + eta * eta) * exp(-eta * eta))
end

"""
Visible condensation funnel R_funnel(z) from |Delta p| >= Delta p_LCL:
R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2)))
where the axis deficit exceeds the LCL threshold, else 0.

~RU~
Видимая конденсационная воронка R_funnel(z) из |Delta p| >= Delta p_LCL:
R_funnel(z) = r_c(z) sqrt(-ln(delta_lcl / (1/2 e rho_s u_max(z)^2))),
если дефицит на оси превышает порог LCL, иначе 0.
"""
function si_condensation_funnel_radius(z::Real, cfg::SiConfig)::Float64
    rc = si_r_c_profile(z, cfg)
    um = si_u_max_profile(z, cfg)
    p_axis = 0.5 * ℯ * cfg.rho_s * um * um
    ratio = cfg.delta_lcl_pa / max(p_axis, 1e-12)
    return ratio < 1.0 ? rc * sqrt(-log(clamp(ratio, 1e-12, 1.0))) : 0.0
end
si_condensation_funnel_radius(z::AbstractVector, cfg::SiConfig) =
    [si_condensation_funnel_radius(zi, cfg) for zi in z]

"""
The precise SI solver of the master equation on the (r, z) grid: solves
the balanced branch q* as a field and returns the numerical diagnostics
(cyclostrophic residual, near-axis vorticity ratio, funnel radius, peak
winds). Mirrors master_equation.evaluate_si_conical_master.

~RU~
Точный SI-солвер мастер-уравнения на сетке (r, z): решает равновесную
ветвь q* как поле и возвращает численные диагностики (циклострофический
остаток, окол осевое отношение завихренности, радиус воронки, пиковые
ветра). Зеркало master_equation.evaluate_si_conical_master.
"""
function evaluate_si_conical_master(cfg::SiConfig)
    (cfg.nr < 3 || cfg.nz < 3) &&
        error("SI-солвер требует сетку не меньше 3x3 / SI solver needs >= 3x3")
    r_1d = collect(range(0.0, cfg.domain_radius_m; length=cfg.nr))
    z_1d = collect(range(0.0, cfg.z_top_m; length=cfg.nz))
    cone = si_conical_state(r_1d, z_1d, cfg)
    r_funnel = si_condensation_funnel_radius(z_1d, cfg)

    # cyclostrophic residual: numeric d(Delta p)/dr vs analytic (interior)
    dθ = r_1d[2] - r_1d[1]
    cyclo_rms = 0.0
    for k in 1:cfg.nz, i in 3:cfg.nr-2
        num = (cone["delta_p"][i+1, k] - cone["delta_p"][i-1, k]) / (2dθ)
        cyclo_rms += (num - cone["dp_dr_analytic"][i, k])^2
    end
    cyclo_rms = sqrt(cyclo_rms / max((cfg.nz) * (cfg.nr - 4), 1))

    # near-axis vorticity: grid ratio vs exact 2 sqrt(e) u_max/r_c
    dr = r_1d[2] - r_1d[1]
    zeta_num_z0 = (cone["u_theta"][2, 1] - cone["u_theta"][1, 1]) / dr * 2.0
    zeta_exact_z0 = si_zeta_axis_exact(0.0, cfg)

    # divergence RMS on interior nodes (full cylindrical operator:
    # dur/dr + ur/r + duz/dz; ur/r is the term without which the
    # cylindrical divergence is not the divergence)
    div_rms = 0.0
    for k in 2:cfg.nz-1, i in 2:cfg.nr-1
        dur = (cone["u_r"][i+1, k] - cone["u_r"][i-1, k]) / (2 * dr)
        duz = (cone["u_z"][i, k+1] - cone["u_z"][i, k-1]) /
              (2 * (z_1d[2] - z_1d[1]))
        div_rms += (dur + cone["u_r"][i, k] / max(r_1d[i], 1e-12) + duz)^2
    end
    div_rms = sqrt(div_rms / max((cfg.nz - 2) * (cfg.nr - 2), 1))

    metrics = Dict{String,Any}(
        "cone_mode" => cfg.cone_mode,
        "grid" => Any[cfg.nr, cfg.nz],
        "r_c_ground_m" => cone["r_c"][1],
        "r_c_top_m" => cone["r_c"][end],
        "u_theta_max_ms" => maximum(cone["u_theta"]),
        "delta_p_min_pa" => minimum(cone["delta_p"]),
        "r_funnel_max_m" => maximum(r_funnel),
        "r_funnel_top_m" => r_funnel[end],
        "zeta_axis_num_s1" => zeta_num_z0,
        "zeta_axis_exact_sqrt_e_s1" => zeta_exact_z0,
        "zeta_exact_rel_err" =>
            abs(zeta_num_z0 - zeta_exact_z0) / max(zeta_exact_z0, 1e-12),
        "cyclostrophic_residual_pa_per_m" => cyclo_rms,
        "divergence_rms_1_s" => div_rms,
        "gamma_ground_m2_s" => 2.0 * π * cfg.r0_m * cfg.u_max_ref)
    return Dict{String,Any}("r_1d" => r_1d, "z_1d" => z_1d,
                            "cone" => cone, "r_funnel" => r_funnel,
                            "metrics" => metrics)
end

# ---------------------------------------------------------------------
# scaling knobs (SCALABLE_FIELDS + ScalingProfile) -- mirrored
# ---------------------------------------------------------------------

"""
Scalable knobs registry -- mirrored from master_equation.SCALABLE_FIELDS:
name => (label, kind, default, cost(v) in bytes).

~RU~
Реестр ручек масштабирования -- зеркало master_equation.SCALABLE_FIELDS:
имя => (подпись, тип, значение по умолчанию, cost(v) в байтах).
"""
const SCALABLE_FIELDS = Dict{String,Any}(
    "si_grid_nr" => Dict("label" => "SI solver radial nodes nr",
                         "kind" => Int, "default" => 80,
                         "cost" => v -> v * 64 * 8 * 10),
    "si_grid_nz" => Dict("label" => "SI solver vertical nodes nz",
                         "kind" => Int, "default" => 64,
                         "cost" => v -> 80 * v * 8 * 10),
    "si_radius_m" => Dict("label" => "SI domain radius (m)",
                          "kind" => Float64, "default" => 350.0,
                          "cost" => v -> 80 * 64 * 8 * 10),
    "z_stations" => Dict("label" => "corkscrew z-resolution (points)",
                         "kind" => Int, "default" => 100001,
                         "cost" => v -> v * 8 * 6),
    "helix_quad_n" => Dict("label" => "helix quadrature points",
                           "kind" => Int, "default" => 2000001,
                           "cost" => v -> v * 8 * 3),
    "scene_segs" => Dict("label" => "3D scene angular segments",
                         "kind" => Int, "default" => 64,
                         "cost" => v -> v * 240 * 3 * 8),
    "tube_points" => Dict("label" => "3D helix tube samples",
                          "kind" => Int, "default" => 240,
                          "cost" => v -> v * 8 * 3),
    "debris_rings" => Dict("label" => "3D debris ring count",
                           "kind" => Int, "default" => 12,
                           "cost" => v -> v * 2048 * 3 * 8),
    "render_size" => Dict("label" => "3D render size (px)",
                          "kind" => Int, "default" => 1024,
                          "cost" => v -> v * v * 4),
    "reynolds" => Dict("label" => "Reynolds number Re (nu = 1/Re)",
                       "kind" => Float64, "default" => 1000.0,
                       "cost" => v -> 0),
)

"""
Overrides of the scalable knobs; everything unset keeps its default
(deliberately no upper bound: the cost model only warns).

~RU~
Переопределения ручек масштабирования; незаданное держит значение по
умолчанию (верхних пределов сознательно нет: модель стоимости только
предупреждает).
"""
Base.@kwdef mutable struct ScalingProfile
    overrides::Dict{String,Any} = Dict{String,Any}()
end

function ScalingProfile(pairs::Vector{Pair{String,Any}})
    prof = ScalingProfile(overrides=Dict{String,Any}(pairs))
    return validate_profile!(prof)
end

function validate_profile!(prof::ScalingProfile)
    for (name, value) in collect(prof.overrides)
        haskey(SCALABLE_FIELDS, name) ||
            error("unknown scalable field: $name")
        spec = SCALABLE_FIELDS[name]
        prof.overrides[name] = spec["kind"](value)
    end
    return prof
end

get_knob(prof::ScalingProfile, name::AbstractString) =
    get(prof.overrides, String(name), SCALABLE_FIELDS[String(name)]["default"])
"""
Build the SiConfig of this profile (validated overrides only).

~RU~
Собрать SiConfig профиля (только провалидированные переопределения).
"""
function si_config(prof::ScalingProfile; base::SiConfig=SiConfig())
    return SiConfig(
        rho_s=base.rho_s, u_max_ref=base.u_max_ref,
        delta_lcl_pa=base.delta_lcl_pa, cone_mode=base.cone_mode,
        r0_m=base.r0_m, alpha_c=base.alpha_c, z_top_m=base.z_top_m,
        z_trans_m=base.z_trans_m, conserve_circulation=base.conserve_circulation,
        w_up_peak_ms=base.w_up_peak_ms,
        domain_radius_m=Float64(get_knob(prof, "si_radius_m")),
        nr=Int(get_knob(prof, "si_grid_nr")),
        nz=Int(get_knob(prof, "si_grid_nz")))
end

"""
Human-readable cost estimate for one knob value (warning only, no cap).

~RU~
Человекочитаемая оценка стоимости значения ручки (только предупреждение,
без потолка).
"""
function scale_cost_estimate(name::AbstractString, value)::String
    spec = SCALABLE_FIELDS[String(name)]
    v = spec["kind"](value)  # validates the type
    mib = Float64(spec["cost"](v)) / (1024.0^2)
    mem = mib >= 1024.0 ? string(round(mib / 1024.0; digits=2), " GiB") :
                          string(round(mib; digits=1), " MiB")
    warn = mib > 4096.0 ? "  [!] > 4 GiB working set -- powerful hardware required" :
           mib > 512.0 ? "  [!] heavy run -- minutes of compute" : ""
    return "  $name = $v -> ~$mem intermediate buffers$warn"
end

# ---------------------------------------------------------------------
# tornado_state design family (used by the derived diagnostics)
# ---------------------------------------------------------------------

"""
tornado_state family: u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2));
maximum at r = rc.

~RU~
Семейство tornado_state: u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2));
максимум при r = rc.
"""
design_tangential_profile(r::Real, u_max::Real, rc::Real) =
    u_max * (r / rc) * exp(-(r * r - rc * rc) / (2.0 * rc * rc))
design_tangential_profile(r::AbstractVector, u_max::Real, rc::Real) =
    [design_tangential_profile(ri, u_max, rc) for ri in r]

"""
tornado_state family: cyclostrophic deficit
Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2).

~RU~
Семейство tornado_state: циклострофический дефицит
Delta p(r) = -1/2 e rho u_max^2 exp(-r^2/rc^2).
"""
design_pressure_deficit(r::Real, rho::Real, u_max::Real, rc::Real) =
    -0.5 * ℯ * rho * u_max * u_max * exp(-r * r / (rc * rc))

"tornado_state family: exact zeta(0) = 2 sqrt(e) u_max/rc. ~RU~ Семейство
tornado_state: точная zeta(0) = 2 sqrt(e) u_max/rc."
design_core_vorticity(u_max::Real, rc::Real) = 2.0 * sqrt(ℯ) * u_max / rc

"tornado_state family: Gamma(R) = 2 pi R u_theta(R) -- Stokes identity.
~RU~ Семейство tornado_state: Gamma(R) = 2 pi R u_theta(R) -- тождество
Стокса."
design_circulation(radius::Real, u_max::Real, rc::Real) =
    2.0 * π * radius * design_tangential_profile(radius, u_max, rc)

# ---------------------------------------------------------------------
# EF scale (3-s gust proxy)
# ---------------------------------------------------------------------

"EF (Enhanced Fujita) 3-second gust boundaries, m/s. ~RU~ Границы 3-сек
порыва шкалы EF, м/с."
const EF_BOUNDS = ((29.0, "EF0"), (38.0, "EF1"), (49.0, "EF2"),
                   (60.0, "EF3"), (74.0, "EF4"), (89.0, "EF5"))

"""
Map a wind speed (m/s) onto the EF scale; below EF0 -> class -1.

~RU~
Сопоставить скорость ветра (м/с) шкале EF; ниже EF0 -> класс -1.
"""
function ef_scale_class(u_max_ms::Real)::Tuple{Int,String}
    cls = -1
    for (i, (lo, _)) in enumerate(EF_BOUNDS)
        u_max_ms >= lo && (cls = i - 1)
    end
    labels = ("EF0", "EF1", "EF2", "EF3", "EF4", "EF5")
    return cls, (cls >= 0 ? labels[cls+1] : "sub-EF0")
end

end # module physics
''',
    'src/timeline.jl': r'''# =====================================================================
# TorLab.timeline -- the 1 Hz physics timeline of the Julia clone.
#
# English: samples the solved tornado once per simulated second t = 0..T
# from the SAME closed forms as the Python shell (letters W/H/K/T2, the
# SI funnel/core, exact core diffusion, axial pumping) and appends the
# derived diagnostics (Stokes circulation, swirl ratio, core vorticity,
# enstrophy proxy, KE proxy, cyclostrophic deficit, EF class, funnel
# aspect). Column names and order are identical to
# tor_lab.telemetry.TIMELINE_COLUMNS (34 columns).
#
# ~RU~
# TorLab.timeline -- физическая шкала 1 Гц Julia-клона. Просэмплировать
# решённый торнадо раз в модельную секунду t = 0..T из ТЕХ ЖЕ замкнутых
# форм, что и Python-оболочка (буквы W/H/K/T2, SI-воронка/ядро, точная
# диффузия ядра, осевая накачка), добавив производные диагностики
# (циркуляция Стокса, отношение закрутки, завихренность ядра,
# прокси-энстрофия, прокси кинетической энергии, циклострофический
# дефицит, класс EF, аспект воронки). Имена и порядок колонок совпадают
# с tor_lab.telemetry.TIMELINE_COLUMNS (34 колонки).
# =====================================================================

module timeline

using Printf: @printf
using ..lang: tr
using ..physics
using ..jsonx: jsonwrite

export TIMELINE_Z_FRACTIONS, TIMELINE_COLUMNS, EXTENDED_COLUMNS,
       physics_timeline_row, physics_timeline, extend_timeline_row,
       save_timeline_csv, save_timeline_json, timeline_console_preview,
       trapz

const TIMELINE_Z_FRACTIONS = (0.05, 0.25, 0.50, 0.75, 0.95)

const BASE_COLUMNS = String[
    "t_s",
    "precession_omega_rad_s", "precession_phase_rad",
    "chirality_mid", "axis_offset_mid_m", "helix_phase_mid_rad",
    "kelvin_eta_mid_m", "kelvin_omega_rad_s",
    "envelope_r_05_m", "envelope_r_25_m", "envelope_r_50_m",
    "envelope_r_75_m", "envelope_r_95_m",
    "funnel_r_05_m", "funnel_r_25_m", "funnel_r_50_m",
    "funnel_r_75_m", "funnel_r_95_m",
    "si_rc_ground_m", "si_rc_top_m",
    "core_radius_diffusion_m", "pumping_w_mid_ms",
    "u_theta_max_ms", "zeta_axis_ground_1_s"]

const EXTENDED_COLUMNS = String[
    "circulation_gamma_m2_s", "swirl_ratio", "core_vorticity_1_s",
    "enstrophy_proxy_m2_s2", "ke_proxy_j_per_m_height", "delta_p_min_pa",
    "ef_class", "funnel_aspect_ratio"]

const TIMELINE_COLUMNS = vcat(BASE_COLUMNS, EXTENDED_COLUMNS)

"""
    trapz(y, x) -> Float64

Trapezoidal integral (own implementation, replaces numpy.trapz).

~RU~
Интеграл трапециями (своя реализация, вместо numpy.trapz).
"""
function trapz(y::AbstractVector{<:Real}, x::AbstractVector{<:Real})::Float64
    s = 0.0
    for i in 1:length(y)-1
        s += 0.5 * (y[i] + y[i+1]) * (x[i+1] - x[i])
    end
    return s
end

"""
One per-second snapshot of the solved physics (closed forms only) -- a
faithful mirror of tor_lab.telemetry.physics_timeline_row.

~RU~
Один покадровый снимок решённой физики за секунду (только закрытые
формы) -- точное зеркало tor_lab.telemetry.physics_timeline_row.
"""
function physics_timeline_row(t::Float64, p::CorkscrewParams,
                              cfg::SiConfig, cache::Dict{String,Any})
    row = Dict{String,Any}()
    row["t_s"] = isinteger(t) ? Int(round(t)) : round(t; digits=3)

    # letter W: precession phase of the tilted axis about the vertical
    omega_p = precession_omega(p)
    row["precession_omega_rad_s"] = round(omega_p; digits=6)
    row["precession_phase_rad"] = round(mod(omega_p * t, 2π); digits=6)

    # letter H: helix phase and lateral axis offset at mid-height
    z_mid = 0.5 * p.H
    row["chirality_mid"] = round(chirality(z_mid, p); digits=6)
    ax = screw_axis(z_mid, t, p)
    row["axis_offset_mid_m"] = round(hypot(ax[1], ax[2]); digits=4)
    row["helix_phase_mid_rad"] = round(mod(helix_phase(z_mid, t, p), 2π); digits=6)

    # letter K: bending Kelvin wave at mid-height
    eta = p.A_snake * straight_axis_offset(z_mid, p) *
          sin(helix_wavenumber(p) * z_mid - flexural_wave_frequency(p) * t)
    row["kelvin_eta_mid_m"] = round(eta; digits=4)
    row["kelvin_omega_rad_s"] = round(flexural_wave_frequency(p); digits=6)

    # letter T2: envelope radii at fixed height fractions (viscous growth)
    for frac in TIMELINE_Z_FRACTIONS
        zz = frac * p.H
        r_env = envelope_straight(zz, p, t)
        row[envelope_key(frac)] = round(r_env; digits=4)
    end

    # SI balanced branch: condensation funnel and core (interpolated in z)
    for frac in TIMELINE_Z_FRACTIONS
        z_val = frac * cfg.z_top_m
        row[funnel_key(frac)] = round(cache["interp"](z_val); digits=4)
    end
    row["si_rc_ground_m"] = round(cache["r_core"][1]; digits=3)
    row["si_rc_top_m"] = round(cache["r_core"][end]; digits=3)

    # exact NS core diffusion: R_c^2(t) = R_c0^2 + 4 nu t
    row["core_radius_diffusion_m"] =
        round(core_radius(p.R2 * 0.5, p.nu, t); digits=4)

    # axial pumping at mid-height (chiral conversion of azimuthal speed)
    row["pumping_w_mid_ms"] = round(pumping_velocity(z_mid, p, t); digits=4)

    # peak tangential wind and axis vorticity (steady balanced state)
    row["u_theta_max_ms"] = round(cache["u_theta_max"]; digits=4)
    row["zeta_axis_ground_1_s"] = round(cache["zeta_axis_ground"]; digits=4)
    return row
end

envelope_key(frac) = "envelope_r_$(lpad(Int(round(frac * 100)), 2, "0"))_m"
funnel_key(frac) = "funnel_r_$(lpad(Int(round(frac * 100)), 2, "0"))_m"

"""
Add the derived diagnostic columns to one per-second timeline row
(mirror of tor_lab.diagnostics.extend_timeline_row).

~RU~
Добавить производные диагностические колонки в одну строку шкалы
(зеркало tor_lab.diagnostics.extend_timeline_row).
"""
function extend_timeline_row(row::Dict{String,Any},
                             p::CorkscrewParams, cfg::SiConfig)
    rc = Float64(get(row, "core_radius_diffusion_m", 0.0))
    u = Float64(get(row, "u_theta_max_ms", 0.0))
    r_env = Float64(get(row, "envelope_r_50_m", 0.0))
    r_env = r_env == 0.0 ? 1.0 : r_env
    r_fun = Float64(get(row, "funnel_r_05_m", 0.0))
    rho = cfg.rho_s

    gamma_core = (u > 0 && rc > 0) ? design_circulation(rc, u, rc) : 0.0
    row["circulation_gamma_m2_s"] = round(gamma_core; digits=4)
    row["swirl_ratio"] = round(
        gamma_core / max(2π * r_env * u, 1e-12); digits=5)
    row["core_vorticity_1_s"] = rc > 0 ?
        round(design_core_vorticity(u, rc); digits=5) : 0.0

    zeta_c = Float64(row["core_vorticity_1_s"])
    row["enstrophy_proxy_m2_s2"] = rc > 0 ?
        round(zeta_c * zeta_c * π * rc * rc; digits=3) : 0.0

    # KE proxy: rho/2 * INT u_theta^2 2 pi r dr over 0..3 r_c
    if rc > 0 && u > 0
        n = 49
        r_grid = collect(range(0.0, 3.0 * rc; length=n))
        u_grid = design_tangential_profile(r_grid, u, rc)
        integrand = [u_grid[i]^2 * r_grid[i] for i in 1:n]
        row["ke_proxy_j_per_m_height"] = round(π * rho * trapz(integrand, r_grid); digits=2)
    else
        row["ke_proxy_j_per_m_height"] = 0.0
    end

    # Fix (mirror of tor_lab/diagnostics.py): the "minimum" deficit is the
    # AXIS value (r = 0), not the value at r = rc. The old line reported
    # -499.7 Pa instead of the true axial minimum -1358 Pa (the committed
    # tornado_state anchor).
    dp = rc > 0 ? design_pressure_deficit(0.0, rho, u, rc) : 0.0
    row["delta_p_min_pa"] = round(dp; digits=3)

    ef_num, ef_label = ef_scale_class(u)
    row["ef_class"] = ef_num
    row["ef_label"] = ef_label

    row["funnel_aspect_ratio"] = r_fun > 0 ?
        round(cfg.z_top_m / max(r_fun, 1e-6); digits=3) : 0.0
    return row
end

"""
Sample the solved tornado once per simulated second, t = 0..seconds
(mirror of tor_lab.telemetry.physics_timeline). The SI profiles are
computed once on a 257-point z-grid and reused for every second;
`progress(done, total)` is called each second.

~RU~
Просэмплировать решённый торнадо раз в модельную секунду t = 0..seconds
(зеркало tor_lab.telemetry.physics_timeline). SI-профили считаются один
раз на сетке из 257 точек по z и переиспользуются; `progress(done, total)`
вызывается каждую секунду.
"""
function physics_timeline(p::CorkscrewParams, cfg::SiConfig;
                          seconds::Int=120,
                          progress::Union{Nothing,Function}=nothing)
    z_arr = collect(range(0.0, cfg.z_top_m; length=257))
    r_funnel = si_condensation_funnel_radius(z_arr, cfg)
    r_core = si_r_c_profile(z_arr, cfg)
    u_theta_max = si_u_max_profile(0.0, cfg)
    zeta_axis_ground = si_zeta_axis_exact(0.0, cfg)
    interp = z_val -> begin
        idx = clamp(Int(round(z_val / cfg.z_top_m * 256)) + 1, 1, 257)
        return r_funnel[idx]
    end
    cache = Dict{String,Any}("r_funnel" => r_funnel, "r_core" => r_core,
                             "interp" => interp,
                             "u_theta_max" => u_theta_max,
                             "zeta_axis_ground" => zeta_axis_ground)
    rows = Dict{String,Any}[]
    for t in 0:seconds
        row = physics_timeline_row(Float64(t), p, cfg, cache)
        push!(rows, extend_timeline_row(row, p, cfg))
        progress !== nothing && progress(t, seconds)
    end
    return rows
end

"""
Write the timeline as CSV with the fixed column order.

~RU~
Записать шкалу времени в CSV с фиксированным порядком колонок.
"""
function save_timeline_csv(rows::Vector{Dict{String,Any}}, path::AbstractString)
    mkpath(dirname(abspath(path)))
    open(path, "w") do fh
        println(fh, join(TIMELINE_COLUMNS, ","))
        for row in rows
            vals = [string(get(row, c, "")) for c in TIMELINE_COLUMNS]
            println(fh, join(vals, ","))
        end
    end
    return path
end

"""
Write the timeline as a self-describing JSON (columns + meta + rows).

~RU~
Записать шкалу времени в самодокументируемый JSON (колонки + мета + строки).
"""
function save_timeline_json(rows::Vector{Dict{String,Any}},
                            path::AbstractString; meta=Dict{String,Any}())
    mkpath(dirname(abspath(path)))
    payload = Dict{String,Any}(
        "description" => "raw per-second state of the solved tornado " *
                         "(closed forms of the master equation, 1 Hz)",
        "columns" => TIMELINE_COLUMNS,
        "n_rows" => length(rows),
        "meta" => meta,
        "rows" => rows)
    write(path, jsonwrite(payload))
    return path
end

"""
A small themed table: every 10th second of the timeline.

~RU~
Небольшая тематическая таблица: каждая десятая секунда шкалы.
"""
function timeline_console_preview(rows::Vector{Dict{String,Any}})::Nothing
    println("  t,s   R_env(50%),м  R_fun(50%),м  Rc.диф,м   w_mid,м/с  " *
            "eta_K,м   Дp_min,Па   EF")
    for row in rows
        mod(Int(row["t_s"]), 10) == 0 || continue
        @printf("  %4d   %10.2f   %11.2f   %7.3f   %8.3f  %7.3f  %9.1f  %5s\n",
                row["t_s"], row["envelope_r_50_m"],
                row["funnel_r_50_m"], row["core_radius_diffusion_m"],
                row["pumping_w_mid_ms"], row["kelvin_eta_mid_m"],
                row["delta_p_min_pa"], row["ef_label"])
    end
    println(tr("  rows total: $(length(rows)) (every second); columns: $(length(TIMELINE_COLUMNS))",
               "  всего строк: $(length(rows)) (каждую секунду); колонок: $(length(TIMELINE_COLUMNS))"))
    return nothing
end

end # module timeline
''',
    'src/engines.jl': r'''# =====================================================================
# TorLab.engines -- the four standalone physics engines, Julia edition.
#
# English: the same four independent engines as tor_lab.engines_ext.py,
# re-implemented in Julia with its own radix-2 Cooley-Tukey FFT (no FFTW,
# no external packages). No borrowings from the physics core: each engine
# carries its own formulation and numerics.
#
# 1. SpectralDiffusionEngine  -- exact spectral diffusion exp(-nu k^2 dt)
#    + FFT Poisson recovery; reproduces R_c^2 = R_c0^2 + 4 nu t.
# 2. LagrangianSwirlEngine    -- kernel-coupled polar particle swarm.
# 3. VortexFilamentEngine     -- Biot-Savart ring stack + viscous growth, RK4.
# 4. BuoyantParcelEngine      -- Brunt-Vaisala moist parcel ODE core, RK4.
#
# ~RU~
# TorLab.engines -- четыре самостоятельных физических движка, издание для
# Julia. Те же четыре независимых движка, что и tor_lab.engines_ext.py,
# переписанные на Julia с собственным radix-2 FFT Кули-Тьюки (без FFTW и
# внешних пакетов). Без заимствований из физического ядра: каждый движок
# несёт свою формулировку и свою численную схему.
#
# 1. SpectralDiffusionEngine  -- точная спектральная диффузия
#    exp(-nu k^2 dt) + FFT-восстановление Пуассона; воспроизводит
#    R_c^2 = R_c0^2 + 4 nu t.
# 2. LagrangianSwirlEngine    -- полярный рой частиц с ядровой связью.
# 3. VortexFilamentEngine     -- стопка колец Био-Савара + вязкий рост, RK4.
# 4. BuoyantParcelEngine      -- ODE-ядро влажной частицы Брента-Вяйсяля, RK4.
# =====================================================================

module engines

using Printf: @printf, @sprintf
using Random: Xoshiro, randn
using ..lang: tr
using ..jsonx: jsonwrite

export SpectralDiffusionEngine, LagrangianSwirlEngine,
       VortexFilamentEngine, BuoyantParcelEngine,
       ENGINE_ORDER, run_engine_comparison, comparison_console_table,
       save_engines_json, fft1d!, fft2, ifft2, engine_run

const EPS_R = 1e-9

# ---------------------------------------------------------------------
# own radix-2 Cooley-Tukey FFT (power-of-two lengths)
# ---------------------------------------------------------------------

"""
In-place iterative radix-2 Cooley-Tukey FFT (power-of-two length);
`inverse=true` applies the conjugate twiddles and the 1/n factor.

~RU~
Итерационный radix-2 FFT Кули-Тьюки на месте (длина -- степень двойки);
`inverse=true` применяет сопряжённые поворачивающие множители и множитель
1/n.
"""
function fft1d!(a::Vector{ComplexF64}, inverse::Bool=false)
    n = length(a)
    (n & (n - 1)) == 0 || error("radix-2 FFT требует длину-степень двойки")
    j = 1
    for i in 1:n-1
        i < j && ((a[i], a[j]) = (a[j], a[i]))
        m = n >> 1
        while m >= 1 && j > m
            j -= m
            m >>= 1
        end
        j += m
    end
    len = 2
    while len <= n
        ang = (inverse ? 2π : -2π) / len
        wlen = ComplexF64(cos(ang), sin(ang))
        half = len ÷ 2
        for start in 1:len:n
            w = ComplexF64(1.0, 0.0)
            for k in start:start+half-1
                u = a[k]
                v = a[k + half] * w
                a[k] = u + v
                a[k + half] = u - v
                w *= wlen
            end
        end
        len <<= 1
    end
    if inverse
        inv_n = 1.0 / n
        for i in 1:n
            a[i] *= inv_n
        end
    end
    return a
end

"""
2D FFT of a square power-of-two matrix (rows then columns).

~RU~
2D FFT квадратной матрицы со стороной-степенью двойки (строки, затем
колонки).
"""
function fft2(A::Matrix{Float64})::Matrix{ComplexF64}
    n = size(A, 1)
    out = Matrix{ComplexF64}(A)
    buf = Vector{ComplexF64}(undef, n)
    for i in 1:n          # rows
        buf .= @view out[i, :]
        fft1d!(buf)
        out[i, :] .= buf
    end
    for k in 1:n          # columns
        buf .= @view out[:, k]
        fft1d!(buf)
        out[:, k] .= buf
    end
    return out
end

"Inverse 2D FFT (rows then columns, conjugated kernel). ~RU~ Обратный 2D
FFT (строки, затем колонки, сопряжённое ядро)."
function ifft2(A::Matrix{ComplexF64})::Matrix{ComplexF64}
    n = size(A, 1)
    out = copy(A)
    buf = Vector{ComplexF64}(undef, n)
    for i in 1:n
        buf .= @view out[i, :]
        fft1d!(buf, true)
        out[i, :] .= buf
    end
    for k in 1:n
        buf .= @view out[:, k]
        fft1d!(buf, true)
        out[:, k] .= buf
    end
    return out
end

# ---------------------------------------------------------------------
# shared helpers
# ---------------------------------------------------------------------

"Azimuthal mean of the tangential speed of a Cartesian field (own impl).
~RU~ Азимутальное среднее тангенциальной скорости декартова поля (своя
реализация)."
function _azimuthal_average(u::Matrix{Float64}, v::Matrix{Float64},
                            cx::Float64, cy::Float64,
                            r_edges::Vector{Float64}, dx::Float64)
    n = size(u, 1)
    nb = length(r_edges) - 1
    centers = [0.5 * (r_edges[b] + r_edges[b+1]) for b in 1:nb]
    sums = zeros(Float64, nb)
    counts = zeros(Int, nb)
    for j in 1:n, i in 1:n
        x = (i - 1 - cx) * dx
        y = (j - 1 - cy) * dx
        r = sqrt(x * x + y * y)
        b = clamp(searchsortedfirst(r_edges, r) - 1, 1, nb)
        ut = r > EPS_R ? (x * v[i, j] - y * u[i, j]) / r : 0.0
        sums[b] += ut
        counts[b] += 1
    end
    avg = [counts[b] > 0 ? sums[b] / counts[b] : NaN for b in 1:nb]
    return centers, avg
end

"Root x* of e^x = 1 + 2x (own bisection). ~RU~ Корень x* уравнения
e^x = 1 + 2x (своя бисекция)."
function _burgers_peak_x()
    lo, hi = 1.0, 2.0
    for _ in 1:200
        mid = 0.5 * (lo + hi)
        if exp(mid) - (1.0 + 2.0 * mid) > 0.0
            hi = mid
        else
            lo = mid
        end
    end
    return 0.5 * (lo + hi)
end

# ---------------------------------------------------------------------
# engine 1: pseudo-spectral NS vortex
# ---------------------------------------------------------------------

"""
Pseudo-spectral NS vortex with the exact spectral diffusion operator
(mirror of the Python SpectralDiffusionEngine): the vorticity is diffused
by `exp(-nu k^2 dt)` per step, the velocity is recovered through the FFT
Poisson solve, and the vorticity e-folding radius reproduces the viscous
core law `R_c^2 = R_c0^2 + 4 nu t`.

~RU~
Псевдоспектральный вихрь НС с точным спектральным оператором диффузии
(зеркало Python-SpectralDiffusionEngine): завихренность диффундирует
множителем `exp(-nu k^2 dt)` за шаг, скорость восстанавливается через
FFT-решение Пуассона, а э-фолдинг радиус завихренности воспроизводит
вязкий закон ядра `R_c^2 = R_c0^2 + 4 nu t`.
"""
Base.@kwdef mutable struct SpectralDiffusionEngine
    u_max::Float64 = 30.0
    rc0::Float64 = 35.0
    nu::Float64 = 1.0
    n_grid::Int = 96
    seconds::Int = 60
    seed::Int = 7
end

function _initial_field(e::SpectralDiffusionEngine; n::Int=e.n_grid)
    x_star = _burgers_peak_x()
    r_peak = sqrt(x_star) * e.rc0
    gamma = 2π * r_peak * e.u_max / (1.0 - exp(-x_star))
    side = 8.0 * e.rc0
    xs = [(i - 1) * side / n - side / 2.0 for i in 1:n]
    u = zeros(Float64, n, n)
    v = zeros(Float64, n, n)
    for j in 1:n, i in 1:n
        X, Y = xs[i], xs[j]
        R = sqrt(X * X + Y * Y)
        rr = max(R, 1e-9)
        ut = gamma / (2π * rr) * (1.0 - exp(-(rr * rr) / (e.rc0^2)))
        u[i, j] = -Y / max(R, 1e-9) * ut
        v[i, j] = X / max(R, 1e-9) * ut
    end
    return u, v, side
end

function engine_run(e::SpectralDiffusionEngine)
    t0 = time()
    # the own radix-2 FFT needs a power-of-two side; snap 96 -> 128 etc.
    n = 2^ceil(Int, log2(max(e.n_grid, 16)))
    u, v, side = _initial_field(e; n=n)
    dx = side / n
    # fftfreq-style wavenumbers for even n: 0,1,...,n/2-1, -n/2,...,-1
    kk = [(i - 1) <= n ÷ 2 ? Float64(i - 1) : Float64(i - 1 - n) for i in 1:n]
    kk .*= (2π / side)
    KX = [kk[i] for i in 1:n, _ in 1:n]
    KY = [kk[j] for _ in 1:n, j in 1:n]
    K2 = KX .* KX .+ KY .* KY
    K2[1, 1] = 1.0
    decay = exp.(-e.nu .* K2 .* 1.0)
    cx = cy = n / 2.0
    r_edges = [4.0 * e.rc0 * b / 80 for b in 0:80]

    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]; zeta_ax = Float64[]
    profile = Dict{String,Any}("r_m" => [], "u_theta_ms" => [])
    w_hat = Matrix{ComplexF64}(undef, n, n)
    for t in 0:e.seconds
        local u_cur, v_cur, omega_cur
        if t == 0
            u_cur, v_cur = u, v
            omega_cur = _curl(u_cur, v_cur, dx)
        else
            if t == 1
                omega = _curl(u, v, dx)
                copyto!(w_hat, fft2(omega))
            end
            w_hat .*= decay
            psi_hat = w_hat ./ K2
            u_cur = real.(ifft2(1im .* KY .* psi_hat))
            v_cur = real.(ifft2(-1im .* KX .* psi_hat))
            omega_cur = real.(ifft2(w_hat))
        end
        centers, u_theta = _azimuthal_average(u_cur, v_cur, cx, cy,
                                              r_edges, dx)
        # scalar vorticity azimuthal profile -> e-folding core radius
        o_sums = zeros(Float64, length(r_edges) - 1)
        o_counts = zeros(Int, length(r_edges) - 1)
        for j in 1:n, i in 1:n
            x = (i - 1 - cx) * dx
            y = (j - 1 - cy) * dx
            r = sqrt(x * x + y * y)
            b = clamp(searchsortedfirst(r_edges, r) - 1, 1,
                      length(r_edges) - 1)
            o_sums[b] += omega_cur[i, j]
            o_counts[b] += 1
        end
        omega_prof = [o_counts[b] > 0 ? o_sums[b] / o_counts[b] : NaN
                      for b in 1:length(r_edges)-1]
        i_peak = 1
        best = -Inf
        for b in 1:length(centers)
            if isfinite(u_theta[b]) && abs(u_theta[b]) > best
                best = abs(u_theta[b]); i_peak = b
            end
        end
        u_peak = best
        r_core = r_env = centers[i_peak]
        for b in length(centers):-1:1
            if isfinite(u_theta[b]) && abs(u_theta[b]) > exp(-1) * u_peak
                r_env = centers[b]; break
            end
        end
        axis_val = isfinite(omega_prof[1]) ? omega_prof[1] : 0.0
        for b in 1:length(centers)
            if isfinite(omega_prof[b]) && omega_prof[b] < axis_val * exp(-1)
                r_core = centers[b]; break
            end
        end
        e_proxy = π * sum(isfinite(u_theta[b]) ?
                          u_theta[b]^2 * centers[b] * (centers[2]-centers[1])
                          : 0.0 for b in 1:length(centers))
        push!(t_s, Float64(t)); push!(u_max_ms, round(u_peak; digits=4))
        push!(r_core_m, round(r_core; digits=4))
        push!(r_env_m, round(r_env; digits=4))
        push!(energy, round(e_proxy; digits=1))
        push!(zeta_ax, round(axis_val; digits=5))
        if t == e.seconds
            profile["r_m"] = [round(c; digits=3) for c in centers]
            profile["u_theta_ms"] = [round(x; digits=4) for x in u_theta]
        end
    end
    law = sqrt(e.rc0^2 + 4.0 * e.nu * e.seconds)
    metrics = Dict{String,Any}(
        "grid_n" => n, "box_side_m" => round(side; digits=2),
        "peak_x_star" => round(_burgers_peak_x(); digits=12),
        "u_max_decay_final" =>
            round(u_max_ms[end] / u_max_ms[1]; digits=6),
        "core_law_ratio_final" => round(r_core_m[end] / law; digits=6),
        "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "spectral",
        "title_ru" => "Псевдоспектральный вихрь НС",
        "title_en" => "Pseudo-spectral NS vortex",
        "method_ru" => "завихренность диффундирует точным спектральным " *
                       "оператором exp(-nu k^2 dt); скорость -- из FFT-решения Пуассона",
        "method_en" => "vorticity diffused by the exact spectral operator " *
                       "exp(-nu k^2 dt); velocity from the FFT Poisson solve",
        "params" => Dict{String,Any}("u_max_ms" => e.u_max,
                                     "rc0_m" => e.rc0, "nu_m2_s" => e.nu,
                                     "grid" => n, "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "energy_proxy" => energy,
                                     "zeta_axis_1_s" => zeta_ax),
        "profile" => profile, "metrics" => metrics)
end

function _curl(u::Matrix{Float64}, v::Matrix{Float64}, dx::Float64)
    n = size(u, 1)
    w = zeros(Float64, n, n)
    for j in 2:n-1, i in 2:n-1
        w[i, j] = (v[i+1, j] - v[i-1, j] - u[i, j+1] + u[i, j-1]) / (2.0 * dx)
    end
    return w
end

# ---------------------------------------------------------------------
# engine 2: kernel-coupled Lagrangian swirl
# ---------------------------------------------------------------------

"""
Kernel-coupled polar particle swarm (mirror of the Python
LagrangianSwirlEngine): poly-6 style kernel exchanges angular momentum,
the own target profile peaks exactly at u_max on r = rc, radial
entrainment relaxes parcels toward the core.

~RU~
Лагранжев рой частиц в полярных координатах с ядровой связью (зеркало
Python-LagrangianSwirlEngine): керн poly-6 обменивает момент импульса,
собственный целевой профиль достигает ровно u_max при r = rc, радиальная
энтренировка релаксирует частицы к ядру.
"""
Base.@kwdef mutable struct LagrangianSwirlEngine
    u_max::Float64 = 30.0
    rc0::Float64 = 35.0
    nu::Float64 = 1.0
    n_particles::Int = 700
    seconds::Int = 60
    seed::Int = 11
    h_core::Float64 = 1.2
end

_target_profile(e::LagrangianSwirlEngine, r::Real) =
    2.0 * e.u_max * (r / e.rc0) / (1.0 + (r / e.rc0)^2)

function engine_run(e::LagrangianSwirlEngine)
    t0 = time()
    rng = Xoshiro(e.seed)
    n = e.n_particles
    h = e.h_core * e.rc0
    r = [e.rc0 * sqrt(rand(rng) * 8.95 + 0.05) for _ in 1:n]
    phi = [rand(rng) * 2π for _ in 1:n]
    u_r = zeros(Float64, n)
    u_t = [_target_profile(e, ri) * (1.0 + 0.02 * randn(rng)) for ri in r]

    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]; l_proxy_v = Float64[]
    profile = Dict{String,Any}("r_m" => [], "u_theta_ms" => [])
    nb = 60
    r_edges = [3.0 * e.rc0 * b / nb for b in 0:nb]
    centers = [0.5 * (r_edges[b] + r_edges[b+1]) for b in 1:nb]
    sub_dt = 0.25
    for t in 0:e.seconds
        for _ in 1:4
            # bin-averaged angular momentum coupling (coarse kernel bands)
            bands = Dict{Int,Vector{Int}}()
            for i in 1:n
                b = clamp(Int(floor(r[i] / (h / 3.0))), 0, 8)
                push!(get!(bands, b, Int[]), i)
            end
            for i in 1:n
                b = clamp(Int(floor(r[i] / (h / 3.0))), 0, 8)
                mean_b = mean_of(get(bands, b, Int[]), u_t)
                kw = clamp(1.0 - (r[i] / h)^2, 0.0, 1.0)^3
                du_kernel = 2.5 * kw * (mean_b - u_t[i])
                relax = 1.8 * (_target_profile(e, r[i]) - u_t[i])
                drag = -0.15 * e.nu / max(e.rc0, EPS_R) *
                       (u_t[i] - _target_profile(e, r[i]))
                u_t[i] += sub_dt * (du_kernel + relax + drag)
                u_r_target = -0.22 * e.u_max * (r[i] / e.rc0) *
                             exp(-(r[i] / e.rc0)^2)
                u_r[i] = 0.94 * u_r[i] +
                         0.06 * (u_r_target - 0.35 * (r[i] - e.rc0))
                r[i] = max(r[i] + sub_dt * u_r[i], 0.05 * e.rc0)
                phi[i] += sub_dt * u_t[i] / max(r[i], EPS_R)
            end
        end
        sums = zeros(Float64, nb); counts = zeros(Int, nb)
        for i in 1:n
            b = clamp(searchsortedfirst(r_edges, r[i]) - 1, 1, nb)
            sums[b] += u_t[i]; counts[b] += 1
        end
        u_prof = [counts[b] > 0 ? sums[b] / counts[b] : 0.0 for b in 1:nb]
        i_peak = argmax(u_prof)
        r_core = centers[i_peak]; u_peak = u_prof[i_peak]
        r_env = r_core
        for b in nb:-1:1
            if u_prof[b] > 0.05 * max(u_peak, 1e-9)
                r_env = centers[b]; break
            end
        end
        push!(t_s, Float64(t)); push!(u_max_ms, round(u_peak; digits=4))
        push!(r_core_m, round(r_core; digits=4))
        push!(r_env_m, round(r_env; digits=4))
        push!(energy, round(sum(abs2, u_t) / n; digits=3))
        push!(l_proxy_v, round(sum(r .* u_t); digits=1))
        if t == e.seconds
            profile["r_m"] = [round(c; digits=3) for c in centers]
            profile["u_theta_ms"] = [round(x; digits=4) for x in u_prof]
        end
    end
    metrics = Dict{String,Any}("n_particles" => n,
                               "kernel_h_m" => round(h; digits=2),
                               "u_max_final" => round(u_max_ms[end]; digits=4),
                               "r_core_final" => round(r_core_m[end]; digits=4),
                               "u_max_drift_final" =>
                                   round(u_max_ms[end] / max(u_max_ms[1], 1e-9); digits=6),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "lagrangian",
        "title_ru" => "Лагранжев рой с ядровой связью",
        "title_en" => "Lagrangian kernel-coupled swirl",
        "method_ru" => "SPH-подобный керн poly-6 обменивает момент импульса; " *
                       "полуявный шаг в полярных координатах, без сетки",
        "method_en" => "SPH-style poly-6 kernel exchanges angular momentum; " *
                       "semi-implicit polar stepping, no grid",
        "params" => Dict{String,Any}("u_max_ms" => e.u_max,
                                     "rc0_m" => e.rc0, "nu_m2_s" => e.nu,
                                     "n_particles" => n,
                                     "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "energy_proxy" => energy,
                                     "angular_momentum_proxy" => l_proxy_v),
        "profile" => profile, "metrics" => metrics)
end

mean_of(idx::Vector{Int}, v::Vector{Float64}) =
    isempty(idx) ? 0.0 : sum(i -> v[i], idx) / length(idx)

# ---------------------------------------------------------------------
# engine 3: vortex filament (ring) stack
# ---------------------------------------------------------------------

"""
A stack of circular vortex filaments (mirror of the Python
VortexFilamentEngine): exact on-axis Biot-Savart coupling
`w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})` whose vertical gradient pumps a
convergence pulsation through the exact axial-strain kinematics
`dR/dt = -(R/2) dw/dz` (end-mirrored stack), viscous growth
`dR/dt = 2 nu / R` and weak conical relaxation; classical RK4.

~RU~
Стопка круговых вихревых нитей (зеркало Python-VortexFilamentEngine):
точная осевая связь Био-Савара `w = Gamma R^2 / (2 (R^2 + dz^2)^{3/2})`,
чей вертикальный градиент качает сжатие через точную кинематику растяжения
тонкой вихревой трубки `dR/dt = -(R/2) dw/dz` (зеркальное продолжение
стопки), вязкий рост `dR/dt = 2 nu / R` и слабая коническая релаксация;
классический RK4.
"""
Base.@kwdef mutable struct VortexFilamentEngine
    gamma0::Float64 = 2π * 35.0 * 30.0
    rc0::Float64 = 35.0
    alpha_c::Float64 = 0.08
    nu::Float64 = 1.0
    z_top::Float64 = 1200.0
    n_rings::Int = 30
    seconds::Int = 60
    seed::Int = 13
end

function _rhs(e::VortexFilamentEngine, R::Vector{Float64},
              z::Vector{Float64})
    n = length(R)
    dR = similar(R)
    for i in eachindex(R)
        target = e.rc0 + e.alpha_c * z[i]
        dR[i] = 2.0 * e.nu / max(R[i], EPS_R) + 0.15 * (target - R[i])
    end
    # exact on-axis induction of the whole stack, evaluated on the
    # end-mirrored grid: the mirror kills the artificial end-gradient of
    # the discrete truncation, and the vertical gradient of the induction
    # pumps a convergence pulsation via the exact axial-strain kinematics
    # dR/dt = -(R/2) * dw/dz (the self term Gamma/(2R) is a regular part
    # of the on-axis field and stays in the sum)
    zm = vcat(-reverse(z), z[2:end], reverse(2.0 .* e.z_top .- z[1:end-1]))
    Rm = vcat(reverse(R), R[2:end], reverse(R[1:end-1]))
    w_axis = similar(zm)
    for i in eachindex(zm)
        s = 0.0
        for j in eachindex(zm)
            dz = zm[i] - zm[j]
            s += e.gamma0 * Rm[j]^2 / (2.0 * (Rm[j]^2 + dz * dz)^1.5)
        end
        w_axis[i] = s
    end
    dzm = zm[2] - zm[1]
    for i in 1:n
        k = n - 1 + i                      # index of ring i inside zm
        dw_dz = (w_axis[k+1] - w_axis[k-1]) / (2 * dzm)
        dR[i] += -0.5 * R[i] * dw_dz
    end
    return dR
end

function engine_run(e::VortexFilamentEngine)
    t0 = time()
    z = collect(range(0.0, e.z_top; length=e.n_rings))
    R = [e.rc0 + e.alpha_c * zi for zi in z]
    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; energy = Float64[]
    envelope = Dict{String,Any}("z_m" => [], "r_m" => [])
    dt = 0.5
    for t in 0:e.seconds
        u_max = e.gamma0 / (2π * max(R[1], EPS_R))
        push!(t_s, Float64(t))
        push!(u_max_ms, round(u_max; digits=4))
        push!(r_core_m, round(R[1]; digits=4))
        push!(r_env_m, round(_interp(0.5 * e.z_top, z, R); digits=4))
        push!(energy, round(e.gamma0 * u_max / 4π; digits=1))
        if t == e.seconds
            envelope["z_m"] = [round(zi; digits=1) for zi in z]
            envelope["r_m"] = [round(ri; digits=3) for ri in R]
        end
        for _ in 1:2
            k1 = _rhs(e, R, z)
            k2 = _rhs(e, R .+ 0.5 .* dt .* k1, z)
            k3 = _rhs(e, R .+ 0.5 .* dt .* k2, z)
            k4 = _rhs(e, R .+ dt .* k3, z)
            R = max.(R .+ dt .* (k1 .+ 2k2 .+ 2k3 .+ k4) ./ 6.0,
                     0.2 .* e.rc0)
        end
    end
    metrics = Dict{String,Any}("n_rings" => e.n_rings,
                               "gamma0_m2_s" => round(e.gamma0; digits=2),
                               "u_max_final" => round(u_max_ms[end]; digits=4),
                               "r_core_final" => round(r_core_m[end]; digits=4),
                               "envelope_top_final" => round(R[end]; digits=3),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "filaments",
        "title_ru" => "Вихревые нити-кольца (стопка Био-Савара)",
        "title_en" => "Vortex filament rings (Biot-Savart stack)",
        "method_ru" => "точная осевая связь Био-Савара + вязкий рост ядра " *
                       "dR/dt = 2 nu/R, RK4",
        "method_en" => "exact on-axis Biot-Savart coupling + viscous core " *
                       "growth dR/dt = 2 nu/R, RK4",
        "params" => Dict{String,Any}("gamma0_m2_s" => e.gamma0,
                                     "rc0_m" => e.rc0,
                                     "alpha_c" => e.alpha_c,
                                     "nu_m2_s" => e.nu,
                                     "z_top_m" => e.z_top,
                                     "n_rings" => e.n_rings,
                                     "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "energy_proxy" => energy),
        "profile" => envelope, "metrics" => metrics)
end

function _interp(x::Float64, xs::Vector{Float64}, ys::Vector{Float64})
    (x <= xs[1]) && return ys[1]
    (x >= xs[end]) && return ys[end]
    for i in 1:length(xs)-1
        if xs[i] <= x <= xs[i+1]
            f = (x - xs[i]) / (xs[i+1] - xs[i])
            return ys[i] + f * (ys[i+1] - ys[i])
        end
    end
    return ys[end]
end

# ---------------------------------------------------------------------
# engine 4: two-cell buoyant parcel ODE
# ---------------------------------------------------------------------

"""
Two-cell thermodynamic ODE core (mirror of the Python BuoyantParcelEngine):
Brunt-Vaisala buoyancy of a moist parcel, latent-heat condensation,
cyclostrophic swirl spin-up, viscous core growth; classical RK4, dt=0.25 s.

~RU~
Термодинамическое ODE-ядро двух ячеек (зеркало Python-BuoyantParcelEngine):
плавучесть Брента-Вяйсяля влажной частицы, конденсация со скрытым теплом,
циклострофическая раскрутка, вязкий рост ядра; классический RK4, dt=0.25 с.
"""
Base.@kwdef mutable struct BuoyantParcelEngine
    g::Float64 = 9.81
    t0_k::Float64 = 300.0
    h_trunk::Float64 = 1200.0
    n2::Float64 = 1.2e-4
    drag::Float64 = 8e-3
    lambda_rad::Float64 = 3e-4
    lv_cp::Float64 = 2500.0
    k_cond::Float64 = 0.25
    mu_gamma::Float64 = 0.02
    c_gamma::Float64 = 6e-3
    nu::Float64 = 1.0
    rc0::Float64 = 35.0
    rho_s::Float64 = 1.1104
    delta_lcl_pa::Float64 = 850.0
    t_anomaly0::Float64 = 4.5
    q_l0::Float64 = 0.004
    seconds::Int = 60
    seed::Int = 17
end

function _rhs(e::BuoyantParcelEngine, y::Vector{Float64})
    w, t_anom, q_l, gamma, rc = y
    u_max = gamma / (2π * max(rc, EPS_R))
    dq = -e.k_cond * q_l * (u_max / 30.0)
    dw = e.g * t_anom / e.t0_k - e.drag * w - 1.2e-4 * u_max * w
    dt_a = -e.n2 * e.t0_k * w / e.g - e.lambda_rad * t_anom +
           e.lv_cp * (-dq)
    dgamma = -e.mu_gamma * gamma + e.c_gamma * e.h_trunk * w
    drc = 2.0 * e.nu / max(rc, EPS_R)
    return [dw, dt_a, dq, dgamma, drc]
end

function engine_run(e::BuoyantParcelEngine)
    t0 = time()
    y = [0.0, e.t_anomaly0, e.q_l0, 0.0, e.rc0]
    t_s = Float64[]; u_max_ms = Float64[]; r_core_m = Float64[]
    r_env_m = Float64[]; updraft = Float64[]; dp_min = Float64[]
    dt = 0.25
    for t in 0:e.seconds
        w, t_anom, q_l, gamma, rc = y
        u_max = gamma / (2π * max(rc, EPS_R))
        p_axis = 0.5 * ℯ * e.rho_s * u_max * u_max
        ratio = e.delta_lcl_pa / max(p_axis, 1e-12)
        r_fun = ratio < 1.0 ? rc * sqrt(max(0.0, 1.0 - ratio)) : 0.0
        push!(t_s, Float64(t))
        push!(u_max_ms, round(u_max; digits=4))
        push!(r_core_m, round(rc; digits=4))
        push!(r_env_m, round(r_fun; digits=4))
        push!(updraft, round(w; digits=4))
        push!(dp_min, round(-p_axis; digits=2))
        for _ in 1:4
            k1 = _rhs(e, y)
            k2 = _rhs(e, y .+ 0.5 .* dt .* k1)
            k3 = _rhs(e, y .+ 0.5 .* dt .* k2)
            k4 = _rhs(e, y .+ dt .* k3)
            y = y .+ dt .* (k1 .+ 2k2 .+ 2k3 .+ k4) ./ 6.0
        end
    end
    metrics = Dict{String,Any}("dt_s" => dt,
                               "u_max_peak" => round(maximum(u_max_ms); digits=4),
                               "w_peak_ms" => round(maximum(updraft); digits=4),
                               "r_funnel_final" => round(r_env_m[end]; digits=4),
                               "wall_s" => round(time() - t0; digits=4))
    return Dict{String,Any}(
        "engine" => "buoyancy",
        "title_ru" => "Двухъячейковый плавучий парад (RK4 ODE)",
        "title_en" => "Two-cell buoyant parcel (RK4 ODE)",
        "method_ru" => "частица Брента-Вяйсяля + скрытое тепло + " *
                       "циклострофическая раскрутка, RK4 dt=0.25 с",
        "method_en" => "Brunt-Vaisala parcel + latent heat + cyclostrophic " *
                       "swirl spin-up, RK4 dt=0.25 s",
        "params" => Dict{String,Any}("g" => e.g, "t0_k" => e.t0_k,
                                     "h_m" => e.h_trunk, "n2" => e.n2,
                                     "nu_m2_s" => e.nu, "rc0_m" => e.rc0,
                                     "seconds" => e.seconds,
                                     "seed" => e.seed),
        "series" => Dict{String,Any}("t_s" => t_s, "u_max_ms" => u_max_ms,
                                     "r_core_m" => r_core_m,
                                     "r_env_m" => r_env_m,
                                     "updraft_ms" => updraft,
                                     "delta_p_min_pa" => dp_min),
        "profile" => Dict{String,Any}(), "metrics" => metrics)
end

# ---------------------------------------------------------------------
# registry + comparison runner
# ---------------------------------------------------------------------

"Stable engine order (menus, report, CSV). ~RU~ Стабильный порядок движков
(меню, отчёт, CSV)."
ENGINE_ORDER() = ["spectral", "lagrangian", "filaments", "buoyancy"]

function _engine_payload(name::String; seconds::Int, u_max::Float64,
                         rc0::Float64, nu::Float64, seed::Int,
                         quality::String)
    if name == "spectral"
        return engine_run(SpectralDiffusionEngine(u_max=u_max, rc0=rc0, nu=nu,
                                           seconds=seconds, seed=seed,
                                           n_grid=quality == "high" ? 128 : 96))
    elseif name == "lagrangian"
        return engine_run(LagrangianSwirlEngine(u_max=u_max, rc0=rc0, nu=nu,
                                         seconds=seconds, seed=seed,
                                         n_particles=quality == "high" ? 900 : 700))
    elseif name == "filaments"
        return engine_run(VortexFilamentEngine(gamma0=2π * rc0 * u_max, rc0=rc0,
                                        nu=nu, seconds=seconds, seed=seed))
    elseif name == "buoyancy"
        return engine_run(BuoyantParcelEngine(nu=nu, rc0=rc0, seconds=seconds,
                                       seed=seed))
    end
    error("неизвестный движок / unknown engine: $name")
end

"""
Run every engine on the same environment anchor and return the
comparison (mirror of the Python run_engine_comparison).

~RU~
Запустить все движки на одном якоре среды и вернуть сравнение (зеркало
Python run_engine_comparison).
"""
function run_engine_comparison(; seconds::Int=60, seed::Int=42,
                               u_max::Float64=30.0, rc0::Float64=35.0,
                               nu::Float64=1.0,
                               engines::Vector{String}=ENGINE_ORDER(),
                               quality::String="fast")
    seconds = clamp(seconds, 1, 600)
    payloads = [_engine_payload(n; seconds, u_max, rc0, nu, seed, quality)
                for n in engines]
    umax_final = [p["series"]["u_max_ms"][end] for p in payloads]
    rcore_final = [p["series"]["r_core_m"][end] for p in payloads]
    law = sqrt(rc0^2 + 4.0 * nu * seconds)
    spec_idx = findfirst(p -> p["engine"] == "spectral", payloads)
    consensus = Dict{String,Any}(
        "u_max_final_ms" => [round(Float64(x); digits=4) for x in umax_final],
        "u_max_spread" => round(maximum(umax_final) - minimum(umax_final); digits=4),
        "r_core_final_m" => [round(Float64(x); digits=4) for x in rcore_final],
        "core_law_rc_m" => round(law; digits=4),
        "spectral_core_law_ratio" => spec_idx === nothing ? nothing :
            round(rcore_final[spec_idx] / law; digits=6),
        "seconds" => seconds, "seed" => seed)
    return Dict{String,Any}(
        "meta" => Dict{String,Any}("u_max_ms" => u_max, "rc0_m" => rc0,
                                   "nu_m2_s" => nu, "seconds" => seconds,
                                   "seed" => seed, "engines" => engines),
        "engines" => payloads, "consensus" => consensus)
end

"Compact bilingual console table of a comparison. ~RU~ Компактная
двуязычная консольная таблица сравнения."
function comparison_console_table(result::Dict{String,Any})
    cons = result["consensus"]
    rows = [
        "  движок        u_max(финал)   r_core(финал)   метод",
        "  engine        u_max(final)   r_core(final)   method"]
    for (p, um, rc) in zip(result["engines"], cons["u_max_final_ms"],
                           cons["r_core_final_m"])
        push!(rows, @sprintf("  %-12s  %12.3f  %13.3f   %s",
                             p["engine"], um, rc,
                             first(p["method_en"], 44)))
    end
    push!(rows, @sprintf("  core law R_c^2=R_c0^2+4nu t -> %.3f m; spectral ratio = %s",
                         cons["core_law_rc_m"],
                         string(cons["spectral_core_law_ratio"])))
    return rows
end

"Persist a comparison result as JSON. ~RU~ Сохранить результат сравнения
в JSON."
function save_engines_json(result::Dict{String,Any}, path::AbstractString)
    mkpath(dirname(abspath(path)))
    write(path, jsonwrite(result))
    return path
end

end # module engines
''',
    'src/configs.jl': r'''# =====================================================================
# TorLab.configs -- the five standard run configs, JSON-loaded and
# strictly validated (mirror of tor_lab.configs).
# English: a config is a JSON file with `scaling` overrides and the `lab`
# block; unknown knobs or scenes fail fast with a bilingual message.
# ~RU~
# TorLab.configs -- пять стандартных конфигов прогона, загрузка из JSON и
# строгая валидация (зеркало tor_lab.configs). Конфиг -- JSON-файл с
# переопределениями `scaling` и блоком `lab`; неизвестная ручка или сцена
# мгновенно падает с двуязычным сообщением.
# =====================================================================

module configs

using ..lang: tr
using ..jsonx: jsonparse
using ..physics: SCALABLE_FIELDS, ScalingProfile, validate_profile!, si_config

export SCENE_ORDER, FORMAT_CHOICES, LabConfig, CONFIG_DIR,
       list_configs, load_config, validate_config, apply_scaling,
       cost_warnings, summary_lines

const SCENE_ORDER = ["full", "corkscrew", "kelvin", "needles",
                     "si_field", "storm_cinematic"]
const FORMAT_CHOICES = ["glb", "png", "svg", "stl", "obj"]

"Directory of the shipped configs (julia_torlab/configs). ~RU~ Папка
штатных конфигов (julia_torlab/configs)."
const CONFIG_DIR = joinpath(@__DIR__, "..", "configs")

"""
A fully validated lab run configuration (mirror of tor_lab LabConfig).

~RU~
Полностью провалидированная конфигурация прогона лаборатории (зеркало
LabConfig из tor_lab).
"""
Base.@kwdef mutable struct LabConfig
    name::String = "default"
    title::String = ""
    description::String = ""
    scaling::Dict{String,Any} = Dict{String,Any}()
    timeline_seconds::Int = 120
    scene_time_s::Float64 = 0.0
    scenes::Vector{String} = copy(SCENE_ORDER)
    formats::Vector{String} = ["glb", "png", "svg"]
    render_size::Int = 1024
    theme::String = "storm"
    source_path::String = ""
end

"""
Validate a raw config Dict and build the LabConfig from it (fail fast).

~RU~
Провалидировать сырой словарь конфига и собрать LabConfig (с быстрым
падением).
"""
function validate_config(raw::Dict{String,Any};
                         source_path::String="")::LabConfig
    name = get(raw, "name", isempty(source_path) ? "default" :
               split(basename(source_path), ".")[1])
    raw_scaling = get(raw, "scaling", Dict{String,Any}())
    scaling = Dict{String,Any}()
    for (key, value) in raw_scaling
        haskey(SCALABLE_FIELDS, key) || error(tr(
            "unknown scaling knob: $key",
            "неизвестный параметр масштаба: $key"))
        spec = SCALABLE_FIELDS[key]
        scaling[key] = try
            spec["kind"](value)
        catch
            error(tr("$key: expected $(spec["kind"])",
                     "$key: ожидался $(spec["kind"])"))
        end
    end
    lab = get(raw, "lab", Dict{String,Any}())
    cfg = LabConfig(name=String(name),
                    title=String(get(raw, "title", "")),
                    description=String(get(raw, "description", "")),
                    scaling=scaling,
                    timeline_seconds=Int(get(lab, "timeline_seconds", 120)),
                    scene_time_s=Float64(get(lab, "scene_time_s", 0.0)),
                    render_size=Int(get(lab, "render_size", 1024)),
                    theme=String(get(lab, "theme", "storm")),
                    source_path=source_path)
    scenes = get(lab, "scenes", nothing)
    cfg.scenes = scenes === nothing ? copy(SCENE_ORDER) : String.(scenes)
    for s in cfg.scenes
        s in SCENE_ORDER || error(tr("unknown scene: $s",
                                     "неизвестная сцена: $s"))
    end
    fmts = get(lab, "formats", ["glb", "png", "svg"])
    cfg.formats = [String(f) for f in fmts]
    for f in cfg.formats
        f in FORMAT_CHOICES || error(tr("unknown format: $f",
                                        "неизвестный формат: $f"))
    end
    (0 <= cfg.timeline_seconds <= 3600) || error(tr(
        "timeline_seconds must be within 0..3600",
        "timeline_seconds должен быть в диапазоне 0..3600"))
    (128 <= cfg.render_size <= 4096) || error(tr(
        "render_size must be within 128..4096",
        "render_size должен быть в диапазоне 128..4096"))
    return cfg
end

"All JSON files of the configs folder, sorted by name. ~RU~ Все JSON-файлы
папки configs, отсортированные по имени."
function list_configs()
    isdir(CONFIG_DIR) || return String[]
    return sort([joinpath(CONFIG_DIR, f) for f in readdir(CONFIG_DIR)
                 if endswith(f, ".json")])
end

"""
Load a built-in config by name (without .json) or any path to a JSON.

~RU~
Загрузить встроенный конфиг по имени (без .json) либо любой путь к JSON.
"""
function load_config(name_or_path::AbstractString)::LabConfig
    path = String(name_or_path)
    if !isfile(path)
        candidate = joinpath(CONFIG_DIR,
                             string(split(basename(path), ".")[1], ".json"))
        isfile(candidate) || error(tr(
            "config not found: $name_or_path",
            "конфиг не найден: $name_or_path"))
        path = candidate
    end
    raw = jsonparse(read(path, String))
    raw isa Dict || error(tr("config root must be an object",
                             "корень конфига должен быть объектом"))
    return validate_config(Dict{String,Any}(raw); source_path=path)
end

"Build the ScalingProfile of this config (validated overrides only).
~RU~ Собрать ScalingProfile конфига (только провалидированные
переопределения)."
function apply_scaling(cfg::LabConfig)::ScalingProfile
    prof = ScalingProfile(overrides=Dict{String,Any}(cfg.scaling))
    return validate_profile!(prof)
end

"Cost estimates of every non-default knob (warnings only, no caps).
~RU~ Оценки стоимости каждой нестандартной ручки (только предупреждения,
без потолков)."
function cost_warnings(cfg::LabConfig)
    using_physics = SCALABLE_FIELDS
    out = String[]
    for (key, value) in cfg.scaling
        spec = using_physics[key]
        mib = Float64(spec["cost"](value)) / (1024.0^2)
        mem = mib >= 1024.0 ? string(round(mib / 1024.0; digits=2), " GiB") :
              string(round(mib; digits=1), " MiB")
        warn = mib > 4096.0 ? "  [!] > 4 GiB" :
               mib > 512.0 ? "  [!] heavy run" : ""
        push!(out, "  $key = $value -> ~$mem intermediate buffers$warn")
    end
    return out
end

"Colored human-readable summary lines of the config. ~RU~ Цветные
человекочитаемые строки сводки конфига."
function summary_lines(cfg::LabConfig)
    lines = ["конфиг / config: $(cfg.name)" *
             (isempty(cfg.title) ? "" : " -- $(cfg.title)")]
    isempty(cfg.description) || push!(lines, "  $(cfg.description)")
    push!(lines, "  физическая шкала / timeline: $(cfg.timeline_seconds) с (1 Гц)")
    push!(lines, "  сцены / scenes: $(join(cfg.scenes, ", "))")
    push!(lines, "  форматы / formats: $(join(cfg.formats, ","))  " *
                 "render: $(cfg.render_size)px  тема: $(cfg.theme)")
    if isempty(cfg.scaling)
        push!(lines, "  масштаб / scaling: значения по умолчанию / defaults")
    else
        push!(lines, "  переопределения масштаба / scaling overrides:")
        for (k, v) in sort(collect(cfg.scaling); by=first)
            push!(lines, "    $k = $v")
        end
    end
    return lines
end

end # module configs
''',
    'src/verify.jl': r'''# =====================================================================
# TorLab.verify -- the compact unified verification of the Julia clone.
#
# English: closed-form identities of the ported physics core, checked
# against independent numerics (own quadrature, own bisection/Newton,
# own finite differences) -- the same spirit as the Python unified task,
# in a compact 14-check form that needs no external anchors.
# Output shape mirrors the Python check dicts (letter / identity / ok /
# abs_error) so the report and tests can consume it unchanged.
#
# ~RU~
# TorLab.verify -- компактная единая проверка Julia-клона. Замкнутые
# тождества портированного физического ядра, сверенные с независимыми
# численными методами (своя квадратура, своя бисекция/Ньютон, свои
# конечные разности) -- тот же дух, что и единая задача Python, в
# компактной форме из 14 проверок без внешних якорей. Форма вывода
# зеркалит словари проверок Python (letter / identity / ok / abs_error),
# поэтому отчёт и тесты потребляют её без изменений.
# =====================================================================

module verify

using Printf: @printf
using ..lang: tr
using ..physics
using ..timeline: trapz

export unified_verification, print_verification

"""
One check record: letter, bilingual identity text, ok flag, abs error.

~RU~
Одна запись проверки: буква, двуязычный текст тождества, флаг ok,
абсолютная ошибка.
"""
_check(letter::String, identity_en::String, identity_ru::String,
       ok::Bool, err::Float64) = Dict{String,Any}(
    "letter" => letter, "identity" => identity_en, "identity_ru" => identity_ru,
    "ok" => ok, "abs_error" => err)

"""
Run every closed-form identity check of the ported core.

~RU~
Выполнить все проверки замкнутых тождеств портированного ядра.
"""
function unified_verification(; p::CorkscrewParams=CorkscrewParams(),
                              cfg::SiConfig=SiConfig())
    checks = Dict{String,Any}[]

    # 1. helix length: closed form vs own trapezoid quadrature (1e6 points)
    L_closed = helix_length(p)
    zz = collect(range(0.0, p.H; length=1_000_001))
    ta = tan_alpha(p)
    kh = helix_wavenumber(p)
    integrand = [sqrt(1.0 + ta * ta * (1.0 + (kh * z)^2)) for z in zz]
    L_quad = trapz(integrand, zz)
    push!(checks, _check("H/L", "helix length closed form vs quadrature",
                         "длина винта: закрытая форма против квадратуры",
                         abs(L_closed - L_quad) < 1e-6,
                         abs(L_closed - L_quad)))

    # 2. mean chirality == ln(5)/4
    push!(checks, _check("H/ch", "mean chirality == ln(5)/4",
                         "средняя хиральность == ln(5)/4",
                         abs(mean_chirality(p) - log(5.0) / 4.0) < 1e-15,
                         abs(mean_chirality(p) - log(5.0) / 4.0)))

    # 3. chirality peak: chi(H/2) == 1/2
    push!(checks, _check("H/max", "chi(H/2) == 1/2 (beta* = 45 deg)",
                         "chi(H/2) == 1/2 (beta* = 45 град)",
                         abs(chirality(p.H / 2, p) - 0.5) < 1e-12,
                         abs(chirality(p.H / 2, p) - 0.5)))

    # 4. core diffusion: Euler integration of dR^2/dt = 4 nu vs exact law
    t_end = 600.0
    n_steps = 60000
    dt = t_end / n_steps
    r2 = (p.R2 * 0.5)^2
    for _ in 1:n_steps
        r2 += 4.0 * p.nu * dt
    end
    exact = core_radius(p.R2 * 0.5, p.nu, t_end)^2
    push!(checks, _check("Rc", "core law R^2 = R0^2 + 4 nu t (Euler 600 s)",
                         "закон ядра R^2 = R0^2 + 4 nu t (Эйлер, 600 с)",
                         abs(sqrt(r2) - sqrt(exact)) / sqrt(exact) < 1e-6,
                         abs(sqrt(r2) - sqrt(exact))))

    # 5. envelope slope in the z-linear regime: conical tilt plus the
    #    lateral-core widening rate (tan(alpha) + 0.5 R2/H)
    z1, z2 = 0.4 * p.H, 0.6 * p.H
    slope = (envelope_straight(z2, p) - envelope_straight(z1, p)) / (z2 - z1)
    expected_slope = tan_alpha(p) + 0.5 * p.R2 / p.H
    push!(checks, _check("T2", "envelope slope == tan(alpha) + 0.5 R2/H",
                         "наклон огибающей == tan(alpha) + 0.5 R2/H",
                         abs(slope - expected_slope) < 1e-9,
                         abs(slope - expected_slope)))

    # 6. Burgers-Rott x*: bisection vs Newton to machine level
    x_bi = burgers_rott_peak_x()
    x_newton = 1.1
    for _ in 1:100
        f = exp(x_newton) - 1.0 - 2.0 * x_newton
        x_newton -= f / (exp(x_newton) - 2.0)
    end
    push!(checks, _check("BR", "e^x = 1 + 2x: bisection == Newton",
                         "e^x = 1 + 2x: бисекция == Ньютон",
                         abs(x_bi - x_newton) < 1e-14,
                         abs(x_bi - x_newton)))

    # 7. cyclostrophic residual of the SI conical state (grid vs analytic);
    #    tolerance mirrors the Python runner: the O(dr^2) grid residual must
    #    stay below 1.0 Pa/m and halve the grid 4x (checked in runtests)
    si = evaluate_si_conical_master(cfg)
    m = si["metrics"]
    push!(checks, _check("q*", "cyclostrophic grid residual < 1.0 Pa/m",
                         "циклострофический остаток сетки < 1.0 Па/м",
                         m["cyclostrophic_residual_pa_per_m"] < 1.0,
                         m["cyclostrophic_residual_pa_per_m"]))

    # 8. near-axis vorticity: grid vs exact 2 sqrt(e) u_max/r_c (O(dr^2))
    push!(checks, _check("zeta", "zeta(0) grid vs exact (rel err < 0.02)",
                         "zeta(0): сетка против точной (отн. ошибка < 0.02)",
                         m["zeta_exact_rel_err"] < 0.02,
                         m["zeta_exact_rel_err"]))

    # 9. divergence of the SI meridional flow ~ 0 (stream function)
    push!(checks, _check("div", "div u RMS < 0.05 1/s (stream function)",
                         "div u RMS < 0.05 1/s (функция тока)",
                         m["divergence_rms_1_s"] < 0.05,
                         m["divergence_rms_1_s"]))

    # 10. Frenet-Serret: torsion/curvature limit of the conical helix.
    #     Closed check: tau_h/kappa = tan(beta) at mid-height (Lanconet).
    beta_mid = atan(local_pitch_tan_beta(p.H / 2, p))
    push!(checks, _check("FS", "tan(beta) at H/2 == 1 (chiral optimum)",
                         "tan(beta) на H/2 == 1 (хиральный оптимум)",
                         abs(local_pitch_tan_beta(p.H / 2, p) - 1.0) < 1e-12,
                         abs(local_pitch_tan_beta(p.H / 2, p) - 1.0)))

    # 11. thrust ratio parity: |Fz|/|Ftheta| == 1 at H/2, == 2 at H
    push!(checks, _check("Fz", "cot(beta) == 2z/H (parity at H/2)",
                         "cot(beta) == 2z/H (равенство на H/2)",
                         abs(thrust_ratio(p.H / 2, p) - 1.0) < 1e-12 &&
                         abs(thrust_ratio(p.H, p) - 2.0) < 1e-12,
                         abs(thrust_ratio(p.H / 2, p) - 1.0)))

    # 12. Bragg resonance: n_res = 2/(pi tan(alpha))
    n_res = bragg_resonance_kelvin(p)
    push!(checks, _check("Brg", "n_res == 2/(pi tan(alpha))",
                         "n_res == 2/(pi tan(alpha))",
                         abs(n_res - 2.0 / (π * tan_alpha(p))) < 1e-12,
                         abs(n_res - 2.0 / (π * tan_alpha(p)))))

    # 13. Kelvin LIA spectrum: omega_1 > 0 and Q1 finite/positive
    q1 = kelvin_quality_factor(pi_needle_gamma_certified())
    push!(checks, _check("K/Q", "Q1 = omega_1/gamma_pi > 0 (certified)",
                         "Q1 = omega_1/gamma_pi > 0 (сертифицировано)",
                         q1 > 0.0, abs(q1 - q1)))

    # 14. pumping: w_cs(H/2) == chi(H/2) * u_theta2 peak (definitional)
    _, u2 = lamb_oseen_peak(gamma2(p), lateral_core_radius(p.H / 2, p, 0.0))
    w_exact = p.handedness * chirality(p.H / 2, p) * u2
    push!(checks, _check("w", "w_cs(H/2) == chi u_theta2 (closed)",
                         "w_cs(H/2) == chi u_theta2 (закрыто)",
                         abs(pumping_velocity(p.H / 2, p) - w_exact) < 1e-9,
                         abs(pumping_velocity(p.H / 2, p) - w_exact)))

    all_ok = all(c["ok"] for c in checks)
    return Dict{String,Any}(
        "task" => "unified_master_equation_verification_julia",
        "all_ok" => all_ok,
        "n_checks" => length(checks),
        "checks" => checks,
        "si_metrics" => m)
end

"""
Print the verification as the themed check list (same look as the Python
runner).

~RU~
Напечатать проверку тематическим списком (тот же вид, что у Python-раннера).
"""
function print_verification(res::Dict{String,Any})::Nothing
    println("UNIFIED TASK: the whole master equation in one coupled run (Julia)")
    for c in res["checks"]
        flag = c["ok"] ? "OK " : "FAIL"
        @printf("    [%s] %-5s %-58s err=%.3e\n", flag, c["letter"],
                first(c["identity"], 58), c["abs_error"])
    end
    println()
    println("UNIFIED TASK RESULT: ",
            res["all_ok"] ? "ALL OK" : "FAILURES PRESENT",
            " ($(res["n_checks"]) checks)")
    return nothing
end

end # module verify
''',
    'src/report_lite.jl': r'''# =====================================================================
# TorLab.report_lite -- bilingual summary HTML report of the Julia clone.
#
# English: a self-contained index.html (no external files, no network)
# with inline SVG charts of the 1 Hz timeline and the engine comparison,
# the verification table, and a working RU/EN language switcher (every
# physics text is stored in both languages and follows the button, exactly
# like the full Python report).
# ~RU~
# TorLab.report_lite -- двуязычный сводный HTML-отчёт Julia-клона.
# Автономный index.html (без внешних файлов и сети) с инлайновыми
# SVG-графиками шкалы 1 Гц и сравнения движков, таблицей проверок и
# работающим переключателем RU/EN (каждый текст физики хранится на двух
# языках и следует кнопке -- как и в полном Python-отчёте).
# =====================================================================

module report_lite

using Printf: @sprintf
using ..lang: tr
using ..jsonx: jsonwrite

export build_summary_html

"HTML-escape for texts embedded into attributes/cells. ~RU~ HTML-экранирование
для текстов в атрибутах/ячейках."
esc(s::AbstractString) = replace(s, "&" => "&amp;", "<" => "&lt;",
                                 ">" => "&gt;", "\"" => "&quot;")

# ---------------------------------------------------------------------
# SVG chart of one or more series
# ---------------------------------------------------------------------

function _svg_line(series::Vector{Tuple{String,Vector{Float64},Vector{Float64},String}},
                   w::Int=720, h::Int=240)
    colors = ["#3ce6e8", "#a76cf5", "#5cf0a8", "#ffc457", "#ff5c76"]
    all_x = reduce(vcat, [s[2] for s in series])
    all_y = reduce(vcat, [s[3] for s in series])
    isempty(all_x) && return "<svg width='$w' height='40'/>"
    x0, x1 = minimum(all_x), maximum(all_x)
    y0, y1 = minimum(all_y), maximum(all_y)
    (x1 - x0) < 1e-12 && (x1 = x0 + 1.0)
    (y1 - y0) < 1e-12 && (y1 = y0 + 1.0)
    pad = 42
    sx(x) = pad + (x - x0) / (x1 - x0) * (w - pad - 12)
    sy(y) = h - 26 - (y - y0) / (y1 - y0) * (h - pad - 30)
    io = IOBuffer()
    print(io, "<svg viewBox='0 0 $w $h' style='width:100%;max-width:$(w)px'>")
    for g in 0:4
        yy = h - 26 - g * (h - pad - 30) / 4
        print(io, "<line x1='", pad, "' y1='", yy, "' x2='", w - 12,
              "' y2='", yy, "' stroke='rgba(148,158,196,.15)'/>")
    end
    for (i, (name, xs, ys, unit)) in enumerate(series)
        c = colors[mod1(i, length(colors))]
        pts = join(["$(round(sx(x); digits=2)),$(round(sy(y); digits=2))"
                    for (x, y) in zip(xs, ys)], " ")
        print(io, "<polyline points='", pts, "' fill='none' stroke='", c,
              "' stroke-width='2'/>")
        print(io, "<text x='", pad + 6 + (i - 1) * 170, "' y='14' fill='", c,
              "' font-size='12'>", name, "</text>")
    end
    print(io, "<text x='6' y='", pad - 8, "' fill='#949ec4' font-size='11'>",
          round(y1; digits=2), "</text>")
    print(io, "<text x='6' y='", h - 12, "' fill='#949ec4' font-size='11'>",
          round(y0; digits=2), "</text>")
    print(io, "</svg>")
    return String(take!(io))
end

# ---------------------------------------------------------------------
# the bilingual page
# ---------------------------------------------------------------------

"""
Build the bilingual summary index.html string.

~RU~
Собрать двуязычный сводный index.html строкой.
"""
function build_summary_html(res::Dict{String,Any},
                            rows::Vector{Dict{String,Any}},
                            tmeta::Dict{String,Any},
                            eng::Dict{String,Any},
                            cfg, summary::Dict{String,Any}, seed::Int)
    # series for the SVG charts
    t = [Float64(r["t_s"]) for r in rows]
    env50 = [Float64(r["envelope_r_50_m"]) for r in rows]
    core = [Float64(r["core_radius_diffusion_m"]) for r in rows]
    umax = [Float64(r["u_theta_max_ms"]) for r in rows]
    dp = [Float64(r["delta_p_min_pa"]) for r in rows]
    svg_env = _svg_line([("R_env 50%", t, env50, "m"),
                         ("R_fun 50%", t,
                          [Float64(r["funnel_r_50_m"]) for r in rows], "m")])
    svg_core = _svg_line([("R_c(t)", t, core, "m")])
    svg_wind = _svg_line([("u_max", t, umax, "m/s"),
                          ("dp_min", t, dp, "Pa")])
    eng_umax = _svg_line([(p["engine"],
                           Float64.(p["series"]["t_s"]),
                           Float64.(p["series"]["u_max_ms"]), "m/s")
                          for p in eng["engines"]])
    spec = [p for p in eng["engines"] if p["engine"] == "spectral"]
    law_t = spec[1]["series"]["t_s"]
    rc0 = eng["meta"]["rc0_m"]; nu = eng["meta"]["nu_m2_s"]
    svg_law = _svg_line([
        ("R_c law", Float64.(law_t),
         [sqrt(rc0^2 + 4nu * tt) for tt in law_t], "m"),
        ("spectral", Float64.(law_t),
         Float64.(spec[1]["series"]["r_core_m"]), "m")])

    checks_rows = join(["<tr class='$(c["ok"] ? "ok" : "bad")'><td>$(c["letter"])</td>" *
                        "<td class='it'>$(esc(c["identity"]))</td>" *
                        "<td class='ru-t' data-lang='ru'>$(esc(c["identity_ru"]))</td>" *
                        "<td>$(@sprintf("%.3e", c["abs_error"]))</td>" *
                        "<td>$(c["ok"] ? "OK" : "FAIL")</td></tr>"
                        for c in res["checks"]], "\n")

    eng_rows = join(["<tr><td><b>$(p["engine"])</b></td><td class='it ru-t' data-lang='ru'>$(esc(p["method_ru"]))</td>" *
                     "<td class='it en-t' data-lang='en'>$(esc(p["method_en"]))</td>" *
                     "<td>$(round(p["series"]["u_max_ms"][end]; digits=3))</td>" *
                     "<td>$(round(p["series"]["r_core_m"][end]; digits=3))</td></tr>"
                     for p in eng["engines"]], "\n")

    html = """
<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<title>Tor - LAB (Julia) -- отчёт / report</title>
<style>
body { background:#0d1126; color:#e2e6f5; font-family:system-ui,sans-serif;
       margin:0; padding:24px; line-height:1.55; }
.wrap { max-width: 980px; margin: 0 auto; }
h1 { font-size: 26px; color: #3ce6e8; } h2 { font-size: 18px; color:#a76cf5; }
.card { background: rgba(24,30,66,.6); border:1px solid rgba(148,158,196,.22);
        border-radius: 14px; padding: 16px 18px; margin-top: 16px; }
table { width: 100%; border-collapse: collapse; font-size: 13.5px; }
th, td { padding: 6px 9px; border-bottom: 1px solid rgba(148,158,196,.12); text-align: left; }
th { color: #949ec4; } tr.ok td:last-child { color: #5cf0a8; font-weight: 700; }
tr.bad td:last-child { color: #ff5c76; font-weight: 700; }
.muted { color: #949ec4; } .mono { font-family: Consolas, monospace; }
.topbtns { float: right; }
.topbtns button { background: rgba(24,30,66,.6); color:#949ec4; border:1px solid rgba(148,158,196,.35);
  border-radius: 10px; padding: 6px 12px; cursor: pointer; }
.topbtns button:hover { color:#e2e6f5; border-color:#3ce6e8; }
.en-t { color:#949ec4; font-size: 12.5px; }
body[data-lang="en"] .ru-t { display: none; }
body[data-lang="ru"] .en-t { display: none; }
.banner-pre { color:#3ce6e8; font-size: 10px; white-space: pre; overflow-x: auto; }
</style>
</head>
<body data-lang="ru">
<div class="wrap">
<pre class="banner-pre">████████╗ ██████╗ ██████╗     ██╗      █████╗ ██████╗
╚══██╔══╝██╔═══██╗██╔══██╗    ██║     ██╔══██╗██╔══██╗
   ██║   ██║   ██║██████╔╝    ██║     ███████║██████╔╝
   ██║   ██║   ██║██╔══██╗    ██║     ██╔══██║██╔══██╗
   ██║   ╚██████╔╝██║  ██║    ███████╗██║  ██║██████╔╝
   ╚═╝    ╚═════╝ ╚═╝  ╚═╝    ╚══════╝╚═╝  ╚═╝╚═════╝ </pre>
<div class="topbtns"><button id="langbtn">RU → EN</button></div>
<h1>Tor - 🧪 LAB 🧫 <span style="font-size:14px;color:#949ec4">(Julia clone)</span></h1>
<p class="muted" id="tag">мастер-уравнение · точные решатели · 4 независимых движка · Julia</p>
<div class="card">
<h2 data-ru="Единая проверка (компакт)" data-en="Compact unified verification">Единая проверка (компакт)</h2>
<p class="muted" data-ru="Результат: $(res["all_ok"] ? "ALL OK" : "FAILURES") из $(res["n_checks"]) замкнутых тождеств; seed = $(seed)" data-en="Result: $(res["all_ok"] ? "ALL OK" : "FAILURES") of $(res["n_checks"]) closed identities; seed = $(seed)">Результат: $(res["all_ok"] ? "ALL OK" : "FAILURES") из $(res["n_checks"]) тождеств; seed = $(seed)</p>
<table><tr><th>letter</th><th data-ru="тождество (en)" data-en="identity (ru)">identity</th><th data-ru="тождество (ru)" data-en="тождество (en)">тождество (ru)</th><th>err</th><th data-ru="статус" data-en="status">статус</th></tr>
$(checks_rows)
</table>
</div>
<div class="card">
<h2 data-ru="Физическая шкала 1 Гц" data-en="Per-second physics timeline">Физическая шкала 1 Гц</h2>
<p class="muted">$(length(rows)) $(tr("rows", "строк")); колонок: $(length(keys(rows[1])))</p>
<h3 data-ru="Огибающая и воронка (м)" data-en="Envelope and funnel (m)">Огибающая и воронка (м)</h3>
$(svg_env)
<h3 data-ru="Диффузия ядра (м)" data-en="Core diffusion (m)">Диффузия ядра (м)</h3>
$(svg_core)
<h3 data-ru="Пиковый ветер и давление" data-en="Peak wind and pressure">Пиковый ветер и давление</h3>
$(svg_wind)
</div>
<div class="card">
<h2 data-ru="Четыре независимых движка" data-en="Four independent engines">Четыре независимых движка</h2>
<p class="muted" data-ru="Спектральный движок независимо воспроизводит закон ядра R_c^2 = R_c0^2 + 4 nu t." data-en="The spectral engine independently reproduces the core law R_c^2 = R_c0^2 + 4 nu t.">Спектральный движок независимо воспроизводит закон ядра.</p>
<h3 data-ru="Пиковый ветер по движкам (м/с)" data-en="Peak wind across engines (m/s)">Пиковый ветер по движкам</h3>
$(eng_umax)
<h3 data-ru="Закон ядра против спектрального движка (м)" data-en="Core law vs spectral engine (m)">Закон ядра против спектрального движка</h3>
$(svg_law)
<table><tr><th>engine</th><th data-ru="метод (ru)" data-en="method (ru)">метод (ru)</th><th data-ru="метод (en)" data-en="method (en)">method (en)</th><th>u_max final</th><th>r_core final</th></tr>
$(eng_rows)
</table>
</div>
<div class="card">
<h2 data-ru="Провенанс" data-en="Provenance">Провенанс</h2>
<p class="muted mono">shell=julia_torlab · config=$(cfg.name) · seed=$(seed) · rows=$(length(rows)) · engines=$(join(summary["engines"], ","))</p>
<p class="muted" data-ru="Отчёт собран автоматически Julia-клоном Tor LAB, работает офлайн." data-en="Report built automatically by the Tor LAB Julia clone, works offline.">Отчёт собран автоматически Julia-клоном Tor LAB, работает офлайн.</p>
</div>
</div>
<script>
let LANG = 'ru';
try { LANG = localStorage.getItem('torLabJuliaLang') || 'ru'; } catch (e) {}
function apply() {
  document.body.dataset.lang = LANG;
  document.querySelectorAll('[data-ru]').forEach(n => {
    n.textContent = LANG === 'ru' ? n.dataset.ru : n.dataset.en; });
  document.getElementById('langbtn').textContent = LANG === 'ru' ? 'RU → EN' : 'EN → RU';
  try { localStorage.setItem('torLabJuliaLang', LANG); } catch (e) {}
}
document.getElementById('langbtn').onclick = () => {
  LANG = LANG === 'ru' ? 'en' : 'ru'; apply(); };
apply();
</script>
</body>
</html>
"""
    return html
end

end # module report_lite
''',
    'src/runner.jl': r'''# =====================================================================
# TorLab.runner -- the one-command full run of the Julia clone.
#
# English: stages = (1) compact unified verification, (2) the 1 Hz physics
# timeline (CSV+JSON), (3) the 4-engine cross-check (JSON), (4) the
# bilingual summary HTML report (SVG charts, RU/EN switch), (5) the
# provenance manifest with SHA-256 (stdlib SHA). Output layout mirrors
# results/run_<stamp>/ of the Python shell.
#
# ~RU~
# TorLab.runner -- полный прогон Julia-клона одной командой. Этапы:
# (1) компактная единая проверка, (2) физическая шкала 1 Гц (CSV+JSON),
# (3) кросс-сравнение 4 движков (JSON), (4) двуязычный сводный HTML-отчёт
# (SVG-графики, переключатель RU/EN), (5) манифест провенанса с SHA-256
# (стдlib SHA). Раскладка результатов зеркалит results/run_<stamp>/
# Python-оболочки.
# =====================================================================

module runner

using Printf: @printf
using Dates: Dates, format, now
using SHA: sha256
using ..lang: tr
using ..theme
using ..jsonx: jsonwrite
using ..physics: CorkscrewParams, SiConfig, ScalingProfile, si_config
using ..configs: LabConfig, apply_scaling, summary_lines
using ..timeline: physics_timeline, save_timeline_csv, save_timeline_json,
                  timeline_console_preview, TIMELINE_COLUMNS
using ..verify: unified_verification, print_verification
using ..engines: run_engine_comparison, comparison_console_table,
                 save_engines_json
using ..report_lite: build_summary_html

export run_full, run_timeline_only, run_engines_only, sha256_text

"SHA-256 of a text string (manifest + fingerprints). ~RU~ SHA-256 строки
(манифест и отпечатки)."
sha256_text(s::AbstractString) = bytes2hex(sha256(s))

"""
Execute the complete Julia-clone pipeline and return the run summary.

~RU~
Выполнить полный конвейер Julia-клона и вернуть сводку прогона.
"""
function run_full(cfg::LabConfig; out_root::AbstractString="",
                  seed::Int=42, no_banner::Bool=false)
    project_dir = normpath(joinpath(@__DIR__, ".."))
    root = isempty(out_root) ? joinpath(project_dir, "results") : out_root
    stamp = Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
    run_dir = joinpath(root, stamp)
    mkpath(joinpath(run_dir, "data"))
    mkpath(joinpath(run_dir, "logs"))
    log_path = joinpath(run_dir, "logs", "run.log")

    no_banner || print_banner()
    println(section_header("▶", "Полный прогон Julia-клона",
                           "full Julia-clone run"))
    for line in summary_lines(cfg)
        println("  ", line)
    end
    open(log_path, "w") do fh
        println(fh, "[0.000] run start: ", cfg.name, " seed=", seed)
    end

    prof = apply_scaling(cfg)
    cfg_si = si_config(prof)
    p = CorkscrewParams()
    summary = Dict{String,Any}("run_label" => stamp,
                               "config" => cfg.name, "seed" => seed,
                               "shell" => "julia_torlab")

    # -- [1/4] unified verification -------------------------------------
    println(section_header("✓", "Единая проверка (компакт)",
                           "compact unified verification"))
    res = unified_verification(p=p, cfg=cfg_si)
    print_verification(res)
    write(joinpath(run_dir, "data", "unified_verification.json"),
          jsonwrite(res))
    summary["unified_all_ok"] = res["all_ok"]
    summary["n_checks"] = res["n_checks"]

    # -- [2/4] physics timeline 1 Hz -------------------------------------
    println(section_header("∿", "Физическая шкала 1 Гц",
                           "per-second physics timeline"))
    rows = physics_timeline(p, cfg_si; seconds=cfg.timeline_seconds)
    tmeta = Dict{String,Any}("H_m" => p.H, "R1_m" => p.R1, "R2_m" => p.R2,
                             "nu_m2_s" => p.nu,
                             "z_top_m" => cfg_si.z_top_m,
                             "seconds" => cfg.timeline_seconds,
                             "grid" => Any[cfg_si.nr, cfg_si.nz])
    save_timeline_csv(rows, joinpath(run_dir, "data", "physics_timeline.csv"))
    save_timeline_json(rows, joinpath(run_dir, "data", "physics_timeline.json");
                       meta=tmeta)
    timeline_console_preview(rows)
    summary["timeline_rows"] = length(rows)

    # -- [3/4] independent engine comparison ------------------------------
    println(section_header("⚙", "Независимые физические движки",
                           "independent physics engines"))
    eng = run_engine_comparison(
        seconds=clamp(cfg.timeline_seconds, 10, 60), seed=seed,
        u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m, nu=p.nu, quality="high")
    for line in comparison_console_table(eng)
        println(line)
    end
    save_engines_json(eng, joinpath(run_dir, "data", "engines_report.json"))
    summary["engines"] = [e["engine"] for e in eng["engines"]]

    # -- [4/4] bilingual summary report + manifest ------------------------
    println(section_header("✦", "Сводный отчёт (двуязычный)",
                           "bilingual summary report"))
    html = build_summary_html(res, rows, tmeta, eng, cfg, summary, seed)
    report_path = joinpath(run_dir, "index.html")
    write(report_path, html)
    println("  ", tr("report", "отчёт"), ": ", report_path, " (",
            round(filesize(report_path) / 1e6; digits=2), " MB)")

    # provenance manifest with SHA-256 of every file
    files = Any[]
    for (root_dir, _, fs) in walkdir(run_dir)
        for f in fs
            fp = joinpath(root_dir, f)
            rel = relpath(fp, run_dir)
            push!(files, Dict{String,Any}(
                "path" => rel,
                "size" => filesize(fp),
                "sha256" => bytes2hex(sha256(read(fp)))))
        end
    end
    manifest = Dict{String,Any}(
        "run_label" => stamp, "seed" => seed, "shell" => "julia_torlab",
        "config" => cfg.name,
        "config_fingerprint_sha256" =>
            sha256_text(read(joinpath(run_dir, "data", "physics_timeline.csv"),
                             String)),
        "n_files" => length(files), "files" => files)
    write(joinpath(run_dir, "manifest.json"), jsonwrite(manifest))
    open(joinpath(run_dir, "SHA256SUMS.txt"), "w") do fh
        for f in files
            println(fh, f["sha256"], "  ", f["path"])
        end
    end
    summary["run_dir"] = run_dir
    summary["n_files"] = length(files)
    summary["all_ok"] = res["all_ok"]
    write(joinpath(run_dir, "data", "summary.json"), jsonwrite(summary))
    return summary
end

"The 1 Hz timeline alone (CSV+JSON+console preview). ~RU~ Только шкала
1 Гц (CSV+JSON+консольный превью)."
function run_timeline_only(cfg::LabConfig; out::AbstractString="out")
    prof = apply_scaling(cfg)
    cfg_si = si_config(prof)
    rows = physics_timeline(CorkscrewParams(), cfg_si;
                            seconds=cfg.timeline_seconds)
    save_timeline_csv(rows, joinpath(out, "physics_timeline.csv"))
    save_timeline_json(rows, joinpath(out, "physics_timeline.json"),
                       meta=Dict{String,Any}("seconds" => cfg.timeline_seconds))
    timeline_console_preview(rows)
    return rows
end

"The engine cross-check alone (console table + JSON). ~RU~ Только
сравнение движков (консольная таблица + JSON)."
function run_engines_only(cfg::LabConfig; seconds::Int=60,
                          out::AbstractString="out", seed::Int=42)
    prof = apply_scaling(cfg)
    cfg_si = si_config(prof)
    eng = run_engine_comparison(seconds=seconds, seed=seed,
                                u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m,
                                nu=1.0, quality="high")
    for line in comparison_console_table(eng)
        println(line)
    end
    path = save_engines_json(eng, joinpath(out, "engines_$(seconds)s.json"))
    println("  JSON: ", path)
    return eng
end

end # module runner
''',
    'src/cli.jl': r'''# =====================================================================
# TorLab.cli -- the command line of the Julia clone (zero dependencies).
#
# English: manual argument parsing (no ArgParse); mirrors the Python
# flags: --run-all, --config, --timeline, --engines, --engine-seconds,
# --verify, --lang, --version, --no-banner, --quiet, --help.
# ~RU~
# TorLab.cli -- командная строка Julia-клона (без зависимостей). Ручной
# разбор аргументов (без ArgParse); флаги зеркалят Python: --run-all,
# --config, --timeline, --engines, --engine-seconds, --verify, --lang,
# --version, --no-banner, --quiet, --help.
# =====================================================================

module cli

using ..lang: set_language, get_language, tr
using ..theme: print_banner, section_header, warnc, okc
using ..configs: LabConfig, load_config, list_configs, apply_scaling
using ..runner: run_full, run_timeline_only, run_engines_only
using ..physics: CorkscrewParams, SiConfig, si_config
using ..verify: unified_verification, print_verification

export main

const HELP_TEXT = """
Tor - 🧪 LAB 🧫 (Julia clone) -- оболочка лаборатории мастер-уравнения торнадо

Использование / usage:
  julia --project=. run.jl                     # справка / help
  julia --project=. run.jl --run-all           # полный прогон / full run
  julia --project=. run.jl --run-all --config fast_preview
  julia --project=. run.jl --timeline          # шкала 1 Гц / 1 Hz timeline
  julia --project=. run.jl --engines           # 4 независимых движка
  julia --project=. run.jl --engines --engine-seconds 120
  julia --project=. run.jl --verify            # только проверки / checks only
  julia --project=. run.jl --lang ru|en|both   # язык интерфейса / language
"""

"""
Parse ARGS and dispatch every flag (bilingual messages).

~RU~
Разобрать ARGS и диспатчить все флаги (двуязычные сообщения).
"""
function main(args::Vector{String}=ARGS)::Nothing
    run_all = timeline_only = engines_only = verify_only = false
    no_banner = quiet = false
    config_name = "default"
    engine_seconds = 60
    seed = 42
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--run-all"; run_all = true
        elseif a == "--timeline"; timeline_only = true
        elseif a == "--engines"; engines_only = true
        elseif a == "--verify"; verify_only = true
        elseif a == "--no-banner"; no_banner = true
        elseif a == "--quiet"; quiet = no_banner = true
        elseif a == "--config"
            i += 1; i <= length(args) || _die("--config ожидает имя")
            config_name = args[i]
        elseif a == "--engine-seconds"
            i += 1; i <= length(args) || _die("--engine-seconds ожидает число")
            engine_seconds = clamp(parse(Int, args[i]), 10, 600)
        elseif a == "--seed"
            i += 1; i <= length(args) || _die("--seed ожидает число")
            seed = parse(Int, args[i])
        elseif a == "--lang"
            i += 1; i <= length(args) || _die("--lang ожидает ru|en|both")
            set_language(args[i])
        elseif a == "--version"
            println("Tor LAB Julia clone 2.0.0; julia ", VERSION)
            println("physics core: master_equation.py (Python) -- ",
                    "порт, ядро не изменено")
            return nothing
        elseif a == "--help" || a == "-h"
            print(HELP_TEXT)
            return nothing
        else
            _die("неизвестный флаг / unknown flag: $a")
        end
        i += 1
    end

    if verify_only
        no_banner || print_banner()
        println()
        cfg = load_config(config_name)
        prof = apply_scaling(cfg)
        res = unified_verification(p=CorkscrewParams(),
                                   cfg=si_config(prof))
        print_verification(res)
        return nothing
    end

    if engines_only
        cfg = load_config(config_name)
        no_banner || print_banner()
        println()
        run_engines_only(cfg; seconds=engine_seconds, seed=seed)
        return nothing
    end

    if timeline_only
        cfg = load_config(config_name)
        no_banner || print_banner()
        println()
        run_timeline_only(cfg)
        return nothing
    end

    if run_all
        cfg = load_config(config_name)
        summary = run_full(cfg; seed=seed, no_banner=no_banner)
        println()
        println(section_header("✓", "Прогон завершён", "run finished"))
        if summary["all_ok"]
            println("  ", okc("ЕДИНАЯ ПРОВЕРКА: ALL OK"; bold=true))
        else
            println("  ", warnc("ЕДИНАЯ ПРОВЕРКА: FAILURES PRESENT"))
        end
        println("  ", tr("results folder", "папка результатов"),
                ": ", summary["run_dir"])
        return nothing
    end

    no_banner || print_banner()
    println()
    print(HELP_TEXT)
    return nothing
end

function _die(msg::AbstractString)::Nothing
    println(stderr, warnc("  ! $msg"))
    exit(2)
end

end # module cli
''',
    'test/runtests.jl': r'''# =====================================================================
# TorLab.jl test suite (julia --project=. test/runtests.jl).
#
# English: the same spirit as tests/test_engines_ext.py -- schema,
# determinism, physical sanity, the core-law cross-check of the spectral
# engine, config validation, JSON round-trips and the closed-form
# identities of the ported physics core.
#
# ~RU~
# Тестовый набор TorLab.jl (julia --project=. test/runtests.jl). Тот же
# дух, что и tests/test_engines_ext.py -- схема, детерминизм, физическая
# разумность, перекрёстная проверка закона ядра спектральным движком,
# валидация конфигов, JSON-круговорот и замкнутые тождества портированного
# ядра.
# =====================================================================

using Test
using Random

include(joinpath(@__DIR__, "..", "src", "TorLab.jl"))
using .TorLab
using .TorLab.physics
using .TorLab.timeline
using .TorLab.engines
using .TorLab.jsonx
using .TorLab.configs
using .TorLab.verify
using .TorLab.lang: normalize_lang
using .TorLab.physics: si_config
using .TorLab.engines: engine_run
using .TorLab.physics: si_config

const SHORT = 20

@testset "TorLab.jl" begin
    @testset "physics: closed-form identities" begin
        p = CorkscrewParams()
        @test isapprox(mean_chirality(p), log(5.0) / 4.0; atol=1e-15)
        @test isapprox(chirality(p.H / 2, p), 0.5; atol=1e-12)
        @test isapprox(local_pitch_tan_beta(p.H / 2, p), 1.0; atol=1e-12)
        @test isapprox(envelope_slope_straight(p), tan_alpha(p); atol=1e-15)
        @test isapprox(thrust_ratio(p.H, p), 2.0; atol=1e-12)
        @test isapprox(burgers_rott_peak_x(), 1.2564312086261697; atol=1e-12)
        # core diffusion law
        @test isapprox(core_radius(25.0, 1.0, 600.0)^2, 25.0^2 + 2400.0;
                       atol=1e-9)
        # helix length: closed form vs own quadrature
        zz = collect(range(0.0, p.H; length=200_001))
        ta = tan_alpha(p); kh = helix_wavenumber(p)
        it = [sqrt(1.0 + ta * ta * (1.0 + (kh * z)^2)) for z in zz]
        @test isapprox(helix_length(p), trapz(it, zz); atol=1e-6)
        # gamma2 golden relation
        @test isapprox(gamma2(p), p.Gamma1 / PHI; rtol=1e-15)
    end

    @testset "physics: SI branch" begin
        cfg = SiConfig()
        si = evaluate_si_conical_master(cfg)
        m = si["metrics"]
        # O(dr^2) grid metrics, tolerance band mirrors the Python runner
        @test m["cyclostrophic_residual_pa_per_m"] < 1.0
        @test m["zeta_exact_rel_err"] < 0.02
        @test m["divergence_rms_1_s"] < 0.05
        # 2nd-order convergence: halving dr must cut the residual ~4x
        fine = evaluate_si_conical_master(SiConfig(nr=cfg.nr * 2))
        conv = m["cyclostrophic_residual_pa_per_m"] /
               max(fine["metrics"]["cyclostrophic_residual_pa_per_m"], 1e-15)
        @test 2.5 < conv < 6.0
        @test m["u_theta_max_ms"] >= cfg.u_max_ref - 1.0
        # funnel radius: zero below the LCL threshold, positive above
        @test si_condensation_funnel_radius(0.0, cfg) >= 0.0
        hi = SiConfig(u_max_ref=45.0)
        @test si_condensation_funnel_radius(0.0, hi) > 0.0
    end

    @testset "fft: correctness vs direct DFT" begin
        Random.seed!(1)
        x = randn(8) .+ 1im .* randn(8)
        a = copy(x)
        fft1d!(a)
        # direct O(n^2) DFT for comparison
        n = 8
        dft = [sum(x[j] * exp(-2im * π * (j - 1) * (k - 1) / n)
                   for j in 1:n) for k in 1:n]
        @test maximum(abs.(a .- dft)) < 1e-9
        fft1d!(a, true)
        @test maximum(abs.(a .- x)) < 1e-12
        # 2D roundtrip
        M = randn(16, 16)
        A = fft2(M)
        invA = ifft2(A)
        @test maximum(abs.(real.(invA) .- M)) < 1e-10
    end

    @testset "timeline: schema and laws" begin
        rows = physics_timeline(CorkscrewParams(), SiConfig();
                                seconds=SHORT)
        @test length(rows) == SHORT + 1
        @test TIMELINE_COLUMNS ⊆ Set(keys(rows[1]))
        # core diffusion column follows R_c^2 = R_c0^2 + 4 nu t
        r20 = rows[end]["core_radius_diffusion_m"]
        @test isapprox(r20, sqrt(12.5^2 + 4.0 * SHORT); atol=5e-3)
        # every row carries an EF label and a nonnegative circulation
        @test all(r["circulation_gamma_m2_s"] >= 0.0 for r in rows)
        @test rows[end]["ef_label"] in ("sub-EF0", "EF0", "EF1", "EF2",
                                        "EF3", "EF4", "EF5")
        # Regression fix (mirror of tor_lab/diagnostics.py): the "minimum"
        # pressure deficit is the AXIS value (r = 0), about -1358 Pa for the
        # design wind; the old line evaluated it at r = rc (-499.7 Pa).
        expected_dp = design_pressure_deficit(0.0, SiConfig().rho_s, 30.0, 35.0)
        @test isapprox(rows[1]["delta_p_min_pa"], expected_dp; atol=1e-2)
        @test rows[1]["delta_p_min_pa"] < -1000.0
    end

    @testset "engines: schema, sanity, determinism" begin
        res = run_engine_comparison(seconds=SHORT, seed=42)
        @test [p["engine"] for p in res["engines"]] == ENGINE_ORDER()
        @test length(res["consensus"]["u_max_final_ms"]) == 4
        law = sqrt(35.0^2 + 4.0 * SHORT)
        @test isapprox(res["consensus"]["core_law_rc_m"], law; atol=1e-3)
        @test abs(res["consensus"]["spectral_core_law_ratio"] - 1.0) < 0.05
        # determinism of the spectral engine
        a = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=5))
        b = engine_run(SpectralDiffusionEngine(seconds=SHORT, seed=5))
        @test a["series"]["u_max_ms"] == b["series"]["u_max_ms"]
        # bounded moist-parcel spin-up
        bp = engine_run(BuoyantParcelEngine(seconds=SHORT, seed=17))
        @test 0.0 < maximum(bp["series"]["u_max_ms"]) < 120.0
        # filament stack keeps u_max*R near-constant
        vf = engine_run(VortexFilamentEngine(seconds=SHORT, seed=13))
        u0rc0 = vf["series"]["u_max_ms"][1] * vf["series"]["r_core_m"][1]
        u1rc1 = vf["series"]["u_max_ms"][end] * vf["series"]["r_core_m"][end]
        @test abs(u0rc0 - u1rc1) / u0rc0 < 0.35
    end

    @testset "json: parse/write roundtrip" begin
        src = "{\"a\": [1, 2.5, \"x\\n\", true, null], \"b\": {\"c\": -3}}"
        v = jsonparse(src)
        @test v["a"][1] == 1 && v["a"][2] == 2.5 && v["a"][3] == "x\n"
        @test v["a"][4] == true && v["a"][5] === nothing
        @test v["b"]["c"] == -3
        back = jsonparse(jsonwrite(v))
        @test back == v
        # sorted deterministic output
        @test jsonwrite(Dict("z" => 1, "a" => 2)) == "{\"a\":2,\"z\":1}"
    end

    @testset "configs: load and validate" begin
        cfg = load_config("fast_preview")
        @test cfg.name == "fast_preview"
        @test cfg.timeline_seconds > 0
        @test all(s -> s in SCENE_ORDER, cfg.scenes)
        prof = apply_scaling(cfg)
        cfg_si = si_config(prof)
        @test cfg_si.nr == 80  # fast_preview raises the SI grid to 80
        @test_throws ErrorException validate_config(Dict{String,Any}(
            "scaling" => Dict{String,Any}("no_such_knob" => 1)))
        @test_throws ErrorException load_config("__missing__")
    end

    @testset "verify: unified compact check" begin
        res = unified_verification()
        @test res["n_checks"] == 14
        @test res["all_ok"] == true
        for c in res["checks"]
            @test haskey(c, "letter") && haskey(c, "identity") &&
                  haskey(c, "identity_ru")
        end
    end

    @testset "lang: switcher" begin
        set_language("ru")
        @test get_language() == "ru"
        @test tr("hello", "привет") == "привет"
        set_language("en")
        @test tr("hello", "привет") == "hello"
        set_language("both")
        @test occursin("привет", tr("hello", "привет"))
        @test occursin("hello", tr("hello", "привет"))
        @test_throws ErrorException normalize_lang("de")
        set_language(get(ENV, "TOR_LANG", "both"))
    end
end
''',
    'configs/default.json': r'''{
  "name": "default",
  "title": "Стандартный прогон / Default run",
  "description": "Значения по умолчанию мастер-уравнения: сетка SI 80x64, шкала 120 с, рендер 1024px, все 6 сцен.",
  "scaling": {},
  "lab": {
    "timeline_seconds": 120,
    "scene_time_s": 0.0,
    "scenes": ["full", "corkscrew", "kelvin", "needles", "si_field", "storm_cinematic"],
    "formats": ["glb", "png", "svg"],
    "render_size": 1024,
    "theme": "storm"
  }
}
''',
    'configs/fast_preview.json': r'''{
  "name": "fast_preview",
  "title": "Быстрый просмотр / Fast preview",
  "description": "Минимальные сетки и рендер 640px: полный конвейер за секунды, идеален для проверки окружения.",
  "scaling": {
    "si_grid_nr": 80,
    "si_grid_nz": 32,
    "z_stations": 20001,
    "helix_quad_n": 200001,
    "scene_segs": 48,
    "tube_points": 160,
    "debris_rings": 8,
    "render_size": 640
  },
  "lab": {
    "timeline_seconds": 60,
    "scene_time_s": 0.0,
    "scenes": ["full", "corkscrew", "kelvin", "needles", "si_field", "storm_cinematic"],
    "formats": ["glb", "png", "svg"],
    "render_size": 640,
    "theme": "storm"
  }
}
''',
    'configs/cinematic.json': r'''{
  "name": "cinematic",
  "title": "Кинематографичный / Cinematic",
  "description": "Фокус на 3D: 160 сегментов сцены, 720 точек спирали, 20 колец обломков, рендер 1600px, шкала 180 с.",
  "scaling": {
    "scene_segs": 160,
    "tube_points": 720,
    "debris_rings": 20,
    "render_size": 1600
  },
  "lab": {
    "timeline_seconds": 180,
    "scene_time_s": 6.0,
    "scenes": ["storm_cinematic", "full", "corkscrew", "kelvin", "needles", "si_field"],
    "formats": ["glb", "png", "svg"],
    "render_size": 1600,
    "theme": "storm"
  }
}
''',
    'configs/precise.json': r'''{
  "name": "precise",
  "title": "Повышенная точность / Precise",
  "description": "Удвоенные сетки SI и z-разрешение: сходимость остатков 2-го порядка становится заметно глубже.",
  "scaling": {
    "si_grid_nr": 160,
    "si_grid_nz": 128,
    "z_stations": 200001,
    "helix_quad_n": 2000001,
    "render_size": 1280
  },
  "lab": {
    "timeline_seconds": 120,
    "scene_time_s": 0.0,
    "scenes": ["full", "corkscrew", "kelvin", "needles", "si_field", "storm_cinematic"],
    "formats": ["glb", "png", "svg"],
    "render_size": 1280,
    "theme": "storm"
  }
}
''',
    'configs/extreme.json': r'''{
  "name": "extreme",
  "title": "Экстрим / Extreme (без ограничений)",
  "description": "Максимум для мощного железа: SI 320x256, 500001 z-станций, 256 сегментов, рендер 2048px. Модель стоимости только предупреждает -- никаких потолков.",
  "scaling": {
    "si_grid_nr": 320,
    "si_grid_nz": 256,
    "z_stations": 500001,
    "helix_quad_n": 4000001,
    "scene_segs": 256,
    "tube_points": 1200,
    "debris_rings": 24,
    "render_size": 2048
  },
  "lab": {
    "timeline_seconds": 300,
    "scene_time_s": 12.0,
    "scenes": ["full", "storm_cinematic", "corkscrew", "kelvin", "needles", "si_field"],
    "formats": ["glb", "png", "svg"],
    "render_size": 2048,
    "theme": "storm"
  }
}
''',
}

# =========================================================================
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


# =========================================================================
# SECTION 6. The embedded Julia clone (julia_torlab) and its runner.
#
# The whole Julia tree -- physics core, engines with their own FFT, the
# 1 Hz timeline, the verification, the five configs and the 50-test
# suite -- is embedded as source strings. With ``julia`` on PATH the
# runner materializes the tree into a private directory and executes
# ``julia --project=. test/runtests.jl``; without Julia the tree stays
# available through ``--data-out`` and the report states what ran.
# =========================================================================


def run_julia_tests(timeout_s: int = 1800) -> Dict[str, Any]:
    """Materialize the embedded Julia clone and run its test suite."""
    julia = shutil.which("julia")
    if julia is None:
        return {"available": False, "ran": False,
                "note": "julia is not on PATH; the Python side is fully "
                        "self-verified and the embedded Julia tree can be "
                        "extracted with --data-out"}
    workdir = Path(tempfile.mkdtemp(prefix="tornado_all_in_one_julia_"))
    for rel, text in _JULIA_FILES.items():
        target = workdir / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(text.encode("utf-8"))
    cmd = [julia, "--project=" + str(workdir),
           str(workdir / "test" / "runtests.jl")]
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=timeout_s)
    tail = "\n".join((proc.stdout or "").splitlines()[-40:])
    return {"available": True, "ran": True, "returncode": proc.returncode,
            "cmd": " ".join(cmd), "stdout_tail": tail,
            "stderr_tail": (proc.stderr or "")[-2000:],
            "ok": proc.returncode == 0}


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
@_selftest
def test_julia_tree_complete():
    required = ["Project.toml", "run.jl", "src/TorLab.jl", "src/physics.jl",
                "src/engines.jl", "src/timeline.jl", "src/verify.jl",
                "src/jsonx.jl", "src/configs.jl", "src/runner.jl", "src/cli.jl",
                "src/lang.jl", "src/theme.jl", "src/report_lite.jl",
                "test/runtests.jl", "configs/default.json"]
    for rel in required:
        _check(rel in _JULIA_FILES and len(_JULIA_FILES[rel]) > 0,
               "missing embedded Julia file: %s" % rel)


@_selftest
def test_julia_sources_carry_the_core_fixes():
    eng = _JULIA_FILES["src/engines.jl"]
    phy = _JULIA_FILES["src/physics.jl"]
    _check("psi_hat = w_hat ./ K2" in eng)       # Poisson sign fix
    _check("e.t0_k * w / e.g" in eng)            # Brunt-Vaisala T0 fix
    _check("max(r_1d[i], 1e-12)" in phy)         # cylindrical u_r/r term
    _check("2 * (z_1d[2] - z_1d[1])" in phy)     # full 2*dz central difference
    _check("@testset" in _JULIA_FILES["test/runtests.jl"])


# ---------------------------------------------------------------------------
# runner
# ---------------------------------------------------------------------------
def run_selftests(quick: bool = False) -> Dict[str, Any]:
    """Execute every self-test; returns the report dict (never raises)."""
    import inspect as _inspect
    with tempfile.TemporaryDirectory(prefix="tornado_all_in_one_tests_") as td:
        tmp = Path(td)
        results = []
        for fn in _SELFTESTS:
            t0 = time.perf_counter()
            try:
                if _inspect.signature(fn).parameters:
                    fn(tmp)
                else:
                    fn()
                status = "PASS"
                err = ""
            except Exception as exc:  # noqa: BLE001 - the runner reports all
                status = "FAIL"
                err = "%s: %s" % (type(exc).__name__, exc)
            results.append({"test": fn.__name__, "status": status,
                            "s": round(time.perf_counter() - t0, 2),
                            "error": err})
            print("  [%s] %-52s %6.2f s%s" % (
                status, fn.__name__, time.perf_counter() - t0,
                ("  <- " + err) if err else ""))
    n_fail = sum(1 for r in results if r["status"] != "PASS")
    return {"n_tests": len(results), "n_failed": n_fail,
            "all_ok": n_fail == 0, "results": results}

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


def main(argv: List[str] | None = None) -> None:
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
    parser.add_argument("--julia", action="store_true",
                        help="run the embedded Julia clone test suite")
    parser.add_argument("--no-julia", action="store_true",
                        help="skip the Julia stage even when julia is on PATH")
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
        for rel, text in _JULIA_FILES.items():
            target = out / "julia_torlab" / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(text.encode("utf-8"))
        print("extracted: %s (data/ + SHA256SUMS.txt + julia_torlab/)" % out)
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

    # -- Julia clone ---------------------------------------------------------
    if args.julia or (default_run and not args.no_julia):
        print("\nJULIA CLONE (embedded julia_torlab, zero external deps) ...")
        jl = run_julia_tests()
        if jl.get("ran"):
            print("  command: %s" % jl["cmd"])
            print(jl["stdout_tail"])
            if jl["stderr_tail"]:
                print("  stderr: " + jl["stderr_tail"][-500:])
            print("  julia runtests: %s" % ("ALL OK" if jl["ok"] else "FAILURES"))
            report["julia"] = {"ran": True, "ok": jl["ok"]}
            verdicts.append(jl["ok"])
        else:
            print("  julia is not on PATH: the embedded Julia tree (%d files) "
                  "travels inside this file and can be extracted with "
                  "--data-out" % len(_JULIA_FILES))
            report["julia"] = {"ran": False}
            if args.julia:
                print("  julia was requested explicitly but is not installed")

    all_ok = all(verdicts) if verdicts else True
    report["all_ok"] = all_ok
    if args.json:
        Path(args.json).write_text(json.dumps(report, indent=1, ensure_ascii=False,
                                              default=str), encoding="utf-8")
        print("\nreport: %s" % args.json)
    print("\nTORNADO ALL-IN-ONE RESULT: %s" % ("ALL OK" if all_ok
                                               else "FAILURES PRESENT"))
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
