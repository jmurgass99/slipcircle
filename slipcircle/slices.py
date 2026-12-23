"""
slices.py — Reusable slice discretization utilities for limit equilibrium methods.

All LEM methods (Bishop, Janbu, Spencer, Morgenstern-Price) operate on a list of
vertical slices. This module provides a single source of truth so the per-slice
quantities are computed consistently across methods.

A slice is represented as a plain dict with these keys:
    x_mid       midpoint x [m]
    x_left      left boundary x [m]
    x_right     right boundary x [m]
    width       b = x_right - x_left [m]
    height      slice height at midpoint [m]
    y_top       ground surface y at midpoint [m]
    y_bot       failure surface y at midpoint [m]
    alpha_rad   inclination of base [rad] (positive upslope)
    weight_kN   total weight per metre run [kN/m]
    cohesion    c' at base [kPa]
    phi_rad     φ' at base [rad]
    u_kPa       pore pressure at base [kPa]
    layer       name of soil layer at base
"""
from __future__ import annotations
import numpy as np
from math import sqrt, atan2
from typing import Sequence

from scipy.optimize import brentq

from .geometry import Slope, CircularSurface


def _pore_pressure(water_model, x: float, y: float, q_soil: float) -> float:
    """u en la base; los modelos r_u necesitan el peso de la columna, no (x, y)."""
    if hasattr(water_model, "u_from_column"):
        return float(water_model.u_from_column(q_soil))
    return float(water_model.u(x, y))


def _edges(slope: Slope, x_lo: float, x_hi: float, n_slices: int, base) -> np.ndarray:
    """Bordes de dovela: reparto uniforme más los puntos donde la superficie cambia de estrato.

    Sin esos cortes una dovela a caballo entre dos estratos toma la resistencia de uno
    solo y el FS salta con ``n_slices``; la búsqueda del mínimo se aprovecha del salto.
    ``base(x)`` da la cota de la superficie de rotura.
    """
    edges = np.linspace(x_lo, x_hi, n_slices + 1)
    if len(slope.layers) == 1:
        return edges
    xs = np.linspace(x_lo, x_hi, 401)
    cuts = []
    for i in range(len(slope.layers) - 1):
        def gap(x: float) -> float:
            return base(x) - slope.layer_bottom(i, x)
        g = [gap(x) for x in xs]
        cuts += [brentq(gap, xs[k], xs[k + 1]) for k in range(400) if g[k] * g[k + 1] < 0.0]
    tiny = 1e-3 * (x_hi - x_lo) / n_slices
    kept = [c for c in sorted(set(cuts)) if np.min(np.abs(edges - c)) > tiny]
    return np.sort(np.concatenate([edges, kept]))


def slices_from_circle(slope: Slope, surface: CircularSurface,
                       n_slices: int = 30,
                       water_model=None) -> list[dict]:
    """
    Discretise a circular failure surface into ``n_slices`` vertical slices.

    Parameters
    ----------
    slope : Slope
    surface : CircularSurface
    n_slices : int  uniform slices; one more is added per crossing of a layer interface
    water_model : object with ``u(x, y)`` method, optional
        If supplied, overrides ``slope.pore_pressure`` for u computation.

    Returns
    -------
    list of slice-dicts (see module docstring). Empty list if the circle does
    not intersect the slope above ground level.
    """
    cx, cy, R = surface.cx, surface.cy, surface.R

    # Horizontal extent where the circle is below ground; the ground continues
    # horizontally beyond the profile ends (Slope.circle_ground_extent).
    extent = slope.circle_ground_extent(surface)
    if extent is None:
        return []
    x_lo, x_hi = extent

    edges = _edges(slope, x_lo, x_hi, n_slices,
                   lambda x: cy - sqrt(max(R * R - (x - cx) ** 2, 0.0)))
    out: list[dict] = []
    for i in range(len(edges) - 1):
        xL, xR = float(edges[i]), float(edges[i + 1])
        xm = 0.5 * (xL + xR)
        dx = xR - xL
        disc = R * R - (xm - cx) ** 2
        if disc <= 0:
            continue
        y_bot = cy - sqrt(disc)
        y_top = slope.ground_y(xm)
        h = y_top - y_bot
        if h <= 1e-6:
            continue

        # Base inclination: sin(alpha) = (xm - cx) / R
        alpha = atan2(xm - cx, cy - y_bot)

        soil = slope.layer_at_depth(y_bot, x=xm)
        q_soil = slope.column_weight(xm, y_bot)
        W = q_soil * dx + (slope.surcharge * dx if slope.surcharge_applies(xm) else 0.0)

        if water_model is not None:
            u = _pore_pressure(water_model, xm, y_bot, q_soil)
        else:
            u = slope.pore_pressure(xm, y_bot)

        # ru override at soil level
        if soil.ru > 0:
            u = max(u, soil.ru * q_soil)

        out.append({
            "x_mid": xm,
            "x_left": xL,
            "x_right": xR,
            "width": dx,
            "height": h,
            "y_top": y_top,
            "y_bot": y_bot,
            "alpha_rad": alpha,
            "weight_kN": W,
            "cohesion": soil.cohesion,
            "phi_rad": soil.phi_rad,
            "u_kPa": u,
            "layer": soil.name,
        })
    return out


def slices_from_polyline(slope: Slope,
                          polyline: Sequence[tuple[float, float]],
                          n_slices: int = 30,
                          water_model=None) -> list[dict]:
    """
    Discretise a non-circular (polyline) failure surface.

    ``polyline`` is a list of (x, y) points sorted by increasing x defining the
    slip surface from left exit point to right exit point.
    """
    pts = np.asarray(polyline, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 2 or len(pts) < 2:
        raise ValueError("polyline must be a list of >=2 (x, y) points")

    x_lo, x_hi = float(pts[0, 0]), float(pts[-1, 0])
    xs = pts[:, 0]
    ys = pts[:, 1]
    edges = _edges(slope, x_lo, x_hi, n_slices, lambda x: float(np.interp(x, xs, ys)))

    out: list[dict] = []
    for i in range(len(edges) - 1):
        xL, xR = float(edges[i]), float(edges[i + 1])
        xm = 0.5 * (xL + xR)
        dx = xR - xL
        y_bot = float(np.interp(xm, xs, ys))
        y_top = slope.ground_y(xm)
        h = y_top - y_bot
        if h <= 1e-6:
            continue

        # Local slope of failure surface at xm => alpha
        yL = float(np.interp(xL, xs, ys))
        yR = float(np.interp(xR, xs, ys))
        alpha = atan2(yR - yL, dx)  # rises to the right => positive

        soil = slope.layer_at_depth(y_bot, x=xm)
        q_soil = slope.column_weight(xm, y_bot)
        W = q_soil * dx + (slope.surcharge * dx if slope.surcharge_applies(xm) else 0.0)
        if water_model is not None:
            u = _pore_pressure(water_model, xm, y_bot, q_soil)
        else:
            u = slope.pore_pressure(xm, y_bot)
        if soil.ru > 0:
            u = max(u, soil.ru * q_soil)

        out.append({
            "x_mid": xm,
            "x_left": xL,
            "x_right": xR,
            "width": dx,
            "height": h,
            "y_top": y_top,
            "y_bot": y_bot,
            "alpha_rad": alpha,
            "weight_kN": W,
            "cohesion": soil.cohesion,
            "phi_rad": soil.phi_rad,
            "u_kPa": u,
            "layer": soil.name,
        })
    return out
