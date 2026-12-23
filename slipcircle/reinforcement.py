"""
reinforcement.py — Geosynthetic and anchor reinforcement of slopes.

Two element types are supported:

* :class:`GeosyntheticLayer` — horizontal geomesh/geotextile layer at a given
  elevation, with tensile capacity and pull-out resistance per unit length.

* :class:`SoilNail` — inclined anchor/nail defined by head coordinates,
  direction, length, allowable axial force and bond strength.

For a circular slip surface, each element contributes a stabilising moment
about the circle centre when intersected by the surface. The design force is
the minimum of:

    * tensile capacity (``T_allow``)
    * pull-out behind the slip surface: ``q_b · perimeter · L_anchored``
    * (for geosynthetics) the available embedment length × bond stress

The resulting moment is added to the resisting moment in the FS expression:

    FS = (M_resist_soil + M_reinforce) / M_drive
"""
from __future__ import annotations
from dataclasses import dataclass
from math import sin, cos, sqrt, atan2, pi
from typing import Iterable
import numpy as np

from .geometry import CircularSurface, Slope


@dataclass
class GeosyntheticLayer:
    """
    Horizontal reinforcement layer at elevation ``y`` between x_left and x_right.

    Parameters
    ----------
    y : float            elevation [m]
    x_left, x_right : float   horizontal extent [m]
    T_allow : float      long-term design tensile strength [kN/m]
    tau_bond : float     pull-out bond strength per unit area [kPa]. It is used as
        given: reduce it yourself where the overburden is low.
    facing_capacity : float   connection strength at the face [kN/m]; 0 (default)
        if the layer simply ends there.
    """
    y: float
    x_left: float
    x_right: float
    T_allow: float
    tau_bond: float = 30.0
    facing_capacity: float = 0.0

    def design_force(self, x_intersect: float, sigma_n: float | None = None) -> float:
        """
        Design force per metre run available at the intersection.

        The slope rises towards +x, so the resisting ground is to the right of the
        crossing and the sliding mass to the left. The layer can pull out of either:
            T = min(T_allow, 2·tau·L_right, facing_capacity + 2·tau·L_left)
        ``sigma_n`` is kept for compatibility and has no effect.
        """
        behind = 2.0 * self.tau_bond * max(0.0, self.x_right - x_intersect)
        front = self.facing_capacity + 2.0 * self.tau_bond * max(0.0, x_intersect - self.x_left)
        return float(min(self.T_allow, behind, front))

    def intersect_circle(self, surf: CircularSurface) -> float | None:
        """x where the layer leaves the sliding mass towards the resisting ground.

        That is the right-hand crossing, ``cx + dx``. At the left-hand one (toe side)
        the layer is anchored ahead of the mass and does not hold it back.
        """
        disc = surf.R ** 2 - (self.y - surf.cy) ** 2
        if disc < 0 or self.y >= surf.cy:
            return None
        x = surf.cx + sqrt(disc)
        return float(x) if self.x_left - 1e-6 <= x <= self.x_right + 1e-6 else None

    def intersect_polyline(self, polyline) -> float | None:
        """Same crossing as :meth:`intersect_circle`: the last one where the surface rises."""
        pts = np.asarray(polyline, dtype=float)
        found = None
        for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
            if y1 <= self.y <= y2 and y2 - y1 > 1e-12:
                xi = float(x1 + (self.y - y1) / (y2 - y1) * (x2 - x1))
                if self.x_left - 1e-6 <= xi <= self.x_right + 1e-6:
                    found = xi
        return found


@dataclass
class SoilNail:
    """
    Inclined reinforcement element (passive bar / soil nail / ground anchor).

    Parameters
    ----------
    x_head, y_head : float   head coordinates [m]
    inclination_deg : float  positive = pointing down into the slope
    length : float           total length [m]
    T_allow : float          tensile/yield capacity of ONE nail [kN]
    bond_stress : float      grout-soil bond [kPa]
    diameter : float         hole diameter [m]
    spacing_h : float        horizontal spacing between nails of the row [m]. The
        analysis is per metre run, so the force per nail is divided by it.
    """
    x_head: float
    y_head: float
    inclination_deg: float
    length: float
    T_allow: float
    bond_stress: float = 80.0
    diameter: float = 0.10
    spacing_h: float = 1.0

    def __post_init__(self) -> None:
        if self.spacing_h <= 0:
            raise ValueError("spacing_h must be > 0")

    @property
    def tip(self) -> tuple[float, float]:
        a = np.radians(self.inclination_deg)
        return (self.x_head + self.length * cos(a),
                self.y_head - self.length * sin(a))

    def intersect_circle(self, surf: CircularSurface) -> tuple[float, float, float] | None:
        """
        Return (x_int, y_int, L_anchored) where L_anchored is the bar length
        beyond the slip surface (from intersection to tip).  Returns None if
        the tip does not leave the sliding mass.
        """
        a = np.radians(self.inclination_deg)
        dx, dy = cos(a), -sin(a)
        # Parameterise: P(t) = head + t * (dx, dy),  t in [0, length]
        # |P - C|^2 = R^2
        fx = self.x_head - surf.cx
        fy = self.y_head - surf.cy
        A = dx * dx + dy * dy
        B = 2 * (fx * dx + fy * dy)
        C = fx * fx + fy * fy - surf.R ** 2
        disc = B * B - 4 * A * C
        if disc < 0:
            return None
        rt = sqrt(disc)
        t = (-B + rt) / (2 * A)  # exit crossing: beyond it the bar is in resisting ground
        if not 0.0 <= t <= self.length:
            return None
        return (float(self.x_head + t * dx), float(self.y_head + t * dy), float(self.length - t))

    def intersect_polyline(self, polyline) -> tuple[float, float, float] | None:
        """Return (x_int, y_int, L_anchored) for intersection with a polyline slip surface."""
        pts = np.asarray(polyline, dtype=float)
        a = np.radians(self.inclination_deg)
        dx, dy = cos(a), -sin(a)
        tip_x, tip_y = self.tip
        if pts[0, 0] <= tip_x <= pts[-1, 0] and tip_y > np.interp(tip_x, pts[:, 0], pts[:, 1]):
            return None  # the tip stays inside the sliding mass
        t_exit = None
        for i in range(len(pts) - 1):
            x1, y1 = float(pts[i, 0]), float(pts[i, 1])
            x2, y2 = float(pts[i + 1, 0]), float(pts[i + 1, 1])
            sx, sy = x2 - x1, y2 - y1
            denom = dx * sy - dy * sx
            if abs(denom) < 1e-12:
                continue
            rx, ry = x1 - self.x_head, y1 - self.y_head
            t = (rx * sy - ry * sx) / denom
            u = (rx * dy - ry * dx) / denom
            if 0.0 <= t <= self.length and -1e-6 <= u <= 1.0 + 1e-6:
                t_exit = t if t_exit is None else max(t_exit, t)
        if t_exit is None:
            return None
        return (float(self.x_head + t_exit * dx), float(self.y_head + t_exit * dy),
                float(self.length - t_exit))

    def design_force(self, L_beyond: float) -> float:
        """Force per metre run [kN/m]: capacity of one nail divided by ``spacing_h``."""
        T_po = pi * self.diameter * self.bond_stress * L_beyond
        return float(min(self.T_allow, T_po) / self.spacing_h)


def reinforcement_moment(reinforcements: Iterable, surface: CircularSurface,
                          slope: Slope) -> float:
    """
    Resisting moment [kN·m/m] contributed by all reinforcement elements that
    cross the circular slip surface.

    Forces are assumed to act along the bar direction (for nails) or
    horizontally (for geosynthetics).  Lever arm is the perpendicular distance
    from the circle centre to the line of action of T.
    """
    M = 0.0
    for r in reinforcements:
        if isinstance(r, GeosyntheticLayer):
            xi = r.intersect_circle(surface)
            if xi is None:
                continue
            T = r.design_force(xi)
            arm = abs(surface.cy - r.y)  # horizontal T => vertical arm
            M += T * arm
        elif isinstance(r, SoilNail):
            hit = r.intersect_circle(surface)
            if hit is None:
                continue
            xi, yi, L_b = hit
            T = r.design_force(L_b)
            a = np.radians(r.inclination_deg)
            # Lever arm = perpendicular distance from (cx, cy) to bar line
            # bar direction (dx, dy) = (cos a, -sin a); normal is (sin a, cos a)
            d = abs((xi - surface.cx) * sin(a) + (yi - surface.cy) * cos(a))
            M += T * d
    return M


def reinforcement_moment_polyline(
    reinforcements: Iterable,
    polyline,
    slope: Slope,
    x_ref: float,
    y_ref: float,
) -> float:
    """Resisting moment [kN·m/m] contributed by reinforcements crossing a polyline surface."""
    M = 0.0
    for r in reinforcements:
        if isinstance(r, GeosyntheticLayer):
            xi = r.intersect_polyline(polyline)
            if xi is None:
                continue
            T = r.design_force(xi)
            arm = max(abs(y_ref - r.y), 1.0)
            M += T * arm
        elif isinstance(r, SoilNail):
            hit = r.intersect_polyline(polyline)
            if hit is None:
                continue
            xi, yi, L_b = hit
            T = r.design_force(L_b)
            a = np.radians(r.inclination_deg)
            d = max(abs((xi - x_ref) * sin(a) + (yi - y_ref) * cos(a)), 1.0)
            M += T * d
    return M
