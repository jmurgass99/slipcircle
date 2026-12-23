"""
janbu.py — Janbu Simplified Method for non-circular failure surfaces.

Reference: Janbu, N. (1954). Application of composite slip surface for
stability analysis. Proc. European Conference on Stability of Earth Slopes.
"""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field
from math import sin, cos, tan, hypot, radians
from typing import Optional, List, Union
from .geometry import Slope
from .reinforcement import GeosyntheticLayer, SoilNail


def janbu_f0(slope: Slope, slices: list[dict]) -> float:
    """Janbu's correction factor f0 = 1 + b1·[d/L − 1.4·(d/L)²].

    L is the chord joining the ends of the slip surface and d the largest distance
    from the chord to it. b1 = 0.69 for φ = 0, 0.31 for c = 0 and 0.50 for c-φ soil
    (some sources print 0.67 for φ = 0; it changes f0 by less than 0.4 %).
    """
    x1, x2 = slices[0]["x_left"], slices[-1]["x_right"]
    y1, y2 = slope.ground_y(x1), slope.ground_y(x2)
    L = hypot(x2 - x1, y2 - y1)
    d = max(((y2 - y1) * (s["x_mid"] - x1) - (x2 - x1) * (s["y_bot"] - y1)) / L for s in slices)
    ratio = min(max(d, 0.0) / L, 1 / 2.8)  # the fit peaks there; beyond it f0 would fall
    if not any(s["phi_rad"] > 0 for s in slices):
        b1 = 0.69
    elif not any(s["cohesion"] > 0 for s in slices):
        b1 = 0.31
    else:
        b1 = 0.50
    return 1.0 + b1 * (ratio - 1.4 * ratio ** 2)


@dataclass
class JanbuAnalysis:
    """
    Janbu Simplified Method — satisfies horizontal force equilibrium.

    Applicable to:
    - Non-circular slip surfaces
    - Layered soils
    - Retaining structures

    Parameters
    ----------
    slope : Slope  slope geometry
    n_slices : int  number of slices
    """
    slope: Slope
    n_slices: int = 20
    reinforcements: Optional[List[Union[GeosyntheticLayer, SoilNail]]] = None

    def factor_of_safety(self, surface, correction_f0: float | None = None) -> dict:
        """
        Compute Janbu FS for a given failure surface.

        Parameters
        ----------
        surface : CircularSurface or list of (x,y) points for non-circular
        correction_f0 : float | None
            Janbu correction factor f0 (accounts for interslice shear forces).
            If None, computed from the d/L ratio of the slip surface, see janbu_f0.

        Janbu Simplified Eq. (horizontal force equilibrium):
          F0 = Σ [c'·b + (W - u·b)·tan(φ')] / nα  /  Σ W·tan(α)
          nα = cos²(α) · [1 + tan(α)·tan(φ')/F0]
          FS = f0 · F0   (f0 multiplies the converged F0; it does not enter nα)
        """
        # For circular surfaces, use same slice discretization
        from .geometry import CircularSurface
        if isinstance(surface, CircularSurface):
            slices = self.slope.discretize_circle(surface, self.n_slices)
        else:
            # Polilínea [(x, y), ...]: misma discretización que Spencer y
            # Morgenstern-Price. (Hasta 2026-10-31 lanzaba NotImplementedError
            # pese a anunciar superficies no circulares.)
            from .slices import slices_from_polyline
            slices = slices_from_polyline(self.slope, surface, self.n_slices)

        if not slices:
            return {"FS": None, "error": "No valid slices"}

        if correction_f0 is None:
            correction_f0 = janbu_f0(self.slope, slices)

        # Driving: Σ W·tan(α)
        H_d = sum(s["weight_kN"] * sin(s["alpha_rad"]) /
                  max(cos(s["alpha_rad"]), 1e-6) for s in slices)

        # Reinforcement: extra horizontal resisting force (constant, FS-indep.).
        H_reinf = 0.0
        if self.reinforcements and isinstance(surface, CircularSurface):
            for r in self.reinforcements:
                if isinstance(r, GeosyntheticLayer):
                    xi = r.intersect_circle(surface)
                    if xi is None:
                        continue
                    T = r.design_force(xi)
                    H_reinf += T  # already horizontal, per metre run
                elif isinstance(r, SoilNail):
                    hit = r.intersect_circle(surface)
                    if hit is None:
                        continue
                    _, _, L_b = hit
                    T = r.design_force(L_b)
                    a = radians(r.inclination_deg)
                    H_reinf += T * cos(a)  # horizontal component

        # Resistance: iterative
        FS = 1.5
        tol = 1e-5
        converged = False
        for _ in range(100):
            FS_old = FS
            num = 0.0
            for s in slices:
                alpha = s["alpha_rad"]
                W = s["weight_kN"]
                b = s["width"]
                c = s["cohesion"]
                phi = s["phi_rad"]
                u = s["u_kPa"]

                cos_a = max(cos(alpha), 1e-6)
                N_eff = W - u * b

                # Janbu nα denominator term
                n_alpha = cos_a ** 2 * (1 + tan(alpha) * tan(phi) / FS)
                if abs(n_alpha) < 1e-6:
                    n_alpha = 1e-6

                shear = (c * b + N_eff * tan(phi))
                num += shear / n_alpha

            if abs(H_d) < 1e-10:
                break
            FS = (num + H_reinf) / H_d
            if abs(FS - FS_old) < tol:
                converged = True
                break

        FS *= correction_f0

        return {
            "method": "Janbu Simplified",
            "FS": round(FS, 4),
            "correction_f0": correction_f0,
            "converged": converged,
            "n_slices": len(slices),
            "H_reinforcement_kN": round(H_reinf, 2),
        }
