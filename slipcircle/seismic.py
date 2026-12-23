"""
seismic.py — Pseudo-static seismic slope stability analysis.

Reference:
  EC8-5 §4.1.3: Seismic slope stability
  Seed & Martin (1966): Seismic coefficient method
  Newmark (1965): Sliding block analysis for permanent displacement
"""
from __future__ import annotations
import numpy as np
import warnings
from dataclasses import dataclass, replace
from math import sin, cos, tan, log10

from scipy.optimize import brentq

from .geometry import Slope, CircularSurface


@dataclass
class PseudoStaticAnalysis:
    """
    Pseudo-static seismic slope stability.

    Adds horizontal and vertical pseudo-static forces:
        Fh = kh × W  (horizontal, destabilizing)
        Fv = kv × W  (vertical, may be ±)

    Parameters
    ----------
    slope : Slope
    kh : float  horizontal seismic coefficient [dimensionless]
    kv : float  vertical seismic coefficient (default 0); both directions are checked
    n_slices : int
    tol : float  convergence tolerance

    EN 1998-5 §4.1.3.3: F_H = 0,5·α·S·W, that is kh = 0,5·α·S with α = ag/g and S
    the soil factor; F_V = ±0,5·F_H (±0,33·F_H if avg/ag <= 0,6). The reduction
    factor r of §7.3.2.2 is for retaining walls, not for slopes.
    NSR-10 is stricter: Table H.5.2-1 sets kh >= 0,80·amax for soils unless a site
    amplification analysis is made. Do not combine ``from_ec8`` with its FS of 1,05.
    """
    slope: Slope
    kh: float
    kv: float = 0.0
    n_slices: int = 20
    tol: float = 1e-6
    max_iter: int = 100

    @classmethod
    def from_ec8(cls, slope: Slope, ag: float, S: float = 1.0,
                 r: float = 1.0, n_slices: int = 20) -> "PseudoStaticAnalysis":
        """
        Create from EC8-5 parameters.

        Parameters
        ----------
        ag : float  PGA [g] (e.g. 0.15 for moderate seismicity)
        S  : float  soil factor (EC8 Table 3.2)
        r  : float  must be 1.0 for slopes; other values lower kh below §4.1.3.3
        """
        if r != 1.0:
            warnings.warn("el factor r de EN 1998-5 §7.3.2.2 es de muros de contención; en taludes "
                          "(§4.1.3.3) k_h = 0,5·α·S. Con r > 1 el resultado queda del lado inseguro.",
                          UserWarning, stacklevel=2)
        kh = ag * S / (2 * r)
        kv = 0.5 * kh  # avg/ag > 0,6
        return cls(slope=slope, kh=kh, kv=kv, n_slices=n_slices)

    def factor_of_safety(self, surface: CircularSurface) -> dict:
        """
        Pseudo-static FS using modified Bishop formulation.

        EN 1998-5 §4.1.3.3 asks for F_V in both directions, so |kv| is applied
        upwards and downwards and the lower FS is returned (``kv_governing``:
        positive upwards, negative downwards).

          FS = Σ [c'·b + (W·(1 ∓ kv) - u·b)·tan(φ')] / mα(FS)
               ─────────────────────────────────────────────────
               Σ Wm·sin(α) + kh·Σ(W·cos(α))

        Downwards, Wm = W·(1 + kv). Upwards, Wm = W: the relief of the driving
        weight is not taken, which is on the safe side. W·kh acts at the slice base,
        not at its centroid, also on the safe side.
        """
        up = self._fs_one_way(surface, abs(self.kv))
        if self.kv == 0 or up["FS"] is None:
            return up
        down = self._fs_one_way(surface, -abs(self.kv))
        return down if down["FS"] is not None and down["FS"] < up["FS"] else up

    def _fs_one_way(self, surface: CircularSurface, kv: float) -> dict:
        """FS with a single direction of F_V (kv > 0 upwards)."""
        slices = self.slope.discretize_circle(surface, self.n_slices)
        if not slices:
            return {"FS": None, "error": "No valid slices"}

        # Driving moment
        M_d = sum(
            s["weight_kN"] * max(1.0, 1.0 - kv) * sin(s["alpha_rad"])
            + self.kh * s["weight_kN"] * cos(s["alpha_rad"])
            for s in slices
        )
        if M_d <= 0:
            return {"FS": None, "error": "Non-positive driving moment"}

        FS = 1.5
        for iteration in range(self.max_iter):
            FS_old = FS
            numerator = 0.0
            for s in slices:
                alpha = s["alpha_rad"]
                W  = s["weight_kN"] * (1 - kv)
                b  = s["width"]
                c  = s["cohesion"]
                phi = s["phi_rad"]
                u  = s["u_kPa"]

                N_eff = W - u * b
                shear_resist = c * b + N_eff * tan(phi)

                m_alpha = cos(alpha) + sin(alpha) * tan(phi) / FS
                if abs(m_alpha) < 1e-8:
                    m_alpha = 1e-8
                numerator += shear_resist / m_alpha

            FS = numerator / M_d
            if abs(FS - FS_old) < self.tol:
                break

        return {
            "method": "Pseudo-static (Bishop modified)",
            "FS": round(FS, 4),
            "kh": self.kh,
            "kv": self.kv,
            "kv_governing": kv,
            "n_slices": len(slices),
            "iterations": iteration + 1,
            "converged": abs(FS - FS_old) < self.tol,
        }

    @staticmethod
    def newmark_integration(time: np.ndarray, accel_g: np.ndarray,
                             ky_g: float, downslope_only: bool = True) -> dict:
        """
        Direct double integration of the Newmark sliding-block equation.

        Solves the rigid-block-on-inclined-plane model: whenever the input
        acceleration (in units of g) exceeds the yield acceleration ``ky_g``,
        the relative velocity is integrated using

            v(t+dt) = v(t) + (a(t) - ky·g) · dt

        and clamped to ``v >= 0``; displacement is the time integral of v.

        Parameters
        ----------
        time : ndarray   time series [s]
        accel_g : ndarray   ground acceleration parallel to slope [g]
        ky_g : float    yield coefficient [g]
        downslope_only : bool
            If True (default), only positive (downslope) sliding is integrated,
            matching the asymmetric, one-sided Newmark model used in
            slope-stability practice (Jibson 2007).

        Returns
        -------
        dict with arrays of velocity and displacement and the peak slip [m].
        """
        time = np.asarray(time, dtype=float)
        a = np.asarray(accel_g, dtype=float) * 9.81  # m/s2
        ay = ky_g * 9.81

        n = len(time)
        v = np.zeros(n)
        d = np.zeros(n)
        for i in range(1, n):
            dt = time[i] - time[i - 1]
            exc = a[i] - ay  # downslope direction positive
            if downslope_only:
                if v[i - 1] > 0 or exc > 0:
                    v[i] = v[i - 1] + exc * dt
                    if v[i] < 0:
                        v[i] = 0.0
                else:
                    v[i] = 0.0
            else:
                v[i] = v[i - 1] + (a[i] - np.sign(v[i - 1] or exc) * ay) * dt
            d[i] = d[i - 1] + 0.5 * (v[i] + v[i - 1]) * dt

        return {
            "method": "Newmark (direct double integration)",
            "velocity_m_s": v,
            "displacement_m": d,
            "peak_displacement_m": float(d.max()),
            "ky_g": ky_g,
        }

    def yield_coefficient(self, surface: CircularSurface) -> float:
        """k_y: k_h que lleva a FS = 1 la superficie dada, con k_v = 0.

        Devuelve 0 si la superficie ya es inestable sin sismo.
        """
        def excess(kh: float) -> float:
            r = replace(self, kh=kh, kv=0.0).factor_of_safety(surface)
            if r["FS"] is None:
                raise ValueError(r["error"])
            return r["FS"] - 1.0

        if excess(0.0) <= 0.0:
            return 0.0
        hi = 1.0
        while excess(hi) > 0.0:
            hi *= 2.0
            if hi > 64.0:
                raise ValueError("no se alcanza FS = 1 con k_h <= 64")
        return float(brentq(excess, 0.0, hi, xtol=1e-5))

    def newmark_displacement(self, ag_peak: float, surface: CircularSurface | None = None,
                             ky: float | None = None, limit_m: float = 0.30) -> dict:
        """
        Estimate Newmark sliding block displacement [m].

        Simplified Ambraseys-Menu (1988) empirical formula:
          log(D) = 0.90 + log[(1-ky/kmax)^2.53 · (ky/kmax)^(-1.09)]

        Parameters
        ----------
        ag_peak : float  peak acceleration of the sliding mass [g]
        surface : CircularSurface  slip surface from which k_y is computed (FS = 1)
        ky : float  yield coefficient [g], instead of ``surface``
        limit_m : float  tolerable displacement [m]. It is a project criterion:
            0.30 m is only a default, not a value taken from EN 1998-5.

        Returns
        -------
        dict with estimated displacement [m] and ``within_limit``. The displacement
        is None if the slope is unstable without earthquake (k_y = 0).
        """
        if ky is None:
            if surface is None:
                raise ValueError("indica surface o ky: k_h del análisis no es la aceleración de fluencia")
            ky = self.yield_coefficient(surface)
        out = {"method": "Newmark (Ambraseys-Menu)", "ky": ky, "kmax": ag_peak, "limit_m": limit_m}
        if ky <= 0.0:
            return {**out, "displacement_m": None, "displacement_cm": None, "within_limit": False,
                    "note": "FS <= 1 sin sismo: el talud es inestable y la formula no aplica"}
        if ag_peak <= 0.0 or ky >= ag_peak:
            return {**out, "displacement_m": 0.0, "displacement_cm": 0.0, "within_limit": True,
                    "note": "ky >= kmax: sin deslizamiento"}
        ratio = ky / ag_peak
        D_m = 10 ** (0.90 + log10((1 - ratio) ** 2.53 * ratio ** -1.09)) / 100
        return {**out, "ratio_ky_kmax": round(ratio, 4), "displacement_m": round(D_m, 4),
                "displacement_cm": round(100 * D_m, 2), "within_limit": D_m <= limit_m,
                "note": "estimacion mediana de cribado"}
