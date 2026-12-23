"""
search.py — Search for the critical circular failure surface.

A coarse grid of centres and radii followed by a Nelder-Mead refinement from the
best grid circles. Without the refinement the grid alone missed the minimum by
5-25 % on published benchmarks (ACADS 1(a), Taylor).
"""
from __future__ import annotations

from dataclasses import dataclass
from math import hypot

import numpy as np
from scipy.optimize import minimize

from .bishop import BishopAnalysis
from .geometry import CircularSurface, Slope
from .janbu import JanbuAnalysis
from .janbu_generalized import JanbuGeneralizedAnalysis
from .morgenstern_price import MorgensternPriceAnalysis
from .spencer import SpencerAnalysis

_METHODS = {
    "bishop": (BishopAnalysis, "Bishop Simplified"),
    "spencer": (SpencerAnalysis, "Spencer"),
    "morgenstern_price": (MorgensternPriceAnalysis, "Morgenstern-Price"),
    "janbu": (JanbuAnalysis, "Janbu Simplified"),
    "janbu_generalized": (JanbuGeneralizedAnalysis, "Janbu Generalized"),
}
_ALIASES = {"mp": "morgenstern_price"}
_DIRECT = ("bishop", "janbu")      # baratos: se evalúan en toda la malla
_N_SCREENED = 12                   # círculos preseleccionados con Bishop para los demás
_M_ALPHA_MIN = 0.2                 # por debajo, la normal de Bishop en el pie no es fiable
_INVALID = 1e6


@dataclass
class CriticalSurfaceSearch:
    """
    Search for the minimum FS circular failure surface.

    Parameters
    ----------
    slope : Slope  must rise towards +x (see ``Slope.mirrored``)
    method : str  'bishop' (default), 'spencer', 'morgenstern_price', 'janbu' or
        'janbu_generalized'. Except for 'bishop' and 'janbu', which are
        fast, the grid is screened with Bishop and the method is
        applied to the best circles and to the refinement.
    n_slices : int  slices for stability calculation
    n_cx, n_cy : int  grid points in x and y for circle centers
    n_R : int  number of radii to try per center
    max_depth_below_toe : float  deepest point allowed, as a multiple of the slope
        height. If the result has ``limited_by_depth`` the minimum may be deeper.
    require_toe_exit : bool  only circles through the toe (within 0.1·H). It leaves
        out base and face failures, so it is off by default.
    refine : bool  Nelder-Mead from the best grid circles
    """
    slope: Slope
    method: str = "bishop"
    n_slices: int = 20
    n_cx: int = 10
    n_cy: int = 10
    n_R: int = 8
    max_depth_below_toe: float = 0.5
    require_toe_exit: bool = False
    refine: bool = True

    # ------------------------------------------------------------------
    def _method_key(self) -> str:
        key = self.method.strip().lower().replace("-", "_")
        key = _ALIASES.get(key, key)
        if key not in _METHODS:
            raise ValueError(f"Unsupported search method {self.method!r}. Use one of {sorted(_METHODS)}.")
        return key

    def _fs(self, analyzer, cx: float, cy: float, R: float) -> float | None:
        """FS of an admissible circle; None if it is not one or the FS is not reliable."""
        toe_x, toe_y = self.slope.face_toe
        H = self._height()
        if R <= 0 or cy <= self.slope.ground_y(cx) + 0.1:
            return None
        if cy < self.slope.ground_y(cx + R):
            return None  # el arco no llega al terreno: quedaría un corte vertical sin resistencia
        if cy - R < toe_y - self.max_depth_below_toe * H - 1e-9:
            return None
        if self.require_toe_exit and abs(hypot(cx - toe_x, cy - toe_y) - R) > 0.1 * H:
            return None
        surface = CircularSurface(cx, cy, R)
        extent = self.slope.circle_ground_extent(surface)
        if extent is None or extent[1] - extent[0] < 0.5 * H:
            return None
        result = analyzer.factor_of_safety(surface)
        fs = result.get("FS")
        if fs is None or not np.isfinite(fs) or fs <= 0.0 or not result.get("converged", True):
            return None
        if result.get("m_alpha_min", 1.0) < _M_ALPHA_MIN:
            return None
        return float(fs)

    def _height(self) -> float:
        return self.slope.face_crest[1] - self.slope.face_toe[1]

    def _radii(self, cx: float, cy: float) -> np.ndarray:
        toe_x, toe_y = self.slope.face_toe
        H = self._height()
        if self.require_toe_exit:
            return hypot(cx - toe_x, cy - toe_y) + 0.1 * H * np.linspace(-1.0, 1.0, self.n_R)
        xs = np.linspace(self.slope.toe[0], self.slope.crest[0], 401)
        ys = np.interp(xs, *self.slope._profile_arr.T)
        r_min = float(np.min(np.hypot(xs - cx, ys - cy)))
        r_max = cy - toe_y + self.max_depth_below_toe * H
        if r_max <= r_min:
            return np.empty(0)
        return np.linspace(r_min, r_max, self.n_R + 1)[1:]

    def _refine(self, analyzer, start: tuple[float, float, float]) -> tuple[float, tuple] | None:
        def objective(v: np.ndarray) -> float:
            fs = self._fs(analyzer, *map(float, v))
            return _INVALID if fs is None else fs

        x0 = np.array(start, dtype=float)
        step = 0.1 * self._height()
        # El radio crece menos que el centro: así el símplex no nace fuera del límite de fondo.
        simplex = np.array([x0, x0 + [step, 0, 0], x0 + [0, step, step], x0 + [0, 0, -step]])
        opt = minimize(objective, x0, method="Nelder-Mead",
                       options={"maxiter": 150, "xatol": 1e-3 * self._height(), "fatol": 1e-4,
                                "initial_simplex": simplex})
        return None if opt.fun >= _INVALID else (float(opt.fun), tuple(map(float, opt.x)))

    def _result(self, label: str, fs: float, circle: tuple[float, float, float]) -> dict:
        cx, cy, R = circle
        H = self._height()
        floor = self.slope.face_toe[1] - self.max_depth_below_toe * H
        return {
            "method": label,
            "critical_FS": round(fs, 4),
            "critical_surface": {"cx": round(cx, 3), "cy": round(cy, 3), "R": round(R, 3)},
            "limited_by_depth": bool(cy - R <= floor + 0.02 * H),
        }

    # ------------------------------------------------------------------
    def search(self, verbose: bool = False) -> dict:
        """
        Grid search over circle centers and radii, refined with Nelder-Mead.

        Centres go from half a height outside the toe to half a height behind the
        crest edge, and from 0.2·H above the crest up to 2·H or the length of the
        face. Radii go from tangent to the ground to tangent to the depth limit.

        Returns
        -------
        dict with critical FS, critical surface parameters, and the best grid results.
        """
        key = self._method_key()
        cls, label = _METHODS[key]
        n_tried = self.n_cx * self.n_cy * self.n_R
        H = self._height()
        if H <= 0:
            return {"critical_FS": None, "n_surfaces_tried": n_tried, "n_valid": 0,
                    "error": "The slope must rise towards +x: use slope.mirrored()"}

        analyzer = cls(self.slope, n_slices=self.n_slices)
        screen = analyzer if key in _DIRECT else BishopAnalysis(self.slope, n_slices=self.n_slices)
        (toe_x, _), (crest_x, crest_y) = self.slope.face_toe, self.slope.face_crest
        found = []
        for cx in np.linspace(toe_x - 0.5 * H, crest_x + 0.5 * H, self.n_cx):
            for cy in np.linspace(crest_y + 0.2 * H, crest_y + max(2.0 * H, crest_x - toe_x), self.n_cy):
                for R in self._radii(float(cx), float(cy)):
                    fs = self._fs(screen, float(cx), float(cy), float(R))
                    if fs is not None:
                        found.append((fs, (float(cx), float(cy), float(R))))
        n_valid = len(found)
        found.sort()
        if screen is not analyzer:
            rated = [(self._fs(analyzer, *c), c) for _, c in found[:_N_SCREENED]]
            found = sorted((fs, c) for fs, c in rated if fs is not None)
        if not found:
            return {"critical_FS": None, "error": "No valid failure surfaces found",
                    "n_surfaces_tried": n_tried, "n_valid": n_valid}

        best = found[0]
        if self.refine:
            for _, circle in self._starts(found, 3 if key in _DIRECT else 1):
                refined = self._refine(analyzer, circle)
                if refined is not None and refined[0] < best[0]:
                    best = refined
        return {
            **self._result(f"{label} (grid search)", *best),
            "n_surfaces_tried": n_tried,
            "n_valid": n_valid,
            "all_results": [{"cx": round(c[0], 2), "cy": round(c[1], 2), "R": round(c[2], 2),
                             "FS": round(fs, 4)} for fs, c in found[:20]],
        }

    def _starts(self, found: list, n: int) -> list:
        """Mejores círculos de la malla con fondos distintos (pie, cara y base)."""
        starts: list = []
        for fs, c in found:
            if all(abs((c[1] - c[2]) - (s[1] - s[2])) > 0.15 * self._height() for _, s in starts):
                starts.append((fs, c))
                if len(starts) == n:
                    break
        return starts

    def optimize_circle(self, initial_surface: CircularSurface | None = None) -> dict:
        """Refine a circle with Nelder-Mead; without ``initial_surface`` it is ``search``."""
        key = self._method_key()
        cls, label = _METHODS[key]
        if initial_surface is None:
            return self.search()
        analyzer = cls(self.slope, n_slices=self.n_slices)
        start = (initial_surface.cx, initial_surface.cy, initial_surface.R)
        best = self._refine(analyzer, start) if self._height() > 0 else None
        if best is None:
            return {"critical_FS": None, "error": "No valid failure surfaces near initial_surface"}
        return self._result(f"{label} (Nelder-Mead)", *best)


def grid_search(slope: Slope, method: str = "bishop", **kwargs) -> dict:
    """Convenience wrapper for :class:`CriticalSurfaceSearch`."""
    return CriticalSurfaceSearch(slope=slope, method=method, **kwargs).search()


def optimize_circle(slope: Slope, method: str = "bishop", **kwargs) -> dict:
    """Convenience wrapper for local Nelder-Mead circle optimization."""
    initial_surface = kwargs.pop("initial_surface", None)
    return CriticalSurfaceSearch(slope=slope, method=method, **kwargs).optimize_circle(initial_surface=initial_surface)
