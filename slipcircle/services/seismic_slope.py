"""Servicio sismico pseudo-estatico para taludes (EC8-5)."""
from __future__ import annotations
from dataclasses import dataclass

from ..seismic import PseudoStaticAnalysis
from ..exceptions import GeometryError, CodeError
from ._common import SlopeSpec, CircleSpec, build_slope, build_circle


@dataclass(frozen=True)
class SeismicSlopeInput:
    slope: SlopeSpec
    circle: CircleSpec
    kh: float
    kv: float = 0.0
    n_slices: int = 30
    ag_peak: float | None = None    # opcional: si se da, calcula desplazamiento Newmark
    limit_m: float = 0.30           # desplazamiento tolerable (criterio de proyecto)


@dataclass(frozen=True)
class SeismicSlopeResult:
    FS: float
    kh: float
    kv: float
    n_slices: int
    iterations: int
    displacement_m: float | None
    ky: float | None
    within_limit: bool | None
    method: str = "Pseudo-static (Bishop modified)"


def analyze(inp: SeismicSlopeInput) -> SeismicSlopeResult:
    """Analisis pseudo-estatico + opcional Newmark."""
    if inp.kh < 0:
        raise CodeError(f"kh debe ser >= 0 (kh={inp.kh}).")
    slope = build_slope(inp.slope)
    surface = build_circle(inp.circle)
    psa = PseudoStaticAnalysis(
        slope=slope, kh=inp.kh, kv=inp.kv, n_slices=inp.n_slices,
    )
    r = psa.factor_of_safety(surface)
    if r.get("FS") is None:
        raise GeometryError(r.get("error", "Superficie invalida"))

    disp = None
    ky = None
    within = None
    if inp.ag_peak is not None:
        nm = psa.newmark_displacement(ag_peak=inp.ag_peak, surface=surface, limit_m=inp.limit_m)
        disp, ky, within = nm["displacement_m"], nm["ky"], nm["within_limit"]

    return SeismicSlopeResult(
        FS=float(r["FS"]),
        kh=float(r["kh"]),
        kv=float(r["kv"]),
        n_slices=int(r["n_slices"]),
        iterations=int(r["iterations"]),
        displacement_m=disp,
        ky=ky,
        within_limit=within,
    )
