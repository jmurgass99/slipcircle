"""Valores independientes para los fallos de la auditoría de diciembre de 2026.

Fuentes:
- Fredlund y Krahn (1977), talud homogéneo 1V:2H de 40 ft: c' = 600 psf, φ' = 20°,
  γ = 120 pcf, círculo (120, 90), R = 80. Factores tomados del manual de verificación de
  Slide2 (problema 21), que los tabula. La geometría está allí solo en figura: coronación
  en (60, 60) y pie en (140, 20); la valida el caso seco, que se comprueba aparte.
- ACADS 1(a): c' = 3 kPa, φ' = 19,6°, γ = 20; referencia 1,00, Bishop 0,987 (mismo manual,
  problema 1). Geometría también en figura: 1V:2H, H = 10 m.
- Taylor (1937), φ = 0, β = 60°: N_s = γH/c = 5,24. Comprobado minimizando la forma cerrada
  c·R²·θ/ΣW·x fuera del paquete: 5,247.
- El resto son integraciones de área o equilibrios escritos aquí, sin usar las dovelas
  del paquete.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from slipcircle import (
    BishopAnalysis, CircularSurface, CriticalSurfaceSearch, GeosyntheticLayer,
    JanbuAnalysis, JanbuGeneralizedAnalysis, MorgensternPriceAnalysis, PiezometricLine,
    PseudoStaticAnalysis, RuModel, Slope, SoilLayer, SoilNail, SpencerAnalysis,
    slices_from_circle,
)
from slipcircle.reinforcement import reinforcement_moment

ALL_METHODS = [BishopAnalysis, JanbuAnalysis, SpencerAnalysis, MorgensternPriceAnalysis,
               JanbuGeneralizedAnalysis]


def _fk(ru: float = 0.0, **kw) -> tuple[Slope, CircularSurface]:
    """Fredlund y Krahn reflejado (x → −x) para que el talud ascienda hacia +x."""
    soil = SoilLayer("FK", cohesion=600.0, friction_angle=20.0, unit_weight=120.0, ru=ru)
    return (Slope([(-140.0, 20.0), (-60.0, 60.0)], [soil], [200.0], **kw),
            CircularSurface(-120.0, 90.0, 80.0))


def _bishop_by_area(ground, gamma, strength, c: CircularSurface, n: int = 1500) -> float:
    """Bishop con el peso integrado sobre una nube de puntos (x, y), no por dovelas del paquete."""
    x = np.linspace(c.cx - c.R, c.cx + c.R, n + 1)
    x = 0.5 * (x[1:] + x[:-1])
    dx = 2 * c.R / n
    yb = c.cy - np.sqrt(c.R ** 2 - (x - c.cx) ** 2)
    yt = np.interp(x, *zip(*ground))
    y = np.linspace(yb.min(), yt.max(), 3001)
    y = 0.5 * (y[1:] + y[:-1])
    dy = y[1] - y[0]
    X, Y = np.meshgrid(x, y)
    W = np.where((Y > yb) & (Y < yt), gamma(X, Y), 0.0).sum(axis=0) * dx * dy
    keep = yt > yb
    coh, tan_phi = strength(x, yb)
    sa = (x - c.cx) / c.R
    ca = np.sqrt(1 - sa ** 2)
    fs = 1.0
    for _ in range(300):
        fs = np.sum(((coh * dx + W * tan_phi) / (ca + sa * tan_phi / fs))[keep]) / np.sum((W * sa)[keep])
    return float(fs)


EMB = [(0.0, 0.0), (12.0, 6.0), (40.0, 6.0)]


def _embankment(**kw) -> Slope:
    return Slope(EMB, [SoilLayer("relleno", 0.0, 35.0, 20.0), SoilLayer("arcilla", 20.0, 0.0, 15.0)],
                 [0.0, 20.0], layer_reference="elevation", **kw)


class TestLayeredWeight:

    @pytest.mark.parametrize("R", [13.0, 15.0])
    def test_embankment_on_soft_clay(self, R):
        c = CircularSurface(5.1, 9.2, R)
        ref = _bishop_by_area(
            EMB, lambda x, y: np.where(y >= 0, 20.0, 15.0),
            lambda x, yb: (np.where(yb >= 0, 0.0, 20.0),
                           np.where(yb >= 0, math.tan(math.radians(35.0)), 0.0)), c)
        assert BishopAnalysis(_embankment(), n_slices=200).factor_of_safety(c)["FS"] == pytest.approx(ref, rel=0.005)

    def test_every_method_sees_the_same_total_weight(self):
        """ΣW = γ₁·A₁ + γ₂·A₂; A₂ es el segmento circular bajo y = 0 (fórmula cerrada)."""
        c = CircularSurface(5.1, 9.2, 13.0)
        half = math.acos(c.cy / c.R)
        area_clay = c.R ** 2 * (half - math.sin(half) * math.cos(half))
        x = np.linspace(-4.2, 20.0, 400_001)
        yb = c.cy - np.sqrt(np.maximum(c.R ** 2 - (x - c.cx) ** 2, 0.0))
        fill = np.clip(np.interp(x, *zip(*EMB)) - np.maximum(yb, 0.0), 0.0, None)
        expected = 15.0 * area_clay + 20.0 * float(np.sum(fill) * (x[1] - x[0]))
        s = _embankment()
        assert sum(q["weight_kN"] for q in slices_from_circle(s, c, 200)) == pytest.approx(expected, rel=0.003)
        assert sum(q["weight_kN"] for q in s.discretize_circle(c, 200)) == pytest.approx(expected, rel=0.003)

    @pytest.mark.parametrize("n", [20, 30, 40])
    def test_fs_does_not_jump_with_the_number_of_slices(self, n):
        """Con pocas dovelas el FS queda a menos del 1 % de la integración de área."""
        c = CircularSurface(4.5, 9.3, 14.6)
        ref = _bishop_by_area(
            EMB, lambda x, y: np.where(y >= 0, 20.0, 15.0),
            lambda x, yb: (np.where(yb >= 0, 0.0, 20.0),
                           np.where(yb >= 0, math.tan(math.radians(35.0)), 0.0)), c)
        assert BishopAnalysis(_embankment(), n_slices=n).factor_of_safety(c)["FS"] == pytest.approx(ref, rel=0.01)

    def test_interfaces_parallel_to_surface(self):
        """Columna de 6 m con 3 m a 17 y 3 m a 20 kN/m³: 111 kPa."""
        s = Slope([(0, 0), (20, 10), (30, 10)],
                  [SoilLayer("a", 5, 28, 17), SoilLayer("b", 45, 22, 20)], [3.0, 25.0])
        assert s.column_weight(25.0, 4.0) == pytest.approx(111.0)

    def test_saturated_unit_weight_below_water(self):
        """4 m a 18 sobre el agua y 6 m a 21 bajo ella: 198 kPa."""
        s = Slope([(0, 0), (20, 10), (30, 10)], [SoilLayer("a", 5, 28, 18, sat_unit_weight=21)],
                  [25.0], water_table_y=6.0)
        assert s.column_weight(25.0, 0.0) == pytest.approx(198.0)


class TestPorePressure:

    PUBLISHED = [(BishopAnalysis, 2.080, 1.766), (SpencerAnalysis, 2.073, 1.761)]

    @pytest.mark.parametrize("cls,dry,wet", PUBLISHED)
    def test_fredlund_krahn_ru(self, cls, dry, wet):
        for ru, ref in ((0.0, dry), (0.25, wet)):
            s, c = _fk(ru)
            assert cls(s, n_slices=60).factor_of_safety(c)["FS"] == pytest.approx(ref, rel=0.01)

    def test_pseudostatic_with_zero_kh_equals_published_ru_value(self):
        s, c = _fk(0.25)
        assert PseudoStaticAnalysis(s, kh=0.0, n_slices=60).factor_of_safety(c)["FS"] == pytest.approx(1.766, rel=0.01)

    @pytest.mark.parametrize("cls", ALL_METHODS)
    def test_ru_model_and_layer_ru_agree_and_reduce_fs(self, cls):
        def fs(slope, c):
            return cls(slope, n_slices=40).factor_of_safety(c)["FS"]
        dry, layer, model = _fk(), _fk(0.25), _fk(water_model=RuModel(0.25))
        assert fs(*layer) < 0.95 * fs(*dry)
        assert fs(*model) == pytest.approx(fs(*layer), rel=1e-3)

    @pytest.mark.parametrize("cls", ALL_METHODS)
    def test_piezometric_line_reaches_every_method(self, cls):
        """Una línea piezométrica horizontal equivale al freático en la misma cota."""
        line = PiezometricLine([(-200.0, 20.0), (0.0, 20.0)], gamma_w=9.81)
        a, c = _fk(water_model=line)
        b, _ = _fk(water_table_y=20.0)
        dry, _ = _fk()
        fa, fb, fd = (cls(s, n_slices=40).factor_of_safety(c)["FS"] for s in (a, b, dry))
        assert fa == pytest.approx(fb, rel=1e-6)
        assert fa < fd


class TestSearch:

    @pytest.mark.parametrize("foreland", [0.0, 10.0, 30.0])
    def test_acads_1a_default_search(self, foreland):
        prof = ([(-foreland, 0.0)] if foreland else []) + [(0.0, 0.0), (20.0, 10.0), (40.0, 10.0)]
        r = CriticalSurfaceSearch(Slope(prof, [SoilLayer("s", 3.0, 19.6, 20.0)], [50.0])).search()
        assert r["critical_FS"] == pytest.approx(0.987, abs=0.01)

    def test_taylor_60_degrees_default_search(self):
        H, dx = 10.0, 10.0 / math.tan(math.radians(60.0))
        s = Slope([(0, 0), (dx, H), (dx + 30, H)], [SoilLayer("a", 20.0 * H / 5.24, 0.0, 20.0)], [60.0])
        assert CriticalSurfaceSearch(s, n_slices=40).search()["critical_FS"] == pytest.approx(1.0, abs=0.02)

    def test_default_search_reaches_soft_foundation(self):
        """El círculo (5,1; 9,2; 12) corta la arcilla: el mínimo no puede superar su FS."""
        s = _embankment()
        r = CriticalSurfaceSearch(s).search()
        known = _bishop_by_area(
            EMB, lambda x, y: np.where(y >= 0, 20.0, 15.0),
            lambda x, yb: (np.where(yb >= 0, 0.0, 20.0),
                           np.where(yb >= 0, math.tan(math.radians(35.0)), 0.0)),
            CircularSurface(5.1, 9.2, 12.0))
        assert r["critical_FS"] <= known * 1.005
        assert r["limited_by_depth"] is True

    def test_slope_descending_to_the_right(self):
        soil = [SoilLayer("s", 3.0, 19.6, 20.0)]
        s = Slope([(0.0, 10.0), (20.0, 10.0), (40.0, 0.0), (50.0, 0.0)], soil, [50.0])
        assert "mirrored" in CriticalSurfaceSearch(s).search()["error"]
        assert CriticalSurfaceSearch(s.mirrored()).search()["critical_FS"] == pytest.approx(0.987, abs=0.01)


class TestSeismicDisplacement:

    def _case(self, cu):
        return (Slope([(0, 0), (20, 10), (30, 10)], [SoilLayer("a", cu, 0.0, 18.0)], [40.0]),
                CircularSurface(15.0, 22.0, 24.0))

    def _ky_by_hand(self, cu, c):
        """φ = 0: c·L·R = ΣW·(x − c_x) + k_y·R·ΣW·cos α  (W_h en la base)."""
        x = np.linspace(c.cx - c.R, c.cx + c.R, 400_001)
        yb = c.cy - np.sqrt(np.maximum(c.R ** 2 - (x - c.cx) ** 2, 0.0))
        h = np.clip(np.interp(x, [0, 20, 30], [0, 10, 10]) - yb, 0.0, None)
        W = 18.0 * h * (x[1] - x[0])
        inside = x[h > 0]
        L = c.R * (math.asin((inside[-1] - c.cx) / c.R) - math.asin((inside[0] - c.cx) / c.R))
        sa = (x - c.cx) / c.R
        return (cu * L - np.sum(W * sa)) / np.sum(W * np.sqrt(1 - sa ** 2))

    @pytest.mark.parametrize("cu", [30.0, 40.0])
    def test_yield_coefficient_and_displacement(self, cu):
        s, c = self._case(cu)
        ky = self._ky_by_hand(cu, c)
        ps = PseudoStaticAnalysis.from_ec8(s, ag=0.4, S=1.2, n_slices=200)
        assert ps.yield_coefficient(c) == pytest.approx(ky, rel=0.01)
        q = ky / 0.4
        d_cm = 10 ** (0.90 + math.log10((1 - q) ** 2.53 * q ** -1.09))
        assert ps.newmark_displacement(ag_peak=0.4, surface=c)["displacement_cm"] == pytest.approx(d_cm, rel=0.03)

    def test_statically_unstable_slope_is_never_acceptable(self):
        s, c = self._case(10.0)
        r = PseudoStaticAnalysis.from_ec8(s, ag=0.3).newmark_displacement(ag_peak=0.3, surface=c)
        assert r["displacement_m"] is None and r["within_limit"] is False

    def test_needs_yield_information(self):
        s, _ = self._case(30.0)
        with pytest.raises(ValueError):
            PseudoStaticAnalysis(s, kh=0.1).newmark_displacement(ag_peak=0.3)

    def test_r_factor_belongs_to_walls(self):
        """EN 1998-5 §4.1.3.3: F_H = 0,5·α·S·W, sin r (r es de muros de contención)."""
        s, _ = self._case(30.0)
        assert PseudoStaticAnalysis.from_ec8(s, ag=0.2, S=1.2).kh == pytest.approx(0.12)
        with pytest.warns(UserWarning, match="muros"):
            PseudoStaticAnalysis.from_ec8(s, ag=0.2, S=1.2, r=1.5)


class TestReinforcement:
    C = CircularSurface(0.0, 10.0, 10.0)     # corta y = 4 en x = ±8

    def _slope(self):
        return Slope([(-10, 0), (10, 10), (30, 10)], [SoilLayer("s", 5, 30, 18)], [30.0])

    def test_geosynthetic_anchorage_is_on_the_resisting_side(self):
        """Quedan 0,5 m tras el círculo: T = 2·10·0,5 = 10 kN/m; brazo 6 m → 60 kN·m/m."""
        g = GeosyntheticLayer(y=4.0, x_left=-2.0, x_right=8.5, T_allow=200.0, tau_bond=10.0)
        assert reinforcement_moment([g], self.C, self._slope()) == pytest.approx(60.0)

    def test_geosynthetic_pullout_from_the_sliding_mass(self):
        """0,5 m dentro de la masa y sin unión al paramento: también 10 kN/m."""
        g = GeosyntheticLayer(y=4.0, x_left=7.5, x_right=30.0, T_allow=200.0, tau_bond=10.0)
        assert reinforcement_moment([g], self.C, self._slope()) == pytest.approx(60.0)
        g.facing_capacity = 15.0
        assert reinforcement_moment([g], self.C, self._slope()) == pytest.approx(150.0)

    def test_geosynthetic_crossing_only_the_toe_side_does_not_resist(self):
        g = GeosyntheticLayer(y=4.0, x_left=-12.0, x_right=0.0, T_allow=200.0)
        assert reinforcement_moment([g], self.C, self._slope()) == 0.0

    def test_polyline_uses_the_same_crossing_as_the_circle(self):
        x = np.linspace(-9.9, 9.9, 2001)
        poly = list(zip(x, 10.0 - np.sqrt(100.0 - x ** 2)))
        g = GeosyntheticLayer(y=4.0, x_left=-12.0, x_right=8.5, T_allow=200.0, tau_bond=10.0)
        assert g.intersect_polyline(poly) == pytest.approx(8.0, abs=1e-3)
        n = SoilNail(-12.0, 4.0, 0.0, 22.0, 100.0)
        assert n.intersect_polyline(poly)[2] == pytest.approx(2.0, abs=1e-3)

    def test_nail_anchorage_counts_from_the_exit_crossing(self):
        """Cabeza en x = −12 y 22 m horizontales: sale del círculo en x = 8; quedan 2 m."""
        assert SoilNail(-12.0, 4.0, 0.0, 22.0, 100.0).intersect_circle(self.C)[2] == pytest.approx(2.0)
        assert SoilNail(-12.0, 4.0, 0.0, 10.0, 100.0).intersect_circle(self.C) is None

    def test_nail_force_per_metre_uses_horizontal_spacing(self):
        """π·0,1·80·2 = 50,27 kN por bulón; a 1,5 m, 33,51 kN/m; brazo 6 m."""
        n = SoilNail(0.0, 4.0, 0.0, 10.0, 100.0, spacing_h=1.5)
        assert reinforcement_moment([n], self.C, self._slope()) == pytest.approx(math.pi * 0.1 * 80 * 2 / 1.5 * 6)


class TestApi:

    def _client(self):
        pytest.importorskip("fastapi")
        from fastapi.testclient import TestClient
        from slipcircle.api.app import app
        return TestClient(app)

    def test_horizontal_layers_and_piezometric_line(self):
        payload = {
            "slope": {"profile": EMB, "layer_reference": "elevation",
                      "piezometric_line": [[-20, 0], [12, 3], [40, 4]],
                      "layers": [
                          {"name": "r", "cohesion": 0, "friction_angle": 35, "unit_weight": 20, "depth_bottom": 0},
                          {"name": "a", "cohesion": 20, "friction_angle": 0, "unit_weight": 15, "depth_bottom": 20}]},
            "circle": {"cx": 5.1, "cy": 9.2, "R": 13.0}, "n_slices": 60}
        c = CircularSurface(5.1, 9.2, 13.0)
        s = _embankment(water_model=PiezometricLine([(-20, 0), (12, 3), (40, 4)]))
        r = self._client().post("/api/slope/bishop", json=payload)
        assert r.status_code == 200
        assert r.json()["FS"] == pytest.approx(BishopAnalysis(s, n_slices=60).factor_of_safety(c)["FS"])


class TestJanbuSimplified:
    """Equilibrio horizontal: FS = f0·Σ[(c·b + (W − u·b)·tan φ)/(cos²α·(1 + tan α·tan φ/FS))]/ΣW·tan α."""

    def test_acads_1a_published_corrected_value(self):
        """Janbu corregido publicado: 0,990 (manual de Slide2, problema 1)."""
        s = Slope([(0.0, 0.0), (20.0, 10.0), (40.0, 10.0)], [SoilLayer("s", 3.0, 19.6, 20.0)], [50.0])
        r = CriticalSurfaceSearch(s, method="janbu", n_slices=40).search()
        assert r["critical_FS"] == pytest.approx(0.990, abs=0.02)

    def test_phi_zero_closed_form(self):
        """φ = 0: ΣW·tan α = (c/F)·Σb/cos²α, integrado aquí sobre el arco."""
        s = Slope([(0, 0), (20, 10), (30, 10)], [SoilLayer("a", 25.0, 0.0, 18.0)], [40.0])
        c = CircularSurface(15.0, 22.0, 24.0)
        x = np.linspace(c.cx - c.R, c.cx + c.R, 400_001)
        yb = c.cy - np.sqrt(np.maximum(c.R ** 2 - (x - c.cx) ** 2, 0.0))
        h = np.interp(x, [0, 20, 30], [0, 10, 10]) - yb
        x, h = x[h > 0], h[h > 0]
        sa = (x - c.cx) / c.R
        ref = 25.0 * np.sum(1 / (1 - sa ** 2)) / np.sum(18.0 * h * sa / np.sqrt(1 - sa ** 2))
        fs = JanbuAnalysis(s, n_slices=200).factor_of_safety(c, correction_f0=1.0)["FS"]
        assert fs == pytest.approx(ref, rel=0.005)

    def test_correction_factor_uses_depth_ratio(self):
        """Círculo con cuerda horizontal L = 16 y flecha d = 4: d/L = 0,25.
        f0 = 1 + 0,5·(0,25 − 1,4·0,0625) = 1,08125."""
        s = Slope([(-20, 0), (20, 0)], [SoilLayer("s", 5.0, 20.0, 18.0)], [30.0])
        from slipcircle.janbu import janbu_f0
        sl = slices_from_circle(s, CircularSurface(0.0, 6.0, 10.0), 401)
        assert janbu_f0(s, sl) == pytest.approx(1.08125, abs=1e-3)


class TestContrasteConXslope:
    """Mismo círculo en xslope 1.2.1 (programa independiente, PyPI), 100 dovelas.

    Los valores se obtuvieron ejecutándolo aparte; no es dependencia del paquete.
    """

    @staticmethod
    def _slope(kind: str) -> tuple[Slope, CircularSurface]:
        face = [(0.0, 0.0), (20.0, 10.0)]
        if kind == "seco":
            return _fk()
        if kind == "ru":
            return _fk(ru=0.25)
        if kind == "piezometrica":
            return _fk(water_model=PiezometricLine([(-140.0, 20.0), (0.0, 40.0)], 62.4))
        if kind == "acads":
            return (Slope(face, [SoilLayer("A", cohesion=3.0, friction_angle=19.6, unit_weight=20.0)], [50.0]),
                    CircularSurface(3.0, 19.0, 19.1))
        fill = SoilLayer("relleno", cohesion=5.0, friction_angle=25.0, unit_weight=20.0)
        clay = SoilLayer("arcilla", cohesion=12.0, friction_angle=10.0, unit_weight=15.0)
        return (Slope(face, [fill, clay], [0.0, 50.0], layer_reference="elevation"),
                CircularSurface(6.0, 16.0, 20.0))

    @pytest.mark.parametrize("kind, bishop, janbu, spencer", [
        ("seco", 2.0756, 2.0216, 2.0719),
        ("ru", 1.7592, 1.7110, 1.7574),
        ("piezometrica", 1.8290, 1.8068, 1.8276),
        ("acads", 1.0229, 1.0046, 1.0209),
        ("estratos", 1.1114, 1.0760, 1.0915),
    ])
    def test_mismo_circulo(self, kind, bishop, janbu, spencer):
        s, c = self._slope(kind)
        for method, ref in ((BishopAnalysis, bishop), (JanbuAnalysis, janbu), (SpencerAnalysis, spencer)):
            assert method(s, n_slices=100).factor_of_safety(c)["FS"] == pytest.approx(ref, rel=0.002), method

    def test_piezometrica_publicada(self):
        """Fredlund y Krahn, caso 5 en la tabla de Itasca: Bishop, Spencer y M-P dan 1,83."""
        s, c = self._slope("piezometrica")
        for method in (BishopAnalysis, SpencerAnalysis, MorgensternPriceAnalysis):
            assert method(s, n_slices=100).factor_of_safety(c)["FS"] == pytest.approx(1.83, abs=0.006)


class TestSismoVerticalEnLosDosSentidos:
    """EN 1998-5 §4.1.3.3(5): F_V = ±0,5·F_H; gobierna el sentido desfavorable."""

    @pytest.mark.parametrize("kv", [0.05, -0.05])
    def test_phi_cero(self, kv):
        """φ = 0, k_v hacia abajo: FS = c·R·θ / Σ W[(1 + k_v)·sen α + k_h·cos α], integrado aquí."""
        c = CircularSurface(3.0, 19.0, 19.1)
        s = Slope([(0.0, 0.0), (20.0, 10.0)],
                  [SoilLayer("A", cohesion=30.0, friction_angle=0.0, unit_weight=20.0)], [50.0])
        x = np.linspace(c.cx - c.R, c.cx + c.R, 400001)
        yb = c.cy - np.sqrt(np.maximum(c.R ** 2 - (x - c.cx) ** 2, 0.0))
        h = np.clip(np.clip(x / 2, 0.0, 10.0) - yb, 0.0, None)
        inside = x[h > 0]
        theta = math.asin((inside[-1] - c.cx) / c.R) - math.asin((inside[0] - c.cx) / c.R)
        sa = (x - c.cx) / c.R
        drive = np.sum(20.0 * h * (1.05 * sa + 0.1 * np.sqrt(1 - np.minimum(sa ** 2, 1.0)))) * (x[1] - x[0])
        r = PseudoStaticAnalysis(s, kh=0.1, kv=kv, n_slices=200).factor_of_safety(c)
        assert r["FS"] == pytest.approx(30.0 * c.R * theta / drive, rel=0.003)
        assert r["kv_governing"] == -0.05

    def test_nunca_por_encima_de_xslope(self):
        """c-φ, k_h = 0,10: xslope da 0,8261 con k_v hacia abajo y 0,8236 hacia arriba."""
        s, c = TestContrasteConXslope._slope("acads")
        for kv in (0.05, -0.05):
            assert PseudoStaticAnalysis(s, kh=0.1, kv=kv, n_slices=100).factor_of_safety(c)["FS"] <= 0.8236


@pytest.mark.parametrize("beta, m", [(53.0, 0.181), (60.0, 0.191), (75.0, 0.219), (90.0, 0.261)])
def test_taylor_forma_cerrada(beta, m):
    """Número de Taylor c/(γH) con φ = 0: el paquete da FS = 1 en el círculo crítico por el pie.

    Los círculos salen de minimizar c·R²·θ/ΣW·x fuera del paquete, que reproduce 0,1803,
    0,1906, 0,2191 y 0,2610.
    """
    cx, cy = {53.0: (0.20797, 1.43816), 60.0: (0.01439, 1.47385), 75.0: (-0.47295, 1.65944),
              90.0: (-1.40700, 2.20509)}[beta]
    run = 1.0 / math.tan(math.radians(beta)) if beta < 90 else 1e-6
    s = Slope([(0.0, 0.0), (run, 1.0)], [SoilLayer("A", cohesion=20.0 * m, friction_angle=0.0, unit_weight=20.0)], [50.0])
    fs = BishopAnalysis(s, n_slices=400).factor_of_safety(CircularSurface(cx, cy, math.hypot(cx, cy)))["FS"]
    assert fs == pytest.approx(1.0, rel=0.006)


@pytest.mark.parametrize("beta, m", [(60.0, 0.191), (75.0, 0.219), (90.0, 0.261)])
def test_taylor_busqueda(beta, m):
    """La búsqueda llega a FS = 1: ni se queda en el corte vertical ni suma la cuña de delante del pie."""
    run = 1.0 / math.tan(math.radians(beta)) if beta < 90 else 1e-6
    s = Slope([(0.0, 0.0), (run, 1.0)], [SoilLayer("A", cohesion=20.0 * m, friction_angle=0.0, unit_weight=20.0)], [50.0])
    assert CriticalSurfaceSearch(s, n_slices=60).search()["critical_FS"] == pytest.approx(1.0, abs=0.015)
