"""Tres modelos de presión de poros sobre la misma superficie: freático horizontal, línea piezométrica y r_u.

Talud de 10 m (1V:2H) en suelo c' = 10 kPa, φ' = 25°, γ = 19 kN/m³, con su círculo crítico en
seco. `Slope(water_model=...)` admite freático horizontal en la cota del pie (y = 0), línea
piezométrica que baja hasta el pie y r_u = 0,25 constante, y lo usan todos los métodos. El FS
se evalúa con el método Ordinario, Bishop y Spencer.

Ejecutar:  python examples/pore_pressure_models_horizontal_piezometric_ru.py
"""
from math import cos, degrees

from slipcircle import (
    BishopAnalysis,
    CircularSurface,
    CriticalSurfaceSearch,
    HorizontalWaterTable,
    PiezometricLine,
    RuModel,
    Slope,
    SoilLayer,
    SpencerAnalysis,
    slices_from_circle,
)
from slipcircle.fellenius import Slice, fellenius_fs

PROFILE = [(0.0, 0.0), (20.0, 10.0), (40.0, 10.0)]
SOIL = SoilLayer("limo arenoso", cohesion=10.0, friction_angle=25.0, unit_weight=19.0)


def fs_fellenius(slices):
    out = []
    for s in slices:
        out.append(Slice(s["weight_kN"], degrees(s["alpha_rad"]), s["cohesion"], degrees(s["phi_rad"]),
                         s["width"] / cos(s["alpha_rad"]), s["u_kPa"]))
    return fellenius_fs(out)


def main() -> None:
    dry = Slope(profile=PROFILE, layers=[SOIL], layer_depths=[30.0])
    cs = CriticalSurfaceSearch(dry, n_cx=12, n_cy=10, n_R=10, n_slices=30).search()["critical_surface"]
    surf = CircularSurface(cs["cx"], cs["cy"], cs["R"])
    print(f"Círculo crítico en seco: centro ({cs['cx']}, {cs['cy']}), R = {cs['R']}\n")

    models = {
        "seco": None,
        "freático horizontal y_w = 0 m (pie)": HorizontalWaterTable(y_w=0.0),
        "línea piezométrica (0, 0) → (20, 6) → (40, 8)": PiezometricLine([(0.0, 0.0), (20.0, 6.0), (40.0, 8.0)]),
        "r_u = 0,25": RuModel(ru=0.25),
    }
    print(f"{'modelo':<46} {'u_máx [kPa]':>11} {'Fellenius':>10} {'Bishop':>8} {'Spencer':>8}")
    for name, model in models.items():
        slope = Slope(profile=PROFILE, layers=[SOIL], layer_depths=[30.0], water_model=model)
        sl = slices_from_circle(slope, surf, n_slices=60)
        bishop = BishopAnalysis(slope, n_slices=60).factor_of_safety(surf)["FS"]
        spencer = SpencerAnalysis(slope, n_slices=60).factor_of_safety(surf)["FS"]
        print(f"{name:<46} {max(s['u_kPa'] for s in sl):11.1f} {fs_fellenius(sl):10.4f} {bishop:8.4f} {spencer:8.4f}")


if __name__ == "__main__":
    main()
