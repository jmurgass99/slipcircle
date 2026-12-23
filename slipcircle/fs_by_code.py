"""
Factores de seguridad mínimos para análisis de estabilidad de taludes
por código.

- EU y SG: 1,0 solo vale si el FS se calculó con resistencias DE CÁLCULO. En EN 1997-1,
  Tabla A.4 (M2), tan φ' y c' se dividen por 1,25 y c_u por 1,4. Un FS con valores
  característicos no se puede comparar con 1,0. El anexo nacional puede cambiarlos.
- CO: NSR-10, Tabla H.2.4-1, condición de diseño con agua subterránea normal; H.5.2.7 remite
  a ella. En construcción la tabla pide 1,25 y 1,00. El 1,05 sísmico va con
  k_h >= 0,80·amax en suelos (Tabla H.5.2-1).
- US estático: USACE EM 1110-2-1902, Tabla 3-1, infiltración a largo plazo en presas; final
  de construcción 1,3. Ese manual no fija mínimo sísmico: 1,1 es un valor habitual sin
  fuente comprobada.
- SG y AU: sin contrastar con su norma.
"""
from __future__ import annotations


# Mínimos típicos según norma
FS_MIN_TABLE = {
    # (code, scenario) -> FS_min
    ("EU", "static_persistent"):  1.0,    # con resistencias de cálculo (EN 1997-1)
    ("EU", "seismic"):             1.0,    # E_d/R_d ≤ 1
    ("SG", "static_persistent"):  1.0,
    ("US", "static_persistent"):  1.5,    # USACE / FHWA típico
    ("US", "seismic"):             1.1,    # sin fuente comprobada
    ("CO", "static_persistent"):  1.5,    # NSR-10 Tabla H.2.4-1
    ("CO", "seismic"):             1.05,
    ("AU", "static_persistent"):  1.5,    # AS 4678 / GNGS
    ("AU", "seismic"):             1.1,    # sin fuente comprobada
}


def fs_minimum(code: str, scenario: str = "static_persistent") -> float:
    """Devuelve FS_min según el código (1.0 = EC7 LRFD style)."""
    key = (code.upper(), scenario)
    if key not in FS_MIN_TABLE:
        raise ValueError(f"sin FS_min para {key}")
    return FS_MIN_TABLE[key]


def is_safe(FS: float, code: str, scenario: str = "static_persistent"
             ) -> bool:
    return FS >= fs_minimum(code, scenario)


__all__ = ["FS_MIN_TABLE", "fs_minimum", "is_safe"]
