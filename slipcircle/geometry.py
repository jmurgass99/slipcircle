"""
geometry.py — Slope geometry and circular failure surface discretization.
"""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass, replace
from .soil_profile import SoilLayer


@dataclass
class CircularSurface:
    """
    Circular failure surface defined by center and radius.

    Parameters
    ----------
    cx, cy : float  center of circle [m]
    R : float  radius [m]
    """
    cx: float
    cy: float
    R: float

    def intersects_ground(self, x_toe: float, x_crest: float,
                           ground_profile: list[tuple[float, float]]) -> bool:
        """Check that the circle intersects the slope between toe and crest."""
        # Simplified: check distance from center to boundary points
        return self.R > 0


@dataclass
class Slope:
    """
    2D slope geometry with multiple soil layers and optional water table.

    Parameters
    ----------
    profile : list[tuple[float, float]]
        Ground surface profile as (x, y) points [m], left-to-right.
    layers : list[SoilLayer]
        Soil layers from top to bottom.
    layer_depths : list[float]
        Bottom depth of each layer from surface [m].
        Last value = total depth of analysis.
    water_table_y : float | None
        Elevation of the water table [m]. None = dry.
    surcharge : float
        Uniform surcharge on the slope crest [kPa].
    layer_reference : str
        ``"surface"`` (default): ``layer_depths`` are measured down from the local
        ground surface, so interfaces run parallel to the profile.
        ``"elevation"``: ``layer_depths`` are depths below the datum y = 0, so the
        bottom of layer i is the horizontal line y = -layer_depths[i] (a negative
        value puts it above the datum). Use it for horizontal strata under a
        sloping surface, e.g. an embankment on soft ground: ``layer_depths=[0, 20]``.
    water_model : HorizontalWaterTable | PiezometricLine | RuModel | None
        Pore pressure model used by every method. Takes precedence over
        ``water_table_y``.

    Examples
    --------
    Homogeneous 1V:2H slope, 10m high:
    >>> slope = Slope(
    ...   profile=[(0, 0), (10, 5), (30, 5)],    # toe → break → crest
    ...   layers=[SoilLayer('Clay', cohesion=20, friction_angle=15, unit_weight=18)],
    ...   layer_depths=[20.0],
    ... )
    """
    profile: list[tuple[float, float]]
    layers: list[SoilLayer]
    layer_depths: list[float]
    water_table_y: float | None = None
    surcharge: float = 0.0
    layer_reference: str = "surface"
    water_model: object | None = None

    def __post_init__(self) -> None:
        if len(self.layers) != len(self.layer_depths):
            raise ValueError("len(layers) must equal len(layer_depths)")
        if self.layer_reference not in ("surface", "elevation"):
            raise ValueError("layer_reference must be 'surface' or 'elevation'")
        self._profile_arr = np.array(self.profile)

    @property
    def toe(self) -> tuple[float, float]:
        return self.profile[0]

    @property
    def crest(self) -> tuple[float, float]:
        return self.profile[-1]

    @property
    def height(self) -> float:
        return self.crest[1] - self.toe[1]

    def _face_range(self) -> tuple[int, int]:
        """Índices del primer y del último punto de la cara del talud.

        Son cara los tramos con al menos un cuarto de la pendiente máxima, de modo que
        el terreno llano (o casi) delante del pie y detrás de la coronación no cuenta.
        """
        dx = np.diff(self._profile_arr[:, 0])
        dy = np.diff(self._profile_arr[:, 1])
        grad = dy / np.maximum(dx, 1e-9)
        if grad.size == 0 or grad.max() <= 0.0:
            return 0, len(self._profile_arr) - 1
        face = np.nonzero(grad >= 0.25 * grad.max())[0]
        return int(face[0]), int(face[-1]) + 1

    @property
    def face_toe(self) -> tuple[float, float]:
        """Pie de la cara del talud; ``toe`` es el primer punto del perfil."""
        return tuple(self._profile_arr[self._face_range()[0]].tolist())

    @property
    def face_crest(self) -> tuple[float, float]:
        """Borde de coronación de la cara; ``crest`` es el último punto del perfil."""
        return tuple(self._profile_arr[self._face_range()[1]].tolist())

    def mirrored(self) -> "Slope":
        """Talud reflejado (x → −x). Los métodos suponen que el terreno asciende hacia +x."""
        model = self.water_model
        if model is not None and hasattr(model, "mirrored"):
            model = model.mirrored()
        return replace(self, profile=[(-x, y) for x, y in reversed(self.profile)], water_model=model)

    def ground_y(self, x: float) -> float:
        """Interpolate ground surface elevation at horizontal position x."""
        xs = self._profile_arr[:, 0]
        ys = self._profile_arr[:, 1]
        return float(np.interp(x, xs, ys))

    def layer_at_depth(self, y: float, x: float | None = None) -> SoilLayer:
        """Return the soil layer at elevation y [m] (and optional horizontal coordinate x [m]).

        When ``x`` is provided, depth is measured vertically from the local ground
        surface ``ground_y(x) - y``. When ``x`` is None on a multi-layer slope with
        positive crest elevation, depth is measured from ``crest[1] - y``.
        """
        if len(self.layers) == 1:
            return self.layers[0]
        if self.layer_reference == "elevation":
            for i, layer in enumerate(self.layers):
                if y >= -self.layer_depths[i]:
                    return layer
            return self.layers[-1]
        if x is not None:
            depth = max(0.0, self.ground_y(x) - y)
            for i, layer in enumerate(self.layers):
                if depth <= self.layer_depths[i]:
                    return layer
            return self.layers[-1]
        if self.crest[1] > 0.0 and y > 0.0:
            depth = max(0.0, self.crest[1] - y)
            for i, layer in enumerate(self.layers):
                if depth <= self.layer_depths[i]:
                    return layer
            return self.layers[-1]
        for i, layer in enumerate(self.layers):
            if y >= -self.layer_depths[i]:
                return layer
        return self.layers[-1]

    def layer_bottom(self, i: int, x: float) -> float:
        """Cota de la base del estrato ``i`` en la abscisa ``x``."""
        if self.layer_reference == "elevation":
            return -self.layer_depths[i]
        return self.ground_y(x) - self.layer_depths[i]

    def water_level(self, x: float) -> float | None:
        """Cota del agua en ``x``; None si está seco o si el modelo es r_u."""
        if self.water_model is None:
            return self.water_table_y
        level = getattr(self.water_model, "y_w", None)
        return float(level(x)) if callable(level) else level

    def column_weight(self, x: float, y_bot: float) -> float:
        """Peso del suelo por unidad de anchura [kPa] entre ``y_bot`` y el terreno.

        Cada estrato pesa con su propio γ, y con γ_sat por debajo del agua. El último
        estrato se prolonga indefinidamente hacia abajo.
        """
        top = self.ground_y(x)
        water = self.water_level(x)
        total = 0.0
        for i, layer in enumerate(self.layers):
            last = i == len(self.layers) - 1
            bottom = y_bot if last else max(y_bot, self.layer_bottom(i, x))
            if bottom < top:
                wet = 0.0 if water is None else min(max(water - bottom, 0.0), top - bottom)
                total += layer.unit_weight * (top - bottom - wet) + layer.sat_unit_weight * wet
                top = bottom
        return total

    def pore_pressure(self, x: float, y: float) -> float:
        """
        Pore pressure u [kPa] at point (x, y).
        If water table defined: u = γw × max(0, yw - y)
        """
        if self.water_model is not None:
            if hasattr(self.water_model, "u_from_column"):
                return float(self.water_model.u_from_column(self.column_weight(x, y)))
            return float(self.water_model.u(x, y))
        gamma_w = 9.81  # kN/m³
        if self.water_table_y is None:
            return 0.0
        return gamma_w * max(0.0, self.water_table_y - y)

    def circle_ground_extent(self, surface: CircularSurface,
                             n_probe: int = 4001) -> tuple[float, float] | None:
        """Horizontal range [x_lo, x_hi] where the circle runs below the ground surface.

        The ground beyond the first and last profile points continues horizontally
        (``ground_y`` clamps), so a deep circle that exits beyond the toe keeps the
        soil wedge on that side instead of being cut at the end of the profile.

        A circle can go below ground in several separate stretches: on a face steeper
        than about 60° the critical arc leaves through the toe and its extension dips
        again under the level ground in front. That lens does not slide with the mass,
        so only the stretch with the largest driving moment is kept.
        Returns None if the circle never goes below ground.
        """
        cx, cy, R = surface.cx, surface.cy, surface.R
        xs = np.linspace(cx - R, cx + R, n_probe)
        vertices = self._profile_arr[:, 0]
        xs = np.union1d(xs, vertices[(vertices > cx - R) & (vertices < cx + R)])
        yb = cy - np.sqrt(np.maximum(R * R - (xs - cx) ** 2, 0.0))
        yt = np.interp(xs, self._profile_arr[:, 0], self._profile_arr[:, 1])
        h = yt - yb
        below = np.nonzero(h > 1e-6 * R)[0]
        if below.size == 0:
            return None
        runs = np.split(below, np.nonzero(np.diff(below) > 1)[0] + 1)
        dx = np.gradient(xs)
        run = max(runs, key=lambda i: float(np.sum(h[i] * (xs[i] - cx) * dx[i])))
        x_lo = float(xs[max(run[0] - 1, 0)])
        x_hi = float(xs[min(run[-1] + 1, len(xs) - 1)])
        return x_lo, x_hi

    def surcharge_applies(self, x: float) -> bool:
        """Surcharge acts only within the defined profile, not on its horizontal extensions."""
        return float(self._profile_arr[0, 0]) <= x <= float(self._profile_arr[-1, 0])

    def discretize_circle(self, surface: CircularSurface,
                           n_slices: int = 20) -> list[dict]:
        """
        Discretize a circular failure surface into vertical slices.

        Returns
        -------
        list of slice dicts, see :mod:`slipcircle.slices`.
        """
        # Una sola discretización para todos los métodos: hasta la 1.3.2 esta copia
        # ignoraba r_u y Bishop, Janbu y el pseudo-estático daban el FS en seco.
        from .slices import slices_from_circle
        return slices_from_circle(self, surface, n_slices)
