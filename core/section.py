"""
section.py — Cross-section geometry helpers (ACI 318-19)

Supported shapes: RECTANGULAR, CIRCULAR
All internal units: mm and mm²
"""

import math


def rebar_area(bar_size: str) -> float:
    """
    Standard US rebar cross-sectional area (mm²).
    Source: ACI 318-19 Table 20.2.2.4a
    """
    TABLE = {
        "#3": 71.0,  "#4": 129.0, "#5": 200.0, "#6": 284.0,
        "#7": 387.0, "#8": 510.0, "#9": 645.0, "#10": 819.0,
        "#11": 1006.0,
    }
    return TABLE.get(bar_size, 0.0)


def rect_rebar_layers(b_mm: float, h_mm: float,
                      n_bars: int, bar_area_mm2: float,
                      cover_mm: float = 40.0,
                      tie_mm: float = 10.0) -> list:
    """
    Build rebar layer list for a rectangular column.

    Bars are distributed around the perimeter proportionally to face length
    (minimum 2 per face), which matches standard ACI column detailing practice.
    For bending about the x-axis (depth = h_mm), bars are grouped by depth:
      - Compression face (d_first): bars along the b-face at top
      - Side-face bars (intermediate depths): bars along the h-faces
      - Tension face (d_last): bars along the b-face at bottom

    Returns list of (di_mm, Asi_mm2) tuples where:
      di_mm   = distance from compression face to bar layer centroid (mm)
      Asi_mm2 = total steel area in that layer (mm²)
    """
    db_half = math.sqrt(bar_area_mm2 / math.pi) * 0.5   # bar radius (mm)
    d_first = cover_mm + tie_mm + db_half                # depth to comp-face bars
    d_last  = h_mm - d_first                             # depth to tens-face bars

    # ── Perimeter bar distribution ────────────────────────────────────────────
    # Top/bottom faces run along b; side faces run along h.
    # Bars proportional to face length, minimum 2 per face (ACI corner-bar rule).
    perimeter   = 2.0 * (b_mm + h_mm)
    n_top       = max(2, round(n_bars * b_mm / perimeter))
    n_bottom    = n_top   # symmetric reinforcement

    n_side_total = n_bars - n_top - n_bottom
    if n_side_total < 0:
        # Rounding pushed top/bottom too high — pull back
        n_top        = n_bars // 2
        n_bottom     = n_bars - n_top
        n_side_total = 0
    n_side_each = n_side_total // 2   # bars per side face (excl. corners)

    # Correct for any remaining rounding discrepancy (odd n_side_total)
    diff = n_bars - (n_top + n_bottom + 2 * n_side_each)
    if diff > 0:
        n_top    += (diff + 1) // 2
        n_bottom += diff // 2

    # ── Assemble layers ───────────────────────────────────────────────────────
    layers = []

    # Compression face
    layers.append((d_first, n_top * bar_area_mm2))

    # Side bars — one bar each side (pair) at each intermediate depth
    if n_side_each > 0:
        spacing = (d_last - d_first) / (n_side_each + 1)
        for i in range(1, n_side_each + 1):
            d_i = d_first + i * spacing
            layers.append((d_i, 2.0 * bar_area_mm2))   # left + right side bar

    # Tension face
    layers.append((d_last, n_bottom * bar_area_mm2))

    return layers


def circ_rebar_layers(D_mm: float, n_bars: int, bar_area_mm2: float,
                      cover_mm: float = 40.0,
                      tie_mm: float = 10.0) -> list:
    """
    Build rebar layer list for a circular column.
    Bars distributed at equal angular spacing around the perimeter.

    Returns list of (di_mm, Asi_mm2) tuples.
    Each bar is its own layer for precise strain compatibility.
    """
    R = D_mm / 2.0
    db_half = math.sqrt(bar_area_mm2 / math.pi) * 0.5
    r_bar   = R - cover_mm - tie_mm - db_half  # radius to bar centroid

    layers = []
    for i in range(n_bars):
        angle  = (2.0 * math.pi * i) / n_bars
        # di = distance from compression face (top of circle) to bar centroid
        di_mm  = R - r_bar * math.cos(angle)
        layers.append((di_mm, bar_area_mm2))

    return layers


def section_properties_rect(b_mm: float, h_mm: float,
                             rebar_layers_mm: list) -> dict:
    """
    Gross section properties for rectangular column.
    rebar_layers_mm: list of (di_mm, Asi_mm2)
    """
    Ag  = b_mm * h_mm
    Ast = sum(a for _, a in rebar_layers_mm)
    Ig  = (b_mm * h_mm**3) / 12.0   # mm⁴ (strong axis, bending about x)
    rho = Ast / Ag
    return {"Ag_mm2": Ag, "Ast_mm2": Ast, "Ig_mm4": Ig, "rho": rho}


def section_properties_circ(D_mm: float, rebar_layers_mm: list) -> dict:
    """Gross section properties for circular column."""
    R   = D_mm / 2.0
    Ag  = math.pi * R**2
    Ast = sum(a for _, a in rebar_layers_mm)
    Ig  = math.pi * R**4 / 4.0   # mm⁴
    rho = Ast / Ag
    return {"Ag_mm2": Ag, "Ast_mm2": Ast, "Ig_mm4": Ig, "rho": rho}
