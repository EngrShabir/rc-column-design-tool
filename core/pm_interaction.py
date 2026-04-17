"""
pm_interaction.py — P-M interaction diagram engine (ACI 318-19)

Strain-compatibility method with Whitney stress block.
References:
  ACI 318-19 §22.2, §22.4, Table 21.2.2
  Wight & MacGregor "Reinforced Concrete" 7th Ed., Ch. 11
"""

import math
import numpy as np

from .materials import beta1, phi_factor, Es_MPa

ecu = 0.003   # ACI 22.2.2.1 — maximum usable concrete strain


# ─────────────────────────────────────────────────────────────────────────────
# RECTANGULAR COLUMN
# ─────────────────────────────────────────────────────────────────────────────

def pm_diagram_rect(fc_mpa: float, fy_mpa: float,
                    b_mm: float, h_mm: float,
                    rebar_layers: list,
                    spiral: bool = False,
                    n_points: int = 100) -> dict:
    """
    Generate φPn–φMn interaction diagram for a rectangular column.

    Parameters
    ----------
    fc_mpa       : concrete compressive strength (MPa)
    fy_mpa       : rebar yield strength (MPa)
    b_mm         : section width — compression face (mm)
    h_mm         : section depth — in direction of bending (mm)
    rebar_layers : list of (di_mm, Asi_mm2)
                   di_mm  = distance from compression face to bar layer
                   Asi_mm2= total steel area in that layer
    spiral       : True → spiral column, False → tied column
    n_points     : neutral-axis sweep resolution

    Returns
    -------
    dict with:
      phiPn_kN  : list — design axial capacities (kN)
      phiMn_kNm : list — design moment capacities (kN·m)
      phiPn_max_kN : pure compression capacity (kN)
      phiMn_max_kNm: moment at balanced point (kN·m)  [max moment on curve]
      Ast_mm2   : total steel area (mm²)
      rho       : reinforcement ratio
      beta1     : Whitney block factor
    """
    b1   = beta1(fc_mpa)
    Ag   = b_mm * h_mm
    Ast  = sum(a for _, a in rebar_layers)
    Ac   = Ag - Ast
    dt   = max(d for d, _ in rebar_layers)   # outermost tension steel depth

    # ── Pure compression (ACI 22.4.2.1) ──────────────────────────────────────
    Pn_max    = 0.85 * fc_mpa * Ac + fy_mpa * Ast
    alpha     = 0.85 if spiral else 0.80
    phi_max   = 0.75 if spiral else 0.65
    phiPn_max = phi_max * alpha * Pn_max

    phiPn_list = [phiPn_max]
    phiMn_list = [0.0]

    # ── Sweep neutral axis from large c (compression) to small c (tension) ────
    c_max    = h_mm * 20.0
    c_min    = h_mm * 0.001
    c_values = np.logspace(np.log10(c_max), np.log10(c_min), n_points)

    for c in c_values:
        a = min(b1 * c, h_mm)   # Whitney block depth, capped at section depth

        # Concrete compression resultant (Whitney block)
        Cc     = 0.85 * fc_mpa * a * b_mm
        arm_Cc = h_mm / 2.0 - a / 2.0   # arm from section centroid

        # Steel contributions
        Pn_s = 0.0
        Mn_s = 0.0
        for di, Asi in rebar_layers:
            esi     = ecu * (c - di) / c
            fsi     = max(-fy_mpa, min(fy_mpa, Es_MPa * esi))
            fsi_net = fsi - 0.85 * fc_mpa if di <= a else fsi  # subtract concrete if in block
            arm_si  = h_mm / 2.0 - di
            Pn_s   += Asi * fsi_net
            Mn_s   += Asi * fsi_net * arm_si

        Pn_nom = min(Cc + Pn_s, Pn_max) if (Cc + Pn_s) > 0 else (Cc + Pn_s)
        Mn_nom = abs(Cc * arm_Cc + Mn_s)

        phi   = phi_factor(c, dt, spiral)
        phiPn_list.append(min(phi * Pn_nom, phiPn_max))
        phiMn_list.append(phi * Mn_nom)

    # ── Pure tension point ────────────────────────────────────────────────────
    phiPn_list.append(0.90 * (-fy_mpa * Ast))
    phiMn_list.append(0.0)

    # Convert to kN and kN·m  (input was MPa × mm² = N, mm → ÷1000 and ÷1e6)
    phiPn_kN  = [p / 1000.0 for p in phiPn_list]
    phiMn_kNm = [m / 1e6    for m in phiMn_list]

    return {
        "phiPn_kN":      phiPn_kN,
        "phiMn_kNm":     phiMn_kNm,
        "phiPn_max_kN":  phiPn_max / 1000.0,
        "phiMn_max_kNm": max(phiMn_kNm),
        "Ast_mm2":       Ast,
        "rho":           Ast / Ag,
        "beta1":         b1,
        "shape":         "rectangular",
    }


# ─────────────────────────────────────────────────────────────────────────────
# CIRCULAR COLUMN
# ─────────────────────────────────────────────────────────────────────────────

def pm_diagram_circ(fc_mpa: float, fy_mpa: float,
                    D_mm: float,
                    rebar_layers: list,
                    spiral: bool = True,
                    n_points: int = 100) -> dict:
    """
    Generate φPn–φMn interaction diagram for a circular column.

    Compression zone uses the exact circular segment formula (ACI 22.2.2 /
    Wight & MacGregor Ch.11), NOT a constant-width rectangle.

    Parameters
    ----------
    D_mm         : overall column diameter (mm)
    rebar_layers : list of (di_mm, Asi_mm2) — di from compression face
    spiral       : almost always True for circular columns (ACI 22.4.2.2)
    """
    R  = D_mm / 2.0
    b1 = beta1(fc_mpa)
    Ag = math.pi * R**2
    Ast = sum(a for _, a in rebar_layers)
    Ac  = Ag - Ast
    dt  = max(d for d, _ in rebar_layers)

    alpha   = 0.85 if spiral else 0.80
    phi_max = 0.75 if spiral else 0.65
    Pn_max    = 0.85 * fc_mpa * Ac + fy_mpa * Ast
    phiPn_max = phi_max * alpha * Pn_max

    phiPn_list = [phiPn_max]
    phiMn_list = [0.0]

    c_max    = D_mm * 20.0
    c_min    = D_mm * 0.001
    c_values = np.logspace(np.log10(c_max), np.log10(c_min), n_points)

    for c in c_values:
        a = min(b1 * c, D_mm)

        # Circular segment geometry (exact)
        arg   = max(-1.0, min(1.0, (R - a) / R))
        theta = math.acos(arg)   # half-angle, 0 ≤ θ ≤ π

        # Segment area: A = R²·(θ − sinθ·cosθ)
        A_seg = R**2 * (theta - math.sin(theta) * math.cos(theta))

        # Centroid of segment from circle centre (toward compression face)
        sin2th = math.sin(2.0 * theta)
        denom  = 2.0 * theta - sin2th
        if abs(denom) < 1e-12:
            y_centroid = 0.0
        else:
            y_centroid = (4.0 * R * math.sin(theta)**3) / (3.0 * denom)

        arm_Cc    = y_centroid   # arm from circle centre (=section centroid)
        Cc_force  = 0.85 * fc_mpa * A_seg

        # Steel contributions
        Pn_s = 0.0
        Mn_s = 0.0
        for di, Asi in rebar_layers:
            esi     = ecu * (c - di) / c if c > 0 else 0.0
            fsi     = max(-fy_mpa, min(fy_mpa, Es_MPa * esi))
            fsi_net = fsi - 0.85 * fc_mpa if di <= a else fsi
            arm_si  = R - di   # arm from circle centre
            Pn_s   += Asi * fsi_net
            Mn_s   += Asi * fsi_net * arm_si

        Pn_nom = min(Cc_force + Pn_s, Pn_max) if (Cc_force + Pn_s) > 0 else (Cc_force + Pn_s)
        Mn_nom = abs(Cc_force * arm_Cc + Mn_s)

        phi = phi_factor(c, dt, spiral)
        phiPn_list.append(min(phi * Pn_nom, phiPn_max))
        phiMn_list.append(phi * Mn_nom)

    # Pure tension
    phiPn_list.append(0.90 * (-fy_mpa * Ast))
    phiMn_list.append(0.0)

    phiPn_kN  = [p / 1000.0 for p in phiPn_list]
    phiMn_kNm = [m / 1e6    for m in phiMn_list]

    return {
        "phiPn_kN":      phiPn_kN,
        "phiMn_kNm":     phiMn_kNm,
        "phiPn_max_kN":  phiPn_max / 1000.0,
        "phiMn_max_kNm": max(phiMn_kNm),
        "Ast_mm2":       Ast,
        "rho":           Ast / Ag,
        "beta1":         b1,
        "shape":         "circular",
    }
