"""
materials.py — Concrete and rebar material properties (ACI 318-19)
"""

import math

# ── Concrete presets (f'c in MPa) ────────────────────────────────────────────
CONCRETE_PRESETS = {
    "21 MPa (3000 psi)": 21.0,
    "28 MPa (4000 psi)": 28.0,
    "35 MPa (5000 psi)": 35.0,
    "42 MPa (6000 psi)": 42.0,
}

# ── Rebar grade presets (fy in MPa) ──────────────────────────────────────────
REBAR_GRADES = {
    "Grade 40 — 276 MPa": 276.0,
    "Grade 60 — 414 MPa": 414.0,
    "Grade 75 — 517 MPa": 517.0,
    "Grade 80 — 552 MPa": 552.0,
}

Es_MPa = 200_000.0  # ACI §20.2.2.2


def concrete_modulus(fc_mpa: float) -> float:
    """Ec = 4700√f'c  (ACI §19.2.2.1), MPa."""
    return 4700.0 * math.sqrt(fc_mpa)


def beta1(fc_mpa: float) -> float:
    """
    Whitney stress block depth factor  (ACI §22.2.2.4.3)
    β₁ = 0.85 − 0.05(f'c − 28)/7,  clamped [0.65, 0.85]
    """
    b1 = 0.85 - 0.05 * max(0.0, fc_mpa - 28.0) / 7.0
    return max(0.65, min(0.85, b1))


def phi_factor(c_m: float, dt_m: float, spiral: bool = False) -> float:
    """
    Strength-reduction factor φ  (ACI Table 21.2.2).
    Net tensile strain:  εt = 0.003 × (dt − c) / c
    Compression-controlled (εt ≤ 0.002): φ = 0.65 tied / 0.75 spiral
    Tension-controlled    (εt ≥ 0.005): φ = 0.90
    Transition: linear interpolation.
    """
    ecu = 0.003
    if c_m <= 0:
        return 0.90
    et = ecu * (dt_m - c_m) / c_m
    phi_comp = 0.75 if spiral else 0.65
    if et <= 0.002:
        return phi_comp
    if et >= 0.005:
        return 0.90
    return phi_comp + (0.90 - phi_comp) * (et - 0.002) / (0.005 - 0.002)
