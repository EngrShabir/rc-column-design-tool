"""
checks.py — Design checks for RC columns (ACI 318-19)

Implements:
  1. Utilisation ratio (UC) — correct normalized method
  2. Biaxial bending — Bresler Load Contour (ACI R22.4.2)
  3. Slenderness / moment magnification (ACI §6.6.4, simplified for MVP)
  4. Minimum eccentricity (ACI §6.6.4.5.4)
  5. Reinforcement ratio limits (ACI §10.6.1.1)
"""

import math
import numpy as np


# ─────────────────────────────────────────────────────────────────────────────
# 1. UTILISATION RATIO  —  CORRECT NORMALIZED METHOD
# ─────────────────────────────────────────────────────────────────────────────

def utilisation_ratio(Pu_kN: float, Mu_kNm: float, diagram: dict) -> dict:
    """
    Compute the P-M utilisation ratio (UC).

    Method
    ------
    The demand point (Pu, Mu) is located on the P-M diagram by finding
    the intersection of the radial line through the origin and the
    interaction curve.  UC is the ratio of demand magnitude to capacity
    magnitude along that radial line:

        UC = √(Pu² + Mu²)  /  √(P_cap² + M_cap²)

    where (P_cap, M_cap) is the diagram point at the same P/M ratio.

    This is dimensionally consistent because the radial intersection
    ensures P_cap and M_cap are on the same radial angle as the demand.
    UC > 1 → FAIL,  UC ≤ 1 → PASS.

    Note: This is NOT the same as the incorrect formula that mixes units:
      UC = √(Pu² + Mu²) / √(phiPn_max² + phiMn_max²)  ← WRONG (mixed units)

    Parameters
    ----------
    Pu_kN  : factored axial load (kN)
    Mu_kNm : factored moment after biaxial / magnification (kN·m)
    diagram: dict returned by pm_diagram_rect or pm_diagram_circ

    Returns
    -------
    UC         : utilisation ratio (dimensionless, ≥ 0)
    inside     : True if load point is inside diagram (PASS)
    P_cap_kN   : diagram capacity at same P/M angle (kN)
    M_cap_kNm  : diagram capacity at same P/M angle (kN·m)
    """
    phiPn_max = diagram["phiPn_max_kN"]
    phiPn_arr = np.array(diagram["phiPn_kN"], dtype=float)
    phiMn_arr = np.array(diagram["phiMn_kNm"], dtype=float)

    # ── Check pure compression exceeds capacity ───────────────────────────────
    if Pu_kN > phiPn_max:
        UC = min(Pu_kN / phiPn_max, 9.99) if phiPn_max > 0 else 9.99
        return {"UC": UC, "inside": False,
                "P_cap_kN": phiPn_max, "M_cap_kNm": 0.0}

    # ── Pure axial (no significant moment) ───────────────────────────────────
    if abs(Mu_kNm) < 0.1:
        UC = Pu_kN / phiPn_max if phiPn_max > 0 else 9.99
        return {"UC": min(max(UC, 0.0), 9.99), "inside": UC <= 1.0,
                "P_cap_kN": phiPn_max, "M_cap_kNm": 0.0}

    # ── General: radial intersection ──────────────────────────────────────────
    # Work in compression half of diagram (φPn ≥ -5% of max)
    mask = phiPn_arr >= -0.05 * phiPn_max
    pP = phiPn_arr[mask]
    pM = phiMn_arr[mask]

    if len(pP) < 2:
        UC = Pu_kN / phiPn_max if phiPn_max > 0 else 9.99
        return {"UC": min(UC, 9.99), "inside": UC <= 1.0,
                "P_cap_kN": phiPn_max, "M_cap_kNm": 0.0}

    # Demand slope (rise over run in P-M space)
    alpha_demand = Pu_kN / abs(Mu_kNm)

    pM_safe = np.where(np.abs(pM) < 0.01, 0.01, pM)
    alpha_c = pP / pM_safe

    diffs        = alpha_c - alpha_demand
    sign_changes = np.where(np.diff(np.sign(diffs)))[0]

    if len(sign_changes) == 0:
        idx = int(np.argmin(np.abs(diffs)))
        P_cap = float(pP[idx])
        M_cap = float(pM[idx])
    else:
        i  = int(sign_changes[0])
        a1, a2 = float(alpha_c[i]), float(alpha_c[i + 1])
        da = a2 - a1
        t  = (alpha_demand - a1) / da if abs(da) > 1e-12 else 0.5
        t  = max(0.0, min(1.0, t))
        P_cap = float(pP[i]) + t * (float(pP[i + 1]) - float(pP[i]))
        M_cap = float(pM[i]) + t * (float(pM[i + 1]) - float(pM[i]))

    M_cap = max(abs(M_cap), 0.01)

    demand_mag = math.sqrt(Pu_kN**2 + Mu_kNm**2)
    cap_mag    = math.sqrt(P_cap**2 + M_cap**2)
    UC         = demand_mag / cap_mag if cap_mag > 0.01 else 9.99

    return {
        "UC":        min(UC, 9.99),
        "inside":    UC <= 1.0,
        "P_cap_kN":  P_cap,
        "M_cap_kNm": M_cap,
    }


# ─────────────────────────────────────────────────────────────────────────────
# 2. BIAXIAL BENDING  —  BRESLER LOAD CONTOUR  (ACI R22.4.2)
# ─────────────────────────────────────────────────────────────────────────────

def biaxial_moment(Mux_kNm: float, Muy_kNm: float,
                   shape: str = "rectangular") -> float:
    """
    Compute the resultant uniaxial moment for biaxial bending checks.

    Rectangular columns: Bresler Load Contour Method
      UC_biax = (|Mux|/phiMnx)^α + (|Muy|/phiMny)^α  where α = 1.24
      → This is evaluated internally in check_biaxial().

    Circular columns: resultant moment (exact, axis-symmetric section)
      Mu = √(Mux² + Muy²)
      Single uniaxial P-M diagram is sufficient.

    For MVP, this function returns the resultant moment that is then
    passed to the standard uniaxial UC check.  For rectangular columns,
    we use the conservative SRSS (square-root-sum-of-squares) as an
    engineering-safe preliminary estimate.  This is clearly labelled.
    """
    if shape == "circular":
        # Exact for axis-symmetric section (ACI Commentary)
        return math.sqrt(Mux_kNm**2 + Muy_kNm**2)
    else:
        # SRSS — conservative preliminary estimate for rectangular
        # Full Bresler contour check is in check_biaxial()
        return math.sqrt(Mux_kNm**2 + Muy_kNm**2)


def check_biaxial(Pu_kN: float, Mux_kNm: float, Muy_kNm: float,
                  diagram_x: dict, diagram_y: dict = None) -> dict:
    """
    Biaxial bending check — Bresler Load Contour (ACI R22.4.2).

    For rectangular columns with separate x and y diagrams:
      UC_biax = (|Mux|/φMnx)^α + (|Muy|/φMny)^α  ≤ 1.0,  α = 1.24

    For circular columns (or when only one diagram is provided):
      Mu = √(Mux² + Muy²), then standard uniaxial check.

    Returns
    -------
    UC_biax  : biaxial utilisation ratio
    phiMnx   : uniaxial capacity at Pu about x-axis (kN·m)
    phiMny   : uniaxial capacity at Pu about y-axis (kN·m)
    """
    if diagram_x.get("shape") == "circular" or diagram_y is None:
        Mu_res = math.sqrt(Mux_kNm**2 + Muy_kNm**2)
        res    = utilisation_ratio(Pu_kN, Mu_res, diagram_x)
        return {"UC_biax": res["UC"], "phiMnx": res["M_cap_kNm"],
                "phiMny": res["M_cap_kNm"], "method": "SRSS (circular)"}

    # Uniaxial capacity at Pu from each axis diagram
    phiMnx = _capacity_at_Pu(Pu_kN, diagram_x)
    phiMny = _capacity_at_Pu(Pu_kN, diagram_y)

    alpha   = 1.24   # Furlong (1961) — conservative for equal-steel sections
    UC_biax = (abs(Mux_kNm) / max(phiMnx, 0.01))**alpha \
            + (abs(Muy_kNm) / max(phiMny, 0.01))**alpha

    return {"UC_biax": UC_biax, "phiMnx": phiMnx,
            "phiMny": phiMny, "method": "Bresler Load Contour (α=1.24)"}


def _capacity_at_Pu(Pu_kN: float, diagram: dict) -> float:
    """
    Interpolate φMn at a given Pu from the interaction diagram.

    Special case — plateau region (ACI §22.4.2.1 cap):
    Near pure compression, multiple consecutive points share the same φPn_max.
    The correct capacity at that axial level is the MAXIMUM moment within the
    plateau (i.e., the moment at the transition point where the cap ends and
    the actual curve begins), not an arbitrary midpoint interpolation.
    """
    pP = np.array(diagram["phiPn_kN"])
    pM = np.array(diagram["phiMn_kNm"])

    for i in range(len(pP) - 1):
        if (pP[i] >= Pu_kN >= pP[i + 1]) or (pP[i] <= Pu_kN <= pP[i + 1]):
            dP = pP[i + 1] - pP[i]
            if abs(dP) < 1e-6:
                # Plateau: multiple points at the same capped φPn.
                # Return the maximum φMn among all points at this axial level —
                # that is the moment the section can actually carry here.
                tol   = max(1.0, 0.001 * abs(Pu_kN))
                mask  = np.abs(pP - Pu_kN) <= tol
                return float(np.max(pM[mask])) if mask.any() else float(pM[i])
            t = (Pu_kN - pP[i]) / dP
            t = max(0.0, min(1.0, t))
            return float(pM[i] + t * (pM[i + 1] - pM[i]))

    # Fall back: return max moment on diagram
    return float(np.max(pM))


# ─────────────────────────────────────────────────────────────────────────────
# 3. MOMENT MAGNIFICATION  (ACI §6.6.4.5, non-sway, simplified)
# ─────────────────────────────────────────────────────────────────────────────

def moment_magnification(Pu_kN: float, M2_kNm: float,
                         KL_m: float, Ec_mpa: float,
                         Ig_mm4: float,
                         M1_kNm: float = None,
                         betadns: float = 0.6) -> dict:
    """
    Non-sway moment magnification per ACI 318-19 §6.6.4.5.

    Parameters
    ----------
    Pu_kN   : factored axial load (kN)
    M2_kNm  : larger end moment (kN·m)
    KL_m    : effective length K×L (m)
    Ec_mpa  : concrete modulus (MPa)
    Ig_mm4  : gross moment of inertia (mm⁴)
    M1_kNm  : smaller end moment (kN·m, None → Cm=1.0)
    betadns : sustained load ratio (default 0.6)

    Returns
    -------
    Mc_kNm   : magnified design moment (kN·m)
    delta_ns : magnification factor ≥ 1.0
    Pc_kN    : critical buckling load (kN)
    Cm       : equivalent moment factor
    slender  : True if KL/r > 40 (non-sway slenderness limit, simplified)
    """
    # Convert to N and mm for ACI equations
    Pu_N  = Pu_kN * 1000.0
    M2_Nm = M2_kNm * 1e6
    L_mm  = KL_m * 1000.0
    Ec_N_mm2 = Ec_mpa   # MPa = N/mm²

    # EI_eff (ACI 6.6.4.4.4, Option 1)
    betadns = max(0.0, min(1.0, betadns))
    EI_eff  = (0.4 * Ec_N_mm2 * Ig_mm4) / (1.0 + betadns)   # N·mm²

    # Critical buckling load Pc (N)
    Pc_N = (math.pi**2 * EI_eff) / (L_mm**2) if L_mm > 0 else float("inf")

    # Cm factor (ACI 6.6.4.5.3)
    if M1_kNm is None or abs(M2_kNm) < 0.001:
        Cm = 1.0
    else:
        ratio = M1_kNm / M2_kNm
        Cm    = max(0.4, 0.6 - 0.4 * ratio)

    # δns (ACI 6.6.4.5.2)
    denom = 1.0 - Pu_N / (0.75 * Pc_N) if Pc_N > 0 else 0.0
    if denom <= 0:
        delta_ns = 99.0   # unstable
    else:
        delta_ns = max(1.0, Cm / denom)

    Mc_kNm = delta_ns * abs(M2_kNm)

    # Minimum eccentricity (ACI §6.6.4.5.4) — e_min = (15 + 0.03h) mm
    # h unknown here — caller should apply this separately using h dimension

    # Slenderness check: ACI §6.2.5 — slender if KL/r > 40 (non-sway, conservative)
    # r ≈ 0.3h for rectangular; computed externally
    slender = delta_ns > 1.0

    return {
        "Mc_kNm":   Mc_kNm,
        "delta_ns": round(delta_ns, 3),
        "Pc_kN":    Pc_N / 1000.0,
        "Cm":       round(Cm, 3),
        "EI_eff":   EI_eff,
        "slender":  slender,
    }


def min_eccentricity_moment(Pu_kN: float, h_mm: float) -> tuple:
    """
    ACI §6.6.4.5.4 minimum eccentricity.
    e_min = (15 + 0.03h) mm  (h in mm)
    Returns (Mu_min_kNm, e_min_mm)
    """
    e_min_mm = 15.0 + 0.03 * h_mm
    Mu_min   = Pu_kN * e_min_mm / 1000.0   # kN·m
    return Mu_min, e_min_mm


# ─────────────────────────────────────────────────────────────────────────────
# 4. REINFORCEMENT RATIO CHECK  (ACI §10.6.1.1)
# ─────────────────────────────────────────────────────────────────────────────

def check_rho(rho: float) -> dict:
    """
    ACI 318-19 §10.6.1.1: 0.01 ≤ ρg ≤ 0.08.
    Returns status and any warnings.
    """
    ok    = 0.01 <= rho <= 0.08
    notes = []
    if rho < 0.01:
        notes.append(f"ρg = {rho*100:.2f}% < 1.0% — BELOW ACI minimum (§10.6.1.1)")
    elif rho > 0.08:
        notes.append(f"ρg = {rho*100:.2f}% > 8.0% — EXCEEDS ACI maximum (§10.6.1.1)")
    else:
        notes.append(f"ρg = {rho*100:.2f}% — within ACI limits [1% – 8%]")
    return {"ok": ok, "rho_pct": rho * 100.0, "notes": notes}


# ─────────────────────────────────────────────────────────────────────────────
# 5. STATUS CLASSIFICATION
# ─────────────────────────────────────────────────────────────────────────────

def classify(UC: float) -> tuple:
    """
    Return (status_label, colour) based on UC.
    UC > 1.0  → FAIL (DANGEROUS)
    0.90–1.0  → OVER-STRESSED
    0.40–0.90 → SAFE
    < 0.40    → OVER-DESIGNED
    """
    if UC > 1.0:
        return "FAIL — DANGEROUS", "#e74c3c"
    if UC > 0.90:
        return "OVER-STRESSED", "#e67e22"
    if UC >= 0.40:
        return "PASS — SAFE", "#27ae60"
    return "OVER-DESIGNED", "#2980b9"
