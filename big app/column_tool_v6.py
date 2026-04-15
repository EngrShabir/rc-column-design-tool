"""
================================================================================
  COLUMN ANALYSIS & PARAMETER STUDY TOOL  —  Version 5.0
  Author : Shabir Ahmad
================================================================================
  NEW IN v5.0
  ────────────
  FIX 1 — Circular column P-M diagram: compression zone is now a circular
           segment (correct geometry) instead of a constant-width rectangle.
           ACI 22.2.2 / Wight & MacGregor Ch.11.
           Area of circular segment at depth a from extreme compression fibre:
             A_seg = R²·arccos((R-a)/R) − (R-a)·√(2Ra−a²)
           Centroid of segment from extreme compression fibre:
             ȳ = (4R·sin³(θ/2)) / (3·(θ−sinθ))
           where θ = 2·arccos((R-a)/R)
           This corrects the previous overestimate of Cc for large neutral
           axis depths, which was unconservative.

  FIX 2 — AISC 360-22 LRFD steel design added (Chapter E + Chapter F).
           The old AISC ASD 9th Edition code path is retained as a
           selectable option. New LRFD path:
           Axial (Chapter E):
             Fe  = π²E / (KL/r)²
             Boundary: 4.71√(E/Fy)
             KL/r ≤ 4.71√(E/Fy): Fcr = 0.658^(Fy/Fe) × Fy
             KL/r > 4.71√(E/Fy): Fcr = 0.877 × Fe
             φcPn = 0.90 × Fcr × Ag
           Bending (Chapter F — compact, doubly symmetric I-shapes):
             φbMn depends on lateral-torsional buckling zone (see Fix 3)
           Combined (Chapter H):
             Pr/Pc ≥ 0.2: Pr/Pc + (8/9)(Mrx/Mcx + Mry/Mcy) ≤ 1.0  H1-1a
             Pr/Pc < 0.2: Pr/(2Pc) + (Mrx/Mcx + Mry/Mcy) ≤ 1.0     H1-1b

  FIX 3 — Lateral-Torsional Buckling (LTB) for W-shapes (AISC 360-22 Ch.F).
           Section compactness check (Table B4.1b):
             λf = bf / (2tf),  λpf = 0.38√(E/Fy)  (flange)
             λw = h / tw,      λpw = 3.76√(E/Fy)  (web)
           Lp = 1.76·ry·√(E/Fy)
           Lr = 1.95·rts·√(EJ/(Sx·ho)) · √(1 + √(1 + 6.76(Sx·ho/(EJ))²·(Fy/E)²))
             where rts = √(√(Iy·Cw)/Sx)
           Cb = 12.5Mmax/(2.5Mmax+3MA+4MB+3MC) (moment gradient factor)
           Zone 1 (Lb ≤ Lp): Mn = Mp = Fy·Zx
           Zone 2 (Lp < Lb ≤ Lr): linear interpolation
           Zone 3 (Lb > Lr): Fcr = Cb·π²E/(Lb/rts)² · √(1+0.078·J/(Sx·ho)·(Lb/rts)²)
           HSS and solid rectangular sections use φbMn = φb·Fy·Zx (no LTB).
           Library sections carry Zx, Cw, J, tf, tw, bf, h for LTB calc.

================================================================================
  FIXES IN v4.0  (peer-review corrections)
  ─────────────────────────────────────────
  BUG 1 FIXED  : Biaxial bending — My_Nm was silently ignored in concrete
                 P-M check.  Now uses Bresler Load Contour Method with a
                 separate uniaxial diagram built for the weak axis and a
                 3D biaxial capacity surface via the reciprocal load equation.
                 Reference: Bresler (1960), ACI 318-19 Commentary R22.4.2

  BUG 2 FIXED  : Load combination governing logic — was selecting the
                 combination with maximum Pu, which is wrong for P-M design.
                 Now ALL combinations are run through the P-M check and the
                 one producing the highest UC governs.

  BUG 3 FIXED  : Sway moment magnification (ACI 318-19 §6.6.4.6) was
                 completely absent.  All frames with wind or seismic load
                 are sway frames.  δs is now computed and applied to sway
                 moments before δns is applied to gravity moments.
                 Combined magnified moment: Mc = δns×Mns + δs×Ms

  WOOD BUG FIXED: Fbx was set to Fc* (compression allowable).  NDS has
                 separate Fc and Fb values.  Added Fb_mpa to all wood
                 presets (NDS 2018 Supplement Table 4A/4B).
                 Douglas Fir Sel.Struct: Fc=1700psi=11.72MPa, Fb=1900psi=13.10MPa
                 Southern Pine No.1:     Fc=1650psi=11.38MPa, Fb=1500psi=10.34MPa

  CODES IMPLEMENTED
  ─────────────────
  AISC 360  ASD 9th Ed. : Steel column design (3-zone curve)
                           AISC H1-1a/b interaction equations
  ACI 318-19             : RC column design
                           P-M interaction diagram (strain compatibility)
                           Whitney stress block (ACI 22.2.2)
                           Biaxial bending — Bresler Load Contour (ACI R22.4.2)
                           Moment magnification non-sway δns (ACI 6.6.4.5)
                           Moment magnification sway     δs  (ACI 6.6.4.6)  ← NEW
                           Governing load combo = highest UC (not max Pu)   ← FIXED
                           Minimum eccentricity (ACI 6.6.4.5.4)
  NDS 2018               : Wood column Cp stability factor (NDS 3.7)
                           Beam-column interaction (NDS 3.9.2) with correct Fb
  ASCE 7-22              : Load combinations (Tables 2.3.1 & 2.4.1)
                           LRFD and ASD combinations
                           Wind load → lateral force → column moment
                           Exposure categories B, C, D

================================================================================
  ENGINEERING BASIS — KEY FORMULAS
  ─────────────────────────────────
  STEEL (AISC ASD 9th Ed.)
    Cc     = π√(2E/Fy)
    KL/r < Cc  → Fa = Fy[1-(KL/r)²/(2Cc²)] / [5/3+3(KL/r)/(8Cc)-(KL/r)³/(8Cc³)]
    KL/r ≥ Cc  → Fa = 12π²E / [23(KL/r)²]
    Combined  : fa/Fa + fbx/Fbx + fby/Fby ≤ 1.0  (H1-1a if fa/Fa≥0.15)

  CONCRETE P-M DIAGRAM (ACI 318-19, strain compatibility)
    ε_cu = 0.003  (ACI 22.2.2.1)
    β₁   = 0.85 - 0.05(f'c-28)/7  clamped [0.65, 0.85]  (ACI 22.2.2.4.3)
    For each neutral axis depth c (0 → ∞):
      a     = β₁ × c
      Cc    = 0.85 × f'c × a × b
      εsi   = ε_cu × (c - di) / c
      fsi   = Es × εsi  clamped ±fy
      Pn    = Cc + ΣAsi×(fsi − 0.85f'c[if in block])
      Mn    = Cc×(h/2 − a/2) + ΣAsi×fsi_net×(h/2 − di)
    Limits: φPn_max = φ×0.80[0.85f'c(Ag-Ast)+fy×Ast]  tied   (ACI 22.4.2.1)
            φPn_max = φ×0.85[0.85f'c(Ag-Ast)+fy×Ast]  spiral
    φ varies: 0.65→0.90 per ACI Table 21.2.2

  BIAXIAL BENDING — BRESLER LOAD CONTOUR (ACI 318-19 R22.4.2)
    Build uniaxial diagrams about both axes (x and y).
    For each (Pu, Mux, Muy):
      phiMnx = capacity about x-axis at Pu  (from x-diagram)
      phiMny = capacity about y-axis at Pu  (from y-diagram)
      Biaxial UC = (|Mux|/phiMnx)^α + (|Muy|/phiMny)^α ≤ 1.0
      α = 1.24  (conservative approximation, Furlong 1961)
    Note: for rectangular columns with equal steel on all faces.
    Reciprocal load check also performed:
      1/phiPn_biaxial = 1/phiPnx + 1/phiPny − 1/phiPn0

  SWAY MOMENT MAGNIFICATION (ACI 318-19 §6.6.4.6) ← NEW IN v4.0
    For sway frames (wind / seismic lateral loads):
      δs = 1 / (1 − ΣPu / (0.75×ΣPc))  ≥ 1.0     (ACI 6.6.4.6.2a)
      where ΣPu  = total factored axial on all columns in storey
            ΣPc  = sum of π²EI_eff/(KL)² for all columns in storey
    Combined magnified moment:
      Mc = δns × Mns  +  δs × Ms
      Mns = non-sway component (gravity loads only)
      Ms  = sway component     (wind or seismic moments)

  NON-SWAY MOMENT MAGNIFICATION (ACI 318-19 §6.6.4.5)
    EI_eff = 0.4EcIg / (1 + βdns)
    Pc     = π²EI_eff / (KL)²
    Cm     = 0.6 − 0.4(M1/M2) ≥ 0.4
    δns    = Cm / (1 − Pu/(0.75Pc)) ≥ 1.0
    Mc_ns  = δns × Mns

  MINIMUM ECCENTRICITY (ACI 318-19 §6.6.4.5.4)
    e_min = (15 + 0.03h) mm   h in mm
    Mu_min = Pu × e_min

  WOOD (NDS 2018)
    Fc*  : adjusted compression allowable (Tables 4A/4B)
    Fb*  : adjusted bending allowable     (Tables 4A/4B)  ← separate from Fc
    FcE  = 0.822 E'min / (le/d)²
    Cp   = [(1+FcE/Fc*)/(2c)] − √{[(1+FcE/Fc*)/(2c)]² − FcE/Fc*/c}
    Beam-column (NDS 3.9.2):
      (fc/Fc')² + fbx/[Fb'(1 − fc/FcEx)] ≤ 1.0

  ASCE 7-22 WIND (SI form)
    qz = 0.613 × Kz × Kzt × Ke × V²  [Pa]
    F  = qz × G × Cf × A_exposed

  ASCE 7-22 LOAD COMBINATIONS (Table 2.3.1 — LRFD)
    1.4D  |  1.2D+1.6L+0.5Lr  |  1.2D+1.6Lr+L
    1.2D+1.0W+L+0.5Lr  |  0.9D+1.0W
    1.2D+1.0E+L+0.2S   |  0.9D+1.0E
================================================================================
"""

import sqlite3
import os
import math
import itertools
from datetime import datetime

import numpy  as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot  as plt
import matplotlib.patches as mpatches
from   matplotlib.gridspec import GridSpec


# ══════════════════════════════════════════════════════════════════════════════
#  SECTION 1 — CONSTANTS & LOOKUP TABLES
# ══════════════════════════════════════════════════════════════════════════════

# ── End conditions (K) ────────────────────────────────────────────────────────
#   Source: AISC Steel Construction Manual, Table C-A-7.1
END_CONDITIONS = {
    "1": {"desc": "Pin – Pin          (both ends pinned)",            "K": 1.0},
    "2": {"desc": "Fixed – Fixed      (both ends fixed, no sway)",    "K": 0.5},
    "3": {"desc": "Fixed – Pin        (one fixed, one pinned)",       "K": 0.7},
    "4": {"desc": "Fixed – Free       (cantilever / flagpole)",       "K": 2.0},
    "5": {"desc": "Fixed – Fixed+Sway (sidesway permitted)",          "K": 1.2},
    "6": {"desc": "Pin   – Fixed+Sway (one pinned, sway)",            "K": 2.0},
    "7": {"desc": "Custom             (enter K value manually)",       "K": None},
}

# ── Material presets ──────────────────────────────────────────────────────────
#   All stresses in MPa, converted to Pa internally
#   Sources documented inline
MATERIAL_PRESETS = {
    # ── Structural Steel ───────────────────────────────────────────────────
    "1": {
        "name": "Steel A36 (ASTM A36)",
        "category": "steel",
        # AISC ASD 9th ed.: Fa = 0.60×Fy for short columns
        # Fy=250 MPa (ASTM A36 Sec 6.1), E=200,000 MPa (AISC Ch.2)
        "Fy_mpa": 250.0, "Fu_mpa": 400.0,
        "allowable_mpa": 150.0,      # 0.60 × 250
        "E_mpa": 200_000, "fc_mpa": None,
    },
    "2": {
        "name": "Steel A572 Grade 50 (ASTM A572)",
        "category": "steel",
        # Fy=345 MPa (ASTM A572), E=200,000 MPa
        "Fy_mpa": 345.0, "Fu_mpa": 450.0,
        "allowable_mpa": 207.0,      # 0.60 × 345
        "E_mpa": 200_000, "fc_mpa": None,
    },
    "3": {
        "name": "Steel A992 — W-shapes (ASTM A992)",
        "category": "steel",
        # Fy=345 MPa, Fu=448 MPa (ASTM A992 Sec 6.1)
        "Fy_mpa": 345.0, "Fu_mpa": 448.0,
        "allowable_mpa": 207.0,
        "E_mpa": 200_000, "fc_mpa": None,
    },
    "4": {
        "name": "Steel A500 Gr.C — HSS (ASTM A500)",
        "category": "steel",
        # Fy=317 MPa round / 345 MPa square — use 317 (conservative)
        "Fy_mpa": 317.0, "Fu_mpa": 427.0,
        "allowable_mpa": 190.0,      # 0.60 × 317
        "E_mpa": 200_000, "fc_mpa": None,
    },
    # ── Reinforced Concrete ────────────────────────────────────────────────
    "5": {
        "name": "Concrete f'c=21 MPa / 3000 psi (ACI 318)",
        "category": "concrete",
        # ACI 318-19: Ec=4700√f'c=21,538 MPa; use ACI equation
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": None,       # ACI uses strength design (φPn)
        "E_mpa": 21_538, "fc_mpa": 21.0,
    },
    "6": {
        "name": "Concrete f'c=28 MPa / 4000 psi (ACI 318)",
        "category": "concrete",
        # Ec = 4700√28 = 24,870 MPa
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": None,
        "E_mpa": 24_870, "fc_mpa": 28.0,
    },
    "7": {
        "name": "Concrete f'c=35 MPa / 5000 psi (ACI 318)",
        "category": "concrete",
        # Ec = 4700√35 = 27,806 MPa
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": None,
        "E_mpa": 27_806, "fc_mpa": 35.0,
    },
    "8": {
        "name": "Concrete f'c=42 MPa / 6000 psi (ACI 318)",
        "category": "concrete",
        # Ec = 4700√42 = 30,456 MPa
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": None,
        "E_mpa": 30_456, "fc_mpa": 42.0,
    },
    # ── Aluminum ──────────────────────────────────────────────────────────
    "9": {
        "name": "Aluminum 6061-T6 (ASTM B308 / ADM 2020)",
        "category": "aluminum",
        # ADM 2020: Fcy=276 MPa, Ftu=310 MPa, E=69,000 MPa
        # Allowable Fc = 124 MPa (ADM Part I-B Table)
        "Fy_mpa": 276.0, "Fu_mpa": 310.0,
        "allowable_mpa": 124.0,
        "E_mpa": 69_000, "fc_mpa": None,
    },
    # ── Wood ──────────────────────────────────────────────────────────────
    "10": {
        "name": "Douglas Fir-Larch — Select Structural (NDS 2018)",
        "category": "wood",
        # NDS 2018 Supplement Table 4A (visually graded, dry service):
        #   Fc  = 1700 psi = 11.72 MPa  → adjusted Fc* ≈ 9.3 MPa
        #   Fb  = 1900 psi = 13.10 MPa  → adjusted Fb* ≈ 11.0 MPa
        #   Emin= 0.69×10⁶ psi = 4,758 MPa  (for stability Cp)
        # Fc* and Fb* use CD=1.0, CM=1.0, Ct=1.0, CF=1.0, Ci=1.0
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": 9.3,        # Fc* adjusted compression allowable
        "Fb_mpa": 11.0,              # Fb* adjusted bending allowable  ← NDS Table 4A
        "E_mpa": 4_758,              # Emin for stability per NDS 2018
        "fc_mpa": None,
    },
    "11": {
        "name": "Southern Pine — No.1 Grade (NDS 2018)",
        "category": "wood",
        # NDS 2018 Supplement Table 4B (visually graded, dry service):
        #   Fc  = 1650 psi = 11.38 MPa → adjusted Fc* ≈ 7.6 MPa
        #   Fb  = 1500 psi = 10.34 MPa → adjusted Fb* ≈  8.7 MPa
        #   Emin= 0.58×10⁶ psi = 3,999 MPa
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": 7.6,        # Fc* adjusted compression allowable
        "Fb_mpa": 8.7,               # Fb* adjusted bending allowable  ← NDS Table 4B
        "E_mpa": 3_999,
        "fc_mpa": None,
    },
    "12": {
        "name": "Custom Material (enter all values manually)",
        "category": "custom",
        "Fy_mpa": None, "Fu_mpa": None,
        "allowable_mpa": None,
        "E_mpa": None, "fc_mpa": None,
    },
}

# ── Rebar grades (ACI 318-19 / ASTM A615) ─────────────────────────────────────
REBAR_GRADES = {
    "1": {"label": "Grade 40  (ASTM A615) — Fy = 276 MPa",  "fy_mpa": 276.0},
    "2": {"label": "Grade 60  (ASTM A615) — Fy = 414 MPa",  "fy_mpa": 414.0},
    "3": {"label": "Grade 75  (ASTM A615) — Fy = 517 MPa",  "fy_mpa": 517.0},
    "4": {"label": "Grade 80  (ASTM A706) — Fy = 552 MPa",  "fy_mpa": 552.0},
}

# ── Standard AISC steel sections ──────────────────────────────────────────────
#   Source: AISC Steel Construction Manual, 16th Edition
#   A  : gross area (mm²)
#   Ix : strong-axis moment of inertia (mm⁴)
#   Iy : weak-axis  moment of inertia (mm⁴)
#   rx : strong-axis radius of gyration (mm)
#   ry : weak-axis  radius of gyration (mm)
#   Zx : strong-axis plastic section modulus (mm³)   ← needed for LRFD Mp
#   Sx : strong-axis elastic section modulus (mm³)   ← needed for LTB
#   J  : torsional constant (mm⁴)                   ← needed for LTB Lr
#   Cw : warping constant (mm⁶)                     ← needed for LTB rts
#   tf : flange thickness (mm)                       ← compactness λf
#   tw : web thickness (mm)                          ← compactness λw
#   bf : flange width (mm)                           ← compactness λf
#   h  : clear distance between flanges (mm)         ← compactness λw
#   ho : distance between flange centroids (mm)      ← LTB Lr (≈ d - tf)
#   d  : total section depth (mm)

STEEL_SECTIONS = {
    "W": {
        # ── W4 ──────────────────────────────────────────────────────────
        "W4x13":   {"A":2470,  "Ix":11.3e6,   "Iy":3.86e6,   "rx":67.6,  "ry":39.6,
                    "Zx":44_400,   "Sx":37_400,   "J":3320,     "Cw":2.96e9,
                    "tf":8.08, "tw":5.84, "bf":103,  "h":84.0,  "ho":93.5,  "d":106},
        # ── W5 ──────────────────────────────────────────────────────────
        "W5x16":   {"A":3030,  "Ix":21.4e6,   "Iy":7.51e6,   "rx":84.1,  "ry":49.8,
                    "Zx":64_700,   "Sx":54_500,   "J":7620,     "Cw":7.44e9,
                    "tf":8.76, "tw":6.22, "bf":127,  "h":109,   "ho":119,   "d":128},
        # ── W6 ──────────────────────────────────────────────────────────
        "W6x15":   {"A":2840,  "Ix":29.1e6,   "Iy":7.34e6,   "rx":101.0, "ry":50.8,
                    "Zx":72_800,   "Sx":60_000,   "J":5500,     "Cw":7.53e9,
                    "tf":8.13, "tw":5.84, "bf":152,  "h":127,   "ho":136,   "d":153},
        "W6x20":   {"A":3790,  "Ix":41.0e6,   "Iy":13.3e6,   "rx":104.0, "ry":59.2,
                    "Zx":100_000,  "Sx":82_500,   "J":11_100,   "Cw":14.4e9,
                    "tf":9.91, "tw":6.60, "bf":152,  "h":127,   "ho":137,   "d":157},
        # ── W8 ──────────────────────────────────────────────────────────
        "W8x24":   {"A":4550,  "Ix":98.3e6,   "Iy":18.3e6,   "rx":147.0, "ry":63.5,
                    "Zx":174_000,  "Sx":152_000,  "J":14_600,   "Cw":46.4e9,
                    "tf":9.91, "tw":5.97, "bf":165,  "h":182,   "ho":191,   "d":210},
        "W8x31":   {"A":5880,  "Ix":127.0e6,  "Iy":37.1e6,   "rx":147.0, "ry":79.5,
                    "Zx":228_000,  "Sx":197_000,  "J":31_000,   "Cw":79.8e9,
                    "tf":10.9, "tw":7.24, "bf":203,  "h":181,   "ho":191,   "d":210},
        "W8x40":   {"A":7610,  "Ix":167.0e6,  "Iy":49.9e6,   "rx":148.0, "ry":81.0,
                    "Zx":299_000,  "Sx":253_000,  "J":59_400,   "Cw":109e9,
                    "tf":13.3, "tw":8.89, "bf":205,  "h":178,   "ho":191,   "d":210},
        "W8x48":   {"A":9100,  "Ix":198.0e6,  "Iy":60.8e6,   "rx":148.0, "ry":81.8,
                    "Zx":361_000,  "Sx":306_000,  "J":95_500,   "Cw":135e9,
                    "tf":15.8, "tw":10.2, "bf":206,  "h":175,   "ho":190,   "d":210},
        # ── W10 ─────────────────────────────────────────────────────────
        "W10x33":  {"A":6260,  "Ix":249.0e6,  "Iy":36.6e6,   "rx":200.0, "ry":76.5,
                    "Zx":197_000,  "Sx":167_000,  "J":20_700,   "Cw":99.6e9,  # Note: Sx recalc
                    "tf":10.9, "tw":6.99, "bf":165,  "h":233,   "ho":244,   "d":254},
        "W10x49":  {"A":9290,  "Ix":379.0e6,  "Iy":93.3e6,   "rx":202.0, "ry":100.0,
                    "Zx":297_000,  "Sx":252_000,  "J":76_800,   "Cw":230e9,
                    "tf":14.2, "tw":8.89, "bf":203,  "h":232,   "ho":247,   "d":254},
        "W10x68":  {"A":12900, "Ix":540.0e6,  "Iy":134.0e6,  "rx":204.0, "ry":102.0,
                    "Zx":418_000,  "Sx":351_000,  "J":189_000,  "Cw":353e9,
                    "tf":18.7, "tw":11.9, "bf":206,  "h":228,   "ho":246,   "d":260},
        # ── W12 ─────────────────────────────────────────────────────────
        "W12x40":  {"A":7550,  "Ix":517.0e6,  "Iy":48.5e6,   "rx":262.0, "ry":80.0,
                    "Zx":263_000,  "Sx":221_000,  "J":28_100,   "Cw":201e9,
                    "tf":10.9, "tw":7.49, "bf":165,  "h":298,   "ho":309,   "d":313},
        "W12x53":  {"A":10100, "Ix":700.0e6,  "Iy":95.8e6,   "rx":264.0, "ry":97.5,
                    "Zx":356_000,  "Sx":298_000,  "J":74_600,   "Cw":396e9,
                    "tf":13.8, "tw":9.14, "bf":203,  "h":297,   "ho":311,   "d":318},
        "W12x72":  {"A":13600, "Ix":979.0e6,  "Iy":186.0e6,  "rx":268.0, "ry":117.0,
                    "Zx":491_000,  "Sx":408_000,  "J":179_000,  "Cw":741e9,
                    "tf":17.3, "tw":10.9, "bf":229,  "h":294,   "ho":311,   "d":318},
        # ── W14 ─────────────────────────────────────────────────────────
        "W14x48":  {"A":9100,  "Ix":993.0e6,  "Iy":93.4e6,   "rx":330.0, "ry":101.0,
                    "Zx":437_000,  "Sx":371_000,  "J":66_400,   "Cw":680e9,
                    "tf":13.7, "tw":8.64, "bf":205,  "h":338,   "ho":353,   "d":358},
        "W14x68":  {"A":12900, "Ix":1450.0e6, "Iy":212.0e6,  "rx":335.0, "ry":128.0,
                    "Zx":631_000,  "Sx":533_000,  "J":197_000,  "Cw":1_480e9,
                    "tf":17.3, "tw":10.9, "bf":254,  "h":335,   "ho":352,   "d":358},
        "W14x82":  {"A":15500, "Ix":1760.0e6, "Iy":338.0e6,  "rx":337.0, "ry":148.0,
                    "Zx":770_000,  "Sx":643_000,  "J":346_000,  "Cw":2_270e9,
                    "tf":21.1, "tw":13.0, "bf":254,  "h":333,   "ho":353,   "d":360},
        "W14x132": {"A":25000, "Ix":2980.0e6, "Iy":976.0e6,  "rx":345.0, "ry":197.0,
                    "Zx":1_330_000,"Sx":1_090_000,"J":1_520_000,"Cw":7_040e9,
                    "tf":34.5, "tw":22.9, "bf":374,  "h":321,   "ho":358,   "d":373},
        # ── W16 ─────────────────────────────────────────────────────────
        "W16x57":  {"A":10800, "Ix":1670.0e6, "Iy":113.0e6,  "rx":394.0, "ry":102.0,
                    "Zx":558_000,  "Sx":466_000,  "J":85_900,   "Cw":1_340e9,
                    "tf":13.3, "tw":8.64, "bf":178,  "h":399,   "ho":413,   "d":417},
        # ── W18 ─────────────────────────────────────────────────────────
        "W18x65":  {"A":12300, "Ix":2700.0e6, "Iy":130.0e6,  "rx":469.0, "ry":103.0,
                    "Zx":798_000,  "Sx":663_000,  "J":102_000,  "Cw":2_490e9,
                    "tf":14.4, "tw":9.14, "bf":191,  "h":449,   "ho":463,   "d":467},
        # ── W21 ─────────────────────────────────────────────────────────
        "W21x68":  {"A":12900, "Ix":4820.0e6, "Iy":162.0e6,  "rx":612.0, "ry":112.0,
                    "Zx":1_040_000,"Sx":860_000,  "J":120_000,  "Cw":5_530e9,
                    "tf":14.0, "tw":9.14, "bf":213,  "h":523,   "ho":538,   "d":549},
        # ── W24 ─────────────────────────────────────────────────────────
        "W24x76":  {"A":14400, "Ix":8210.0e6, "Iy":182.0e6,  "rx":756.0, "ry":113.0,
                    "Zx":1_520_000,"Sx":1_250_000,"J":155_000,  "Cw":11_200e9,
                    "tf":14.4, "tw":9.14, "bf":228,  "h":597,   "ho":612,   "d":616},
    },
    "HSS_SQ": {
        # HSS square: no LTB — φbMn = φb·Fy·Zx  (compact by default for Fy≤345)
        # Zx for square HSS = 2·(b·t·(b-t)/2 + t·(b-2t)²/4) approx
        # Stored directly from AISC tables
        "HSS4x4x1/4":   {"A":1200,  "Ix":5.44e6,  "Iy":5.44e6,  "rx":67.3,"ry":67.3,
                          "Zx":37_700, "Sx":27_200,  "J":8_860,    "Cw":0,
                          "tf":5.84,"tw":5.84,"bf":102,"h":90.2,"ho":102,"d":102},
        "HSS5x5x1/4":   {"A":1510,  "Ix":10.8e6,  "Iy":10.8e6,  "rx":84.6,"ry":84.6,
                          "Zx":58_800, "Sx":43_200,  "J":17_400,   "Cw":0,
                          "tf":5.84,"tw":5.84,"bf":127,"h":115, "ho":127,"d":127},
        "HSS6x6x3/8":   {"A":2580,  "Ix":27.4e6,  "Iy":27.4e6,  "rx":103.0,"ry":103.0,
                          "Zx":122_000,"Sx":91_300,  "J":50_300,   "Cw":0,
                          "tf":8.89,"tw":8.89,"bf":152,"h":134, "ho":152,"d":152},
        "HSS6x6x1/2":   {"A":3350,  "Ix":34.3e6,  "Iy":34.3e6,  "rx":101.0,"ry":101.0,
                          "Zx":155_000,"Sx":114_000, "J":62_800,   "Cw":0,
                          "tf":11.7,"tw":11.7,"bf":152,"h":128, "ho":152,"d":152},
        "HSS8x8x3/8":   {"A":3500,  "Ix":65.2e6,  "Iy":65.2e6,  "rx":136.0,"ry":136.0,
                          "Zx":219_000,"Sx":163_000, "J":115_000,  "Cw":0,
                          "tf":8.89,"tw":8.89,"bf":203,"h":185, "ho":203,"d":203},
        "HSS8x8x1/2":   {"A":4580,  "Ix":83.7e6,  "Iy":83.7e6,  "rx":135.0,"ry":135.0,
                          "Zx":283_000,"Sx":209_000, "J":147_000,  "Cw":0,
                          "tf":11.7,"tw":11.7,"bf":203,"h":180, "ho":203,"d":203},
        "HSS10x10x1/2": {"A":5810,  "Ix":170.0e6, "Iy":170.0e6, "rx":171.0,"ry":171.0,
                          "Zx":451_000,"Sx":340_000, "J":300_000,  "Cw":0,
                          "tf":11.7,"tw":11.7,"bf":254,"h":231, "ho":254,"d":254},
        "HSS12x12x1/2": {"A":7030,  "Ix":301.0e6, "Iy":301.0e6, "rx":207.0,"ry":207.0,
                          "Zx":663_000,"Sx":501_000, "J":531_000,  "Cw":0,
                          "tf":11.7,"tw":11.7,"bf":305,"h":282, "ho":305,"d":305},
    },
    "HSS_RD": {
        # HSS round (pipe): no LTB — closed section, φbMn = φb·Fy·Zx
        "HSS3.500x0.250":{"A":1290, "Ix":7.82e6,  "Iy":7.82e6,  "rx":77.8,"ry":77.8,
                           "Zx":58_200, "Sx":44_700,  "J":15_600,  "Cw":0,
                           "tf":5.84,"tw":5.84,"bf":88.9,"h":77.2,"ho":88.9,"d":88.9},
        "HSS4.000x0.250":{"A":1480, "Ix":11.7e6,  "Iy":11.7e6,  "rx":89.0,"ry":89.0,
                           "Zx":76_800, "Sx":58_500,  "J":23_400,  "Cw":0,
                           "tf":5.84,"tw":5.84,"bf":102,"h":90.2,"ho":102,"d":102},
        "HSS5.000x0.250":{"A":1870, "Ix":23.2e6,  "Iy":23.2e6,  "rx":111.0,"ry":111.0,
                           "Zx":122_000,"Sx":93_000,  "J":46_500,  "Cw":0,
                           "tf":5.84,"tw":5.84,"bf":127,"h":115,"ho":127,"d":127},
        "HSS6.000x0.375":{"A":3270, "Ix":61.5e6,  "Iy":61.5e6,  "rx":137.0,"ry":137.0,
                           "Zx":271_000,"Sx":205_000, "J":123_000, "Cw":0,
                           "tf":8.89,"tw":8.89,"bf":152,"h":134,"ho":152,"d":152},
        "HSS8.000x0.375":{"A":4410, "Ix":149.0e6, "Iy":149.0e6, "rx":184.0,"ry":184.0,
                           "Zx":492_000,"Sx":373_000, "J":298_000, "Cw":0,
                           "tf":8.89,"tw":8.89,"bf":203,"h":185,"ho":203,"d":203},
        "HSS10.00x0.500":{"A":7350, "Ix":416.0e6, "Iy":416.0e6, "rx":238.0,"ry":238.0,
                           "Zx":1_090_000,"Sx":832_000,"J":832_000,"Cw":0,
                           "tf":11.7,"tw":11.7,"bf":254,"h":231,"ho":254,"d":254},
    },
}

# ── Unit conversion tables ────────────────────────────────────────────────────
FORCE_UNITS = {
    "1": {"label": "N",   "to_N": 1.0},
    "2": {"label": "kN",  "to_N": 1_000.0},
    "3": {"label": "kip", "to_N": 4_448.22},
    "4": {"label": "lbf", "to_N": 4.44822},
}
DIM_UNITS = {
    "1": {"label": "mm", "to_m": 0.001},
    "2": {"label": "cm", "to_m": 0.01},
    "3": {"label": "m",  "to_m": 1.0},
    "4": {"label": "in", "to_m": 0.0254},
    "5": {"label": "ft", "to_m": 0.3048},
}
STRESS_UNITS = {
    "1": {"label": "MPa", "from_Pa": 1e-6},
    "2": {"label": "kPa", "from_Pa": 1e-3},
    "3": {"label": "Pa",  "from_Pa": 1.0},
    "4": {"label": "ksi", "from_Pa": 1/6_894_757.0},
    "5": {"label": "psi", "from_Pa": 1/6_894.757},
}
MOMENT_UNITS = {
    "1": {"label": "kN·m",  "to_Nm": 1_000.0},
    "2": {"label": "N·m",   "to_Nm": 1.0},
    "3": {"label": "kip·ft","to_Nm": 1_355.818},
    "4": {"label": "kip·in","to_Nm": 112.985},
}

# ── ASCE 7-22 Exposure category Kz coefficients (Table 26.10-1) ───────────────
#   Kz at z = 0–15 ft, z=20, z=25 ... For simplicity we use the formula:
#   z ≤ zg: Kz = 2.41(z/zg)^(2/α)  where α, zg per Table 26.11-1
#   Exposure B: α=7.0, zg=365.76m   C: α=9.5, zg=274.32m   D: α=11.5, zg=213.36m
EXPOSURE_PARAMS = {
    "B": {"alpha": 7.0,  "zg_m": 365.76, "desc": "Urban / suburban / wooded"},
    "C": {"alpha": 9.5,  "zg_m": 274.32, "desc": "Open terrain, scattered obstructions"},
    "D": {"alpha": 11.5, "zg_m": 213.36, "desc": "Flat unobstructed coast / water"},
}

# ASCE 7-22 Importance factors (Table 1.5-2) — for wind
RISK_CATEGORY = {
    "I":  {"Iw": 0.87, "desc": "Low hazard (storage, agriculture)"},
    "II": {"Iw": 1.00, "desc": "Standard (most buildings)"},
    "III":{"Iw": 1.15, "desc": "Substantial hazard (schools, hospitals)"},
    "IV": {"Iw": 1.15, "desc": "Essential facilities (fire, EMS, hospitals)"},
}


# ══════════════════════════════════════════════════════════════════════════════
#  SECTION 2 — ENGINEERING CALCULATION ENGINE  (pure math, no IO)
# ══════════════════════════════════════════════════════════════════════════════

class SectionProps:
    """
    Cross-section geometric properties.
    All values stored internally in SI: m, m², m⁴.
    """
    def __init__(self, A, Ix, Iy, cx, cy):
        """
        A  : gross area (m²)
        Ix : moment of inertia about strong axis (m⁴)
        Iy : moment of inertia about weak axis   (m⁴)
        cx : extreme fibre distance from NA, strong axis (m)  = h/2 for rect
        cy : extreme fibre distance from NA, weak axis   (m)  = b/2 for rect
        """
        self.A  = A
        self.Ix = Ix
        self.Iy = Iy
        self.I_min = min(Ix, Iy)
        self.rx = math.sqrt(Ix / A) if A > 0 else 0.0
        self.ry = math.sqrt(Iy / A) if A > 0 else 0.0
        self.r_min = min(self.rx, self.ry)
        self.cx = cx
        self.cy = cy
        self.Sx = Ix / cx if cx > 0 else 0.0   # elastic section modulus
        self.Sy = Iy / cy if cy > 0 else 0.0

    @classmethod
    def rectangular(cls, b_m, h_m):
        """Solid rectangular section: b = width, h = height (depth)."""
        A  = b_m * h_m
        Ix = b_m * h_m**3 / 12.0
        Iy = h_m * b_m**3 / 12.0
        return cls(A, Ix, Iy, h_m / 2.0, b_m / 2.0)

    @classmethod
    def circular(cls, d_m):
        """Solid circular section."""
        r  = d_m / 2.0
        A  = math.pi * r**2
        I  = math.pi * r**4 / 4.0
        return cls(A, I, I, r, r)

    @classmethod
    def from_library(cls, data: dict):
        """
        Build from STEEL_SECTIONS dict.
        data keys: A(mm²), Ix(mm⁴), Iy(mm⁴), rx(mm), ry(mm)
        """
        A  = data["A"]  * 1e-6
        Ix = data["Ix"] * 1e-12
        Iy = data["Iy"] * 1e-12
        rx = data["rx"] * 1e-3
        ry = data["ry"] * 1e-3
        # cx from Ix: cx = Ix/A × 1/ry ... use rx, ry directly
        # For standard shapes cx & cy approximated from r
        cx = math.sqrt(Ix / A) if A > 0 else 0   # approximation for std shapes
        cy = math.sqrt(Iy / A) if A > 0 else 0
        sp = cls(A, Ix, Iy, cx, cy)
        sp.rx = rx
        sp.ry = ry
        sp.r_min = min(rx, ry)
        return sp

    @classmethod
    def from_user(cls, A_m2, I_min_m4):
        """User-defined: enter A and I_min directly."""
        sp = cls(A_m2, I_min_m4, I_min_m4,
                 math.sqrt(I_min_m4 / A_m2) if A_m2 > 0 else 0.0,
                 math.sqrt(I_min_m4 / A_m2) if A_m2 > 0 else 0.0)
        return sp


class SteelColumn:
    """
    Steel column design.
    Supports TWO code paths — user selects at runtime:
      (A) AISC 360-22 LRFD  — Chapters E, F, H  (current standard)
      (B) AISC ASD 9th Ed.  — legacy, retained for existing building checks

    ═══════════════════════════════════════════════════════════════════
    AISC 360-22 LRFD — Chapter E (Axial)
    ───────────────────────────────────────────────────────────────────
    Fe  = π²E / (KL/r)²
    Boundary: 4.71√(E/Fy)  [= √(E/0.044Fy) from AISC Commentary]

    If KL/r ≤ 4.71√(E/Fy):   Fcr = [0.658^(Fy/Fe)] × Fy    E3-2
    If KL/r  > 4.71√(E/Fy):  Fcr = 0.877 × Fe               E3-3

    φcPn = 0.90 × Fcr × Ag                                    E3-1

    ═══════════════════════════════════════════════════════════════════
    AISC 360-22 LRFD — Chapter F (Bending, doubly-symmetric I-shapes)
    ───────────────────────────────────────────────────────────────────
    Compactness (Table B4.1b):
      λf = bf / (2·tf),    λpf = 0.38√(E/Fy)   (flange)
      λw = h  / tw,        λpw = 3.76√(E/Fy)   (web)

    Lp = 1.76·ry·√(E/Fy)                                      F2-5

    rts = √(√(Iy·Cw)/Sx)                                      F2-7
    Lr  = 1.95·rts·(E/(0.7Fy))·√(J/(Sx·ho) +
          √((J/(Sx·ho))² + 6.76·(0.7Fy/E)²))                  F2-6

    Cb = 12.5Mmax/(2.5Mmax+3MA+4MB+3MC) ≥ 1.0                 F1-1

    Zone 1 — Lb ≤ Lp (fully braced or short):
      Mn = Mp = Fy·Zx                                          F2-1

    Zone 2 — Lp < Lb ≤ Lr (inelastic LTB):
      Mn = Cb[Mp − (Mp − 0.7Fy·Sx)(Lb−Lp)/(Lr−Lp)] ≤ Mp     F2-2

    Zone 3 — Lb > Lr (elastic LTB):
      Fcr = Cb·π²E/(Lb/rts)² · √(1 + 0.078J/(Sx·ho)·(Lb/rts)²)  F2-4
      Mn  = Fcr·Sx ≤ Mp                                        F2-3

    HSS (square/rectangular) and solid rectangular: no LTB,
      Mn = Mp = Fy·Zx  (compact sections for Fy ≤ 345 MPa)

    φbMn = 0.90·Mn

    ═══════════════════════════════════════════════════════════════════
    AISC 360-22 LRFD — Chapter H (Combined Loading)
    ───────────────────────────────────────────────────────────────────
    Pr/Pc ≥ 0.2:
      Pr/Pc + (8/9)(Mrx/Mcx + Mry/Mcy) ≤ 1.0                  H1-1a

    Pr/Pc < 0.2:
      Pr/(2Pc) + (Mrx/Mcx + Mry/Mcy) ≤ 1.0                    H1-1b

    Pr  = required axial (= Pu for LRFD)
    Pc  = φcPn
    Mrx = required flexural (= Mux)
    Mcx = φbMnx
    """

    # ── LRFD — Axial capacity (Chapter E) ─────────────────────────────────────
    @staticmethod
    def lrfd_axial(E_Pa, Fy_Pa, KL_m, r_min_m, Ag_m2):
        """
        AISC 360-22 Chapter E axial compressive strength.
        Returns φcPn (N) and intermediate values.
        """
        if r_min_m <= 0 or Ag_m2 <= 0:
            return {"phiPn_N": 0.0, "Fcr_Pa": 0.0, "Fe_Pa": 0.0,
                    "KL_r": 999.0, "zone": "Invalid", "too_slender": True}

        KL_r = KL_m / r_min_m
        Fe   = (math.pi**2 * E_Pa) / (KL_r**2) if KL_r > 0 else float("inf")

        boundary = 4.71 * math.sqrt(E_Pa / Fy_Pa)
        too_slender = KL_r > 200   # AISC advisory

        if KL_r <= boundary:
            # Inelastic / Johnson-like (E3-2)
            Fcr  = (0.658 ** (Fy_Pa / Fe)) * Fy_Pa
            zone = "Inelastic (E3-2)"
        else:
            # Elastic (E3-3)
            Fcr  = 0.877 * Fe
            zone = "Elastic (E3-3)"

        phiPn = 0.90 * Fcr * Ag_m2    # φc = 0.90

        return {"phiPn_N": phiPn, "Fcr_Pa": Fcr, "Fe_Pa": Fe,
                "KL_r": KL_r, "boundary": boundary,
                "zone": zone, "too_slender": too_slender}

    # ── LRFD — Bending capacity with LTB (Chapter F) ──────────────────────────
    @staticmethod
    def lrfd_bending(E_Pa, Fy_Pa, sec_data: dict,
                     Lb_m: float = 0.0,
                     Cb: float   = 1.0,
                     section_family: str = "W"):
        """
        AISC 360-22 Chapter F bending strength φbMn.

        Parameters
        ──────────
        sec_data      : dict from STEEL_SECTIONS — must contain
                        Zx(mm³), Sx(mm³), Iy(mm⁴), J(mm⁴), Cw(mm⁶),
                        ry(mm), bf(mm), tf(mm), tw(mm), h(mm), ho(mm)
        Lb_m          : unbraced length (m). 0 = fully braced → Mn = Mp
        Cb            : moment gradient factor (default 1.0, conservative)
        section_family: "W" → LTB computed; "HSS_SQ","HSS_RD" → no LTB

        Returns
        ───────
        dict with phiMn_N_m, Mn_N_m, Mp_N_m, Lp_m, Lr_m, ltb_zone,
                  compact_flange, compact_web, lambda_f, lambda_w
        """
        # Convert section properties to SI (m units)
        Zx_m3 = sec_data.get("Zx", 0) * 1e-9     # mm³ → m³
        Sx_m3 = sec_data.get("Sx", 0) * 1e-9
        Iy_m4 = sec_data.get("Iy", 0) * 1e-12    # mm⁴ → m⁴
        J_m4  = sec_data.get("J",  0) * 1e-12
        Cw_m6 = sec_data.get("Cw", 0) * 1e-18    # mm⁶ → m⁶
        ry_m  = sec_data.get("ry", 0) * 1e-3      # mm → m
        bf_m  = sec_data.get("bf", 0) * 1e-3
        tf_m  = sec_data.get("tf", 0) * 1e-3
        tw_m  = sec_data.get("tw", 0) * 1e-3
        h_m   = sec_data.get("h",  0) * 1e-3
        ho_m  = sec_data.get("ho", 0) * 1e-3

        # Plastic moment Mp = Fy·Zx
        Mp_Nm = Fy_Pa * Zx_m3

        # ── Compactness (Table B4.1b) ─────────────────────────────────────
        lambda_pf = 0.38 * math.sqrt(E_Pa / Fy_Pa)
        lambda_pw = 3.76 * math.sqrt(E_Pa / Fy_Pa)

        lf = (bf_m / (2.0 * tf_m)) if tf_m > 0 else 0.0   # flange λf
        lw = (h_m / tw_m)           if tw_m > 0 else 0.0   # web λw

        compact_flange = lf <= lambda_pf
        compact_web    = lw <= lambda_pw

        # Compact section reduction factor
        # For non-compact or slender, a full Chapter F calc would be needed.
        # Here we conservatively use 0.9·Mp for non-compact flange,
        # and 0.7·Mp for slender flange.  Web non-compact: minor reduction.
        # This is conservative and clearly flagged.
        if lf > 1.03 * math.sqrt(E_Pa / Fy_Pa):      # slender flange
            Mp_eff = 0.70 * Mp_Nm
            compact_note = "Slender flange — Mn reduced to 0.70Mp"
        elif not compact_flange:                        # non-compact
            Mp_eff = 0.90 * Mp_Nm
            compact_note = "Non-compact flange — Mn reduced to 0.90Mp"
        else:
            Mp_eff = Mp_Nm
            compact_note = "Compact"

        # ── No LTB for closed sections ────────────────────────────────────
        if section_family in ("HSS_SQ", "HSS_RD"):
            phiMn = 0.90 * Mp_eff
            return {
                "phiMn_Nm": phiMn, "Mn_Nm": Mp_eff, "Mp_Nm": Mp_Nm,
                "Lp_m": float("inf"), "Lr_m": float("inf"),
                "ltb_zone": "No LTB (closed section)",
                "compact_flange": compact_flange, "compact_web": compact_web,
                "lambda_f": lf, "lambda_w": lw,
                "compact_note": compact_note, "Cb": Cb,
            }

        # ── LTB for open sections (W, Channel) ────────────────────────────
        # Lp = 1.76·ry·√(E/Fy)                                      F2-5
        Lp = 1.76 * ry_m * math.sqrt(E_Pa / Fy_Pa)

        # rts = √(√(Iy·Cw)/Sx)                                       F2-7
        if Iy_m4 > 0 and Cw_m6 > 0 and Sx_m3 > 0:
            rts = math.sqrt(math.sqrt(Iy_m4 * Cw_m6) / Sx_m3)
        elif ry_m > 0:
            rts = ry_m   # fallback
        else:
            rts = 0.001

        # Lr — AISC F2-6
        if Sx_m3 > 0 and ho_m > 0 and J_m4 > 0 and rts > 0:
            c1 = J_m4 / (Sx_m3 * ho_m)
            c2 = 6.76 * (0.7 * Fy_Pa / E_Pa)**2
            Lr = (1.95 * rts * (E_Pa / (0.7 * Fy_Pa)) *
                  math.sqrt(c1 + math.sqrt(c1**2 + c2)))
        else:
            Lr = 2.0 * Lp   # conservative fallback

        # LTB zone
        if Lb_m <= 0 or Lb_m <= Lp:
            # Zone 1 — fully plastic
            Mn   = Mp_eff
            zone = f"Zone 1 (Lb≤Lp={Lp*1000:.0f}mm — plastic)"
        elif Lb_m <= Lr:
            # Zone 2 — inelastic LTB  F2-2
            Mn = Cb * (Mp_eff - (Mp_eff - 0.7 * Fy_Pa * Sx_m3) *
                       (Lb_m - Lp) / (Lr - Lp))
            Mn = min(Mn, Mp_eff)
            zone = f"Zone 2 (Lp<Lb≤Lr — inelastic LTB)"
        else:
            # Zone 3 — elastic LTB  F2-3/F2-4
            if rts > 0 and Sx_m3 > 0 and ho_m > 0:
                Lb_rts = Lb_m / rts
                Fcr = (Cb * math.pi**2 * E_Pa / Lb_rts**2 *
                       math.sqrt(1.0 + 0.078 * J_m4 / (Sx_m3 * ho_m) * Lb_rts**2))
            else:
                Fcr = 0.0
            Mn   = min(Fcr * Sx_m3, Mp_eff)
            zone = f"Zone 3 (Lb>Lr={Lr*1000:.0f}mm — elastic LTB)"

        phiMn = 0.90 * Mn   # φb = 0.90

        return {
            "phiMn_Nm": phiMn, "Mn_Nm": Mn, "Mp_Nm": Mp_Nm,
            "Lp_m": Lp, "Lr_m": Lr,
            "ltb_zone": zone,
            "compact_flange": compact_flange, "compact_web": compact_web,
            "lambda_f": lf, "lambda_w": lw,
            "compact_note": compact_note, "Cb": Cb,
        }

    # ── LRFD — Combined loading (Chapter H) ───────────────────────────────────
    @staticmethod
    def lrfd_combined(Pr_N, phiPn_N, Mrx_Nm, phiMnx_Nm,
                      Mry_Nm=0.0, phiMny_Nm=None):
        """
        AISC 360-22 Chapter H1 interaction equation.

        H1-1a (Pr/Pc ≥ 0.2):
          Pr/Pc + (8/9)(Mrx/Mcx + Mry/Mcy) ≤ 1.0

        H1-1b (Pr/Pc < 0.2):
          Pr/(2Pc) + (Mrx/Mcx + Mry/Mcy) ≤ 1.0
        """
        if phiMny_Nm is None:
            phiMny_Nm = phiMnx_Nm

        ratio_P  = Pr_N    / phiPn_N    if phiPn_N    > 0 else 999.0
        ratio_Mx = Mrx_Nm  / phiMnx_Nm  if phiMnx_Nm  > 0 else 0.0
        ratio_My = Mry_Nm  / phiMny_Nm  if phiMny_Nm  > 0 else 0.0

        if ratio_P >= 0.2:
            UC  = ratio_P + (8.0 / 9.0) * (ratio_Mx + ratio_My)
            eq  = "H1-1a  (Pr/Pc ≥ 0.2)"
        else:
            UC  = ratio_P / 2.0 + (ratio_Mx + ratio_My)
            eq  = "H1-1b  (Pr/Pc < 0.2)"

        return {
            "UC": UC, "eq": eq,
            "ratio_P": ratio_P, "ratio_Mx": ratio_Mx, "ratio_My": ratio_My,
        }


    # ── B1 second-order amplification — AISC 360-22 Chapter C ────────────────
    @staticmethod
    def b1_amplification(Pr_N, Pe1_N, M1_Nm, M2_Nm, alpha=1.0):
        """
        AISC 360-22 §C2.1 — B1 amplifier for P-delta (member curvature) effect.

        B1 amplifies the non-sway (gravity) moment component Mnt.
        Applied BEFORE the Chapter H interaction check.

        Formula  (AISC C2-2):
          B1 = Cm / (1 - alpha*Pr/Pe1) >= 1.0

        where:
          Cm  = equivalent uniform moment factor (AISC C2-4)
               = 0.6 - 0.4*(M1/M2)   for members with no transverse load
               M1/M2 positive when moments cause reverse curvature (better)
               M1/M2 negative when moments cause single curvature (worse)
               = 1.0 for members with transverse load (conservative default)
          Pr  = required axial strength (= Pu for LRFD)  [N]
          Pe1 = pi^2*E*I / (K1*L)^2  evaluated with K1=1.0  [N]
               (effective length for buckling in the plane of bending)
          alpha = 1.0 for LRFD, 1.6 for ASD

        Amplified moment:
          Mr = B1 * Mnt + Mlt   (Mlt = sway moment, amplified by B2 separately)
          For columns without sway: Mr = B1 * Mnt (conservative: Mlt handled by delta_s)

        Note on Pe1:
          Pe1 uses K1=1.0 (per AISC Commentary C2.1 — P-delta is a local effect
          independent of end conditions which govern the P-Delta term K).
          Pe1 = pi^2*E*I_bending / L^2

        Parameters
        ----------
        Pr_N    : factored axial load  (N)
        Pe1_N   : elastic critical buckling load, K1=1.0  (N)
        M1_Nm   : smaller end moment   (N*m) — positive if reverse curvature
        M2_Nm   : larger  end moment   (N*m)
        alpha   : 1.0 for LRFD (default), 1.6 for ASD

        Returns
        -------
        dict: B1, Cm, stable (True if denominator > 0)
        """
        # Cm — AISC C2-4
        # M1_Nm = None  → unknown end moments or transverse load → Cm = 1.0
        # M1/M2 positive = reverse curvature (inflection between ends, beneficial)
        # M1/M2 negative = single curvature (same direction both ends, worst case)
        if M1_Nm is None or abs(M2_Nm) < 1e-3:
            Cm = 1.0   # unknown end moments or no gradient — conservative per AISC C2-4
        else:
            ratio = M1_Nm / M2_Nm
            Cm    = max(0.4, 0.6 - 0.4 * ratio)

        denom = 1.0 - alpha * Pr_N / Pe1_N if Pe1_N > 0 else 0.0
        if denom <= 0:
            B1     = 999.0   # unstable — Pr >= Pe1
            stable = False
        else:
            B1     = max(1.0, Cm / denom)
            stable = True

        return {"B1": B1, "Cm": Cm, "Pe1_N": Pe1_N, "stable": stable}

    @staticmethod
    def pe1(E_Pa, I_m4, L_m):
        """
        Elastic critical buckling load with K1=1.0.
        Pe1 = pi^2 * E * I / L^2   (AISC C2.1, K1=1 per Commentary)
        """
        if L_m <= 0:
            return float("inf")
        return math.pi**2 * E_Pa * I_m4 / (L_m**2)

    # ── ASD — Axial (kept for legacy / existing building checks) ──────────────
    @staticmethod
    def allowable_axial(E_Pa, Fy_Pa, KL_m, r_min_m):
        """
        AISC ASD 9th Edition — allowable axial stress Fa.
        Three zones: short, intermediate (Johnson), long (Euler).
        Retained for ASD code path.
        """
        if r_min_m <= 0:
            return {"Fa_Pa": 0.0, "KL_r": float("inf"),
                    "Cc": 0.0, "zone": "Invalid", "too_slender": True}

        KL_r = KL_m / r_min_m
        Cc   = math.pi * math.sqrt(2.0 * E_Pa / Fy_Pa)
        too_slender = KL_r > 200

        if KL_r == 0:
            Fa_Pa = 0.6 * Fy_Pa; zone = "Short"
        elif KL_r < Cc:
            num   = (1.0 - KL_r**2 / (2.0 * Cc**2)) * Fy_Pa
            den   = 5.0/3.0 + 3.0*KL_r/(8.0*Cc) - KL_r**3/(8.0*Cc**3)
            Fa_Pa = num / den
            zone  = "Intermediate (Johnson Parabolic)"
        else:
            Fa_Pa = 12.0 * math.pi**2 * E_Pa / (23.0 * KL_r**2)
            zone  = "Long (Euler)"

        return {"Fa_Pa": Fa_Pa, "KL_r": KL_r, "Cc": Cc,
                "zone": zone, "too_slender": too_slender}

    # ── ASD — Bending ──────────────────────────────────────────────────────────
    @staticmethod
    def allowable_bending(Fy_Pa, compact=True, braced=True):
        """AISC ASD — Fb = 0.66Fy (compact, braced) or 0.60Fy."""
        return 0.66 * Fy_Pa if (compact and braced) else 0.60 * Fy_Pa

    # ── ASD — Combined interaction (H1) ───────────────────────────────────────
    @staticmethod
    def interaction(fa, Fa, fbx, Fbx, fby=0.0, Fby=None):
        """AISC ASD H1 interaction. Retained for ASD code path."""
        if Fby is None: Fby = Fbx
        ratio_a  = fa  / Fa  if Fa  > 0 else 999.0
        ratio_bx = fbx / Fbx if Fbx > 0 else 0.0
        ratio_by = fby / Fby if Fby > 0 else 0.0
        UC = ratio_a + ratio_bx + ratio_by
        eq = "H1-1a" if ratio_a >= 0.15 else "H1-1b"
        return {"UC": UC, "eq": eq,
                "fa_Fa": ratio_a, "fbx_Fbx": ratio_bx, "fby_Fby": ratio_by}

    # ── Moment gradient factor Cb (AISC F1-1) ─────────────────────────────────
    @staticmethod
    def Cb_factor(Mmax, MA, MB, MC):
        """
        AISC 360-22 F1-1:
        Cb = 12.5·Mmax / (2.5·Mmax + 3·MA + 4·MB + 3·MC) ≥ 1.0

        Mmax : absolute maximum moment in unbraced segment
        MA   : moment at quarter point
        MB   : moment at midpoint
        MC   : moment at three-quarter point
        All moments are absolute values.
        Returns Cb ≥ 1.0.
        """
        denom = 2.5*abs(Mmax) + 3.0*abs(MA) + 4.0*abs(MB) + 3.0*abs(MC)
        if denom < 1e-12:
            return 1.0
        return max(1.0, 12.5 * abs(Mmax) / denom)


class ConcreteColumn:
    """
    ACI 318-19 reinforced concrete column design.
    P-M interaction diagram via strain compatibility + Whitney stress block.

    Reference:
      ACI 318-19 Sections 4.8, 6.6.4, 21.2, 22.2, 22.4
      Wight & MacGregor "Reinforced Concrete" 7th Ed. Ch.11
    """

    Es_Pa = 200_000e6    # ACI 318-19: Es = 200,000 MPa (§20.2.2.2)
    ecu   = 0.003        # ACI 22.2.2.1: maximum concrete strain

    # ── β₁ (Whitney stress block depth factor) ───────────────────────────────
    @staticmethod
    def beta1(fc_Pa):
        """
        ACI 318-19 §22.2.2.4.3
        β₁ = 0.85 for f'c ≤ 28 MPa
        β₁ = 0.85 - 0.05(f'c-28)/7  for f'c > 28 MPa
        β₁ ≥ 0.65
        """
        fc_mpa = fc_Pa / 1e6
        b1 = 0.85 - 0.05 * max(0.0, (fc_mpa - 28.0)) / 7.0
        return max(0.65, min(0.85, b1))

    # ── phi factor (ACI Table 21.2.2) ─────────────────────────────────────────
    @staticmethod
    def phi_factor(ecu, c_m, dt_m, spiral=False):
        """
        ACI 318-19 Table 21.2.2
        Net tensile strain εt = εcu × (dt - c)/c
        dt = depth to outermost tension steel

        Compression controlled (εt ≤ 0.002): φ = 0.65 tied, 0.75 spiral
        Transition (0.002 < εt < 0.005):     linear interpolation
        Tension controlled (εt ≥ 0.005):     φ = 0.90
        """
        if c_m <= 0:
            return 0.90
        et = ConcreteColumn.ecu * (dt_m - c_m) / c_m
        phi_comp = 0.75 if spiral else 0.65
        if et <= 0.002:
            phi = phi_comp
        elif et >= 0.005:
            phi = 0.90
        else:
            # linear interpolation (ACI Table 21.2.2)
            phi = phi_comp + (0.90 - phi_comp) * (et - 0.002) / (0.005 - 0.002)
        return phi

    # ── P-M diagram (strain compatibility, full curve) ────────────────────────
    @classmethod
    def pm_diagram(cls, fc_Pa, fy_Pa, b_m, h_m, rebar_layers,
                   spiral=False, n_points=80):
        """
        Generate the full φPn–φMn interaction diagram.

        Parameters
        ──────────
        fc_Pa        : f'c (Pa)
        fy_Pa        : rebar yield strength (Pa)
        b_m          : section width (m)   — compression face width
        h_m          : section height (m)  — direction of bending
        rebar_layers : list of (di_m, Asi_m2) tuples
                       di_m  = distance from compression face to bar layer (m)
                       Asi_m2= total steel area in that layer (m²)
        spiral       : True → spiral column (φ=0.75), False → tied (φ=0.65)
        n_points     : number of neutral axis positions to iterate

        Returns
        ───────
        dict with:
          "Pn"  : list of nominal axial capacities (N)    — factored below
          "Mn"  : list of nominal moment capacities (N·m)
          "phiPn": list of design axial capacities (N)   [φPn]
          "phiMn": list of design moment capacities (N·m) [φMn]
          "phi" : list of φ values used
          "Pn_max_N"  : max axial capacity (pure compression)
          "phiPn_max_N": φ × Pn_max
        """
        b1   = cls.beta1(fc_Pa)
        Ag   = b_m * h_m
        Ast  = sum(Asi for _, Asi in rebar_layers)
        Ac   = Ag - Ast

        # Pure compression limit (ACI 22.4.2.1)
        Pn_max = 0.85 * fc_Pa * Ac + fy_Pa * Ast
        if spiral:
            phi_max, alpha = 0.75, 0.85
        else:
            phi_max, alpha = 0.65, 0.80
        phiPn_max = phi_max * alpha * Pn_max

        # Outermost tension steel depth (for φ calculation)
        dt_m = max(di for di, _ in rebar_layers) if rebar_layers else h_m

        Pn_list   = []
        Mn_list   = []
        phiPn_list = []
        phiMn_list = []
        phi_list  = []

        # ── Pure compression point ──────────────────────────────────────────
        Pn_list.append(Pn_max)
        Mn_list.append(0.0)
        phiPn_list.append(phiPn_max)
        phiMn_list.append(0.0)
        phi_list.append(phi_max)

        # ── Sweep neutral axis from near-pure-compression to pure tension ──
        # c ranges from very large (pure compression) down through zero (tension)
        # Use 1/c parameterization for uniform point spacing
        c_max = h_m * 20.0          # very large c → near pure compression
        c_min = h_m * 0.001         # very small c → near pure tension

        # Log-spaced c values for smooth curve
        c_values = np.logspace(np.log10(c_max), np.log10(c_min), n_points)

        for c in c_values:
            a = b1 * c
            a = min(a, h_m)         # Whitney block cannot exceed section depth

            # Concrete compression resultant
            Cc_force = 0.85 * fc_Pa * a * b_m
            Cc_arm   = h_m / 2.0 - a / 2.0   # from section centroid

            # Steel contributions
            Pn_steel = 0.0
            Mn_steel = 0.0
            for di, Asi in rebar_layers:
                # Strain in bar (positive = compression)
                esi = cls.ecu * (c - di) / c
                # Stress (clamped to ±fy)
                fsi = max(-fy_Pa, min(fy_Pa, cls.Es_Pa * esi))
                # Subtract concrete displaced by steel (ACI convention)
                if di < a:
                    # bar is inside compression block → subtract 0.85f'c
                    fsi_net = fsi - 0.85 * fc_Pa
                else:
                    fsi_net = fsi
                arm = h_m / 2.0 - di          # from centroid (+ toward comp. face)
                Pn_steel += Asi * fsi_net
                Mn_steel += Asi * fsi_net * arm

            Pn_nominal = Cc_force + Pn_steel
            Mn_nominal = Cc_force * Cc_arm - Mn_steel
            Mn_nominal = abs(Mn_nominal)       # moment is always positive

            # φ factor based on net tensile strain in outermost tension steel
            phi = cls.phi_factor(cls.ecu, c, dt_m, spiral)

            # ACI 22.4.2.1: cap only applies to COMPRESSION axial load.
            # If Pn_nominal is negative (tension governs at this c), do NOT
            # clip it — that would replace a tensile value with Pn_max which
            # is large and positive, completely corrupting the tension zone.
            if Pn_nominal > 0:
                Pn_nominal = min(Pn_nominal, Pn_max)

            Pn_list.append(Pn_nominal)
            Mn_list.append(Mn_nominal)
            phiPn_list.append(phi * Pn_nominal)
            phiMn_list.append(phi * Mn_nominal)
            phi_list.append(phi)

        # ── Pure tension point (ACI 22.4.3.1) ──────────────────────────────
        Pn_tension = -fy_Pa * Ast    # negative = tension
        Pn_list.append(Pn_tension)
        Mn_list.append(0.0)
        phiPn_list.append(0.90 * Pn_tension)
        phiMn_list.append(0.0)
        phi_list.append(0.90)

        return {
            "Pn_N":     Pn_list,
            "Mn_Nm":    Mn_list,
            "phiPn_N":  phiPn_list,
            "phiMn_Nm": phiMn_list,
            "phi":      phi_list,
            "Pn_max_N": Pn_max,
            "phiPn_max_N": phiPn_max,
            "Ast_m2":   Ast,
            "rho":      Ast / Ag if Ag > 0 else 0.0,
            "beta1":    b1,
        }

    # ── P-M diagram — CIRCULAR section (ACI 318-19, correct geometry) ────────
    @classmethod
    def pm_diagram_circular(cls, fc_Pa, fy_Pa, D_m, rebar_layers,
                            spiral=True, n_points=80):
        """
        P-M interaction diagram for a CIRCULAR column section.

        The compression zone is a circular segment — NOT a rectangle.
        The chord width varies with depth into the circle.

        Reference:
          Wight & MacGregor "Reinforced Concrete" 7th Ed. §11.4
          ACI 318-19 §22.2.2 (Whitney block), §22.4.2 (maximum axial)

        Geometry (per ACI 318-19 with Whitney block)
        ─────────────────────────────────────────────
        R   = D/2  (radius)
        a   = β₁·c  (Whitney block depth from extreme compression fibre)
        θ   = half angle of compression chord = arccos((R-a)/R)

        Area of circular segment:
          A_seg = R²·(θ − sinθ·cosθ)   [exact]
               = R²·arccos((R-a)/R) − (R-a)·√(2Ra − a²)

        Centroid of segment from extreme compression fibre:
          ȳ_seg = R − (4R·sin³θ) / (3·(2θ − sin2θ))
               = R − (4R·sin³θ) / (3·(θ−sinθ)·2)   ... simplified:
          ȳ_seg = (4/3)·R·sin³θ / (2θ − sin2θ)   from section centroid:
          arm_Cc = (D/2) − ȳ_seg

        Concrete compression resultant:
          Cc = 0.85·f'c·A_seg

        Parameters
        ──────────
        D_m          : overall diameter (m)
        rebar_layers : list of (di_m, Asi_m2)  — di from compression face
                       For circular columns bars are at equal angular spacing.
                       The layer arrangement from _get_rebar_layout applies.
        spiral       : True (default for circular, ACI 22.4.2.2)

        Returns same dict structure as pm_diagram().
        """
        R   = D_m / 2.0
        b1  = cls.beta1(fc_Pa)
        Ag  = math.pi * R**2
        Ast = sum(Asi for _, Asi in rebar_layers)
        Ac  = Ag - Ast

        # Pure compression limit (ACI 22.4.2.2 — spiral column)
        if spiral:
            phi_max, alpha = 0.75, 0.85
        else:
            phi_max, alpha = 0.65, 0.80
        Pn_max    = 0.85 * fc_Pa * Ac + fy_Pa * Ast
        phiPn_max = phi_max * alpha * Pn_max

        # Outermost tension steel depth
        dt_m = max(di for di, _ in rebar_layers) if rebar_layers else D_m

        Pn_list    = [Pn_max]
        Mn_list    = [0.0]
        phiPn_list = [phiPn_max]
        phiMn_list = [0.0]
        phi_list   = [phi_max]

        c_max    = D_m * 20.0
        c_min    = D_m * 0.001
        c_values = np.logspace(np.log10(c_max), np.log10(c_min), n_points)

        for c in c_values:
            a = b1 * c
            a = min(a, D_m)   # block cannot exceed section depth

            # ── Circular segment area and centroid ────────────────────────
            # θ = arccos((R-a)/R)  — half-angle of the compression chord
            arg = max(-1.0, min(1.0, (R - a) / R))
            theta = math.acos(arg)          # θ in radians, 0 ≤ θ ≤ π

            # Area of circular segment (exact):
            # A = R²·(θ − sinθ·cosθ) = R²·(θ − 0.5·sin2θ)
            A_seg = R**2 * (theta - math.sin(theta) * math.cos(theta))

            # Centroid of segment from the chord (flat face of segment):
            # ȳ from the extreme compression fibre:
            # For segment: ȳ_from_comp_face = R − R·sinθ·(4sin²(θ/2))/(3(2θ−sin2θ))
            # Simplified exact form:
            sin2th = math.sin(2.0 * theta)
            denom  = 2.0 * theta - sin2th
            if abs(denom) < 1e-12:
                y_centroid = 0.0        # degenerate (zero area)
            else:
                # ȳ = centroid from centre of circle toward compression face
                y_centroid = (4.0 * R * math.sin(theta)**3) / (3.0 * denom)
            # arm from section centroid (positive toward compression face)
            arm_Cc = y_centroid         # because ȳ is measured from circle centre

            Cc_force = 0.85 * fc_Pa * A_seg

            # ── Steel contributions ────────────────────────────────────────
            Pn_steel = 0.0
            Mn_steel = 0.0
            for di, Asi in rebar_layers:
                esi     = cls.ecu * (c - di) / c if c > 0 else 0.0
                fsi     = max(-fy_Pa, min(fy_Pa, cls.Es_Pa * esi))
                fsi_net = fsi - 0.85 * fc_Pa if di < a else fsi
                arm_s   = R - di     # arm from circle centre (+= toward comp.)
                Pn_steel += Asi * fsi_net
                Mn_steel += Asi * fsi_net * arm_s

            Pn_nominal = Cc_force + Pn_steel
            Mn_nominal = abs(Cc_force * arm_Cc - Mn_steel)

            phi = cls.phi_factor(cls.ecu, c, dt_m, spiral)
            # Only cap compressive Pn — never overwrite a tensile value
            if Pn_nominal > 0:
                Pn_nominal = min(Pn_nominal, Pn_max)

            Pn_list.append(Pn_nominal)
            Mn_list.append(Mn_nominal)
            phiPn_list.append(phi * Pn_nominal)
            phiMn_list.append(phi * Mn_nominal)
            phi_list.append(phi)

        # Pure tension
        Pn_tension = -fy_Pa * Ast
        Pn_list.append(Pn_tension);    Mn_list.append(0.0)
        phiPn_list.append(0.90 * Pn_tension); phiMn_list.append(0.0)
        phi_list.append(0.90)

        return {
            "Pn_N":      Pn_list,
            "Mn_Nm":     Mn_list,
            "phiPn_N":   phiPn_list,
            "phiMn_Nm":  phiMn_list,
            "phi":       phi_list,
            "Pn_max_N":  Pn_max,
            "phiPn_max_N": phiPn_max,
            "Ast_m2":    Ast,
            "rho":       Ast / Ag,
            "beta1":     b1,
            "section":   "circular",
        }

    @classmethod
    def check_point(cls, Pu_N, Mu_Nm, diagram: dict):
        """
        Check if a factored load point (Pu, Mu) lies inside the φPn–φMn
        interaction diagram using the RADIAL METHOD.

        Method
        ──────
        The utilisation ratio UC is computed as the ratio of the demand
        vector magnitude to the capacity vector magnitude along the same
        radial line from the origin through (Pu, Mu).

        UC  =  √(Pu² + Mu²)  /  √(Pcap² + Mcap²)
        where (Pcap, Mcap) is the diagram point at the same P/M ratio.

        Handles:
          - Pure axial (Mu ≈ 0)
          - Near-zero Pu (moment-dominant)
          - Tension-side demands (Pu < 0)
          - Non-monotone P-M curves near balanced point

        Returns
        ───────
        inside  : True if UC ≤ 1.0  (load point inside diagram → PASS)
        UC      : utilisation ratio  (1.0 = exactly on the curve)
        phiPn_cap_N  : φPn on diagram at the same P/M angle (N)
        phiMn_cap_Nm : φMn on diagram at the same P/M angle (N·m)
        """
        phiPn_max = diagram["phiPn_max_N"]

        # ── Clamp: Pu cannot exceed pure compression capacity ────────────
        if Pu_N > phiPn_max:
            # Axial demand exceeds capacity even with no moment
            UC = Pu_N / phiPn_max if phiPn_max > 0 else 9.99
            return {"inside": False, "UC": min(UC, 9.99),
                    "phiPn_cap_N": phiPn_max, "phiMn_cap_Nm": 0.0}

        # ── Special case: pure axial (Mu ≈ 0) ────────────────────────────
        if abs(Mu_Nm) < 1.0:     # less than 1 N·m — treat as axial only
            UC     = Pu_N / phiPn_max if phiPn_max > 0 else 9.99
            inside = UC <= 1.0
            return {"inside": inside, "UC": min(max(UC, 0.0), 9.99),
                    "phiPn_cap_N": phiPn_max, "phiMn_cap_Nm": 0.0}

        # ── General case: radial intersection ────────────────────────────
        phiPn_arr = np.array(diagram["phiPn_N"],  dtype=float)
        phiMn_arr = np.array(diagram["phiMn_Nm"], dtype=float)

        # Work only on the compression side (φPn ≥ 0) — columns are
        # primarily compression members; tension region rarely governs.
        # But include a small buffer below zero to catch near-balanced points.
        mask  = phiPn_arr >= -0.05 * phiPn_max
        pP    = phiPn_arr[mask]
        pM    = phiMn_arr[mask]

        if len(pP) < 2:
            # Degenerate diagram — fall back to simple axial check
            UC = Pu_N / phiPn_max if phiPn_max > 0 else 9.99
            return {"inside": UC <= 1.0, "UC": min(UC, 9.99),
                    "phiPn_cap_N": phiPn_max, "phiMn_cap_Nm": 0.0}

        # Demand angle α = Pu / |Mu| in P-M space (rise/run)
        alpha_demand = Pu_N / abs(Mu_Nm)

        # Curve slope at each point: αi = pP[i] / max(pM[i], 1.0)
        pM_safe  = np.where(np.abs(pM) < 1.0, 1.0, pM)
        alpha_c  = pP / pM_safe

        # Find curve segments that straddle the demand slope
        diffs        = alpha_c - alpha_demand
        sign_changes = np.where(np.diff(np.sign(diffs)))[0]

        if len(sign_changes) == 0:
            # No crossing — pick the closest point by angular difference
            idx_close = int(np.argmin(np.abs(diffs)))
            P_cap = float(pP[idx_close])
            M_cap = float(pM[idx_close])
        else:
            # Use the FIRST crossing (closest to pure compression, most
            # representative for column design)
            i  = int(sign_changes[0])
            a1 = float(alpha_c[i])
            a2 = float(alpha_c[i + 1])
            da = a2 - a1
            t  = (alpha_demand - a1) / da if abs(da) > 1e-12 else 0.5
            t  = max(0.0, min(1.0, t))
            P_cap = float(pP[i]) + t * (float(pP[i+1]) - float(pP[i]))
            M_cap = float(pM[i]) + t * (float(pM[i+1]) - float(pM[i]))

        # Ensure M_cap is positive (moment capacity is always ≥ 0)
        M_cap = abs(M_cap)
        M_cap = max(M_cap, 1.0)   # guard against near-zero capacity points

        # Radial utilisation ratio
        demand_mag = math.sqrt(Pu_N**2 + Mu_Nm**2)
        cap_mag    = math.sqrt(P_cap**2 + M_cap**2)
        UC         = demand_mag / cap_mag if cap_mag > 1.0 else 9.99
        inside     = UC <= 1.0

        return {
            "inside":       inside,
            "UC":           min(UC, 9.99),
            "phiPn_cap_N":  P_cap,
            "phiMn_cap_Nm": M_cap,
        }

    # ── Moment magnification (ACI 318-19 §6.6.4) ─────────────────────────────
    @classmethod
    def moment_magnification(cls, Pu_N, M1_Nm, M2_Nm, KL_m, Ec_Pa,
                             Ig_m4, betadns=0.6, spiral=False,
                             transverse_load=False):
        """
        Non-sway moment magnification per ACI 318-19 §6.6.4.

        Parameters
        ──────────
        Pu_N           : factored axial load (N)
        M1_Nm          : smaller end moment (N·m)
                         SIGN CONVENTION (ACI 6.6.4.5.3):
                           Positive  M1/M2 → reverse curvature (double curvature)
                           Negative  M1/M2 → single curvature  (worst case)
                         When end moments are unknown, pass M1_Nm = None
                         to trigger Cm = 1.0 (ACI 6.6.4.5.3 clause for members
                         with transverse loads or unknown end conditions).
        M2_Nm          : larger  end moment (N·m), always positive magnitude
        KL_m           : effective length (m) — use K from end conditions
        Ec_Pa          : concrete modulus (Pa) = 4700√f'c (ACI §19.2.2.1)
        Ig_m4          : gross moment of inertia (m⁴)
        betadns        : βdns = max sustained factored axial load / total
                         factored axial load (ACI 6.6.4.4.4).
                         Typical values:
                           0.6  — gravity-dominated columns (D+L, D governs)
                           0.4  — mixed live/dead
                           0.0  — short-term load only (wind/seismic)
                         Default 0.6 is typical but should be user-supplied.
        transverse_load: True → column carries transverse load between ends
                         → Cm = 1.0 regardless of M1/M2 (ACI 6.6.4.5.3)

        Returns
        ───────
        Mc_Nm    : magnified design moment (N·m)  ← use this for P-M check
        delta_ns : magnification factor (≥ 1.0)
        Pc_N     : critical buckling load (N)
        Cm       : equivalent uniform moment factor
        EI_eff   : effective flexural stiffness used (N·m²)
        """
        # ── ACI 6.6.4.4.4: EI_eff Option 1 (conservative, always valid) ──
        # EI_eff = 0.4·Ec·Ig / (1 + βdns)
        betadns = max(0.0, min(1.0, betadns))   # clamp to [0, 1]
        EI_eff  = (0.4 * Ec_Pa * Ig_m4) / (1.0 + betadns)
        Pc      = (math.pi**2 * EI_eff) / (KL_m**2) if KL_m > 0 else float("inf")

        # ── ACI 6.6.4.5.3: Cm ─────────────────────────────────────────────
        # For members with no transverse loads between supports:
        #   Cm = 0.6 - 0.4·(M1/M2)
        #   M1/M2 is POSITIVE when the column bends in reverse curvature
        #   (inflection point between ends — better behaviour).
        #   M1/M2 is NEGATIVE when bending in single curvature (worst case).
        #   Cm ≥ 0.4 always.
        #
        # For members with transverse loads between supports OR when end
        # moments are unknown: Cm = 1.0 (ACI 6.6.4.5.3, last paragraph).
        #
        # IMPORTANT: The old code had this backwards (subtracted M1/M2 but
        # passed M1 = +0.4·M2 suggesting reverse curvature, which makes Cm
        # lower and thus UNDER-magnifies). When end conditions are unknown
        # the code must default to Cm = 1.0, not 0.4×something.
        if transverse_load or M1_Nm is None:
            Cm = 1.0   # ACI 6.6.4.5.3: transverse load or unknown end moments
        elif abs(M2_Nm) < 1e-6:
            Cm = 1.0   # No moment gradient — treat as uniform moment
        else:
            # Positive ratio = reverse curvature (beneficial)
            # Negative ratio = single curvature (detrimental)
            ratio = M1_Nm / M2_Nm
            Cm    = max(0.4, 0.6 - 0.4 * ratio)

        # ── ACI 6.6.4.5.2: δns = Cm / (1 − Pu / (0.75·Pc)) ≥ 1.0 ────────
        denom = 1.0 - Pu_N / (0.75 * Pc) if Pc > 0 else 0.0
        if denom <= 0:
            delta_ns = 99.0   # column is unstable — Pu ≥ 0.75·Pc
        else:
            delta_ns = max(1.0, Cm / denom)

        Mc_Nm = delta_ns * abs(M2_Nm)

        return {
            "Mc_Nm":    Mc_Nm,
            "delta_ns": delta_ns,
            "Pc_N":     Pc,
            "Cm":       Cm,
            "EI_eff":   EI_eff,
            "betadns":  betadns,
        }

    @staticmethod
    def min_eccentricity_moment(Pu_N, h_m):
        """
        ACI 318-19 §6.6.4.5.4 minimum eccentricity:
        e_min = (15 + 0.03×h) mm  where h is column depth in mm.
        Returns minimum moment = Pu × e_min (N·m).
        """
        h_mm  = h_m * 1000.0
        e_min = (15.0 + 0.03 * h_mm) / 1000.0    # convert back to metres
        return Pu_N * e_min, e_min


    # ── Shear design — ACI 318-19 §22.5 ─────────────────────────────────────
    @staticmethod
    def shear_design(Vu_N, fc_Pa, Ag_m2, Nu_N, bw_m, d_m,
                     Av_m2=0.0, s_m=None, fyt_Pa=414e6,
                     lambda_factor=1.0):
        """
        ACI 318-19 §22.5 — Column shear capacity.
        Vc  = [0.17λ√f'c + Nu/(6Ag)] · bw · d   (ACI 22.5.5.1)
        Vs  = Av·fyt·d / s                        (ACI 22.5.10.5)
        Vn  = Vc + Vs
        φVn = 0.75·Vn   (φ=0.75, ACI Table 21.2.1)
        Vs_max = 0.66√f'c·bw·d  (ACI 22.5.1.2)
        Av_min/s = max(0.062√f'c·bw/fyt, 0.35·bw/fyt)  (ACI 9.6.3.4)
        """
        phi_v = 0.75

        # ── Unit-consistent implementation ────────────────────────────────
        # ACI 318-19 §22.5 constants are calibrated for MPa / mm units.
        # Convert: sqrt(fc_MPa) = sqrt(fc_Pa/1e6),  Nu/6Ag in MPa, bw/d in m
        # Vc [N] = [0.17λ√(fc_MPa) + Nu_N/(6·Ag_m2·1e6)] · bw_m · d_m · 1e6
        fc_MPa = fc_Pa / 1e6
        Nu_Ag_MPa = Nu_N / (6.0 * Ag_m2 * 1e6)   # [MPa]
        Vc = (0.17 * lambda_factor * math.sqrt(fc_MPa) + Nu_Ag_MPa) * bw_m * d_m * 1e6
        Vc = max(0.0, Vc)   # tensile Nu can make term negative — floor at 0

        notes = []
        if Av_m2 > 0 and s_m and s_m > 0:
            # Vs [N] = Av[m2] · fyt[Pa] · d[m] / s[m]  — already SI, no conversion needed
            Vs     = Av_m2 * fyt_Pa * d_m / s_m
            # Vs_max [N] = 0.66·√(fc_MPa)·bw_mm·d_mm = 0.66·√fc_MPa·bw·d·1e6
            Vs_max = 0.66 * math.sqrt(fc_MPa) * bw_m * d_m * 1e6
            if Vs > Vs_max:
                Vs = Vs_max
                notes.append("Vs capped at 0.66√f'c·bw·d — enlarge section (ACI 22.5.1.2)")
        else:
            Vs = 0.0
            notes.append("No shear reinforcement — Vn = Vc only")

        Vn    = Vc + Vs
        phiVn = phi_v * Vn
        UC    = Vu_N / phiVn if phiVn > 0 else 999.0

        # Av_min/s [m2/m]: ACI 9.6.3.4 — convert from mm-based formula
        # [mm2/mm] -> [m2/m]: same ratio, but work in consistent units
        # Av_min/s [mm2/mm] = max(0.062√fc_MPa·bw_mm/fyt_MPa, 0.35·bw_mm/fyt_MPa)
        # [m2/m] = same (mm2/mm = m2/m since both numerator and denominator scale equally)
        fyt_MPa = fyt_Pa / 1e6
        Av_min_s = max(0.062 * math.sqrt(fc_MPa) * bw_m * 1e3 / fyt_MPa,
                       0.35  * bw_m * 1e3 / fyt_MPa) * 1e-3   # [m2/m]
        if Vu_N > 0.5 * phi_v * Vc:
            if Av_m2 > 0 and s_m and s_m > 0:
                if (Av_m2 / s_m) < Av_min_s:
                    notes.append(
                        f"Av/s = {Av_m2/s_m*1e6:.1f} mm2/m < Av_min/s = {Av_min_s*1e6:.1f} mm2/m (ACI 9.6.3.4)")
            else:
                notes.append("Shear reinforcement required: Vu > 0.5*phi*Vc (ACI 9.6.3.3)")
        else:
            notes.append("Vu <= 0.5*phi*Vc — shear reinf not required (ACI 9.6.3.3)")
        shear_status = "FAIL" if UC > 1.0 else ("MARGINAL" if UC > 0.90 else "OK")
        return {"Vc_N": Vc, "Vs_N": Vs, "Vn_N": Vn, "phiVn_N": phiVn,
                "phi_v": phi_v, "UC_shear": min(UC, 9.99),
                "shear_status": shear_status,
                "Av_min_s_m2m": Av_min_s, "notes": notes}

    # ── Transverse reinforcement — ACI 318-19 §25.7 ──────────────────────────
    @staticmethod
    def transverse_reinforcement(db_long_mm, b_mm, h_mm,
                                 fc_Pa, fyt_Pa, Ag_m2,
                                 spiral=False, Ach_m2=None):
        """
        ACI 318-19 §25.7.2 (ties) / §25.7.3 (spiral).
        Tied:
          Bar size: db<=32 -> Phi10; db>32 -> Phi13  (ACI 25.7.2.2)
          s <= min(16*db_long, 48*db_tie, b_min)     (ACI 25.7.2.1)
        Spiral:
          rho_s >= 0.45*(Ag/Ach-1)*(f'c/fyt)        (ACI 25.7.3.3)
          25 <= s <= min(75, Dcore/6)                 (ACI 25.7.3.1)
        """
        import math as _math
        notes = []
        if not spiral:
            db_tie_mm = 10.0 if db_long_mm <= 32.0 else 13.0
            notes.append(f"Phi{db_tie_mm:.0f} ties — ACI 25.7.2.2")
            s1 = 16.0 * db_long_mm
            s2 = 48.0 * db_tie_mm
            s3 = min(b_mm, h_mm)
            s_max = min(s1, s2, s3)
            gov   = ("16*db_long" if s_max==s1 else ("48*db_tie" if s_max==s2 else "b_min"))
            notes.append(f"Max tie spacing = {s_max:.0f} mm [governs: {gov}] (ACI 25.7.2.1)")
            return {"spiral": False, "db_tie_mm": db_tie_mm,
                    "s_max_mm": s_max, "s1_16db": s1, "s2_48dbtie": s2,
                    "s3_bmin": s3, "gov_spacing": gov,
                    "rho_s_min": None, "s_max_spiral": None,
                    "s_min_spiral": None, "notes": notes}
        else:
            if Ach_m2 is None:
                Ach_m2 = 0.785 * Ag_m2
                notes.append("Ach estimated as 0.785*Ag")
            rho_s_min = 0.45 * (Ag_m2 / Ach_m2 - 1.0) * (fc_Pa / fyt_Pa)
            rho_s_min = max(0.0, rho_s_min)
            notes.append(f"Min spiral rho_s = {rho_s_min*100:.3f}% (ACI 25.7.3.3)")
            D_core_mm = 2.0 * _math.sqrt(Ach_m2 / _math.pi) * 1000.0
            s_max_sp  = min(75.0, D_core_mm / 6.0)
            s_min_sp  = max(25.0, 4.0/3.0*20.0)
            notes.append(f"Pitch: {s_min_sp:.0f} <= s <= {s_max_sp:.0f} mm (ACI 25.7.3.1)")
            return {"spiral": True, "db_tie_mm": 10.0,
                    "s_max_mm": s_max_sp, "s_min_mm": s_min_sp,
                    "rho_s_min": rho_s_min, "D_core_mm": D_core_mm,
                    "Ach_m2": Ach_m2, "s1_16db": None,
                    "s2_48dbtie": None, "s3_bmin": None,
                    "gov_spacing": None, "notes": notes}

    # ── Sway moment magnification (ACI 318-19 §6.6.4.6) ─────────────────────
    @classmethod
    def sway_magnification(cls, Pu_N, Mns_Nm, Ms_Nm,
                           KL_m, Ec_Pa, Ig_m4,
                           sum_Pu_N=None, sum_Pc_N=None,
                           betads=0.0):
        """
        ACI 318-19 §6.6.4.6 — Sway moment magnification δs.

        For columns in sway frames (any frame resisting lateral loads:
        wind, seismic). Applied only to the SWAY component of moment.

        Parameters
        ──────────
        Pu_N     : factored axial load on THIS column (N)
        Mns_Nm   : non-sway moment (gravity loads only) (N·m)
        Ms_Nm    : sway moment (wind or seismic) (N·m)
        KL_m     : effective length of THIS column (m)
        Ec_Pa    : concrete elastic modulus (Pa)
        Ig_m4    : gross moment of inertia (m⁴)
        sum_Pu_N : ΣPu for all columns in the storey (N)
                   If None → conservative single-column approximation
        sum_Pc_N : ΣPc for all columns in the storey (N)
                   If None → computed from this column only
        betads   : ratio of max sustained shear to total factored shear
                   ≈ 0 for wind (no sustained lateral load, ACI 6.6.4.6.1)
                   ≈ 0 for seismic  (same reasoning)

        Method: ACI 6.6.4.6.2(a)
        ─────────────────────────
        EI_eff_s = 0.4EcIg / (1 + βds)       (ACI 6.6.4.4.4)
        Pc       = π²EI_eff_s / (KL)²
        δs       = 1 / (1 − ΣPu / (0.75·ΣPc))  ≥ 1.0
        Mc_s     = δs × Ms

        Combined magnified design moment:
        ───────────────────────────────────
        Mc = δns × Mns  +  δs × Ms           (ACI 6.6.4.6.1)

        Returns
        ───────
        delta_s  : sway magnification factor
        Mc_s_Nm  : magnified sway moment (N·m)
        Pc_N     : critical buckling load for this column (N)
        note     : instability warning if δs > 2.5 (ACI 6.6.4.6.2 limit)
        """
        # EI_eff for sway (βds ≈ 0 for wind/seismic — no sustained lateral)
        EI_eff_s = (0.4 * Ec_Pa * Ig_m4) / (1.0 + betads)
        Pc_this  = (math.pi**2 * EI_eff_s) / (KL_m**2) if KL_m > 0 else float("inf")

        # If storey sums not provided, use this column alone (conservative)
        sPu = sum_Pu_N if sum_Pu_N is not None else Pu_N
        sPc = sum_Pc_N if sum_Pc_N is not None else Pc_this

        denom = 1.0 - sPu / (0.75 * sPc) if sPc > 0 else 0.0

        if denom <= 0:
            # Column / storey is unstable under lateral load
            delta_s = 99.0
            note    = "⛔ UNSTABLE — ΣPu ≥ 0.75ΣPc  (sway frame collapse)"
        else:
            delta_s = max(1.0, 1.0 / denom)
            if delta_s > 2.5:
                # ACI 6.6.4.6.2: if δs > 2.5, must use second-order analysis
                note = ("⚠ δs > 2.5 — ACI 6.6.4.6.2 requires second-order "
                        "analysis or stiffness increase. Results are approximate.")
            else:
                note = ""

        Mc_s_Nm = delta_s * abs(Ms_Nm)

        return {
            "delta_s":  delta_s,
            "Mc_s_Nm":  Mc_s_Nm,
            "Pc_N":     Pc_this,
            "EI_eff_s": EI_eff_s,
            "note":     note,
        }

    # ── Biaxial bending — Bresler Load Contour Method ─────────────────────────
    @classmethod
    def biaxial_bresler(cls, Pu_N, Mux_Nm, Muy_Nm,
                        diag_x: dict, diag_y: dict,
                        alpha: float = 1.24):
        """
        Biaxial bending check using Bresler Load Contour Method.
        Reference: Bresler (1960) ACI Journal, ACI 318-19 Commentary R22.4.2,
                   Furlong (1961) approximation α=1.24 for rectangular sections.

        Method
        ──────
        For a given Pu, find:
          phiMnx = uniaxial moment capacity about x-axis (strong, from diag_x)
          phiMny = uniaxial moment capacity about y-axis (weak,   from diag_y)

        Biaxial Load Contour interaction equation:
          UC_biaxial = (|Mux| / phiMnx)^α  +  (|Muy| / phiMny)^α  ≤ 1.0

        α = 1.24  — conservative constant valid for rectangular columns
                    with equal reinforcement on all faces (Furlong 1961).
                    CSiCol and most codes use 1.15–1.30 range.

        Reciprocal Load Equation (Bresler 1960) — axial capacity check:
          1/phiPn_biax = 1/phiPnx + 1/phiPny − 1/phiPn0
          where:
            phiPnx = φPn at (Mux, 0)   from x-diagram
            phiPny = φPn at (Muy, 0)   from y-diagram
            phiPn0 = φPn at pure compression (both diagrams share same value)

        Parameters
        ──────────
        Pu_N    : factored axial load (N)
        Mux_Nm  : factored moment about x-axis (strong axis) (N·m)
        Muy_Nm  : factored moment about y-axis (weak axis)   (N·m)
        diag_x  : P-M diagram dict from pm_diagram() — strong axis
        diag_y  : P-M diagram dict from pm_diagram() — weak axis
        alpha   : load contour exponent (default 1.24, Furlong 1961)

        Returns
        ───────
        UC_contour   : load contour unity check (≤ 1.0 → PASS)
        UC_reciprocal: reciprocal load unity check (≤ 1.0 → PASS)
        UC           : governing (maximum) of the two checks
        phiMnx_N     : uniaxial moment capacity x at Pu
        phiMny_N     : uniaxial moment capacity y at Pu
        inside       : True if UC ≤ 1.0
        """
        phiPn0 = diag_x["phiPn_max_N"]   # same for both axes

        # ── φMnx at Pu (from x-diagram) ──────────────────────────────────
        phiMnx = cls._capacity_M_at_P(Pu_N, diag_x)
        # ── φMny at Pu (from y-diagram) ──────────────────────────────────
        phiMny = cls._capacity_M_at_P(Pu_N, diag_y)

        # ── Load Contour (Furlong) ────────────────────────────────────────
        term_x = (abs(Mux_Nm) / phiMnx) ** alpha if phiMnx > 1.0 else 9.99
        term_y = (abs(Muy_Nm) / phiMny) ** alpha if phiMny > 1.0 else 9.99
        UC_contour = term_x + term_y

        # ── Reciprocal Load (Bresler) ─────────────────────────────────────
        # phiPnx = φPn on x-diagram at Mux moment demand (Muy=0)
        chk_x = cls.check_point(Pu_N, Mux_Nm, diag_x)
        chk_y = cls.check_point(Pu_N, Muy_Nm, diag_y)
        phiPnx = chk_x.get("phiPn_cap_N", phiPn0)
        phiPny = chk_y.get("phiPn_cap_N", phiPn0)

        if phiPnx > 1.0 and phiPny > 1.0 and phiPn0 > 1.0:
            inv_biax = 1.0/phiPnx + 1.0/phiPny - 1.0/phiPn0
            phiPn_biax = 1.0 / inv_biax if inv_biax > 0 else 0.0
            UC_reciprocal = Pu_N / phiPn_biax if phiPn_biax > 0 else 9.99
        else:
            UC_reciprocal = 9.99

        UC     = max(UC_contour, UC_reciprocal)
        inside = UC <= 1.0

        return {
            "UC":             min(UC, 9.99),
            "UC_contour":     min(UC_contour, 9.99),
            "UC_reciprocal":  min(UC_reciprocal, 9.99),
            "phiMnx_Nm":      phiMnx,
            "phiMny_Nm":      phiMny,
            "alpha":          alpha,
            "inside":         inside,
        }

    @classmethod
    def _capacity_M_at_P(cls, Pu_N, diagram: dict) -> float:
        """
        Extract φMn capacity at a given φPn level from an interaction diagram.

        Uses robust interpolation:
        1. Sort diagram points by descending φPn (pure compression at top)
        2. Extract unique P values and corresponding max M values
           (the P-M curve can fold back near the balanced point — take the
           largest M at each P level, which is the outer envelope)
        3. Use monotone linear interpolation between straddling points.

        Returns φMn in N·m.  Returns 1.0 (near-zero) if Pu > φPn_max.
        """
        phiPn_arr = np.array(diagram["phiPn_N"],  dtype=float)
        phiMn_arr = np.array(diagram["phiMn_Nm"], dtype=float)

        # Compression side only (include a small buffer below 0)
        phiPn_max = diagram["phiPn_max_N"]
        mask  = phiPn_arr >= -0.05 * phiPn_max
        pP    = phiPn_arr[mask]
        pM    = phiMn_arr[mask]

        if Pu_N > phiPn_max:
            return 1.0   # Demand above pure compression — no bending capacity

        if len(pP) < 2:
            return 1.0

        # Sort by pP descending so we can walk from high P to low P
        idx = np.argsort(pP)[::-1]
        pP  = pP[idx]
        pM  = pM[idx]

        # Build a monotone envelope: at each P level keep the max M seen so far.
        # This handles the non-monotone region near the balanced point where
        # two diagram points at similar P values have different M values.
        pM_env = np.maximum.accumulate(pM)

        # Now pP is descending (decreasing from pure compression toward tension),
        # pM_env is the outer M envelope. np.interp needs increasing xp → reverse.
        pP_asc  = pP[::-1]
        pM_asc  = pM_env[::-1]

        # Ensure strictly increasing for interp (deduplicate close P values)
        _, unique_idx = np.unique(pP_asc, return_index=True)
        pP_u = pP_asc[unique_idx]
        pM_u = pM_asc[unique_idx]

        if len(pP_u) < 2:
            return max(float(np.max(pM)), 1.0)

        try:
            phiMn = float(np.interp(Pu_N, pP_u, pM_u))
        except Exception:
            phiMn = 1.0

        return max(phiMn, 1.0)   # prevent division by zero in Bresler


class WoodColumn:
    """
    NDS 2018 wood column design.
    Reference: National Design Specification for Wood Construction, 2018 Ed.
    Section 3.7 — Solid Columns
    Section 3.9 — Combined Loading
    """

    @staticmethod
    def cp_stability(Fc_star_Pa, Emin_Pa, KL_m, d_min_m, c=0.8):
        """
        NDS 2018 §3.7.1 Column Stability Factor Cp.

        Fc*   : adjusted Fc (all factors applied except Cp) [Pa]
        Emin  : adjusted modulus for stability [Pa]
                NDS Table 4A: Emin = 0.69×10⁶ psi for D.Fir Sel.Struct.
        KL    : effective length (m)
        d_min : least dimension (m)
        c     : 0.8 sawn lumber, 0.9 glulam (NDS 3.7.1.5)

        Returns Cp and Fc' = Fc* × Cp [Pa]
        """
        le_d = KL_m / d_min_m if d_min_m > 0 else float("inf")
        # NDS 3.7.1.3: le/d limit = 50
        if le_d > 50:
            return {"Cp": 0.0, "Fc_prime_Pa": 0.0,
                    "FcE_Pa": 0.0, "le_d": le_d,
                    "warning": "le/d > 50 — exceeds NDS limit, column fails"}

        # FcE = 0.822 × E'min / (le/d)²   (NDS 3.7.1.3)
        FcE = 0.822 * Emin_Pa / (le_d**2) if le_d > 0 else float("inf")
        ratio = FcE / Fc_star_Pa if Fc_star_Pa > 0 else 0.0

        term = (1.0 + ratio) / (2.0 * c)
        Cp   = term - math.sqrt(max(0.0, term**2 - ratio / c))
        Cp   = max(0.0, min(1.0, Cp))

        return {
            "Cp": Cp, "Fc_prime_Pa": Fc_star_Pa * Cp,
            "FcE_Pa": FcE, "le_d": le_d, "warning": None,
        }

    @staticmethod
    def beam_column_interaction(fc_Pa, Fc_prime_Pa, fbx_Pa, Fbx_Pa,
                                FcEx_Pa, fby_Pa=0.0, Fby_Pa=1.0):
        """
        NDS 2018 §3.9.2 combined axial + bending interaction.

        (fc/Fc')² + fbx / [Fbx'(1 - fc/FcEx)] + fby/[Fby'(1 - fc/FcEy)] ≤ 1.0

        FcEx = 0.822E'min / (le/d_x)²  — buckling in plane of bending
        """
        term1 = (fc_Pa / Fc_prime_Pa)**2 if Fc_prime_Pa > 0 else 999.0
        denom_x = max(0.001, Fbx_Pa * (1.0 - fc_Pa / FcEx_Pa)) if FcEx_Pa > 0 else 0.001
        term2 = fbx_Pa / denom_x
        denom_y = Fby_Pa  # simplified — omit fc/FcEy for this case
        term3 = fby_Pa / denom_y if denom_y > 0 else 0.0

        UC = term1 + term2 + term3
        return {"UC": UC, "term1": term1, "term2": term2, "term3": term3}


class ASCE7Wind:
    """
    ASCE 7-22 wind load on a structural column (simplified open-structure method).
    Chapter 26-27: Directional Procedure, Main Wind Force Resisting System.

    Simplified for a single exposed column/post:
      qz  = 0.613 × Kz × Kzt × Ke × V²  [Pa]  (SI version of ASCE 7-22 §26.10.2)
      F   = qz × G × Cf × A_exposed
    where:
      G   = 0.85 (rigid structures, ASCE 7-22 §26.11.4)
      Cf  = 2.0  (rounded/square section, conservative per ASCE Fig 29.4-2)
      Kzt = 1.0  (flat terrain, no topographic effects)
      Ke  = 1.0  (conservative, ground elevation factor)
    """

    G  = 0.85    # gust factor, rigid structure (ASCE 7-22 §26.11.4)
    Cf = 2.0     # force coefficient, conservative for exposed column

    @staticmethod
    def Kz(z_m, exposure="C"):
        """
        Velocity pressure exposure coefficient Kz at height z (m).
        ASCE 7-22 Table 26.10-1 / §26.10.1 formula:
        Kz = 2.41 × (z/zg)^(2/α)   for z ≥ 4.6 m (15 ft)
        Kz at z < 4.6 m = Kz at 4.6 m
        """
        p = EXPOSURE_PARAMS[exposure]
        alpha = p["alpha"]
        zg    = p["zg_m"]
        z_use = max(4.572, z_m)    # ASCE min reference height = 15 ft = 4.572 m
        Kz    = 2.41 * (z_use / zg) ** (2.0 / alpha)
        return min(Kz, 2.41)       # practical upper bound

    @staticmethod
    def velocity_pressure(V_mps, z_m, exposure="C", Kzt=1.0, Ke=1.0):
        """
        Velocity pressure qz (Pa).
        SI form: qz = 0.613 × Kz × Kzt × Ke × V²  [Pa]
        (ASCE 7-22 §26.10.2 — SI units version where V is in m/s)
        """
        Kz = ASCE7Wind.Kz(z_m, exposure)
        qz = 0.613 * Kz * Kzt * Ke * V_mps**2
        return qz, Kz

    @staticmethod
    def wind_force_on_column(V_mps, z_m, width_m, height_m,
                              exposure="C", Kzt=1.0, Ke=1.0):
        """
        Total lateral wind force on an exposed column (N)
        and resulting base moment (N·m).

        Assumes wind acts uniformly over the exposed height.
        A_exposed = width × height
        F = qz × G × Cf × A_exposed
        M_base = F × height/2  (resultant at mid-height)
        """
        qz, Kz = ASCE7Wind.velocity_pressure(V_mps, z_m, exposure, Kzt, Ke)
        A_exp  = width_m * height_m
        F_N    = qz * ASCE7Wind.G * ASCE7Wind.Cf * A_exp
        M_Nm   = F_N * height_m / 2.0   # moment at base
        return {
            "qz_Pa": qz, "Kz": Kz,
            "F_N": F_N, "M_base_Nm": M_Nm,
            "A_exposed_m2": A_exp,
        }


class LoadCombiner:
    """
    ASCE 7-22 load combinations.
    Tables 2.3.1 (LRFD/strength) and 2.4.1 (ASD/allowable).
    """

    # LRFD combinations (Table 2.3.1)
    LRFD = [
        {"label": "1.4D",                    "D":1.4, "L":0,   "Lr":0,  "S":0,  "W":0,  "E":0},
        {"label": "1.2D+1.6L+0.5Lr",         "D":1.2, "L":1.6, "Lr":0.5,"S":0,  "W":0,  "E":0},
        {"label": "1.2D+1.6L+0.5S",          "D":1.2, "L":1.6, "Lr":0,  "S":0.5,"W":0,  "E":0},
        {"label": "1.2D+1.6Lr+L",            "D":1.2, "L":1.0, "Lr":1.6,"S":0,  "W":0,  "E":0},
        {"label": "1.2D+1.6S+L",             "D":1.2, "L":1.0, "Lr":0,  "S":1.6,"W":0,  "E":0},
        {"label": "1.2D+1.0W+L+0.5Lr",       "D":1.2, "L":1.0, "Lr":0.5,"S":0,  "W":1.0,"E":0},
        {"label": "1.2D+1.0W+L+0.5S",        "D":1.2, "L":1.0, "Lr":0,  "S":0.5,"W":1.0,"E":0},
        {"label": "0.9D+1.0W",               "D":0.9, "L":0,   "Lr":0,  "S":0,  "W":1.0,"E":0},
        {"label": "1.2D+1.0E+L+0.2S",        "D":1.2, "L":1.0, "Lr":0,  "S":0.2,"W":0,  "E":1.0},
        {"label": "0.9D+1.0E",               "D":0.9, "L":0,   "Lr":0,  "S":0,  "W":0,  "E":1.0},
    ]

    # ASD combinations (Table 2.4.1)
    ASD = [
        {"label": "D",                "D":1.0,"L":0,   "Lr":0,  "S":0,  "W":0,   "E":0},
        {"label": "D+L",              "D":1.0,"L":1.0, "Lr":0,  "S":0,  "W":0,   "E":0},
        {"label": "D+Lr",             "D":1.0,"L":0,   "Lr":1.0,"S":0,  "W":0,   "E":0},
        {"label": "D+S",              "D":1.0,"L":0,   "Lr":0,  "S":1.0,"W":0,   "E":0},
        {"label": "D+0.75L+0.75Lr",   "D":1.0,"L":0.75,"Lr":0.75,"S":0, "W":0,   "E":0},
        {"label": "D+0.75L+0.75S",    "D":1.0,"L":0.75,"Lr":0,  "S":0.75,"W":0,  "E":0},
        {"label": "D+0.6W",           "D":1.0,"L":0,   "Lr":0,  "S":0,  "W":0.6, "E":0},
        {"label": "D+0.75L+0.75(0.6W)+0.75S","D":1.0,"L":0.75,"Lr":0,"S":0.75,"W":0.45,"E":0},
        {"label": "0.6D+0.6W",        "D":0.6,"L":0,   "Lr":0,  "S":0,  "W":0.6, "E":0},
        {"label": "D+0.7E",           "D":1.0,"L":0,   "Lr":0,  "S":0,  "W":0,   "E":0.7},
        {"label": "0.6D+0.7E",        "D":0.6,"L":0,   "Lr":0,  "S":0,  "W":0,   "E":0.7},
    ]

    @staticmethod
    def factored_loads(D_N, L_N, Lr_N, S_N, W_N, E_N,
                       D_M, L_M, Lr_M, S_M, W_M, E_M,
                       D_My=0.0, L_My=0.0, Lr_My=0.0,
                       S_My=0.0, W_My=0.0, E_My=0.0,
                       method="LRFD"):
        """
        Apply all ASCE 7-22 combinations and return every (Pu, Mux, Muy) set.

        Strong-axis (x) moments: D_M, L_M, Lr_M, S_M, W_M, E_M
        Weak-axis  (y) moments: D_My, L_My, Lr_My, S_My, W_My, E_My
        Both axes factored by the same load factor per combination.

        Returns
        ───────
        results : list of {combo, Pu_N, Mu_Nm, Muy_Nm, Mns_Nm, Ms_Nm,
                           Mns_y_Nm, Ms_y_Nm}
        gov_provisional : combination with max (|Pu| + |Mux| + |Muy|)
        """
        combos = LoadCombiner.LRFD if method == "LRFD" else LoadCombiner.ASD
        results = []

        for c in combos:
            Pu  = (c["D"]*D_N  + c["L"]*L_N  + c["Lr"]*Lr_N +
                   c["S"]*S_N  + c["W"]*W_N  + c["E"]*E_N)
            # Strong-axis moments
            Mu  = (c["D"]*D_M  + c["L"]*L_M  + c["Lr"]*Lr_M +
                   c["S"]*S_M  + c["W"]*W_M  + c["E"]*E_M)
            Mns = (c["D"]*D_M  + c["L"]*L_M  + c["Lr"]*Lr_M + c["S"]*S_M)
            Ms  = (c["W"]*W_M  + c["E"]*E_M)
            # Weak-axis moments
            Muy  = (c["D"]*D_My + c["L"]*L_My + c["Lr"]*Lr_My +
                    c["S"]*S_My + c["W"]*W_My + c["E"]*E_My)
            Mns_y = (c["D"]*D_My + c["L"]*L_My + c["Lr"]*Lr_My + c["S"]*S_My)
            Ms_y  = (c["W"]*W_My + c["E"]*E_My)

            results.append({
                "combo":   c["label"],
                "Pu_N":    Pu,
                "Mu_Nm":   Mu,
                "Muy_Nm":  Muy,
                "Mns_Nm":  Mns,
                "Ms_Nm":   Ms,
                "Mns_y_Nm": Mns_y,
                "Ms_y_Nm":  Ms_y,
            })

        gov_provisional = max(
            results,
            key=lambda x: abs(x["Pu_N"]) + abs(x["Mu_Nm"]) + abs(x["Muy_Nm"])
        )
        return results, gov_provisional


# ══════════════════════════════════════════════════════════════════════════════
#  SECTION 3 — REPORT / PLOT ENGINE
# ══════════════════════════════════════════════════════════════════════════════

class Reporter:
    """Handles all file-based output: plots, text reports, CSV."""

    @staticmethod
    def plot_pm_diagram(fc_Pa, fy_Pa, b_m, h_m, rebar_layers,
                        Pu_N, Mu_Nm, spiral=False,
                        title="P-M Interaction Diagram",
                        save_path=None):
        """
        Plot the full φPn–φMn interaction diagram with the applied
        load point marked.

        Uses ACI 318-19 strain compatibility (ConcreteColumn.pm_diagram).
        """
        diag = ConcreteColumn.pm_diagram(fc_Pa, fy_Pa, b_m, h_m,
                                          rebar_layers, spiral)
        phiPn = np.array(diag["phiPn_N"]) / 1000.0    # → kN
        phiMn = np.array(diag["phiMn_Nm"]) / 1e6      # → kN·m ... actually N·m/1e6 = MN·m
        # Better: display in kN·m
        phiMn_kNm = np.array(diag["phiMn_Nm"]) / 1000.0
        Pu_kN  = Pu_N  / 1000.0
        Mu_kNm = Mu_Nm / 1000.0

        fig, ax = plt.subplots(figsize=(9, 11))

        # Interaction curve
        ax.plot(phiMn_kNm, phiPn, "b-", linewidth=2.5,
                label="φPn–φMn Interaction Curve (ACI 318-19)")

        # Fill inside of diagram
        ax.fill_betweenx(phiPn, 0, phiMn_kNm, alpha=0.08, color="blue")

        # Load point
        ax.plot(Mu_kNm, Pu_kN, "ro", markersize=11,
                label=f"Applied Load  (Pu={Pu_kN:.1f} kN, Mu={Mu_kNm:.1f} kN·m)",
                zorder=5)
        ax.axvline(Mu_kNm, color="red", linestyle=":", alpha=0.5)
        ax.axhline(Pu_kN,  color="red", linestyle=":", alpha=0.5)

        # Max axial limit line
        phiPn_max = diag["phiPn_max_N"] / 1000.0
        ax.axhline(phiPn_max, color="darkorange", linestyle="--",
                   linewidth=1.5, label=f"φPn_max = {phiPn_max:.1f} kN (ACI 22.4.2.1)")

        # Pure tension line
        ax.axhline(0, color="gray", linewidth=0.8, linestyle="--")

        # Check result text
        check = ConcreteColumn.check_point(Pu_N, Mu_Nm, diag)
        status_txt = "✔ INSIDE (PASS)" if check["inside"] else "✘ OUTSIDE (FAIL)"
        ax.text(0.97, 0.97, f"UC = {check['UC']:.3f}\n{status_txt}",
                transform=ax.transAxes, ha="right", va="top",
                fontsize=12, fontweight="bold",
                color="green" if check["inside"] else "red",
                bbox=dict(boxstyle="round,pad=0.4", facecolor="lightyellow",
                          edgecolor="gray"))

        # Labels
        ax.set_xlabel("φMn  (kN·m)", fontsize=12)
        ax.set_ylabel("φPn  (kN)",   fontsize=12)
        ax.set_title(title, fontsize=13, fontweight="bold")
        ax.legend(fontsize=9, loc="lower left")
        ax.grid(True, alpha=0.3)

        # Annotation box — section info
        rho_pct = diag["rho"] * 100.0
        info = (f"f'c = {fc_Pa/1e6:.0f} MPa\n"
                f"fy  = {fy_Pa/1e6:.0f} MPa\n"
                f"b × h = {b_m*1000:.0f} × {h_m*1000:.0f} mm\n"
                f"ρ = {rho_pct:.2f}%\n"
                f"β₁ = {diag['beta1']:.3f}\n"
                f"{'Spiral' if spiral else 'Tied'}")
        ax.text(0.03, 0.97, info, transform=ax.transAxes,
                ha="left", va="top", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.4", facecolor="lightcyan",
                          edgecolor="gray"))

        plt.tight_layout()
        if save_path:
            plt.savefig(save_path, dpi=150, bbox_inches="tight")
            plt.close()
        return diag, check

    @staticmethod
    def plot_dashboard(df, stress_unit_label="MPa", save_path=None):
        """4-panel results dashboard."""
        if df.empty:
            return

        df = df.copy()
        df["sim_num"] = range(1, len(df) + 1)

        color_map = {
            "SAFE": "forestgreen", "OVER-DESIGNED": "steelblue",
            "OVER-STRESSED": "darkorange", "DANGEROUS": "crimson",
        }
        colors = df["status"].map(color_map).fillna("gray")

        fig = plt.figure(figsize=(16, 12))
        fig.suptitle("Column Analysis — Results Dashboard", fontsize=14,
                     fontweight="bold")
        gs = GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)

        # Panel 1 — Utilisation ratio
        ax1 = fig.add_subplot(gs[0, 0])
        ax1.bar(df["sim_num"], df["utilisation"], color=colors, edgecolor="k",
                linewidth=0.3)
        ax1.axhline(1.0,  color="crimson",     linestyle="--", lw=1.5, label="Limit 1.0")
        ax1.axhline(0.90, color="darkorange",  linestyle=":",  lw=1.2, label="Warning 0.90")
        ax1.axhline(0.40, color="steelblue",   linestyle=":",  lw=1.2, label="Over-designed 0.40")
        patches = [mpatches.Patch(color=c, label=s) for s, c in color_map.items()]
        ax1.legend(handles=patches, fontsize=7, loc="upper right")
        ax1.set_title("Utilisation Ratio  (U = fa / Fa)")
        ax1.set_xlabel("Run #"); ax1.set_ylabel("U")
        ax1.set_ylim(bottom=0)

        # Panel 2 — Slenderness KL/r
        ax2 = fig.add_subplot(gs[0, 1])
        sl_colors = ["crimson" if v > 200 else "darkorange" if v > 120
                     else "forestgreen" for v in df["KL_r"]]
        ax2.bar(df["sim_num"], df["KL_r"], color=sl_colors,
                edgecolor="k", linewidth=0.3)
        ax2.axhline(200, color="crimson",    linestyle="--", lw=1.5, label="Max 200")
        ax2.axhline(120, color="darkorange", linestyle="--", lw=1.2, label="Interm.~120")
        ax2.axhline(50,  color="steelblue",  linestyle=":",  lw=1.2, label="Short <50")
        ax2.legend(fontsize=7, loc="upper right")
        ax2.set_title("Slenderness Ratio  KL/r")
        ax2.set_xlabel("Run #"); ax2.set_ylabel("KL/r")

        # Panel 3 — Applied vs Allowable
        ax3 = fig.add_subplot(gs[1, 0])
        x = df["sim_num"]
        ax3.bar(x - 0.2, df["axial_stress_Pa"] * 1e-6, 0.4, color=colors,
                edgecolor="k", linewidth=0.3, label="Applied fa")
        ax3.bar(x + 0.2, df["allowable_Pa"] * 1e-6, 0.4,
                color="lightgray", edgecolor="k", linewidth=0.3, label="Allowable Fa")
        ax3.set_title(f"Applied vs Allowable Stress (MPa)")
        ax3.set_xlabel("Run #"); ax3.set_ylabel("Stress (MPa)")
        ax3.legend(fontsize=8)

        # Panel 4 — Status pie
        ax4 = fig.add_subplot(gs[1, 1])
        sc   = df["status"].value_counts()
        wcol = [color_map.get(s, "gray") for s in sc.index]
        ax4.pie(sc.values, labels=sc.index, colors=wcol,
                autopct="%1.0f%%", startangle=90, textprops={"fontsize": 9})
        ax4.set_title("Status Distribution")

        if save_path:
            plt.savefig(save_path, dpi=150, bbox_inches="tight")
            plt.close()


# ══════════════════════════════════════════════════════════════════════════════
#  SECTION 4 — MAIN APPLICATION CLASS
# ══════════════════════════════════════════════════════════════════════════════

class ColumnTool:
    """
    Command-line application.
    All user IO is here. Calculation is delegated to the engine classes.
    """

    DB_SCHEMA = """
        CREATE TABLE IF NOT EXISTS results (
            id                INTEGER PRIMARY KEY AUTOINCREMENT,
            run_tag           TEXT,
            material          TEXT,
            category          TEXT,
            section_type      TEXT,
            section_name      TEXT,
            K_factor          REAL,
            end_condition     TEXT,
            E_Pa              REAL,
            Fy_Pa             REAL,
            fc_Pa             REAL,
            Pu_N              REAL,
            Mu_Nm             REAL,
            My_Nm             REAL,
            width_m           REAL,
            height_m          REAL,
            length_m          REAL,
            KL_m              REAL,
            A_m2              REAL,
            I_min_m4          REAL,
            r_min_m           REAL,
            KL_r              REAL,
            Cc                REAL,
            axial_stress_Pa   REAL,
            allowable_Pa      REAL,
            utilisation       REAL,
            interaction_UC    REAL,
            interaction_eq    TEXT,
            column_type       TEXT,
            status            TEXT,
            too_slender       INTEGER,
            load_combo        TEXT,
            notes             TEXT,
            timestamp         TEXT
        )
    """

    STATUS_ICON = {
        "SAFE":          "✅",
        "OVER-DESIGNED": "🔵",
        "OVER-STRESSED": "⚠️ ",
        "DANGEROUS":     "🚨",
    }

    def __init__(self, db_name="column_v3.db"):
        self.BASE_DIR    = os.path.dirname(os.path.abspath(__file__))
        self.reports_dir = os.path.join(self.BASE_DIR, "reports")
        os.makedirs(self.reports_dir, exist_ok=True)

        db_path   = os.path.join(self.BASE_DIR, db_name)
        self.conn = sqlite3.connect(db_path)
        self.cur  = self.conn.cursor()
        self.cur.execute(self.DB_SCHEMA)
        self.conn.commit()

        # Session units (defaults)
        self.fu = FORCE_UNITS["2"]     # kN
        self.du = DIM_UNITS["1"]       # mm
        self.su = STRESS_UNITS["1"]    # MPa
        self.mu = MOMENT_UNITS["1"]    # kN·m

    def close(self):
        self.conn.close()

    # ══════════════════════════════════════════════════════════════════════
    #  IO HELPERS
    # ══════════════════════════════════════════════════════════════════════

    def _sep(self, ch="─", w=70): print(ch * w)
    def _hdr(self, t):
        self._sep("═"); print(f"  {t}"); self._sep("═")

    def _pos(self, prompt, allow_zero=False):
        """Get a positive (or non-negative) float."""
        while True:
            try:
                v = float(input(f"  {prompt}").strip())
                if allow_zero and v >= 0: return v
                if not allow_zero and v > 0: return v
                print(f"    Must be {'≥0' if allow_zero else '>0'}.")
            except ValueError:
                print("    Invalid number.")

    def _choice(self, options: dict, prompt="  Choose: "):
        while True:
            ch = input(prompt).strip()
            if ch in options: return ch
            print(f"    Invalid. Valid choices: {list(options.keys())}")

    def _list_input(self, prompt):
        """Parse space/comma-separated list of positive numbers."""
        while True:
            raw = input(f"  {prompt}").strip()
            if not raw:
                print("    Enter at least one value."); continue
            try:
                vals = [float(t) for t in
                        raw.replace(",", " ").replace(";", " ").split()
                        if t]
                if vals: return vals
            except ValueError:
                pass
            print("    Example: 500 750 1000  or  500,750,1000")

    def _fmt_f(self, N): return f"{N/self.fu['to_N']:.3f} {self.fu['label']}"
    def _fmt_d(self, m): return f"{m/self.du['to_m']:.2f} {self.du['label']}"
    def _fmt_s(self, Pa):return f"{Pa*self.su['from_Pa']:.4f} {self.su['label']}"
    def _fmt_m(self, Nm):return f"{Nm/self.mu['to_Nm']:.4f} {self.mu['label']}"

    def _ts(self): return datetime.now().strftime("%Y%m%d_%H%M%S")

    # ══════════════════════════════════════════════════════════════════════
    #  MENU ITEMS — SETUP
    # ══════════════════════════════════════════════════════════════════════

    def menu_units(self):
        self._hdr("Unit Selection")
        for label, options, attr in [
            ("Force",    FORCE_UNITS,  "fu"),
            ("Dimension",DIM_UNITS,   "du"),
            ("Stress",   STRESS_UNITS,"su"),
            ("Moment",   MOMENT_UNITS,"mu"),
        ]:
            print(f"\n  {label}:")
            for k, v in options.items():
                print(f"    {k}. {v['label']}")
            ch = self._choice(options)
            setattr(self, attr, options[ch])
        print(f"\n  ✔ Set — Force:{self.fu['label']} Dim:{self.du['label']} "
              f"Stress:{self.su['label']} Moment:{self.mu['label']}")

    def _select_material(self):
        self._hdr("Material Selection")
        for k, v in MATERIAL_PRESETS.items():
            fc  = f"f'c={v['fc_mpa']} MPa" if v["fc_mpa"] else ""
            fa  = f"Fa={v['allowable_mpa']} MPa" if v["allowable_mpa"] else "φPn method"
            print(f"  {k:>2}. {v['name']:<55} [{fa}  {fc}]")

        ch  = self._choice(MATERIAL_PRESETS)
        p   = MATERIAL_PRESETS[ch]
        mat = dict(p)

        if p["category"] == "custom":
            mat["allowable_mpa"] = self._pos("Allowable stress (MPa): ")
            mat["E_mpa"]         = self._pos("Modulus of Elasticity E (MPa): ")
            Fy = self._pos("Yield strength Fy (MPa, or 0 if unknown): ", allow_zero=True)
            mat["Fy_mpa"]        = Fy if Fy > 0 else mat["allowable_mpa"] / 0.6
            mat["fc_mpa"]        = None

        # Convert all to Pa
        mat["allowable_Pa"] = (mat["allowable_mpa"] or 0.0) * 1e6
        mat["E_Pa"]         = (mat["E_mpa"] or 0.0) * 1e6
        mat["Fy_Pa"]        = (mat.get("Fy_mpa") or 0.0) * 1e6
        mat["fc_Pa"]        = (mat["fc_mpa"] or 0.0) * 1e6

        # ACI: Ec = 4700√f'c (MPa) — override E if concrete
        if mat["category"] == "concrete" and mat["fc_mpa"]:
            Ec = 4700.0 * math.sqrt(mat["fc_mpa"])
            mat["E_Pa"]  = Ec * 1e6
            mat["E_mpa"] = Ec
            print(f"    Ec (ACI 318-19 §19.2.2) = {Ec:.0f} MPa")

        return mat

    def _select_end_condition(self):
        self._sep()
        print("  End Conditions  —  Source: AISC Table C-A-7.1\n")
        for k, v in END_CONDITIONS.items():
            kstr = f"K={v['K']}" if v["K"] else "custom K"
            print(f"    {k}. {v['desc']:<52} [{kstr}]")
        ch = self._choice(END_CONDITIONS, "\n  Choose: ")
        ec = END_CONDITIONS[ch]
        if ec["K"] is None:
            K = self._pos("  Enter K value (0.5–2.0 typical): ")
            return K, "Custom"
        return ec["K"], ec["desc"]

    def _select_section(self, category):
        """
        Returns (SectionProps, section_type_str, section_name_str, b_m, h_m).
        b_m, h_m = 0 for library sections.
        """
        self._sep()
        print("  Section Type:\n")

        if category == "steel":
            opts = {"1":"Rectangular solid (plate/bar)",
                    "2":"W-shape (wide flange)  — AISC library",
                    "3":"HSS Square             — AISC library",
                    "4":"HSS Round/Pipe         — AISC library",
                    "5":"User-defined (enter A and I_min directly)"}
        elif category == "concrete":
            opts = {"1":"Rectangular tied column",
                    "2":"Circular spiral column",
                    "3":"User-defined (enter A and I_min directly)"}
        else:
            opts = {"1":"Rectangular solid",
                    "2":"User-defined (enter A and I_min directly)"}

        for k, v in opts.items(): print(f"    {k}. {v}")
        ch = self._choice(opts)

        du = self.du

        if ch == "1":
            if category == "concrete":
                b = self._pos(f"Width  b ({du['label']}): ") * du["to_m"]
                h = self._pos(f"Height h ({du['label']}): ") * du["to_m"]
                self._check_aspect(b, h)
                sp = SectionProps.rectangular(b, h)
                return sp, "Rectangular (Tied)", f"{b*1000:.0f}×{h*1000:.0f}mm", b, h
            else:
                b = self._pos(f"Width  b ({du['label']}): ") * du["to_m"]
                h = self._pos(f"Height h ({du['label']}): ") * du["to_m"]
                self._check_aspect(b, h)
                sp = SectionProps.rectangular(b, h)
                return sp, "Rectangular Solid", f"{b*1000:.0f}×{h*1000:.0f}mm", b, h

        elif ch == "2" and category == "concrete":
            d = self._pos(f"Diameter ({du['label']}): ") * du["to_m"]
            sp = SectionProps.circular(d)
            return sp, "Circular (Spiral)", f"Ø{d*1000:.0f}mm", d, d

        elif ch == "2" and category == "steel":
            return self._library_section("W")
        elif ch == "3" and category == "steel":
            return self._library_section("HSS_SQ")
        elif ch == "4" and category == "steel":
            return self._library_section("HSS_RD")

        else:
            # User-defined
            A     = self._pos("Gross area A (mm²): ") * 1e-6
            I_min = self._pos("Min moment of inertia I_min (mm⁴): ") * 1e-12
            sp    = SectionProps.from_user(A, I_min)
            return sp, "User-defined", "Custom", 0.0, 0.0

    def _library_section(self, family):
        secs  = STEEL_SECTIONS[family]
        names = list(secs.keys())
        print(f"\n  {'#':>3}  {'Section':<20} {'A(mm²)':>8} {'rx(mm)':>8} {'ry(mm)':>8}")
        self._sep("-", 60)
        for i, nm in enumerate(names, 1):
            s = secs[nm]
            print(f"  {i:>3}. {nm:<20} {s['A']:>8,} {s['rx']:>8.1f} {s['ry']:>8.1f}")
        while True:
            try:
                idx = int(input("\n  Choose #: ").strip()) - 1
                if 0 <= idx < len(names):
                    nm = names[idx]
                    sp = SectionProps.from_library(secs[nm])
                    return sp, family, nm, 0.0, 0.0
            except ValueError:
                pass
            print("  Invalid.")

    def _check_aspect(self, b, h):
        if b > 0 and h > 0:
            r = max(b, h) / min(b, h)
            if r > 20:
                print(f"\n  ⚠  Aspect ratio {r:.1f} > 20 — extreme section. Verify.")

    def _get_rebar_layout(self, b_m, h_m, circular=False):
        """
        Interactive rebar input for P-M diagram.
        Returns list of (di_m, Asi_m2) where di = dist from compression face.

        For simplicity: user enters number of bars, bar area, cover.
        Bars are arranged in layers: top, middle (optional), bottom.
        """
        self._sep()
        print("  Reinforcement Layout  —  ACI 318-19\n")
        print("  Rebar Grade:")
        for k, v in REBAR_GRADES.items():
            print(f"    {k}. {v['label']}")
        ch    = self._choice(REBAR_GRADES)
        fy_Pa = REBAR_GRADES[ch]["fy_mpa"] * 1e6

        print("\n  ACI 318-19 limits: 1% ≤ ρ ≤ 8%")
        print("  Enter bar information for each face (compression face = top)\n")

        cover = self._pos("Clear cover to stirrup (mm): ") / 1000.0  # → m
        bar_d = self._pos("Bar diameter (mm, e.g. 16, 19, 25, 32): ") / 1000.0

        if circular:
            n_bars = int(self._pos("Number of bars (evenly spaced around circle, min 6): "))
            Asi    = math.pi * (bar_d/2)**2     # one bar area (m²)
            Ast    = n_bars * Asi
            # ── Correct angular bar positioning ─────────────────────────────
            # ACI 318-19 circular column: bars at equal angular spacing.
            # Each bar i is at angle θi = 2π·i/n from the compression face axis.
            # di = distance from extreme compression fibre to bar i centroid:
            #   di = R - r_bar·cos(θi)
            # where r_bar = radius to bar centreline = R - cover - db_tie - db_long/2
            # This gives exact di for each bar position; bars near compression
            # face get di < R; bars near tension face get di > R.
            R        = h_m / 2.0
            r_bar    = R - cover - 0.010 - bar_d/2.0  # radius to bar CL
            r_bar    = max(r_bar, 0.05 * R)            # sanity min
            layers   = []
            for i in range(n_bars):
                theta_i = 2.0 * math.pi * i / n_bars   # angle from comp. face
                di_i    = R - r_bar * math.cos(theta_i) # dist from comp. face
                di_i    = max(bar_d/2.0, min(h_m - bar_d/2.0, di_i))  # clamp
                layers.append((di_i, Asi))
            print(f"\n  Bars placed at exact angular positions (r_bar={r_bar*1000:.1f}mm)")
            print(f"  di range: {min(d for d,_ in layers)*1000:.1f}mm "
                  f"to {max(d for d,_ in layers)*1000:.1f}mm from comp. face")
        else:
            print("\n  Layers: Top face = compression face (max stress side)")
            n_top  = int(self._pos("Bars on TOP face (compression face): "))
            n_mid  = int(self._pos("Bars on MIDDLE layers (0 if none): ",
                                    allow_zero=True))
            n_bot  = int(self._pos("Bars on BOTTOM face (tension face): "))

            Asi     = math.pi * (bar_d/2)**2
            d_cover = cover + 0.010 + bar_d/2.0   # cover + stirrup + half-bar
            d_bot   = h_m - d_cover

            layers = []
            if n_top > 0: layers.append((d_cover,   n_top * Asi))
            if n_mid > 0: layers.append((h_m/2.0,   n_mid * Asi))
            if n_bot > 0: layers.append((d_bot,      n_bot * Asi))

        # Check rho
        Ag  = math.pi * (h_m/2)**2 if circular else b_m * h_m
        Ast = sum(A for _, A in layers)
        rho = Ast / Ag * 100.0
        print(f"\n  → Ast = {Ast*1e6:.1f} mm²   ρ = {rho:.2f}%", end="")
        if rho < 1.0:
            print("  ⚠ Below ACI min (1%) — increase bars")
        elif rho > 8.0:
            print("  ⚠ Exceeds ACI max (8%) — reduce bars")
        else:
            print("  ✔ Within ACI 318-19 limits")

        return layers, fy_Pa, rho

    def _get_loads_simple(self):
        """Single factored load input (Pu, Mux, Muy)."""
        print("\n  Factored Loads (LRFD) or Service Loads (ASD):")
        Pu = self._pos(f"Axial load Pu ({self.fu['label']}): ") * self.fu["to_N"]
        Mx = self._pos(f"Moment Mux ({self.mu['label']}, enter 0 if none): ",
                        allow_zero=True) * self.mu["to_Nm"]
        My = self._pos(f"Moment Muy ({self.mu['label']}, enter 0 if none): ",
                        allow_zero=True) * self.mu["to_Nm"]
        return Pu, Mx, My

    def _get_loads_asce7(self):
        """
        ASCE 7-22 load combination workflow.
        User enters unfactored D, L, Lr, S, W, E loads separately.

        v4.0 fix (Bug 2):
        Returns ALL combinations so the analysis engine can run each
        through the P-M check and govern by the worst UC — not by max Pu.
        Also returns the Mns / Ms split for each combination so the
        concrete sway magnification engine can use them correctly.

        Returns
        ───────
        all_combos : list of all combo dicts
        gov_combo  : provisionally governing combo (by max Pu+Mu magnitude)
                     — for display only; concrete governs by UC after P-M
        method     : "LRFD" or "ASD"
        """
        self._hdr("ASCE 7-22 Load Combinations  —  v6.0")
        print("  Enter unfactored (service) loads.\n"
              "  Enter 0 for loads that do not apply.\n")

        fu = self.fu; mu = self.mu
        print("  ── Axial Loads (positive = compression)")
        D_N  = self._pos(f"Dead load  D  ({fu['label']}): ", allow_zero=True) * fu["to_N"]
        L_N  = self._pos(f"Live load  L  ({fu['label']}): ", allow_zero=True) * fu["to_N"]
        Lr_N = self._pos(f"Roof live  Lr ({fu['label']}): ", allow_zero=True) * fu["to_N"]
        S_N  = self._pos(f"Snow load  S  ({fu['label']}): ", allow_zero=True) * fu["to_N"]
        W_N  = self._pos(f"Wind axial W  ({fu['label']}): ", allow_zero=True) * fu["to_N"]
        E_N  = self._pos(f"Seismic    E  ({fu['label']}): ", allow_zero=True) * fu["to_N"]

        print("\n  ── Strong-axis Moments Mux (about x-axis, direction of major bending)")
        D_M  = self._pos(f"Dead moment  D  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        L_M  = self._pos(f"Live moment  L  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        Lr_M = self._pos(f"Roof live Lr    ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        S_M  = self._pos(f"Snow moment  S  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        W_M  = self._pos(f"Wind moment  W  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        E_M  = self._pos(f"Seismic mom. E  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]

        print("\n  ── Weak-axis Moments Muy (about y-axis — enter 0 if uniaxial)")
        D_My  = self._pos(f"Dead Muy     D  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        L_My  = self._pos(f"Live Muy     L  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        Lr_My = self._pos(f"Roof live Lr    ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        S_My  = self._pos(f"Snow Muy     S  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        W_My  = self._pos(f"Wind Muy     W  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]
        E_My  = self._pos(f"Seismic Muy  E  ({mu['label']}): ", allow_zero=True) * mu["to_Nm"]

        print("\n  Design method:")
        print("    1. LRFD (strength design — ACI 318, AISC LRFD)")
        print("    2. ASD  (allowable stress — AISC ASD, NDS)")
        method = "LRFD" if self._choice({"1", "2"}) == "1" else "ASD"

        all_combos, gov_prov = LoadCombiner.factored_loads(
            D_N, L_N, Lr_N, S_N, W_N, E_N,
            D_M, L_M, Lr_M, S_M, W_M, E_M,
            D_My, L_My, Lr_My, S_My, W_My, E_My,
            method=method)

        # ── Display all combinations ──────────────────────────────────────
        _has_y = any(abs(c["Muy_Nm"]) > 0.01 for c in all_combos)
        print(f"\n  All {method} combinations:")
        if _has_y:
            print(f"  {'Combination':<32} {'Pu':>8} {'Mux':>8} {'Muy':>8} "
                  f"{'Mns':>8} {'Ms':>7}")
            self._sep("-", 80)
            for c in all_combos:
                gflag = " ←" if c["combo"] == gov_prov["combo"] else ""
                print(f"  {c['combo']:<32} "
                      f"{c['Pu_N']/fu['to_N']:>8.1f} "
                      f"{c['Mu_Nm']/mu['to_Nm']:>8.1f} "
                      f"{c['Muy_Nm']/mu['to_Nm']:>8.1f} "
                      f"{c['Mns_Nm']/mu['to_Nm']:>8.1f} "
                      f"{c['Ms_Nm']/mu['to_Nm']:>7.1f}"
                      f"{gflag}")
        else:
            print(f"  {'Combination':<32} {'Pu':>8} {'Mux':>8} "
                  f"{'Mns':>8} {'Ms':>7}")
            self._sep("-", 75)
            for c in all_combos:
                gflag = " ←" if c["combo"] == gov_prov["combo"] else ""
                print(f"  {c['combo']:<32} "
                      f"{c['Pu_N']/fu['to_N']:>8.1f} "
                      f"{c['Mu_Nm']/mu['to_Nm']:>8.1f} "
                      f"{c['Mns_Nm']/mu['to_Nm']:>8.1f} "
                      f"{c['Ms_Nm']/mu['to_Nm']:>7.1f}"
                      f"{gflag}")
        self._sep("-", 80 if _has_y else 75)
        print(f"  Units: {fu['label']} / {mu['label']}  |  "
              f"Mns=gravity, Ms=sway(W/E)  |  "
              f"Provisional governing (max magnitude): {gov_prov['combo']}\n")

        return all_combos, gov_prov, method

    def _get_wind_load(self):
        """
        ASCE 7-22 wind load on an isolated column.
        Returns lateral force and moment at column base.
        """
        self._hdr("ASCE 7-22 Wind Load on Column")
        print("  Directional Procedure  —  ASCE 7-22 §26-27\n")
        print("  Exposure Category:")
        for k, v in EXPOSURE_PARAMS.items():
            print(f"    {k}. {v['desc']}")
        exp  = self._choice(EXPOSURE_PARAMS)

        V_mph = self._pos("Basic wind speed V (mph, from ASCE 7-22 Fig 26.5-1): ")
        V_mps = V_mph * 0.44704            # mph → m/s

        print("\n  Risk Category:")
        for k, v in RISK_CATEGORY.items():
            print(f"    {k}. {v['desc']}")
        rc    = self._choice(RISK_CATEGORY)
        Iw    = RISK_CATEGORY[rc]["Iw"]
        V_mps = V_mps * math.sqrt(Iw)     # Adjust for risk category

        z_m   = self._pos(f"Column height / mean roof height ({self.du['label']}): ") * self.du["to_m"]
        w_m   = self._pos(f"Column width (exposed face) ({self.du['label']}): ")      * self.du["to_m"]

        res = ASCE7Wind.wind_force_on_column(V_mps, z_m, w_m, z_m, exp)

        print(f"\n  ── Wind Load Results ──────────────────────────────")
        print(f"  Kz               = {res['Kz']:.4f}")
        print(f"  qz               = {res['qz_Pa']:.2f} Pa")
        print(f"  Exposed area     = {res['A_exposed_m2']:.4f} m²")
        print(f"  Lateral force  F = {res['F_N']/1000:.3f} kN")
        print(f"  Base moment    M = {res['M_base_Nm']/1000:.3f} kN·m")
        print(f"\n  (G={ASCE7Wind.G}, Cf={ASCE7Wind.Cf} — conservative per ASCE 7-22 Fig 29.4-2)")

        return res["F_N"], res["M_base_Nm"]

    # ══════════════════════════════════════════════════════════════════════
    #  ANALYSIS METHODS
    # ══════════════════════════════════════════════════════════════════════

    def _classify(self, UC):
        if UC > 1.0:  return "DANGEROUS"
        if UC > 0.90: return "OVER-STRESSED"
        if UC < 0.40: return "OVER-DESIGNED"
        return "SAFE"

    def _analyse_steel(self, mat, sp, K, ec_desc, KL_m,
                        Pu_N, Mx_Nm, My_Nm, b_m, h_m, L_m,
                        run_tag, sec_type, sec_name, combo_label="",
                        design_code="LRFD", Lb_m=0.0, Cb=1.0,
                        sec_data=None,
                        m1_m2_x=None, m1_m2_y=None):
        """
        Steel column analysis — AISC 360-22 LRFD (default) or ASD 9th Ed.

        Parameters
        ──────────
        design_code : "LRFD" (default, AISC 360-22) or "ASD" (legacy)
        Lb_m        : unbraced length for LTB (m). 0 = fully braced.
        Cb          : moment gradient factor (1.0 = conservative)
        sec_data    : dict from STEEL_SECTIONS library (for LTB).
                      None → LTB not computed (rectangular/custom sections).
        """
        E_Pa  = mat["E_Pa"]
        Fy_Pa = mat["Fy_Pa"] if mat["Fy_Pa"] > 0 else mat["allowable_Pa"] / 0.6

        # ── Determine section family for LTB routing ───────────────────────
        fam = "W" if "W" in sec_type or sec_type == "W" else (
              "HSS_SQ" if "SQ" in sec_type or "Square" in sec_type else (
              "HSS_RD" if "RD" in sec_type or "Round" in sec_type or "Pipe" in sec_type
              else "rect"))

        if design_code == "LRFD":
            # ── LRFD axial (Chapter E) ────────────────────────────────────
            ax   = SteelColumn.lrfd_axial(E_Pa, Fy_Pa, KL_m, sp.r_min, sp.A)
            phiPn = ax["phiPn_N"]

            # ── LRFD bending (Chapter F) — with LTB if W-shape library ───
            if sec_data is not None and fam == "W":
                bnd = SteelColumn.lrfd_bending(
                    E_Pa, Fy_Pa, sec_data, Lb_m, Cb, section_family="W")
            elif sec_data is not None and fam in ("HSS_SQ", "HSS_RD"):
                bnd = SteelColumn.lrfd_bending(
                    E_Pa, Fy_Pa, sec_data, Lb_m, Cb, section_family=fam)
            else:
                # Rectangular or custom — no LTB, use Mp conservatively
                Zx_m3 = sp.Ix / sp.cx if sp.cx > 0 else 0.0   # Sx ≈ Ix/cx
                # For solid rect: Zx = b·h²/4, Sx = b·h²/6 → Zx = 1.5·Sx
                Zx_m3 = 1.5 * Zx_m3
                Mp    = Fy_Pa * Zx_m3
                phiMnx = 0.90 * Mp
                bnd = {"phiMn_Nm": phiMnx, "Mn_Nm": Mp, "Mp_Nm": Mp,
                       "Lp_m": 0.0, "Lr_m": 0.0,
                       "ltb_zone": "No LTB (non-library section)",
                       "compact_flange": True, "compact_web": True,
                       "lambda_f": 0.0, "lambda_w": 0.0,
                       "compact_note": "Compact assumed", "Cb": Cb}

            phiMnx = bnd["phiMn_Nm"]
            # Weak-axis: no LTB for any doubly-symmetric section
            # phiMny = 0.90*Fy*Zy — use Sy*1.5 as conservative estimate
            Sy_m3  = sp.Iy / sp.cy if sp.cy > 0 else 0.0
            Zy_m3  = 1.5 * Sy_m3
            phiMny = 0.90 * Fy_Pa * Zy_m3

            # ── B1 second-order amplification (AISC 360-22 §C2.1) ─────────
            # Pe1 uses K1=1.0 per AISC Commentary C2.1.
            # Cm: AISC C2-4 — requires M1/M2 end moment ratio.
            # When end moments are unknown (most single-column cases):
            #   Cm = 1.0  (AISC 360-22 C2-4, transverse load / unknown case)
            # The caller passes m1_m2_x / m1_m2_y if known; else None → Cm=1.0.
            Pe1_x = SteelColumn.pe1(E_Pa, sp.Ix, L_m)
            Pe1_y = SteelColumn.pe1(E_Pa, sp.Iy, L_m)

            # Resolve M1 for each axis from the ratio if supplied
            _m1x = (m1_m2_x * abs(Mx_Nm)) if (m1_m2_x is not None
                    and abs(Mx_Nm) > 1e-3) else None
            _m1y = (m1_m2_y * abs(My_Nm)) if (m1_m2_y is not None
                    and abs(My_Nm) > 1e-3) else None

            b1x    = SteelColumn.b1_amplification(Pu_N, Pe1_x, _m1x, Mx_Nm)
            b1y    = SteelColumn.b1_amplification(Pu_N, Pe1_y, _m1y, My_Nm)
            B1x    = b1x["B1"]
            B1y    = b1y["B1"]
            Mrx_Nm = B1x * abs(Mx_Nm)   # amplified strong-axis moment
            Mry_Nm = B1y * abs(My_Nm)   # amplified weak-axis  moment

            # ── LRFD combined (Chapter H) ──────────────────────────────────
            if Mrx_Nm > 0 or Mry_Nm > 0:
                cm = SteelColumn.lrfd_combined(
                    Pu_N, phiPn, Mrx_Nm, phiMnx, Mry_Nm, phiMny)
                UC     = cm["UC"]
                eq_lbl = (cm["eq"] + "  (AISC 360-22 LRFD + B1 amplification)")
            else:
                UC     = Pu_N / phiPn if phiPn > 0 else 999.0
                eq_lbl = "Axial only  (AISC 360-22 LRFD Chapter E)"

            # Store for DB (equivalent allowable stress concept)
            Fa_equiv = ax["Fcr_Pa"] * 0.90   # = phiPn/Ag
            fa_Pa    = Pu_N / sp.A if sp.A > 0 else 0.0
            extra    = {
                "code":       "LRFD",
                "phiPn_N":    phiPn,
                "Fcr_Pa":     ax["Fcr_Pa"],
                "Fe_Pa":      ax["Fe_Pa"],
                "KL_r":       ax["KL_r"],
                "boundary":   ax["boundary"],
                "zone":       ax["zone"],
                "phiMnx_Nm":  phiMnx,
                "phiMny_Nm":  phiMny,
                "Mrx_Nm":     Mrx_Nm,
                "Mry_Nm":     Mry_Nm,
                "B1x":        B1x,
                "B1y":        B1y,
                "Cm_x":       b1x["Cm"],
                "Pe1x_N":     Pe1_x,
                "ltb_zone":   bnd["ltb_zone"],
                "Lp_m":       bnd["Lp_m"],
                "Lr_m":       bnd["Lr_m"],
                "Lb_m":       Lb_m,
                "Cb":         Cb,
                "lambda_f":   bnd["lambda_f"],
                "lambda_w":   bnd["lambda_w"],
                "compact_note": bnd["compact_note"],
                "fa_equiv":   fa_Pa,
                "Fa_equiv":   Fa_equiv,
            }
            col_zone  = ax["zone"]
            too_slen  = ax["too_slender"]
            Cc_val    = ax["boundary"]

        else:
            # ── ASD legacy path ────────────────────────────────────────────
            col    = SteelColumn.allowable_axial(E_Pa, Fy_Pa, KL_m, sp.r_min)
            Fa_Pa  = col["Fa_Pa"]
            fa_Pa  = Pu_N / sp.A if sp.A > 0 else 0.0
            Fb_Pa  = SteelColumn.allowable_bending(Fy_Pa)
            fbx_Pa = Mx_Nm * sp.cx / sp.Ix if sp.Ix > 0 and sp.cx > 0 else 0.0
            fby_Pa = My_Nm * sp.cy / sp.Iy if sp.Iy > 0 and sp.cy > 0 else 0.0

            if Mx_Nm > 0 or My_Nm > 0:
                ia     = SteelColumn.interaction(fa_Pa, Fa_Pa, fbx_Pa, Fb_Pa,
                                                 fby_Pa, Fb_Pa)
                UC     = ia["UC"]
                eq_lbl = ia["eq"] + "  (AISC ASD 9th Ed.)"
            else:
                UC     = fa_Pa / Fa_Pa if Fa_Pa > 0 else 999.0
                eq_lbl = "Axial only  (AISC ASD 9th Ed.)"

            Fa_equiv = Fa_Pa
            extra    = {
                "code":    "ASD",
                "fa":      fa_Pa, "Fa":   Fa_Pa,
                "fbx":     fbx_Pa,"fby":  fby_Pa,
                "Fb":      Fb_Pa,
                "KL_r":    col["KL_r"], "Cc": col["Cc"],
                "zone":    col["zone"],
                "ltb_zone":"ASD path — LTB not computed (conservative Fb=0.66Fy)",
                "Lb_m":    Lb_m,
            }
            col_zone  = col["zone"]
            too_slen  = col["too_slender"]
            Cc_val    = col["Cc"]
            Fa_equiv  = Fa_Pa
            fa_Pa     = fa_Pa

        status = self._classify(UC)

        return {
            "run_tag": run_tag, "material": mat["name"],
            "category": "steel", "section_type": sec_type,
            "section_name": sec_name, "K": K, "end_condition": ec_desc,
            "E_Pa": E_Pa, "Fy_Pa": Fy_Pa, "fc_Pa": 0.0,
            "Pu_N": Pu_N, "Mx_Nm": Mx_Nm, "My_Nm": My_Nm,
            "b_m": b_m, "h_m": h_m, "L_m": L_m, "KL_m": KL_m,
            "A_m2": sp.A, "I_min_m4": sp.I_min, "r_min_m": sp.r_min,
            "KL_r": extra.get("KL_r", 0.0), "Cc": Cc_val,
            "axial_stress_Pa": fa_Pa if design_code == "ASD" else Pu_N / sp.A,
            "allowable_Pa": Fa_equiv,
            "utilisation": min(UC, 9.99),
            "interaction_UC": min(UC, 9.99), "interaction_eq": eq_lbl,
            "column_type": col_zone,
            "status": status, "too_slender": too_slen,
            "load_combo": combo_label, "notes": "",
            "extra": extra,
        }

    def _analyse_concrete_full(self, mat, sp, K, ec_desc, KL_m,
                                Pu_N, Mx_Nm, My_Nm, b_m, h_m, L_m,
                                rebar_layers, fy_steel_Pa, spiral,
                                run_tag, sec_type, sec_name,
                                combo_label="",
                                Mns_Nm=None, Ms_Nm=None,
                                betadns=0.6,
                                m1_m2_ratio=None):
        """
        Full ACI 318-19 RC column analysis — v4.0.

        Steps
        ─────
        1.  Slenderness check (KL/r vs 22)
        2a. Non-sway magnification δns  (gravity moments, ACI §6.6.4.5)
        2b. Sway magnification δs       (lateral moments, ACI §6.6.4.6)
        3.  Combined magnified moment Mc = δns×Mns + δs×Ms
        4.  Minimum eccentricity check  (ACI §6.6.4.5.4)
        5.  Build x-axis P-M diagram    (strong axis)
        6.  Build y-axis P-M diagram    (weak axis, swaps b↔h)
        7.  Uniaxial point check on x-axis diagram
        8.  If My > 0: biaxial Bresler Load Contour + Reciprocal Load check
        9.  Governing UC = max(uniaxial_UC, biaxial_UC)
        """
        fc_Pa = mat["fc_Pa"]
        Ec_Pa = mat["E_Pa"]
        Ig_x  = sp.Ix        # strong-axis gross inertia
        Ig_y  = sp.Iy        # weak-axis  gross inertia
        KL_r  = KL_m / sp.r_min if sp.r_min > 0 else 999.0

        # ── ACI 6.2.5 Slenderness limits ──────────────────────────────────
        # Sway (unbraced) frames:   slender if KL/r > 22           (ACI 6.2.5b)
        # Non-sway (braced) frames: slender if KL/r > 34-12(M1/M2) (ACI 6.2.5a)
        #   where M1/M2 positive = reverse curvature; range capped [22, 40]
        # Frame classification: lateral load present → sway frame.
        _ms_present = (Ms_Nm is not None and abs(Ms_Nm) > 1.0)
        if _ms_present:
            slender_limit = 22.0      # sway frame
            frame_type    = "Sway"
        else:
            # Braced frame — conservative: assume single curvature → limit=22
            slender_limit = 22.0
            frame_type    = "Non-sway (braced)"
        slender = KL_r > slender_limit

        # ── Split moments into sway / non-sway components ─────────────────
        # If caller did not separate, assume all gravity (conservative:
        # no sway amplification applied unless caller passes Ms_Nm > 0)
        if Mns_Nm is None:
            Mns_Nm = Mx_Nm   # treat total moment as non-sway
        if Ms_Nm is None:
            Ms_Nm = 0.0

        notes = []

        # ── Step 2a: Non-sway magnification (δns) ─────────────────────────
        # Cm=1.0 when end moments are not explicitly known (ACI 6.6.4.5.3).
        # betadns should be supplied by the caller from the load combination
        # (ratio of sustained factored axial to total factored axial load).
        if slender and abs(Mns_Nm) > 1.0:
            # Derive M1 from m1_m2_ratio if provided; otherwise None → Cm=1.0
            if m1_m2_ratio is not None and abs(Mns_Nm) > 1.0:
                M1_for_Cm = m1_m2_ratio * abs(Mns_Nm)
            else:
                M1_for_Cm = None   # → Cm = 1.0 per ACI 6.6.4.5.3

            mag_ns = ConcreteColumn.moment_magnification(
                Pu_N,
                M1_for_Cm,
                Mns_Nm,
                KL_m, Ec_Pa, Ig_x,
                betadns=betadns)
            delta_ns   = mag_ns["delta_ns"]
            Pc_ns_N    = mag_ns["Pc_N"]
            Mc_ns_Nm   = mag_ns["Mc_Nm"]
            notes.append(
                f"δns={delta_ns:.3f} (Cm={mag_ns['Cm']:.2f} βdns={betadns:.2f} "
                f"Pc={Pc_ns_N/1000:.1f}kN)  Mc_ns={Mc_ns_Nm/1000:.2f}kN·m"
            )
        else:
            delta_ns   = 1.0
            Pc_ns_N    = 0.0
            Mc_ns_Nm   = abs(Mns_Nm)
            if not slender:
                notes.append(
                    f"Short column (KL/r={KL_r:.1f} ≤ {slender_limit:.0f}): "
                    f"δns=1.0  [{frame_type}]"
                )

        # ── Step 2b: Sway magnification (δs) ──────────────────────────────
        if abs(Ms_Nm) > 1.0:
            # Single-column approximation for δs (conservative).
            # For a full storey check the user would supply ΣPu and ΣPc.
            sway = ConcreteColumn.sway_magnification(
                Pu_N, Mns_Nm, Ms_Nm,
                KL_m, Ec_Pa, Ig_x)
            delta_s  = sway["delta_s"]
            Mc_s_Nm  = sway["Mc_s_Nm"]
            if sway["note"]:
                notes.append(sway["note"])
            notes.append(f"δs={delta_s:.3f}  Mc_s={Mc_s_Nm/1000:.2f}kN·m")
        else:
            delta_s  = 1.0
            Mc_s_Nm  = 0.0

        # ── Step 3: Combined magnified moment ─────────────────────────────
        # ACI 6.6.4.6.1: Mc = δns × Mns + δs × Ms
        Mc_Nm = Mc_ns_Nm + Mc_s_Nm

        # ── Step 4: Minimum eccentricity ──────────────────────────────────
        M_emin, e_min_m = ConcreteColumn.min_eccentricity_moment(Pu_N, h_m)
        if Mc_Nm < M_emin:
            Mc_Nm = M_emin
            notes.append(
                f"Min eccentricity governs: e_min={e_min_m*1000:.1f}mm "
                f"→ Mc={Mc_Nm/1000:.2f}kN·m")

        # ── Step 5: Strong-axis P-M diagram ───────────────────────────────
        diag_x = ConcreteColumn.pm_diagram(
            fc_Pa, fy_steel_Pa, b_m, h_m, rebar_layers, spiral)

        # ── Step 6: Weak-axis P-M diagram (swap b ↔ h) ────────────────────
        # For weak-axis bending the compression face width = h_m,
        # and the section depth in bending direction = b_m.
        # Rebar layers are re-mapped: di_y = cover (symmetric steel assumed)
        # For simplicity: use same rebar layers, swap section dimensions.
        # This is correct for columns with equal steel on all four faces.
        diag_y = ConcreteColumn.pm_diagram(
            fc_Pa, fy_steel_Pa, h_m, b_m, rebar_layers, spiral)

        # ── Step 7: Uniaxial point check (strong axis) ────────────────────
        chk_uni = ConcreteColumn.check_point(Pu_N, Mc_Nm, diag_x)
        UC_uni  = chk_uni["UC"]

        # ── Step 8: Biaxial check (Bresler) if My is present ──────────────
        biaxial_active = abs(My_Nm) > 1.0
        if biaxial_active:
            bx_result = ConcreteColumn.biaxial_bresler(
                Pu_N, Mc_Nm, My_Nm, diag_x, diag_y)
            UC_biax   = bx_result["UC"]
            biax_note = (f"Biaxial (Bresler): UC_contour={bx_result['UC_contour']:.3f}  "
                         f"UC_recip={bx_result['UC_reciprocal']:.3f}")
            notes.append(biax_note)
        else:
            UC_biax   = 0.0
            bx_result = None

        # ── Step 9: Governing UC ──────────────────────────────────────────
        UC     = max(UC_uni, UC_biax)
        inside = UC <= 1.0
        status = self._classify(UC)

        # DB consistency columns
        fa_Pa    = Pu_N / sp.A if sp.A > 0 else 0.0
        allow_eq = diag_x["phiPn_max_N"] / sp.A if sp.A > 0 else 0.0

        # ── Step 10: Shear design (ACI 318-19 §22.5) ─────────────────────
        #
        # Effective depth d (ACI 2.3):
        #   d = h - cover - db_tie - db_long/2  (distance to tension steel centroid)
        #   This is computed from the outermost tension bar position.
        #   The outermost tension layer is the layer with the largest di.
        #   d_eff = that di (it's already distance from comp. face to bar centre).
        #
        # Vu estimation — end condition matters (ACI R6.5.4):
        #   Fixed–Fixed (both ends restrained):  Vu = 2·Mc / L  (double curvature)
        #   Fixed–Free (cantilever):              Vu = Mc / L
        #   Fixed–Pin  or unknown:                Vu = Mc / L   (conservative)
        #   If Ms_Nm > 0 (lateral load governs shear):
        #     Use sway shear directly: Vu = (Mc_top + Mc_bot) / L ≈ 2·Mc/L
        #   Conservative default: Vu = Mc / (L/2) = 2·Mc/L  (fixed-fixed)
        #   which is MORE conservative than the old Mc/(L/2) = 2Mc/L ... wait:
        #   OLD code: Vu = Mc / (L/2) → Vu = 2·Mc/L  ← actually this IS fixed-fixed
        #   PROBLEM was the comment said "cantilever" but the formula was fixed-fixed.
        #   The REAL cantilever gives Vu = Mc/L (NOT Mc/(L/2)).
        #   We now use:
        #     If K == 2.0 (cantilever): Vu = Mc / L
        #     Otherwise (restrained):   Vu = 2·Mc / L  (AISC/ACI sway column shear)
        _K_val = K if K else 1.0
        if abs(_K_val - 2.0) < 0.05:
            # True cantilever: shear = moment / length
            Vu_est = abs(Mc_Nm) / L_m if L_m > 0 else 0.0
            _vu_note = "Vu = Mc/L (cantilever, K=2)"
        else:
            # Both-ends-restrained or sway: Vu = (Mtop + Mbot)/L ≈ 2Mc/L
            Vu_est = 2.0 * abs(Mc_Nm) / L_m if L_m > 0 else 0.0
            _vu_note = "Vu = 2·Mc/L (restrained ends assumption)"
        notes.append(f"Shear: {_vu_note}  Vu={Vu_est/1000:.2f}kN")

        # Effective depth from actual rebar layout (ACI §2.3 definition)
        # d = distance from extreme compression fibre to centroid of tension steel
        # For the tension face, that is the rebar layer with largest di.
        if rebar_layers:
            d_eff_m = max(di for di, _ in rebar_layers)
        else:
            d_eff_m = 0.8 * h_m   # ACI approximate fallback (no rebar data)
        # Sanity bounds: d must be < h and > 0.5h
        d_eff_m = max(min(d_eff_m, 0.95 * h_m), 0.5 * h_m)

        shear   = ConcreteColumn.shear_design(
            Vu_est, fc_Pa, sp.A, Pu_N, b_m, d_eff_m)

        # ── Step 11: Tie / spiral spacing (ACI 25.7) ──────────────────────
        # Estimate longitudinal bar diameter from Ast and number of bars
        n_bars_est = max(4, int(sp.A * 1e6 / 645))   # rough count
        Ast_total  = sum(a for _, a in rebar_layers)
        db_long_mm = max(10.0, math.sqrt(Ast_total / (n_bars_est * math.pi / 4)) * 1000.0
                         if n_bars_est > 0 else 25.0)
        ties = ConcreteColumn.transverse_reinforcement(
            db_long_mm=db_long_mm,
            b_mm=b_m * 1000.0,
            h_mm=h_m * 1000.0,
            fc_Pa=fc_Pa,
            fyt_Pa=fy_steel_Pa,
            Ag_m2=sp.A,
            spiral=spiral,
            Ach_m2=None)

        return {
            "run_tag": run_tag, "material": mat["name"],
            "category": "concrete", "section_type": sec_type,
            "section_name": sec_name, "K": K, "end_condition": ec_desc,
            "E_Pa": Ec_Pa, "Fy_Pa": fy_steel_Pa, "fc_Pa": fc_Pa,
            "Pu_N": Pu_N, "Mx_Nm": Mc_Nm, "My_Nm": My_Nm,
            "b_m": b_m, "h_m": h_m, "L_m": L_m, "KL_m": KL_m,
            "A_m2": sp.A, "I_min_m4": sp.I_min, "r_min_m": sp.r_min,
            "KL_r": KL_r, "Cc": 22.0,
            "axial_stress_Pa": fa_Pa, "allowable_Pa": allow_eq,
            "utilisation": min(UC, 9.99),
            "interaction_UC": min(UC, 9.99),
            "interaction_eq": (
                f"{'Biaxial Bresler' if biaxial_active else 'Uniaxial P-M'} "
                f"(ACI 318-19) — {'PASS' if inside else 'FAIL'}"
            ),
            "column_type": f"{'Slender' if slender else 'Short'} — {frame_type} (KL/r={KL_r:.1f} vs {slender_limit:.0f})",
            "status": status,
            "too_slender": slender,
            "load_combo": combo_label,
            "notes": " | ".join(notes),
            "extra": {
                "diag_x":         diag_x,
                "diag_y":         diag_y,
                "chk_uni":        chk_uni,
                "biax_result":    bx_result,
                "biaxial_active": biaxial_active,
                "UC_uni":         UC_uni,
                "UC_biax":        UC_biax,
                "Mc_Nm":          Mc_Nm,
                "Mc_ns_Nm":       Mc_ns_Nm,
                "Mc_s_Nm":        Mc_s_Nm,
                "shear":          shear,
                "ties":           ties,
                "Vu_est_N":       Vu_est,
                "d_eff_m":        d_eff_m,
                "delta_ns":       delta_ns,
                "delta_s":        delta_s,
                "Pc_ns_N":        Pc_ns_N,
                "e_min_m":        e_min_m,
                "M_emin_Nm":      M_emin,
                "KL_r":           KL_r,
                "slender":        slender,
                "rebar_layers":   rebar_layers,
                "fy_steel_Pa":    fy_steel_Pa,
                "spiral":         spiral,
                "phiPn_max":      diag_x["phiPn_max_N"],
                "rho":            diag_x["rho"],
                "Mns_Nm":         Mns_Nm,
                "Ms_Nm":          Ms_Nm,
                "betadns":        betadns,
                "m1_m2_ratio":    m1_m2_ratio,
                "frame_type":     frame_type,
                "slender_limit":  slender_limit,
            }
        }

    def _analyse_wood(self, mat, sp, K, ec_desc, KL_m,
                       Pu_N, Mx_Nm, My_Nm, b_m, h_m, L_m,
                       run_tag, sec_type, sec_name, combo_label=""):
        """
        NDS 2018 wood column analysis.
        v4.0 fix: Fbx now uses mat['Fb_mpa'] (bending allowable from NDS
        Supplement Table 4A/4B), NOT mat['allowable_mpa'] (which is Fc*).
        Fc and Fb are distinct reference design values in NDS.
        """
        Fc_star = mat["allowable_Pa"]          # Fc* adjusted compression
        # ── FIXED: use proper bending allowable Fb, not Fc* ──────────────
        Fb_mpa  = mat.get("Fb_mpa")           # NDS Table 4A/4B bending value
        if Fb_mpa is not None:
            Fbx_Pa = Fb_mpa * 1e6             # correct bending allowable
        else:
            # Custom material: user supplied no Fb — use 1.15×Fc* as
            # conservative estimate (NDS ratios typically Fb > Fc)
            Fbx_Pa = mat["allowable_Pa"] * 1.15
        Emin_Pa = mat["E_Pa"]
        d_min   = min(b_m, h_m) if b_m > 0 and h_m > 0 else sp.r_min * math.sqrt(12)

        wood = WoodColumn.cp_stability(Fc_star, Emin_Pa, KL_m, d_min)
        Fc_prime = wood["Fc_prime_Pa"]
        KL_r     = KL_m / sp.r_min if sp.r_min > 0 else 999.0

        fa_Pa   = Pu_N / sp.A if sp.A > 0 else 0.0
        fbx_Pa  = Mx_Nm * sp.cx / sp.Ix if sp.Ix > 0 and sp.cx > 0 else 0.0

        # Beam-column interaction (NDS 3.9.2)
        # Fbx_Pa already set above from NDS Table 4A/4B
        FcEx_Pa = wood.get("FcE_Pa", Fc_star) if Fc_star > 0 else 1.0

        if Mx_Nm > 0:
            ia = WoodColumn.beam_column_interaction(
                fa_Pa, Fc_prime if Fc_prime > 0 else 1.0,
                fbx_Pa, Fbx_Pa, FcEx_Pa)
            UC    = ia["UC"]
            eq_lb = "NDS 3.9.2"
        else:
            UC    = fa_Pa / Fc_prime if Fc_prime > 0 else 999.0
            eq_lb = "NDS 3.7 (axial)"

        if wood.get("warning"):
            UC     = 9.99
            eq_lb += f" — {wood['warning']}"

        status = self._classify(UC)

        return {
            "run_tag": run_tag, "material": mat["name"],
            "category": "wood", "section_type": sec_type,
            "section_name": sec_name, "K": K, "end_condition": ec_desc,
            "E_Pa": Emin_Pa, "Fy_Pa": 0.0, "fc_Pa": 0.0,
            "Pu_N": Pu_N, "Mx_Nm": Mx_Nm, "My_Nm": My_Nm,
            "b_m": b_m, "h_m": h_m, "L_m": L_m, "KL_m": KL_m,
            "A_m2": sp.A, "I_min_m4": sp.I_min, "r_min_m": sp.r_min,
            "KL_r": KL_r, "Cc": 0.0,
            "axial_stress_Pa": fa_Pa, "allowable_Pa": Fc_prime,
            "utilisation": min(UC, 9.99),
            "interaction_UC": min(UC, 9.99), "interaction_eq": eq_lb,
            "column_type": f"NDS Cp={wood['Cp']:.3f}",
            "status": status, "too_slender": wood["le_d"] > 50,
            "load_combo": combo_label, "notes": wood.get("warning") or "",
            "extra": wood,
        }

    # ══════════════════════════════════════════════════════════════════════
    #  PRINT RESULT
    # ══════════════════════════════════════════════════════════════════════

    def _print_result(self, r):
        self._sep("═")
        print("  ANALYSIS RESULT")
        self._sep("═")
        ex = r.get("extra", {})

        print(f"  Material      : {r['material']}")
        print(f"  Category      : {r['category'].upper()}")
        print(f"  Section       : {r['section_type']}  —  {r['section_name']}")
        print(f"  End condition : {r['end_condition']}  (K={r['K']})")
        print(f"  Length L      : {self._fmt_d(r['L_m'])}")
        print(f"  Eff. len KL   : {self._fmt_d(r['KL_m'])}")
        print(f"  Area A        : {r['A_m2']*1e6:.2f} mm²")
        print(f"  I_min         : {r['I_min_m4']*1e12:.2f} mm⁴")
        print(f"  r_min         : {r['r_min_m']*1000:.2f} mm")
        print(f"  KL/r          : {r['KL_r']:.2f}")
        if r["load_combo"]:
            print(f"  Load combo    : {r['load_combo']}")

        cat = r["category"]

        if cat == "steel":
            code = ex.get("code", "ASD")
            if code == "LRFD":
                print(f"\n  ── AISC 360-22 LRFD Column Check ──────────────────────")
                print(f"  Design code   : AISC 360-22  LRFD")
                print(f"  Column zone   : {ex.get('zone','')}")
                print(f"  KL/r          : {ex.get('KL_r',0):.2f}  "
                      f"(boundary={ex.get('boundary',0):.1f})")
                print(f"  Fe            : {self._fmt_s(ex.get('Fe_Pa',0))}")
                print(f"  Fcr           : {self._fmt_s(ex.get('Fcr_Pa',0))}")
                print(f"  φcPn          : {self._fmt_f(ex.get('phiPn_N',0))}")
                if r["Mx_Nm"] > 0 or r["My_Nm"] > 0:
                    print(f"\n  ── Bending (Chapter F) ─────────────────────────────")
                    print(f"  LTB zone      : {ex.get('ltb_zone','')}")
                    if ex.get('Lb_m', 0) > 0:
                        print(f"  Lb            : {ex['Lb_m']*1000:.0f} mm")
                        print(f"  Lp            : {ex.get('Lp_m',0)*1000:.0f} mm")
                        print(f"  Lr            : {ex.get('Lr_m',0)*1000:.0f} mm")
                        print(f"  Cb            : {ex.get('Cb',1.0):.3f}")
                    print(f"  Compactness   : {ex.get('compact_note','')}")
                    print(f"  lf / lpf      : {ex.get('lambda_f',0):.2f} / "
                          f"{0.38*math.sqrt(mat['E_Pa']/mat['Fy_Pa']):.2f}")
                    print(f"  phiMnx        : {self._fmt_m(ex.get('phiMnx_Nm',0))}")
                    print(f"  phiMny        : {self._fmt_m(ex.get('phiMny_Nm',0))}")
                    B1x = ex.get('B1x', 1.0)
                    B1y = ex.get('B1y', 1.0)
                    if B1x > 1.001 or B1y > 1.001:
                        print(f"\n  ── B1 Amplification (AISC 360-22 §C2.1) ───────────")
                        print(f"  B1x (strong)  : {B1x:.4f}  Cm={ex.get('Cm_x',0):.4f}")
                        print(f"  B1y (weak)    : {B1y:.4f}")
                        print(f"  Mrx (amplified): {self._fmt_m(ex.get('Mrx_Nm',0))}")
                        print(f"  Mry (amplified): {self._fmt_m(ex.get('Mry_Nm',0))}")
                    else:
                        print(f"  B1x / B1y     : {B1x:.4f} / {B1y:.4f}  (no amplification)")
            else:
                print(f"\n  ── AISC ASD 9th Ed. Column Check ──────────────────────")
                print(f"  Column zone   : {ex.get('zone','')}")
                print(f"  Cc            : {r['Cc']:.2f}")
                print(f"  fa (applied)  : {self._fmt_s(ex.get('fa',0))}")
                print(f"  Fa (allowable): {self._fmt_s(ex.get('Fa',0))}")
                if r["Mx_Nm"] > 0 or r["My_Nm"] > 0:
                    print(f"  fbx           : {self._fmt_s(ex.get('fbx',0))}")
                    print(f"  fby           : {self._fmt_s(ex.get('fby',0))}")
                    print(f"  Fb            : {self._fmt_s(ex.get('Fb',0))}")

        elif cat == "concrete":
            print(f"\n  ── ACI 318-19 RC Column Check ─────────────────────────")
            print(f"  Column type   : {r['column_type']}")
            _sl_lim = ex.get("slender_limit", 22)
            _ft     = ex.get("frame_type", "")
            print(f"  Frame type    : {_ft}  (slenderness limit = {_sl_lim:.0f})")
            print(f"  KL/r          : {r['KL_r']:.2f}  "
                  f"{'⚠ SLENDER — magnification applied' if r['too_slender'] else '✔ Short — no magnification'}")
            print(f"  βdns          : {ex.get('betadns', 0.6):.2f}  "
                  f"(sustained/total factored axial ratio — ACI §6.6.4.4.4)")
            _m12 = ex.get("m1_m2_ratio")
            if _m12 is not None:
                print(f"  M1/M2         : {_m12:.2f}  "
                      f"({'reverse curvature' if _m12 > 0 else 'single curvature'})")
            else:
                print(f"  M1/M2         : unknown → Cm = 1.0  (ACI 6.6.4.5.3 default)")

            # Magnification
            dns = ex.get("delta_ns", 1.0)
            ds  = ex.get("delta_s",  1.0)
            if dns > 1.0:
                print(f"  δns (non-sway): {dns:.4f}  "
                      f"Mc_ns={self._fmt_m(ex.get('Mc_ns_Nm', 0))}")
            if ds > 1.0:
                print(f"  δs  (sway)    : {ds:.4f}  "
                      f"Mc_s={self._fmt_m(ex.get('Mc_s_Nm', 0))}")
            if dns > 1.0 or ds > 1.0:
                print(f"  Mc (combined) : {self._fmt_m(ex.get('Mc_Nm', 0))}")

            # Min eccentricity
            if ex.get("M_emin_Nm", 0) > 0:
                print(f"  e_min         : {ex['e_min_m']*1000:.1f} mm  "
                      f"M_emin={self._fmt_m(ex['M_emin_Nm'])}")

            # Diagram info
            diag_x = ex.get("diag_x", {})
            if diag_x:
                print(f"  φPn_max       : {self._fmt_f(diag_x.get('phiPn_max_N', 0))}")
                print(f"  ρ             : {diag_x.get('rho', 0)*100:.2f}%")
                print(f"  β₁            : {diag_x.get('beta1', 0):.3f}")

            # Uniaxial UC
            print(f"  UC (uniaxial) : {ex.get('UC_uni', 0):.4f}")

            # Biaxial
            if ex.get("biaxial_active"):
                bx = ex.get("biax_result", {})
                print(f"  UC (biaxial)  : {ex.get('UC_biax', 0):.4f}  "
                      f"[contour={bx.get('UC_contour',0):.4f}  "
                      f"reciprocal={bx.get('UC_reciprocal',0):.4f}]")
                print(f"  φMnx at Pu    : {self._fmt_m(bx.get('phiMnx_Nm', 0))}")
                print(f"  φMny at Pu    : {self._fmt_m(bx.get('phiMny_Nm', 0))}")
                print(f"  α (Furlong)   : {bx.get('alpha', 1.24):.2f}")

            print(f"  Notes         : {r['notes']}")

            # Shear check
            sh = ex.get("shear", {})
            if sh:
                print(f"\n  ── Shear Check (ACI 318-19 §22.5) ─────────────────────")
                print(f"  Vu (estimated): {self._fmt_f(ex.get('Vu_est_N',0))}")
                print(f"  Vc            : {self._fmt_f(sh.get('Vc_N',0))}")
                print(f"  Vs            : {self._fmt_f(sh.get('Vs_N',0))}")
                print(f"  phiVn         : {self._fmt_f(sh.get('phiVn_N',0))}")
                print(f"  UC_shear      : {sh.get('UC_shear',0):.4f}  [{sh.get('shear_status','?')}]")
                for n in sh.get("notes", []):
                    print(f"  {n}")

            # Tie/spiral check
            ti = ex.get("ties", {})
            if ti:
                print(f"\n  ── Transverse Reinforcement (ACI 25.7) ─────────────────")
                if ti.get("spiral"):
                    print(f"  Type          : Spiral column")
                    print(f"  Min rho_s     : {ti.get('rho_s_min',0)*100:.3f}%")
                    print(f"  Pitch range   : {ti.get('s_min_mm','?'):.0f} – {ti.get('s_max_mm','?'):.0f} mm")
                else:
                    print(f"  Type          : Tied column")
                    print(f"  Tie bar       : Φ{ti.get('db_tie_mm',10):.0f}")
                    print(f"  Max spacing   : {ti.get('s_max_mm','?'):.0f} mm  "
                          f"[governs: {ti.get('gov_spacing','?')}]")
                for n in ti.get("notes", []):
                    print(f"  {n}")

        elif cat == "wood":
            print(f"\n  ── NDS 2018 Wood Column Check ─────────────────────────")
            print(f"  le/d          : {ex.get('le_d',0):.2f}"
                  f"  {'⚠ >50 FAIL' if ex.get('le_d',0)>50 else '✔'}")
            print(f"  Cp            : {ex.get('Cp',0):.4f}")
            print(f"  FcE           : {self._fmt_s(ex.get('FcE_Pa',0))}")
            print(f"  Fc' (adj)     : {self._fmt_s(ex.get('Fc_prime_Pa',0))}")

        self._sep()
        print(f"  Interaction UC  : {r['interaction_UC']:.4f}   ({r['interaction_eq']})")
        if r["too_slender"] and cat != "concrete":
            print(f"  ⚠  KL/r > 200 — section too slender per AISC")

        icon   = self.STATUS_ICON.get(r["status"], "")
        print(f"\n  STATUS  :  {icon} {r['status']}")
        self._sep("═")

    # ══════════════════════════════════════════════════════════════════════
    #  DB OPERATIONS
    # ══════════════════════════════════════════════════════════════════════

    def _save(self, r):
        ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        self.cur.execute("""
            INSERT INTO results (
                run_tag, material, category, section_type, section_name,
                K_factor, end_condition, E_Pa, Fy_Pa, fc_Pa,
                Pu_N, Mu_Nm, My_Nm, width_m, height_m, length_m,
                KL_m, A_m2, I_min_m4, r_min_m, KL_r, Cc,
                axial_stress_Pa, allowable_Pa, utilisation,
                interaction_UC, interaction_eq, column_type, status,
                too_slender, load_combo, notes, timestamp
            ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,
                      ?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
        """, (
            r["run_tag"], r["material"], r["category"],
            r["section_type"], r["section_name"],
            r["K"], r["end_condition"],
            r["E_Pa"], r["Fy_Pa"], r["fc_Pa"],
            r["Pu_N"], r["Mx_Nm"], r["My_Nm"],
            r["b_m"], r["h_m"], r["L_m"], r["KL_m"],
            r["A_m2"], r["I_min_m4"], r["r_min_m"],
            r["KL_r"], r["Cc"],
            r["axial_stress_Pa"], r["allowable_Pa"],
            r["utilisation"], r["interaction_UC"],
            r["interaction_eq"], r["column_type"], r["status"],
            int(r["too_slender"]), r["load_combo"], r["notes"], ts
        ))

    # ══════════════════════════════════════════════════════════════════════
    #  MAIN MENU ACTIONS
    # ══════════════════════════════════════════════════════════════════════

    def action_single_analysis(self):
        """
        Full single column analysis — all material types.
        v5.0:
          - Steel: asks design code (LRFD 360-22 / ASD 9th), unbraced length Lb, Cb
          - Circular concrete: routes to pm_diagram_circular (correct segment geometry)
          - ASCE 7-22 path governs all combos by worst UC
        """
        self._hdr("Single Column Analysis  —  v6.0")

        mat              = self._select_material()
        K, ec            = self._select_end_condition()
        sp, st, sn, b, h = self._select_section(mat["category"])
        du = self.du
        L_m  = self._pos(f"Unsupported column length ({du['label']}): ") * du["to_m"]
        KL_m = K * L_m

        # ── Steel-specific: design code + LTB inputs ──────────────────────
        design_code = "LRFD"
        Lb_m        = 0.0
        Cb          = 1.0
        sec_data    = None   # will be set if library section

        if mat["category"] in ("steel", "aluminum", "custom"):
            print("\n  Design Code:")
            print("    1. AISC 360-22  LRFD  (current standard — recommended)")
            print("    2. AISC ASD     9th Ed. (legacy / existing buildings)")
            design_code = "LRFD" if self._choice({"1", "2"}) == "1" else "ASD"

            # If library section selected, offer LTB inputs
            is_library = sn not in ("Custom", "") and b == 0.0
            if is_library and design_code == "LRFD":
                print("\n  Lateral-Torsional Buckling (AISC Chapter F):")
                print("    Enter 0 if the compression flange is fully braced.")
                Lb_m = self._pos(f"  Unbraced length Lb ({du['label']}): ",
                                  allow_zero=True) * du["to_m"]
                if Lb_m > 0:
                    print("  Moment gradient factor Cb (AISC F1-1):")
                    print("    1. Conservative: Cb = 1.0")
                    print("    2. Compute from moments (enter Mmax, MA, MB, MC)")
                    cb_ch = self._choice({"1", "2"})
                    if cb_ch == "2":
                        mu_lab = self.mu["label"]
                        Mmax = self._pos(f"  Mmax ({mu_lab}): ") * self.mu["to_Nm"]
                        MA   = self._pos(f"  MA   ({mu_lab}): ", allow_zero=True) * self.mu["to_Nm"]
                        MB   = self._pos(f"  MB   ({mu_lab}): ", allow_zero=True) * self.mu["to_Nm"]
                        MC   = self._pos(f"  MC   ({mu_lab}): ", allow_zero=True) * self.mu["to_Nm"]
                        Cb   = SteelColumn.Cb_factor(Mmax, MA, MB, MC)
                        print(f"  → Cb = {Cb:.3f}")

            # Retrieve library sec_data for LTB
            for fam, secs in STEEL_SECTIONS.items():
                if sn in secs:
                    sec_data = secs[sn]
                    break

            # ── M1/M2 end moment ratio for B1 Cm (AISC C2-4) ─────────────
            print("\n  ── End Moment Ratio for B1 Amplification (AISC C2-4) ──")
            print("  Cm = 0.6 - 0.4(M1/M2)  where M1/M2:")
            print("    > 0  Reverse curvature (inflection between ends) — less amplification")
            print("    < 0  Single curvature  (same direction both ends) — more amplification")
            print("    Enter 'u' if unknown → Cm = 1.0 (AISC C2-4 conservative default)")
            _m_sx = input("  M1/M2 strong axis [-1.0 to +1.0, or 'u']: ").strip().lower()
            if _m_sx in ("u", ""):
                m1_m2_x = None
                print("  → Cm_x = 1.0 (conservative)")
            else:
                try:
                    m1_m2_x = max(-1.0, min(1.0, float(_m_sx)))
                    print(f"  → Cm_x = {max(0.4, 0.6 - 0.4*m1_m2_x):.3f}")
                except ValueError:
                    m1_m2_x = None
                    print("  → Cm_x = 1.0 (invalid input)")

            # Always ask for weak-axis M1/M2 — user may have My even if not yet entered
            _m_sy = input("  M1/M2 weak axis  [-1.0 to +1.0, or 'u']: ").strip().lower()
            if _m_sy in ("u", ""):
                m1_m2_y = None
            else:
                try:
                    m1_m2_y = max(-1.0, min(1.0, float(_m_sy)))
                    print(f"  → Cm_y = {max(0.4, 0.6 - 0.4*m1_m2_y):.3f}")
                except ValueError:
                    m1_m2_y = None

        # ── Concrete rebar (collected once, reused across all combos) ──────
        if mat["category"] == "concrete":
            circular = (st == "Circular (Spiral)")
            layers, fy_s, _ = self._get_rebar_layout(b, h, circular)

            # ── βdns — ratio of sustained to total factored axial load ──────
            # ACI 318-19 §6.6.4.4.4.  This affects EI_eff and δns.
            # Must be computed from the actual load combination in principle.
            # For a quick single analysis, ask the engineer for a representative value.
            print("\n  ── Sustained Load Ratio βdns (ACI §6.6.4.4.4) ──────────")
            print("  βdns = max sustained factored axial load / total factored axial load")
            print("  Typical values:")
            print("    0.6  — gravity column, dead load dominant  (most common)")
            print("    0.4  — mixed dead + live (parking, warehouse)")
            print("    0.0  — wind/seismic load combination only")
            print("    Enter 0.6 if unsure (conservative for gravity columns).")
            betadns = self._pos("βdns [0.0 – 1.0]: ", allow_zero=True)
            betadns = max(0.0, min(1.0, betadns))

            # ── End moment ratio M1/M2 (for Cm — ACI 6.6.4.5.3) ─────────────
            # Only needed for non-sway (braced) frames with known end moments.
            # For sway frames, Cm = 1.0 per ACI 6.6.4.5.3.
            # If unknown, leave as None → Cm = 1.0 (conservative, correct per ACI).
            print("\n  ── End Moment Ratio M1/M2 (ACI §6.6.4.5.3) ─────────────")
            print("  For NON-SWAY (braced) frames only:")
            print("    M1/M2  > 0 → Reverse curvature (inflection between ends) — less amplification")
            print("    M1/M2  < 0 → Single curvature  (same direction both ends) — more amplification")
            print("    Enter 'u' if unknown or if this is a sway frame → Cm = 1.0 (ACI default)")
            _m_ratio_input = input("  M1/M2 [-1.0 to +1.0, or 'u' for unknown]: ").strip().lower()
            if _m_ratio_input == "u" or _m_ratio_input == "":
                m1_m2_ratio = None   # → Cm = 1.0
                print("  → Cm = 1.0 (conservative default, ACI 6.6.4.5.3)")
            else:
                try:
                    m1_m2_ratio = max(-1.0, min(1.0, float(_m_ratio_input)))
                    _cm_preview = max(0.4, 0.6 - 0.4 * m1_m2_ratio)
                    print(f"  → M1/M2 = {m1_m2_ratio:.2f}   Cm = {_cm_preview:.3f}")
                except ValueError:
                    m1_m2_ratio = None
                    print("  → Invalid input — using Cm = 1.0")
        else:
            layers = fy_s = circular = None
            betadns    = 0.6
            m1_m2_ratio = None
            m1_m2_x    = None
            m1_m2_y    = None

        print("\n  Load Input Method:")
        print("    1. Direct factored loads (Pu, Mux, Muy)")
        print("    2. ASCE 7-22 load combinations (enter D, L, W, E separately)")
        lm = self._choice({"1", "2"})

        def _run_analysis(Pu, Mx, My, combo, Mns=None, Ms=None):
            """Inner helper — runs one load point through correct engine."""
            if mat["category"] == "concrete":
                # ── Route circular to correct P-M method ──────────────────
                if circular:
                    return self._analyse_concrete_full(
                        mat, sp, K, ec, KL_m, Pu, Mx, My, b, h, L_m,
                        layers, fy_s, True,
                        "single", st, sn, combo_label=combo,
                        Mns_Nm=Mns if Mns is not None else Mx,
                        Ms_Nm=Ms   if Ms  is not None else 0.0,
                        betadns=betadns,
                        m1_m2_ratio=m1_m2_ratio)
                else:
                    return self._analyse_concrete_full(
                        mat, sp, K, ec, KL_m, Pu, Mx, My, b, h, L_m,
                        layers, fy_s, False,
                        "single", st, sn, combo_label=combo,
                        Mns_Nm=Mns if Mns is not None else Mx,
                        Ms_Nm=Ms   if Ms  is not None else 0.0,
                        betadns=betadns,
                        m1_m2_ratio=m1_m2_ratio)
            elif mat["category"] == "wood":
                return self._analyse_wood(
                    mat, sp, K, ec, KL_m, Pu, Mx, My,
                    b, h, L_m, "single", st, sn, combo)
            else:
                return self._analyse_steel(
                    mat, sp, K, ec, KL_m, Pu, Mx, My,
                    b, h, L_m, "single", st, sn, combo,
                    design_code=design_code,
                    Lb_m=Lb_m, Cb=Cb, sec_data=sec_data,
                    m1_m2_x=m1_m2_x, m1_m2_y=m1_m2_y)

        # ── Load input path ────────────────────────────────────────────────
        if lm == "1":
            Pu, Mx, My = self._get_loads_simple()
            gov_result  = _run_analysis(Pu, Mx, My, "Direct input")
            self._print_result(gov_result)

        else:
            all_combos, gov_prov, method = self._get_loads_asce7()
            print(f"\n  Running {len(all_combos)} combinations...\n")

            best_r  = None
            best_UC = -1.0

            for c in all_combos:
                r_c = _run_analysis(
                    c["Pu_N"], c["Mu_Nm"], c["Muy_Nm"],
                    c["combo"], c["Mns_Nm"], c["Ms_Nm"])
                UC_c = r_c["interaction_UC"]
                print(f"    {c['combo']:<32}  "
                      f"Pu={c['Pu_N']/self.fu['to_N']:>7.1f}  "
                      f"Mux={c['Mu_Nm']/self.mu['to_Nm']:>7.1f}  "
                      f"Muy={c['Muy_Nm']/self.mu['to_Nm']:>6.1f}  "
                      f"UC={UC_c:.4f}  {r_c['status']}")
                if UC_c > best_UC:
                    best_UC = UC_c
                    best_r  = r_c

            self._sep()
            print(f"\n  ✔ GOVERNING  (UC={best_UC:.4f}): {best_r['load_combo']}")
            self._print_result(best_r)
            gov_result = best_r

        # ── P-M diagram for concrete ───────────────────────────────────────
        if mat["category"] == "concrete" and "extra" in gov_result:
            ex = gov_result["extra"]
            print("  Generating P-M diagram...")
            path = os.path.join(self.reports_dir, f"pm_diagram_{self._ts()}.png")
            # Use correct diagram method
            if circular:
                diag_plot = ConcreteColumn.pm_diagram_circular(
                    mat["fc_Pa"], ex["fy_steel_Pa"],
                    b, layers, spiral=True)
            else:
                diag_plot = ex.get("diag_x",
                    ConcreteColumn.pm_diagram(
                        mat["fc_Pa"], ex["fy_steel_Pa"], b, h,
                        ex["rebar_layers"], False))
            Reporter.plot_pm_diagram(
                mat["fc_Pa"], ex["fy_steel_Pa"], b, h,
                ex["rebar_layers"],
                gov_result["Pu_N"], ex["Mc_Nm"],
                spiral=ex["spiral"],
                title=(f"P-M  —  {sn}  f'c={mat['fc_mpa']}MPa  "
                       f"[{gov_result['load_combo']}]"),
                save_path=path)
            print(f"  ✔ P-M diagram → {path}")

        self._save(gov_result)
        self.conn.commit()
        print("  ✔ Governing result saved.")

    def action_wind_then_column(self):
        """Compute wind load then run full column check."""
        F_N, M_Nm = self._get_wind_load()

        print(f"\n  Apply this wind moment to a column analysis?")
        if input("  (yes/no): ").strip().lower() not in ("y", "yes"):
            return

        mat              = self._select_material()
        K, ec            = self._select_end_condition()
        sp, st, sn, b, h = self._select_section(mat["category"])
        du = self.du
        L_m  = self._pos(f"Column length ({du['label']}): ") * du["to_m"]
        KL_m = K * L_m

        # Gravity load
        P_grav = self._pos(f"Additional axial gravity load ({self.fu['label']}): ",
                            allow_zero=True) * self.fu["to_N"]
        Pu = P_grav
        Mx = M_Nm

        if mat["category"] == "concrete":
            layers, fy_s, rho = self._get_rebar_layout(b, h)
            r = self._analyse_concrete_full(
                mat, sp, K, ec, KL_m, Pu, Mx, 0.0, b, h, L_m,
                layers, fy_s, False, "wind", st, sn, "Wind + Gravity",
                Mns_Nm=0.0, Ms_Nm=Mx,   # wind moment = 100% sway
                betadns=0.0,             # no sustained lateral load (ACI 6.6.4.6.1)
                m1_m2_ratio=None)        # unknown end moments → Cm = 1.0
        elif mat["category"] == "wood":
            r = self._analyse_wood(mat, sp, K, ec, KL_m, Pu, Mx, 0.0,
                                   b, h, L_m, "wind", st, sn, "Wind")
        else:
            r = self._analyse_steel(mat, sp, K, ec, KL_m, Pu, Mx, 0.0,
                                    b, h, L_m, "wind", st, sn, "Wind + Gravity")

        self._print_result(r)
        self._save(r)
        self.conn.commit()

    def action_parameter_study(self):
        """Rectangular sections, steel/aluminum/wood only — multi-combo."""
        self._hdr("Parameter Study — Multiple Combinations")

        mat = self._select_material()
        if mat["category"] == "concrete":
            print("  Note: parameter study uses rectangular sections. "
                  "For concrete, P-M diagram is only generated in single analysis.")

        K, ec = self._select_end_condition()
        du, fu = self.du, self.fu

        print(f"\n  Enter space/comma separated values.\n")
        forces  = self._list_input(f"Axial loads  ({fu['label']}): ")
        widths  = self._list_input(f"Widths       ({du['label']}): ")
        heights = self._list_input(f"Heights      ({du['label']}): ")
        lengths = self._list_input(f"Lengths      ({du['label']}): ")

        forces  = [f * fu["to_N"]  for f in forces]
        widths  = [w * du["to_m"]  for w in widths]
        heights = [h * du["to_m"]  for h in heights]
        lengths = [l * du["to_m"]  for l in lengths]

        combos = list(itertools.product(forces, widths, heights, lengths))
        print(f"\n  Running {len(combos)} combinations...\n")

        saved = 0
        for P_N, w_m, h_m, L_m in combos:
            if w_m <= 0 or h_m <= 0 or L_m <= 0: continue
            sp  = SectionProps.rectangular(w_m, h_m)
            KLm = K * L_m

            if mat["category"] == "concrete":
                # Simplified: pure axial capacity check (no rebar input per combo)
                fc_Pa = mat["fc_Pa"]
                rho   = 0.02    # default 2%
                Ag    = sp.A
                Ast   = rho * Ag
                Ac    = Ag - Ast
                fy_Pa = 414e6   # Grade 60 default
                alpha = 0.80
                phi   = 0.65
                phiPn = phi * alpha * (0.85 * fc_Pa * Ac + fy_Pa * Ast)
                UC    = P_N / phiPn if phiPn > 0 else 999.0
                KL_r  = KLm / sp.r_min if sp.r_min > 0 else 999.0
                r_out = {
                    "run_tag":"study", "material":mat["name"],
                    "category":"concrete", "section_type":"Rect",
                    "section_name":f"{w_m*1000:.0f}×{h_m*1000:.0f}mm",
                    "K":K, "end_condition":ec,
                    "E_Pa":mat["E_Pa"],"Fy_Pa":fy_Pa,"fc_Pa":fc_Pa,
                    "Pu_N":P_N,"Mx_Nm":0,"My_Nm":0,
                    "b_m":w_m,"h_m":h_m,"L_m":L_m,"KL_m":KLm,
                    "A_m2":sp.A,"I_min_m4":sp.I_min,"r_min_m":sp.r_min,
                    "KL_r":KL_r,"Cc":22.0,
                    "axial_stress_Pa":P_N/sp.A,"allowable_Pa":phiPn/sp.A,
                    "utilisation":min(UC,9.99),"interaction_UC":min(UC,9.99),
                    "interaction_eq":"φPn (ACI 22.4, ρ=2% assumed)",
                    "column_type":"Short (assumed)",
                    "status":self._classify(UC),
                    "too_slender": KL_r > 22,
                    "load_combo":"","notes":"ρ=2% assumed for study",
                }
            elif mat["category"] == "wood":
                r_out = self._analyse_wood(mat, sp, K, ec, KLm,
                                           P_N, 0.0, 0.0, w_m, h_m, L_m,
                                           "study", "Rect",
                                           f"{w_m*1000:.0f}×{h_m*1000:.0f}mm")
            else:
                r_out = self._analyse_steel(mat, sp, K, ec, KLm,
                                            P_N, 0.0, 0.0, w_m, h_m, L_m,
                                            "study", "Rect",
                                            f"{w_m*1000:.0f}×{h_m*1000:.0f}mm")

            self._save(r_out)
            saved += 1

        self.conn.commit()
        print(f"  ✔ {saved} combinations saved.")

    def action_batch_file(self):
        """Run from CSV/Excel file."""
        self._hdr("Batch Run — CSV / Excel")
        fname = input("  Filename: ").strip()
        fpath = os.path.join(self.BASE_DIR, fname)
        if not os.path.exists(fpath):
            print(f"  File not found: {fpath}"); return
        try:
            df = pd.read_csv(fpath) if fname.endswith(".csv") \
                 else pd.read_excel(fpath)
        except Exception as e:
            print(f"  Read error: {e}"); return

        req = {"force", "width", "height", "length"}
        if not req.issubset(df.columns):
            print(f"  Required columns: {req}"); return

        mat   = self._select_material()
        K, ec = self._select_end_condition()
        self.menu_units()

        du = self.du; fu = self.fu; mu = self.mu
        saved = 0
        errors = 0
        for row_idx, row in df.iterrows():
            try:
                P_N = float(row["force"])  * fu["to_N"]
                w_m = float(row["width"])  * du["to_m"]
                h_m = float(row["height"]) * du["to_m"]
                L_m = float(row["length"]) * du["to_m"]
                Mx  = float(row.get("Mx", 0) or 0) * mu["to_Nm"]
                My  = float(row.get("My", 0) or 0) * mu["to_Nm"]
                if w_m <= 0 or h_m <= 0 or L_m <= 0:
                    print(f"  Row {row_idx}: skipped (zero dimension)")
                    continue
                sp   = SectionProps.rectangular(w_m, h_m)
                KLm  = K * L_m
                sn_r = f"{w_m*1000:.0f}×{h_m*1000:.0f}mm"
                cat  = mat["category"]

                if cat == "concrete":
                    # Batch concrete: pure axial φPn check (no rebar per row)
                    # Uses ρ=2% Grade 60 default — clearly labelled
                    fc_Pa  = mat["fc_Pa"]
                    fy_Pa  = 414e6
                    rho    = 0.02
                    Ast    = rho * sp.A
                    Ac     = sp.A - Ast
                    phi_al = 0.65
                    alph   = 0.80
                    phiPn  = phi_al * alph * (0.85 * fc_Pa * Ac + fy_Pa * Ast)
                    UC     = P_N / phiPn if phiPn > 0 else 999.0
                    KL_r   = KLm / sp.r_min if sp.r_min > 0 else 999.0
                    r = {
                        "run_tag":"file", "material":mat["name"],
                        "category":"concrete", "section_type":"Rect",
                        "section_name":sn_r, "K":K, "end_condition":ec,
                        "E_Pa":mat["E_Pa"], "Fy_Pa":fy_Pa, "fc_Pa":fc_Pa,
                        "Pu_N":P_N, "Mx_Nm":Mx, "My_Nm":My,
                        "b_m":w_m, "h_m":h_m, "L_m":L_m, "KL_m":KLm,
                        "A_m2":sp.A, "I_min_m4":sp.I_min, "r_min_m":sp.r_min,
                        "KL_r":KL_r, "Cc":22.0,
                        "axial_stress_Pa":P_N/sp.A,
                        "allowable_Pa":phiPn/sp.A,
                        "utilisation":min(UC, 9.99),
                        "interaction_UC":min(UC, 9.99),
                        "interaction_eq":"φPn (ACI 318-19, ρ=2% assumed)",
                        "column_type":"Batch (short assumed)",
                        "status":self._classify(UC),
                        "too_slender":KL_r > 22,
                        "load_combo":"Batch", "notes":"ρ=2% Gr60 assumed",
                    }
                elif cat == "wood":
                    r = self._analyse_wood(mat, sp, K, ec, KLm,
                                          P_N, Mx, My, w_m, h_m, L_m,
                                          "file", "Rect", sn_r, "Batch")
                else:
                    # Steel / aluminum / custom
                    r = self._analyse_steel(mat, sp, K, ec, KLm,
                                           P_N, Mx, My, w_m, h_m, L_m,
                                           "file", "Rect", sn_r, "Batch")

                self._save(r)
                saved += 1
            except Exception as e:
                print(f"  Row {row_idx}: error — {e}")
                errors += 1

        self.conn.commit()
        print(f"  ✔ {saved} rows processed"
              + (f"  ({errors} errors — see above)" if errors else "") + ".")

    def action_view(self):
        df = pd.read_sql_query("SELECT * FROM results", self.conn)
        if df.empty: print("  No results."); return
        print(f"\n  Columns: {', '.join(df.columns)}")
        raw = input("  Columns to show (Enter=all): ").strip()
        if raw:
            cols = [c.strip() for c in raw.replace(";",",").split(",") if c.strip()]
            bad  = [c for c in cols if c not in df.columns]
            if bad: print(f"  Unknown: {bad}"); return
            df = df[cols]
        print(f"\n  Showing {min(len(df),30)} of {len(df)} rows\n")
        print(df.head(30).to_string(index=False))

    def action_analyse_db(self):
        df = pd.read_sql_query("SELECT * FROM results", self.conn)
        if df.empty: print("  No results."); return
        self._hdr("Database Analysis")
        print(f"  Total records : {len(df)}")
        print(f"  Materials     : {', '.join(df['material'].unique())}")
        print(f"  Categories    : {', '.join(df['category'].unique())}")

        print(f"\n  Status breakdown:")
        for s in ["SAFE","OVER-DESIGNED","OVER-STRESSED","DANGEROUS"]:
            n = len(df[df["status"]==s])
            bar = "█"*n + "░"*max(0,30-n)
            print(f"    {s:<15}: {n:>4}  {bar}")

        print(f"\n  Slenderness (KL/r):")
        print(f"    Min  = {df['KL_r'].min():.1f}  |  Max = {df['KL_r'].max():.1f}"
              f"  |  Mean = {df['KL_r'].mean():.1f}")
        ns = len(df[df["too_slender"]==1])
        if ns: print(f"  ⚠  {ns} record(s) flagged too slender.")

        print(f"\n  Utilisation ratio:")
        print(f"    Min={df['utilisation'].min():.4f}  "
              f"Max={df['utilisation'].max():.4f}  "
              f"Mean={df['utilisation'].mean():.4f}")

        safe_df = df[df["status"]=="SAFE"]
        if not safe_df.empty:
            best = safe_df.loc[safe_df["utilisation"].idxmax()]
            print(f"\n  ✅ Most Efficient SAFE:")
            print(f"     {best['material']}  |  {best['section_name']}"
                  f"  |  KL/r={best['KL_r']:.1f}  |  U={best['utilisation']:.4f}")

        danger = df[df["status"]=="DANGEROUS"]
        if not danger.empty:
            worst = danger.loc[danger["utilisation"].idxmax()]
            print(f"\n  🚨 Most Dangerous:")
            print(f"     {worst['material']}  |  {worst['section_name']}"
                  f"  |  KL/r={worst['KL_r']:.1f}  |  U={worst['utilisation']:.4f}")

    def action_plot(self):
        df = pd.read_sql_query("SELECT * FROM results", self.conn)
        if df.empty: print("  No results."); return
        path = os.path.join(self.reports_dir, f"dashboard_{self._ts()}.png")
        Reporter.plot_dashboard(df, self.su["label"], path)
        print(f"  ✔ Dashboard saved → {path}")

    def action_export_report(self):
        df = pd.read_sql_query("SELECT * FROM results", self.conn)
        if df.empty: print("  No results."); return
        path = os.path.join(self.reports_dir, f"report_{self._ts()}.txt")
        with open(path, "w", encoding="utf-8") as f:
            f.write("="*72 + "\n")
            f.write("  COLUMN ANALYSIS TOOL v6.0  —  Engineering Report\n")
            f.write(f"  Generated : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write("  Codes: AISC 360-22 LRFD/ASD | ACI 318-19 | NDS 2018 | ASCE 7-22\n")
            f.write("="*72 + "\n\n")
            f.write(f"  Total records  : {len(df)}\n")
            f.write(f"  Materials      : {', '.join(df['material'].unique())}\n")
            f.write(f"  Categories     : {', '.join(df['category'].unique())}\n\n")
            for s in ["SAFE","OVER-DESIGNED","OVER-STRESSED","DANGEROUS"]:
                f.write(f"  {s:<15} : {len(df[df['status']==s])}\n")
            f.write("\n  Slenderness:\n")
            f.write(f"    Min={df['KL_r'].min():.1f}  Max={df['KL_r'].max():.1f}"
                    f"  Mean={df['KL_r'].mean():.1f}\n\n")
            safe_df = df[df["status"]=="SAFE"]
            if not safe_df.empty:
                best = safe_df.loc[safe_df["utilisation"].idxmax()]
                f.write(f"  Best SAFE:\n    {best['material']}  "
                        f"{best['section_name']}  U={best['utilisation']:.4f}\n\n")
            f.write("="*72 + "\n  FULL RESULTS\n" + "="*72 + "\n")
            f.write(df.to_string(index=False))
        print(f"  ✔ Report → {path}")

    def action_export_csv(self):
        df = pd.read_sql_query("SELECT * FROM results", self.conn)
        if df.empty: print("  No results."); return
        path = os.path.join(self.reports_dir, f"results_{self._ts()}.csv")
        df.to_csv(path, index=False)
        print(f"  ✔ CSV → {path}")

    def action_clear(self):
        if input("  Type YES to delete all records: ").strip().upper() == "YES":
            self.cur.execute("DELETE FROM results")
            self.conn.commit()
            print("  Cleared.")

    def action_guide(self):
        self._hdr("Engineering Quick Reference  —  v3.0")
        print("""
  STEEL  (AISC ASD 9th Ed.)
  ─────────────────────────────────────────────────────────────────
  Cc = π√(2E/Fy)     — critical slenderness (A36≈126, A572≈107)
  KL/r < Cc  → Inelastic (Johnson parabolic):
    Fa = Fy[1-(KL/r)²/(2Cc²)] / [5/3 + 3(KL/r)/(8Cc) - (KL/r)³/(8Cc³)]
  KL/r ≥ Cc  → Elastic (Euler):
    Fa = 12π²E / [23(KL/r)²]
  Combined (H1-1a if fa/Fa≥0.15):
    fa/Fa + fbx/Fbx + fby/Fby ≤ 1.0
  Fb (compact, braced) = 0.66Fy  (AISC F1-1)

  CONCRETE  (ACI 318-19) — P-M Diagram (Strain Compatibility)
  ─────────────────────────────────────────────────────────────────
  ε_cu = 0.003  (ACI 22.2.2.1)
  β₁   = 0.85 − 0.05(f'c−28)/7  clamped [0.65, 0.85]
  Neutral axis sweep: for each c → a=β₁c → Cc=0.85f'ca·b
    εsi = ε_cu(c−di)/c  → fsi = Es·εsi clamped ±fy
    Pn  = Cc + ΣAsi(fsi − 0.85f'c [if in block])
    Mn  = Cc(h/2−a/2) + ΣAsi·fsi·(h/2−di)
  φ varies:  0.65 (tied compression) → 0.90 (tension control)
  φPn_max = φ×0.80×[0.85f'c(Ag−Ast)+fy·Ast]  (tied, ACI 22.4.2.1)

  MOMENT MAGNIFICATION  (ACI 318-19 §6.6.4) — Non-sway
  ─────────────────────────────────────────────────────────────────
  EI_eff = 0.4EcIg / (1+βdns)    (ACI 6.6.4.4.4)
  Pc     = π²EI_eff / (KL)²
  Cm     = 0.6 − 0.4(M1/M2) ≥ 0.4
  δns    = Cm / [1 − Pu/(0.75Pc)] ≥ 1.0
  Mc     = δns × M2    ← use this moment for P-M diagram check

  MINIMUM ECCENTRICITY  (ACI 318-19 §6.6.4.5.4)
  ─────────────────────────────────────────────────────────────────
  e_min = (15 + 0.03h) mm   (h = column depth in mm)
  Mu_min = Pu × e_min  → if Mc < Mu_min, use Mu_min

  WOOD  (NDS 2018 §3.7)
  ─────────────────────────────────────────────────────────────────
  FcE = 0.822 E'min / (le/d)²
  Cp  = [(1+ratio)/(2c)] − √{[(1+ratio)/(2c)]² − ratio/c}
  c   = 0.8 sawn lumber,  0.9 glulam
  le/d ≤ 50  (NDS hard limit)
  Beam-column (NDS 3.9.2):
    (fc/Fc')² + fbx/[Fbx'(1−fc/FcEx)] ≤ 1.0

  ASCE 7-22 WIND  (§26.10 SI form)
  ─────────────────────────────────────────────────────────────────
  qz = 0.613 × Kz × Kzt × Ke × V²   [Pa,  V in m/s]
  F  = qz × G × Cf × A_exposed
  G  = 0.85 (rigid),  Cf = 2.0 (conservative)
  Kz = 2.41 × (z/zg)^(2/α)
    Exposure B: α=7.0, zg=365.76m
    Exposure C: α=9.5, zg=274.32m
    Exposure D: α=11.5,zg=213.36m

  BIAXIAL BENDING — BRESLER LOAD CONTOUR  (ACI 318-19 R22.4.2)  ← NEW v4.0
  ─────────────────────────────────────────────────────────────────
  Build uniaxial P-M diagrams about both axes.
  At given Pu: read φMnx (x-diagram) and φMny (y-diagram).
  Load Contour (Furlong 1961):
    UC = (|Mux|/φMnx)^1.24 + (|Muy|/φMny)^1.24 ≤ 1.0
  Reciprocal Load (Bresler 1960):
    1/φPn_biax = 1/φPnx + 1/φPny − 1/φPn0
  Governing UC = max(contour UC, reciprocal UC)

  SWAY MOMENT MAGNIFICATION  (ACI 318-19 §6.6.4.6)  ← NEW v4.0
  ─────────────────────────────────────────────────────────────────
  Applied to frames with lateral loads (wind / seismic).
  EI_eff_s = 0.4EcIg / (1+βds)     βds≈0 for wind/seismic
  Pc       = π²EI_eff_s / (KL)²
  δs       = 1 / (1 − ΣPu/0.75ΣPc) ≥ 1.0
  If δs > 2.5 → second-order analysis required (ACI 6.6.4.6.2)
  Combined:  Mc = δns×Mns + δs×Ms

  GOVERNING LOAD COMBINATION  (v4.0 Bug 2 fix)
  ─────────────────────────────────────────────────────────────────
  ALL combinations are run through the P-M check.
  Governing = combination with highest utilisation UC on P-M diagram.
  (NOT the combination with highest Pu — that is incorrect for P-M design.)

  STATUS CLASSIFICATION
  ─────────────────────────────────────────────────────────────────
  UC > 1.0          → 🚨 DANGEROUS      — redesign immediately
  0.90 < UC ≤ 1.0   → ⚠️  OVER-STRESSED  — within 10% of limit
  0.40 ≤ UC ≤ 0.90  → ✅ SAFE           — acceptable
  UC < 0.40         → 🔵 OVER-DESIGNED  — uneconomical section
        """)

    # ══════════════════════════════════════════════════════════════════════
    #  MAIN LOOP
    # ══════════════════════════════════════════════════════════════════════

    def run(self):
        print("\n" + "═"*70)
        print("  COLUMN ANALYSIS & PARAMETER STUDY TOOL  —  v6.0")
        print("  AISC 360-22 LRFD/ASD  |  ACI 318-19  |  NDS 2018  |  ASCE 7-22")
        print("═"*70)

        menu = {
            "1":  ("Set Units",                          self.menu_units),
            "2":  ("Single Column Analysis  (full)",     self.action_single_analysis),
            "3":  ("Wind Load → Column Check  (ASCE 7-22)", self.action_wind_then_column),
            "4":  ("Parameter Study  (multiple combos)", self.action_parameter_study),
            "5":  ("Batch Run from CSV / Excel",         self.action_batch_file),
            "6":  ("View Results",                       self.action_view),
            "7":  ("Analyse Results  (statistics)",      self.action_analyse_db),
            "8":  ("Plot Dashboard  (4-chart)",          self.action_plot),
            "9":  ("Export Report  (.txt)",              self.action_export_report),
            "10": ("Export CSV",                         self.action_export_csv),
            "11": ("Clear All Results",                  self.action_clear),
            "12": ("Engineering Quick Reference Guide",  self.action_guide),
            "13": ("Exit",                               None),
        }

        while True:
            print("\n  ── Main Menu " + "─"*56)
            for k, (label, _) in menu.items():
                print(f"   {k:>2}. {label}")
            print("  " + "─"*68)

            ch = input("  Choice: ").strip()
            if ch == "13":
                self.close()
                print("\n  Goodbye.\n")
                break
            if ch in menu:
                try:
                    menu[ch][1]()
                except KeyboardInterrupt:
                    print("\n  (Cancelled)")
            else:
                print("  Invalid choice.")

    def __str__(self):
        return "Column Analysis Tool v6.0 — AISC 360-22/ACI 318-19/NDS 2018/ASCE 7-22"


# ══════════════════════════════════════════════════════════════════════════════
if __name__ == "__main__":
    tool = ColumnTool()
    tool.run()
