"""
app.py — RC Column Design Tool (MVP)
ACI 318-19 | Preliminary Design Use Only

Run with:  streamlit run app.py
"""

import math
import streamlit as st
import plotly.graph_objects as go
import numpy as np

from core.materials import (
    CONCRETE_PRESETS, REBAR_GRADES, concrete_modulus, beta1
)
from core.section import (
    rebar_area, rect_rebar_layers, circ_rebar_layers,
    section_properties_rect, section_properties_circ
)
from core.pm_interaction import pm_diagram_rect, pm_diagram_circ
from core.checks import (
    utilisation_ratio, biaxial_moment, check_biaxial,
    moment_magnification, min_eccentricity_moment,
    check_rho, classify
)

# ─────────────────────────────────────────────────────────────────────────────
# PAGE CONFIG
# ─────────────────────────────────────────────────────────────────────────────

st.set_page_config(
    page_title="RC Column Design Tool",
    page_icon="🏗️",
    layout="wide",
)

# ─────────────────────────────────────────────────────────────────────────────
# HEADER & DISCLAIMER
# ─────────────────────────────────────────────────────────────────────────────

st.title("🏗️ RC Column Design Tool")
st.caption("ACI 318-19 | P-M Interaction Diagram | Preliminary Design")

st.warning(
    "⚠️ **Engineering Disclaimer:** This tool is for **preliminary design and "
    "educational purposes only**. Results must be verified by a licensed "
    "structural engineer before use in any construction project.",
    icon="⚠️"
)

st.divider()

# ─────────────────────────────────────────────────────────────────────────────
# SIDEBAR — INPUTS
# ─────────────────────────────────────────────────────────────────────────────

with st.sidebar:
    st.header("📐 Column Inputs")

    # ── Section Shape ─────────────────────────────────────────────────────────
    st.subheader("1. Section Shape")
    shape = st.radio("Column shape", ["Rectangular", "Circular"], horizontal=True)
    spiral = (shape == "Circular")

    if shape == "Rectangular":
        col1, col2 = st.columns(2)
        b_mm = col1.number_input("Width b (mm)", 200, 2000, 400, step=25)
        h_mm = col2.number_input("Depth h (mm)", 200, 2000, 500, step=25)
        D_mm = None
    else:
        D_mm = st.number_input("Diameter D (mm)", 300, 3000, 500, step=25)
        b_mm = h_mm = D_mm

    # ── Materials ─────────────────────────────────────────────────────────────
    st.subheader("2. Materials")
    fc_label = st.selectbox("Concrete f'c", list(CONCRETE_PRESETS.keys()), index=1)
    fc_mpa   = CONCRETE_PRESETS[fc_label]

    fy_label = st.selectbox("Rebar grade fy", list(REBAR_GRADES.keys()), index=1)
    fy_mpa   = REBAR_GRADES[fy_label]

    # ── Reinforcement ─────────────────────────────────────────────────────────
    st.subheader("3. Reinforcement")
    bar_sizes   = ["#3","#4","#5","#6","#7","#8","#9","#10","#11"]
    bar_label   = st.selectbox("Bar size", bar_sizes, index=4)   # default #7
    bar_area_mm2= rebar_area(bar_label)
    st.caption(f"Bar area = {bar_area_mm2:.0f} mm²")

    n_bars  = st.number_input("Total number of bars", 4, 64, 8, step=2)
    cover   = st.number_input("Clear cover (mm)", 25, 75, 40, step=5)

    # ── Applied Loads ─────────────────────────────────────────────────────────
    st.subheader("4. Factored Loads")
    st.caption("User must calculate load combinations externally (ASCE 7 / local code).")
    Pu  = st.number_input("Pu — axial load (kN)", 0.0, 100_000.0, 1500.0, step=50.0)
    Mux = st.number_input("Mux — moment x-axis (kN·m)", 0.0, 10_000.0, 150.0, step=10.0)
    Muy = st.number_input("Muy — moment y-axis (kN·m)", 0.0, 10_000.0, 0.0, step=10.0)

    # ── Slenderness ───────────────────────────────────────────────────────────
    st.subheader("5. Slenderness (optional)")
    st.caption("⚠️ Slenderness effects simplified — preliminary check only.")
    use_slender = st.checkbox("Apply moment magnification (ACI §6.6.4.5)", value=False)
    if use_slender:
        K_eff = st.number_input("Effective length factor K", 0.5, 2.5, 1.0, step=0.1)
        L_col = st.number_input("Unsupported column length L (m)", 1.0, 30.0, 4.0, step=0.5)
        betadns = st.slider("βdns — sustained load ratio", 0.0, 1.0, 0.6, step=0.1)
    else:
        K_eff = 1.0; L_col = 4.0; betadns = 0.6

    run = st.button("▶  Run Analysis", type="primary", use_container_width=True)

# ─────────────────────────────────────────────────────────────────────────────
# MAIN — RUN ANALYSIS
# ─────────────────────────────────────────────────────────────────────────────

# ─────────────────────────────────────────────────────────────────────────────
# HELPER FUNCTIONS  (defined before main block)
# ─────────────────────────────────────────────────────────────────────────────

def _build_pm_plot(diagram, Pu_kN, Mu_kNm, uc_result, status, colour):
    """Build the Plotly P-M interaction diagram."""
    phiPn = diagram["phiPn_kN"]
    phiMn = diagram["phiMn_kNm"]

    fig = go.Figure()

    fig.add_trace(go.Scatter(
        x=phiMn, y=phiPn,
        mode="lines",
        name="φPn–φMn Envelope",
        line=dict(color="#2c3e50", width=2.5),
        fill="tozeroy",
        fillcolor="rgba(52,73,94,0.08)",
    ))

    point_colour = colour
    fig.add_trace(go.Scatter(
        x=[Mu_kNm], y=[Pu_kN],
        mode="markers+text",
        name="Applied (Pu, Mu)",
        marker=dict(size=14, color=point_colour,
                    line=dict(color="white", width=2)),
        text=[f"  ({Pu_kN:.0f} kN, {Mu_kNm:.1f} kN·m)"],
        textposition="middle right",
        textfont=dict(size=11),
    ))

    P_cap = uc_result.get("P_cap_kN", 0)
    M_cap = uc_result.get("M_cap_kNm", 0)
    if M_cap > 0:
        fig.add_trace(go.Scatter(
            x=[0, M_cap], y=[0, P_cap],
            mode="lines",
            name="Radial line",
            line=dict(color="grey", width=1, dash="dot"),
            showlegend=False,
        ))
        fig.add_trace(go.Scatter(
            x=[M_cap], y=[P_cap],
            mode="markers",
            name="Capacity at same P/M ratio",
            marker=dict(size=10, color="#7f8c8d",
                        symbol="x", line=dict(color="white", width=1)),
        ))

    fig.update_layout(
        xaxis_title="φMn (kN·m)",
        yaxis_title="φPn (kN)",
        legend=dict(x=0.01, y=0.01, bgcolor="rgba(255,255,255,0.7)"),
        margin=dict(l=10, r=10, t=30, b=10),
        height=480,
        plot_bgcolor="#f8f9fa",
        paper_bgcolor="white",
        xaxis=dict(gridcolor="#dfe6e9", zeroline=True, zerolinecolor="#bdc3c7"),
        yaxis=dict(gridcolor="#dfe6e9", zeroline=True, zerolinecolor="#bdc3c7"),
    )
    return fig


def _show_summary(shape, dim_label, fc_mpa, fy_mpa, bar_label,
                  n_bars, props, Pu, Mux, Muy, Mux_design,
                  Mu_min_x, e_min_mm, Mu_resultant,
                  UC, uc_result, diagram, rho_check,
                  mag_result, use_slender, K_eff, L_col):

    st.markdown("**Section**")
    st.write(f"Shape: {shape}")
    st.write(f"Dims: {dim_label}")
    st.write(f"f'c = {fc_mpa} MPa,  fy = {fy_mpa} MPa")
    st.write(f"Bars: {n_bars} × {bar_label} ({props['Ast_mm2']:.0f} mm²)")

    st.divider()
    st.markdown("**Reinforcement**")
    for note in rho_check["notes"]:
        icon = "✅" if rho_check["ok"] else "⚠️"
        st.write(f"{icon} {note}")

    st.divider()
    st.markdown("**Applied Loads**")
    st.write(f"Pu = {Pu:.1f} kN")
    st.write(f"Mux = {Mux:.1f} kN·m")
    if Muy > 0:
        st.write(f"Muy = {Muy:.1f} kN·m")
    st.write(f"e_min = {e_min_mm:.1f} mm  →  Mu_min = {Mu_min_x:.1f} kN·m")

    if use_slender and mag_result:
        st.divider()
        st.markdown("**Slenderness (non-sway)**")
        st.write(f"KL = {K_eff} × {L_col} = {K_eff*L_col:.2f} m")
        st.write(f"δns = {mag_result['delta_ns']:.3f}")
        st.write(f"Cm = {mag_result['Cm']:.3f}")
        st.write(f"Pc = {mag_result['Pc_kN']:.1f} kN")
        st.write(f"Mc = {mag_result['Mc_kNm']:.1f} kN·m")

    if Muy > 0:
        st.divider()
        st.markdown("**Biaxial**")
        st.write(f"Mu_resultant = {Mu_resultant:.1f} kN·m")
        st.caption("SRSS method — conservative preliminary estimate")

    st.divider()
    st.markdown("**Capacities**")
    st.write(f"φPn_max = {diagram['phiPn_max_kN']:.0f} kN")
    st.write(f"φMn_max = {diagram['phiMn_max_kNm']:.1f} kN·m")
    st.write(f"φPn at demand = {uc_result['P_cap_kN']:.0f} kN")
    st.write(f"φMn at demand = {uc_result['M_cap_kNm']:.1f} kN·m")
    st.write(f"**UC = {UC:.3f}**")


def _build_report(shape, dim_label, fc_mpa, fy_mpa, bar_label, n_bars,
                  props, Pu, Mux, Muy, Mux_design, Mu_resultant,
                  UC, status, diagram, rho_check, mag_result, use_slender,
                  K_eff, L_col, e_min_mm, Mu_min_x):
    sep = "=" * 64
    lines = [
        sep,
        "  RC COLUMN DESIGN REPORT",
        "  ACI 318-19 — Preliminary Design Tool",
        "  FOR PRELIMINARY USE ONLY. Verify with licensed engineer.",
        sep,
        "",
        "  SECTION",
        f"    Shape       : {shape}",
        f"    Dimensions  : {dim_label}",
        f"    f'c         : {fc_mpa} MPa",
        f"    fy          : {fy_mpa} MPa",
        f"    Bars        : {n_bars} × {bar_label}",
        f"    Ast         : {props['Ast_mm2']:.0f} mm²",
        f"    rho_g       : {props['rho']*100:.2f}%",
        "",
        "  REINFORCEMENT CHECK  (ACI 10.6.1.1)",
    ]
    for note in rho_check["notes"]:
        lines.append(f"    {'OK' if rho_check['ok'] else 'WARN'}: {note}")

    lines += [
        "",
        "  APPLIED LOADS",
        f"    Pu          : {Pu:.1f} kN",
        f"    Mux         : {Mux:.1f} kN·m",
        f"    Muy         : {Muy:.1f} kN·m",
        f"    e_min       : {e_min_mm:.1f} mm  (ACI 6.6.4.5.4)",
        f"    Mu_min      : {Mu_min_x:.1f} kN·m",
    ]

    if use_slender and mag_result:
        lines += [
            "",
            "  SLENDERNESS  (ACI 6.6.4.5, non-sway, simplified)",
            f"    KL          : {K_eff} x {L_col} = {K_eff*L_col:.2f} m",
            f"    delta_ns    : {mag_result['delta_ns']:.3f}",
            f"    Cm          : {mag_result['Cm']:.3f}",
            f"    Pc          : {mag_result['Pc_kN']:.1f} kN",
            f"    Mc          : {mag_result['Mc_kNm']:.1f} kN·m",
        ]

    lines += [
        "",
        "  BIAXIAL",
        f"    Mu_resultant: {Mu_resultant:.1f} kN·m  (SRSS)",
        "",
        "  CAPACITIES",
        f"    phiPn_max   : {diagram['phiPn_max_kN']:.0f} kN",
        f"    phiMn_max   : {diagram['phiMn_max_kNm']:.1f} kN·m",
        "",
        "  RESULT",
        f"    UC          : {UC:.4f}",
        f"    STATUS      : {status}",
        "",
        sep,
        "  Shabir Ahmad | RC Column Design Tool v1.0 | ACI 318-19",
        sep,
    ]
    return "\n".join(lines)


# ─────────────────────────────────────────────────────────────────────────────
# MAIN RUN BLOCK
# ─────────────────────────────────────────────────────────────────────────────

if run:
    # ── Build rebar layers ────────────────────────────────────────────────────
    if shape == "Rectangular":
        layers_mm = rect_rebar_layers(b_mm, h_mm, n_bars, bar_area_mm2, cover)
        props     = section_properties_rect(b_mm, h_mm, layers_mm)
        diagram   = pm_diagram_rect(fc_mpa, fy_mpa, b_mm, h_mm,
                                    layers_mm, spiral=False)
        Ec_mpa    = concrete_modulus(fc_mpa)
        Ig_mm4    = props["Ig_mm4"]
        dim_label = f"{b_mm} × {h_mm} mm"
    else:
        layers_mm = circ_rebar_layers(D_mm, n_bars, bar_area_mm2, cover)
        props     = section_properties_circ(D_mm, layers_mm)
        diagram   = pm_diagram_circ(fc_mpa, fy_mpa, D_mm,
                                    layers_mm, spiral=True)
        Ec_mpa    = concrete_modulus(fc_mpa)
        Ig_mm4    = props["Ig_mm4"]
        dim_label = f"D = {D_mm} mm"

    # ── Reinforcement ratio check ─────────────────────────────────────────────
    rho_check = check_rho(props["rho"])

    # ── Minimum eccentricity ──────────────────────────────────────────────────
    h_check   = h_mm if shape == "Rectangular" else D_mm
    Mu_min_x, e_min_mm = min_eccentricity_moment(Pu, h_check)
    Mux_design = max(abs(Mux), Mu_min_x)

    # ── Moment magnification (if requested) ───────────────────────────────────
    mag_result = None
    if use_slender:
        KL_m      = K_eff * L_col
        mag_result = moment_magnification(
            Pu, Mux_design, KL_m, Ec_mpa, Ig_mm4,
            M1_kNm=None, betadns=betadns
        )
        Mux_design = mag_result["Mc_kNm"]

    # ── Biaxial resultant ─────────────────────────────────────────────────────
    Mu_resultant = biaxial_moment(Mux_design, Muy, shape=shape.lower())

    # ── Utilisation ratio ─────────────────────────────────────────────────────
    uc_result = utilisation_ratio(Pu, Mu_resultant, diagram)
    UC        = uc_result["UC"]
    status, colour = classify(UC)

    # ─────────────────────────────────────────────────────────────────────────
    # RESULTS LAYOUT
    # ─────────────────────────────────────────────────────────────────────────

    # ── KPI cards ─────────────────────────────────────────────────────────────
    k1, k2, k3, k4 = st.columns(4)
    k1.metric("Utilisation Ratio UC", f"{UC:.3f}")
    k2.metric("φPn max", f"{diagram['phiPn_max_kN']:.0f} kN")
    k3.metric("φMn max", f"{diagram['phiMn_max_kNm']:.1f} kN·m")
    k4.metric("ρg (steel ratio)", f"{props['rho']*100:.2f}%")

    # ── Status banner ─────────────────────────────────────────────────────────
    st.markdown(
        f"<div style='background:{colour};padding:18px;border-radius:10px;"
        f"text-align:center;font-size:1.5rem;font-weight:bold;color:white;'>"
        f"{status}  |  UC = {UC:.3f}</div>",
        unsafe_allow_html=True
    )
    st.write("")

    # ── Two-column layout: plot + summary ─────────────────────────────────────
    col_plot, col_sum = st.columns([2, 1])

    with col_plot:
        st.subheader("P-M Interaction Diagram")
        fig = _build_pm_plot(diagram, Pu, Mu_resultant, uc_result, status, colour)
        st.plotly_chart(fig, use_container_width=True)

    with col_sum:
        st.subheader("Design Summary")
        _show_summary(
            shape, dim_label, fc_mpa, fy_mpa, bar_label,
            n_bars, props, Pu, Mux, Muy, Mux_design,
            Mu_min_x, e_min_mm, Mu_resultant,
            UC, uc_result, diagram, rho_check,
            mag_result, use_slender,
            K_eff if use_slender else None,
            L_col if use_slender else None,
        )

    # ── Downloadable report ────────────────────────────────────────────────────
    st.divider()
    report_txt = _build_report(
        shape, dim_label, fc_mpa, fy_mpa, bar_label, n_bars, props,
        Pu, Mux, Muy, Mux_design, Mu_resultant, UC, status, diagram,
        rho_check, mag_result, use_slender,
        K_eff if use_slender else None,
        L_col if use_slender else None,
        e_min_mm, Mu_min_x,
    )
    st.download_button(
        "📄 Download Design Summary (.txt)",
        data=report_txt,
        file_name="rc_column_design.txt",
        mime="text/plain",
        use_container_width=False,
    )

else:
    st.info("👈 Enter column parameters in the sidebar, then click **Run Analysis**.")


# ─────────────────────────────────────────────────────────────────────────────
# HELPER FUNCTIONS
# ─────────────────────────────────────────────────────────────────────────────

