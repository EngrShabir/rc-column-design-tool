"""
app.py — RC Column Design Tool (MVP)
ACI 318-19 | Preliminary Design Use Only

Run with:  streamlit run app.py
"""

import math
import io
import streamlit as st
import plotly.graph_objects as go
import numpy as np

from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, HRFlowable
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib import colors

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
# LOAD EXAMPLE — session_state pre-fill (must run before sidebar widgets)
# ─────────────────────────────────────────────────────────────────────────────

if st.session_state.get("_load_ex"):
    st.session_state["_load_ex"] = False
    st.session_state["inp_shape"]  = "Rectangular"
    st.session_state["inp_b"]      = 400
    st.session_state["inp_h"]      = 500
    st.session_state["inp_fc"]     = "28 MPa (4000 psi)"
    st.session_state["inp_fy"]     = "Grade 60 — 414 MPa"
    st.session_state["inp_bar"]    = "#7"
    st.session_state["inp_n_bars"] = 8
    st.session_state["inp_cover"]  = 40
    st.session_state["inp_Pu"]     = 1500.0
    st.session_state["inp_Mux"]    = 150.0
    st.session_state["inp_Muy"]    = 80.0

# ─────────────────────────────────────────────────────────────────────────────
# SIDEBAR — INPUTS
# ─────────────────────────────────────────────────────────────────────────────

with st.sidebar:
    st.header("📐 Column Inputs")

    # ── Section Shape ─────────────────────────────────────────────────────────
    st.subheader("1. Section Shape")
    shape = st.radio("Column shape", ["Rectangular", "Circular"],
                     horizontal=True, key="inp_shape")
    spiral = (shape == "Circular")

    if shape == "Rectangular":
        col1, col2 = st.columns(2)
        b_mm = col1.number_input("Width b (mm)", 200, 2000, 400, step=25, key="inp_b")
        h_mm = col2.number_input("Depth h (mm)", 200, 2000, 500, step=25, key="inp_h")
        D_mm = None
    else:
        D_mm = st.number_input("Diameter D (mm)", 300, 3000, 500, step=25, key="inp_D")
        b_mm = h_mm = D_mm

    # ── Materials ─────────────────────────────────────────────────────────────
    st.subheader("2. Materials")
    fc_label = st.selectbox("Concrete f'c", list(CONCRETE_PRESETS.keys()), index=1,
                            key="inp_fc")
    fc_mpa   = CONCRETE_PRESETS[fc_label]

    fy_label = st.selectbox("Rebar grade fy", list(REBAR_GRADES.keys()), index=1,
                            key="inp_fy")
    fy_mpa   = REBAR_GRADES[fy_label]

    # ── Reinforcement ─────────────────────────────────────────────────────────
    st.subheader("3. Reinforcement")
    bar_sizes   = ["#3","#4","#5","#6","#7","#8","#9","#10","#11"]
    bar_label   = st.selectbox("Bar size", bar_sizes, index=4, key="inp_bar")
    bar_area_mm2= rebar_area(bar_label)
    st.caption(f"Bar area = {bar_area_mm2:.0f} mm²")

    n_bars  = st.number_input("Total number of bars", 4, 64, 8, step=2, key="inp_n_bars")
    cover   = st.number_input("Clear cover (mm)", 25, 75, 40, step=5, key="inp_cover")

    # ── Applied Loads ─────────────────────────────────────────────────────────
    st.subheader("4. Factored Loads")
    st.caption("User must calculate load combinations externally (ASCE 7 / local code).")
    Pu  = st.number_input("Pu — axial load (kN)", 0.0, 100_000.0, 1500.0, step=50.0, key="inp_Pu")
    Mux = st.number_input("Mux — moment x-axis (kN·m)", 0.0, 10_000.0, 150.0, step=10.0, key="inp_Mux")
    Muy = st.number_input("Muy — moment y-axis (kN·m)", 0.0, 10_000.0, 0.0, step=10.0, key="inp_Muy")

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

    st.divider()
    if st.button("📋 Load Example", use_container_width=True):
        st.session_state["_load_ex"] = True
        st.rerun()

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
                  n_bars, props, Pu, Mux, Muy, Mux_design, Muy_design,
                  Mu_min_x, e_min_mm, Mu_resultant,
                  UC, uc_result, diagram, rho_check,
                  mag_result, use_slender, K_eff, L_col,
                  biaxial_result=None):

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
        st.write(f"Mux (design) = {Mux_design:.1f} kN·m")
        st.write(f"Muy (design) = {Muy_design:.1f} kN·m")
        st.write(f"Mu_resultant (SRSS) = {Mu_resultant:.1f} kN·m")
        if biaxial_result is not None and shape == "Rectangular":
            bx_uc    = biaxial_result["UC_biax"]
            uni_uc   = uc_result["UC"]
            governs  = "Bresler" if bx_uc >= uni_uc else "SRSS"
            st.write(f"φMnx at Pu = {biaxial_result['phiMnx']:.1f} kN·m")
            st.write(f"φMny at Pu = {biaxial_result['phiMny']:.1f} kN·m")
            st.write(f"Biaxial UC = {bx_uc:.3f}  ({biaxial_result['method']})")
            st.write(f"Uniaxial UC = {uni_uc:.3f}  (SRSS)")
            st.write(f"**Governing UC = {UC:.3f}** ({governs} governs)")
        else:
            st.caption("SRSS method — circular column, exact")

    st.divider()
    st.markdown("**Capacities**")
    st.write(f"φPn_max = {diagram['phiPn_max_kN']:.0f} kN")
    st.write(f"φMn_max = {diagram['phiMn_max_kNm']:.1f} kN·m")
    st.write(f"φPn at demand = {uc_result['P_cap_kN']:.0f} kN")
    st.write(f"φMn at demand = {uc_result['M_cap_kNm']:.1f} kN·m")
    st.write(f"**Governing UC = {UC:.3f}**")


def _build_report(shape, dim_label, fc_mpa, fy_mpa, bar_label, n_bars,
                  props, Pu, Mux, Muy, Mux_design, Muy_design, Mu_resultant,
                  UC, status, diagram, rho_check, mag_result, use_slender,
                  K_eff, L_col, e_min_mm, Mu_min_x,
                  biaxial_result=None):
    """Generate a PDF design report and return bytes."""
    buf = io.BytesIO()
    doc = SimpleDocTemplate(
        buf, pagesize=A4,
        leftMargin=20*mm, rightMargin=20*mm,
        topMargin=20*mm, bottomMargin=20*mm,
    )

    styles = getSampleStyleSheet()
    title_style  = ParagraphStyle("title",  parent=styles["Title"],
                                  fontSize=16, spaceAfter=4)
    h2_style     = ParagraphStyle("h2",     parent=styles["Heading2"],
                                  fontSize=11, spaceBefore=8, spaceAfter=2)
    body_style   = ParagraphStyle("body",   parent=styles["Normal"],
                                  fontSize=9,  spaceAfter=2, leading=13)
    warn_style   = ParagraphStyle("warn",   parent=styles["Normal"],
                                  fontSize=8,  textColor=colors.red,
                                  spaceAfter=4)

    story = []

    story.append(Paragraph("RC Column Design Report", title_style))
    story.append(Paragraph("ACI 318-19 — Preliminary Design Tool", styles["Normal"]))
    story.append(Spacer(1, 4*mm))
    story.append(Paragraph(
        "FOR PRELIMINARY USE ONLY. Results must be verified by a licensed structural engineer.",
        warn_style))
    story.append(HRFlowable(width="100%", thickness=1, color=colors.black))
    story.append(Spacer(1, 3*mm))

    # Section
    story.append(Paragraph("Section", h2_style))
    story.append(Paragraph(f"Shape: {shape}", body_style))
    story.append(Paragraph(f"Dimensions: {dim_label}", body_style))
    story.append(Paragraph(f"f'c = {fc_mpa} MPa", body_style))
    story.append(Paragraph(f"fy = {fy_mpa} MPa", body_style))
    story.append(Paragraph(f"Bars: {n_bars} × {bar_label}", body_style))
    story.append(Paragraph(f"Ast = {props['Ast_mm2']:.0f} mm²", body_style))
    story.append(Paragraph(f"ρg = {props['rho']*100:.2f}%", body_style))

    # Reinforcement check
    story.append(Paragraph("Reinforcement Check (ACI §10.6.1.1)", h2_style))
    for note in rho_check["notes"]:
        tag = "OK" if rho_check["ok"] else "WARN"
        story.append(Paragraph(f"{tag}: {note}", body_style))

    # Applied loads
    story.append(Paragraph("Applied Loads", h2_style))
    story.append(Paragraph(f"Pu = {Pu:.1f} kN", body_style))
    story.append(Paragraph(f"Mux = {Mux:.1f} kN·m", body_style))
    story.append(Paragraph(f"Muy = {Muy:.1f} kN·m", body_style))
    story.append(Paragraph(f"e_min = {e_min_mm:.1f} mm  (ACI §6.6.4.5.4)", body_style))
    story.append(Paragraph(f"Mu_min = {Mu_min_x:.1f} kN·m", body_style))

    # Slenderness
    if use_slender and mag_result:
        story.append(Paragraph("Slenderness (ACI §6.6.4.5, non-sway)", h2_style))
        story.append(Paragraph(
            f"KL = {K_eff} × {L_col} = {K_eff*L_col:.2f} m", body_style))
        story.append(Paragraph(f"δns = {mag_result['delta_ns']:.3f}", body_style))
        story.append(Paragraph(f"Cm = {mag_result['Cm']:.3f}", body_style))
        story.append(Paragraph(f"Pc = {mag_result['Pc_kN']:.1f} kN", body_style))
        story.append(Paragraph(f"Mc = {mag_result['Mc_kNm']:.1f} kN·m", body_style))

    # Biaxial
    story.append(Paragraph("Biaxial Bending", h2_style))
    story.append(Paragraph(f"Mux (design) = {Mux_design:.1f} kN·m", body_style))
    story.append(Paragraph(f"Muy (design) = {Muy_design:.1f} kN·m", body_style))
    story.append(Paragraph(f"Mu_resultant (SRSS) = {Mu_resultant:.1f} kN·m", body_style))
    if biaxial_result is not None and shape == "Rectangular":
        bx_uc   = biaxial_result["UC_biax"]
        story.append(Paragraph(
            f"φMnx at Pu = {biaxial_result['phiMnx']:.1f} kN·m", body_style))
        story.append(Paragraph(
            f"φMny at Pu = {biaxial_result['phiMny']:.1f} kN·m", body_style))
        story.append(Paragraph(
            f"Biaxial UC (Bresler) = {bx_uc:.4f}  ({biaxial_result['method']})",
            body_style))

    # Capacities
    story.append(Paragraph("Capacities", h2_style))
    story.append(Paragraph(f"φPn_max = {diagram['phiPn_max_kN']:.0f} kN", body_style))
    story.append(Paragraph(f"φMn_max = {diagram['phiMn_max_kNm']:.1f} kN·m", body_style))

    # Result
    story.append(Paragraph("Result", h2_style))
    story.append(Paragraph(f"UC = {UC:.4f}", body_style))
    story.append(Paragraph(f"Status: {status}", body_style))

    story.append(Spacer(1, 6*mm))
    story.append(HRFlowable(width="100%", thickness=1, color=colors.black))
    story.append(Spacer(1, 2*mm))
    story.append(Paragraph(
        "Shabir Ahmad | RC Column Design Tool v1.0 | ACI 318-19",
        ParagraphStyle("footer", parent=styles["Normal"], fontSize=8,
                       textColor=colors.grey)))

    doc.build(story)
    return buf.getvalue()


# ─────────────────────────────────────────────────────────────────────────────
# MAIN RUN BLOCK
# ─────────────────────────────────────────────────────────────────────────────

if run:
    # ── Cover vs. section-depth sanity check ──────────────────────────────────
    # If d_first ≥ half-depth, both bar layers collapse toward mid-section,
    # producing meaningless results.  Catch this before any analysis runs.
    _db_half      = math.sqrt(bar_area_mm2 / math.pi) * 0.5
    _d_first_chk  = cover + 10.0 + _db_half   # 10 mm assumed tie diameter
    _h_ref        = h_mm if shape == "Rectangular" else D_mm
    if _d_first_chk >= _h_ref / 2.0:
        st.error(
            f"**Cover too large for this section.**  "
            f"cover = {cover} mm, tie = 10 mm, bar radius ≈ {_db_half:.1f} mm  →  "
            f"d_first = {_d_first_chk:.0f} mm ≥ {_h_ref/2:.0f} mm (half-depth).  "
            f"Reduce clear cover or increase section depth."
        )
        st.stop()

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
    # Mux → magnified about x-axis using Ig = b·h³/12  (strong axis, ACI §6.6.4.4)
    # Muy → magnified about y-axis using Ig = b³·h/12  (weak axis, same KL)
    # Using the correct Ig per axis fixes the prior bug where both were using
    # the same strong-axis Ig, which unconservatively underestimated δns for Muy.
    mag_result = None
    Muy_design = Muy   # default: no magnification

    if use_slender:
        KL_m       = K_eff * L_col
        Ig_x_mm4   = (b_mm * h_mm**3) / 12.0   # x-axis (already in props for rect)
        mag_result = moment_magnification(
            Pu, Mux_design, KL_m, Ec_mpa, Ig_x_mm4,
            M1_kNm=None, betadns=betadns
        )
        Mux_design = mag_result["Mc_kNm"]

        # Magnify Muy about y-axis (ACI §6.6.4.5 — required for biaxial slender)
        if shape == "Rectangular" and Muy > 0:
            Ig_y_mm4   = (h_mm * b_mm**3) / 12.0   # weak axis
            mag_y      = moment_magnification(
                Pu, Muy, KL_m, Ec_mpa, Ig_y_mm4,
                M1_kNm=None, betadns=betadns
            )
            Muy_design = mag_y["Mc_kNm"]

    # ── Biaxial ───────────────────────────────────────────────────────────────
    Mu_resultant   = biaxial_moment(Mux_design, Muy_design, shape=shape.lower())
    biaxial_result = None

    if Muy > 0 and shape == "Rectangular":
        # Build y-axis P-M diagram (bending about y: compression width = h, depth = b)
        layers_y   = rect_rebar_layers(h_mm, b_mm, n_bars, bar_area_mm2, cover)
        diagram_y  = pm_diagram_rect(fc_mpa, fy_mpa, h_mm, b_mm,
                                     layers_y, spiral=False)
        biaxial_result = check_biaxial(Pu, Mux_design, Muy_design, diagram, diagram_y)

    # ── Utilisation ratio ─────────────────────────────────────────────────────
    uc_result = utilisation_ratio(Pu, Mu_resultant, diagram)
    UC        = uc_result["UC"]

    # ── Governing UC (Bug 7 fix) ──────────────────────────────────────────────
    # For rectangular biaxial cases, the Bresler Load Contour UC is the proper
    # biaxial check (ACI R22.4.2).  The uniaxial SRSS check is plotted on the
    # P-M diagram for visual reference but must not hide a Bresler failure.
    if biaxial_result is not None:
        UC = max(UC, biaxial_result["UC_biax"])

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
            n_bars, props, Pu, Mux, Muy, Mux_design, Muy_design,
            Mu_min_x, e_min_mm, Mu_resultant,
            UC, uc_result, diagram, rho_check,
            mag_result, use_slender,
            K_eff, L_col,
            biaxial_result=biaxial_result,
        )

    # ── Downloadable report ────────────────────────────────────────────────────
    st.divider()
    report_pdf = _build_report(
        shape, dim_label, fc_mpa, fy_mpa, bar_label, n_bars, props,
        Pu, Mux, Muy, Mux_design, Muy_design, Mu_resultant, UC, status, diagram,
        rho_check, mag_result, use_slender,
        K_eff, L_col,
        e_min_mm, Mu_min_x,
        biaxial_result=biaxial_result,
    )
    st.download_button(
        "📄 Download Design Report (PDF)",
        data=report_pdf,
        file_name="rc_column_design.pdf",
        mime="application/pdf",
        use_container_width=False,
    )

else:
    st.info("👈 Enter column parameters in the sidebar, then click **Run Analysis**.")


# ─────────────────────────────────────────────────────────────────────────────
# HELPER FUNCTIONS
# ─────────────────────────────────────────────────────────────────────────────
