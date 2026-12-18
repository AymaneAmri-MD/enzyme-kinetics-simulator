import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

sys.path.append(str(Path(__file__).resolve().parents[1]))
from src import kinetics as k  # noqa: E402

# ---------------------------------------------------------------------------
# Texts you can edit freely
# ---------------------------------------------------------------------------
APP_TITLE = "Enzyme Kinetics Simulator"
APP_ICON = "🧪"
SUBTITLE = "Explore Michaelis-Menten kinetics, reversible enzyme inhibition and curve fitting."
AUTHOR = "Aymane Amri Amine, MD candidate · Clinical Innovation Architect"
GITHUB_URL = "https://github.com/AymaneAmri-MD/enzyme-kinetics-simulator"

INHIBITION_INFO = {
    "None": "No inhibitor: the enzyme follows the classic hyperbolic Michaelis-Menten curve.",
    "Competitive": "The inhibitor competes with the substrate for the active site. "
                   "Vmax is unchanged, apparent Km increases. Can be overcome with more substrate.",
    "Non-competitive": "The inhibitor binds the free enzyme and the ES complex equally. "
                       "Apparent Vmax decreases, Km is unchanged. Cannot be overcome with more substrate.",
    "Uncompetitive": "The inhibitor binds only the enzyme-substrate complex. "
                     "Both apparent Vmax and Km decrease (parallel lines on a Lineweaver-Burk plot).",
    "Mixed": "The inhibitor binds both E and ES with different affinities (Ki and Ki'). "
             "Apparent Vmax decreases and Km can go up or down.",
}


def apparent_parameters(model, vmax, km, i, ki, kii):
    """Theoretical apparent Vmax and Km for each inhibition type."""
    if model == "None":
        return vmax, km
    a = 1 + i / ki
    if model == "Competitive":
        return vmax, km * a
    if model == "Non-competitive":
        return vmax / a, km
    if model == "Uncompetitive":
        return vmax / a, km / a
    ap = 1 + i / kii
    return vmax / ap, km * a / ap


def pct_change(new, old):
    return f"{(new - old) / old * 100:+.0f}%"


# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------
st.set_page_config(page_title=APP_TITLE, page_icon=APP_ICON, layout="wide")

st.title(f"{APP_ICON} {APP_TITLE}")
st.caption(f"{SUBTITLE}  \nBuilt by **{AUTHOR}** · [Source code on GitHub]({GITHUB_URL})")

with st.expander("About this app"):
    st.markdown(
        "This tool simulates how an enzyme's reaction rate **v** depends on the "
        "substrate concentration **[S]**, and how different inhibitors change the curve."
    )
    st.latex(r"v = \frac{V_{max}\,[S]}{K_m + [S]}")
    st.markdown(
        "- **Vmax**: maximal velocity at saturating substrate.\n"
        "- **Km**: substrate concentration at which v = Vmax / 2.\n"
        "- **Lineweaver-Burk plot**: 1/v against 1/[S]; each inhibition type has a "
        "recognisable pattern (lines meeting on the y-axis, on the x-axis, parallel, or off-axis).\n\n"
        "Educational tool, not for clinical use."
    )

tab_sim, tab_fit = st.tabs(["Simulator", "Fit your data"])

# ---------------------------------------------------------------------------
# Simulator tab
# ---------------------------------------------------------------------------
with tab_sim:
    c1, c2 = st.columns([1, 3])
    with c1:
        vmax = st.slider("Vmax (µM/min)", 10.0, 500.0, 120.0)
        km = st.slider("Km (mM)", 0.5, 50.0, 8.0)
        model = st.selectbox(
            "Inhibition type",
            ["None", "Competitive", "Non-competitive", "Uncompetitive", "Mixed"],
        )
        i = ki = kii = None
        if model != "None":
            i = st.slider("[I] (mM)", 0.0, 20.0, 5.0)
            ki = st.slider("Ki (mM)", 0.5, 20.0, 2.0)
            if model == "Mixed":
                kii = st.slider("Ki' (mM)", 0.5, 20.0, 6.0)

    s = np.linspace(0.1, 100, 400)
    v0 = k.michaelis_menten(s, vmax, km)
    if model == "None":
        v1 = None
    elif model == "Competitive":
        v1 = k.competitive(s, vmax, km, i, ki)
    elif model == "Non-competitive":
        v1 = k.noncompetitive(s, vmax, km, i, ki)
    elif model == "Uncompetitive":
        v1 = k.uncompetitive(s, vmax, km, i, ki)
    else:
        v1 = k.mixed(s, vmax, km, i, ki, kii)

    fig = make_subplots(rows=1, cols=2, subplot_titles=("Michaelis-Menten", "Lineweaver-Burk"))
    fig.add_trace(go.Scatter(x=s, y=v0, name="No inhibitor"), row=1, col=1)
    xs, ys = k.lineweaver_burk(s, v0)
    fig.add_trace(go.Scatter(x=xs, y=ys, name="No inhibitor", showlegend=False), row=1, col=2)
    if v1 is not None:
        fig.add_trace(go.Scatter(x=s, y=v1, name=model), row=1, col=1)
        xs, ys = k.lineweaver_burk(s, v1)
        fig.add_trace(go.Scatter(x=xs, y=ys, name=model, showlegend=False), row=1, col=2)
    fig.update_xaxes(title_text="[S] (mM)", row=1, col=1)
    fig.update_yaxes(title_text="v (µM/min)", row=1, col=1)
    fig.update_xaxes(title_text="1/[S] (1/mM)", row=1, col=2)
    fig.update_yaxes(title_text="1/v (min/µM)", row=1, col=2)

    with c2:
        st.plotly_chart(fig, width="stretch")

        st.info(INHIBITION_INFO[model])
        vmax_app, km_app = apparent_parameters(model, vmax, km, i, ki, kii)
        m1, m2 = st.columns(2)
        m1.metric(
            "Apparent Vmax (µM/min)", f"{vmax_app:.1f}",
            delta=None if model == "None" else pct_change(vmax_app, vmax),
            delta_color="off",
        )
        m2.metric(
            "Apparent Km (mM)", f"{km_app:.2f}",
            delta=None if model == "None" else pct_change(km_app, km),
            delta_color="off",
        )

# ---------------------------------------------------------------------------
# Fit tab
# ---------------------------------------------------------------------------
with tab_fit:
    st.write("Upload a CSV with two columns: substrate concentration (mM) and velocity (µM/min).")
    example_path = Path(__file__).resolve().parents[1] / "data" / "example_assay.csv"
    st.download_button(
        "Download example CSV", example_path.read_bytes(), file_name="example_assay.csv", mime="text/csv"
    )
    up = st.file_uploader("CSV file", type="csv")
    df = pd.read_csv(up) if up else pd.read_csv(example_path)
    if not up:
        st.caption("Showing the example dataset. Upload your own file to replace it.")
    st.dataframe(df, width="stretch")

    (vm, kmf), (svm, skm) = k.fit_michaelis_menten(df.iloc[:, 0], df.iloc[:, 1])
    vm_lb, km_lb = k.fit_lineweaver_burk(df.iloc[:, 0], df.iloc[:, 1])
    st.markdown(
        f"**Non-linear fit (recommended):** Vmax = {vm:.1f} ± {svm:.1f}, Km = {kmf:.2f} ± {skm:.2f}  \n"
        f"**Lineweaver-Burk (linear):** Vmax = {vm_lb:.1f}, Km = {km_lb:.2f}"
    )
    sx = np.linspace(0.1, df.iloc[:, 0].max() * 1.1, 300)
    f2 = go.Figure()
    f2.add_trace(go.Scatter(x=df.iloc[:, 0], y=df.iloc[:, 1], mode="markers", name="Data"))
    f2.add_trace(go.Scatter(x=sx, y=k.michaelis_menten(sx, vm, kmf), name="Non-linear fit"))
    f2.add_trace(go.Scatter(x=sx, y=k.michaelis_menten(sx, vm_lb, km_lb), name="Lineweaver-Burk fit", line=dict(dash="dash")))
    f2.update_layout(xaxis_title="[S] (mM)", yaxis_title="v (µM/min)")
    st.plotly_chart(f2, width="stretch")
