import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

sys.path.append(str(Path(__file__).resolve().parents[1]))
from src import kinetics as k  # noqa: E402

st.set_page_config(page_title="Enzyme Kinetics Simulator", layout="wide")
st.title("Enzyme Kinetics Simulator")

tab_sim, tab_fit = st.tabs(["Simulator", "Fit your data"])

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
        st.plotly_chart(fig, use_container_width=True)

with tab_fit:
    st.write("Upload a CSV with columns `substrate_mM` and `velocity_uM_per_min`.")
    up = st.file_uploader("CSV file", type="csv")
    df = pd.read_csv(up) if up else pd.read_csv(Path(__file__).resolve().parents[1] / "data" / "example_assay.csv")
    st.dataframe(df, use_container_width=True)
    (vm, kmf), (svm, skm) = k.fit_michaelis_menten(df.iloc[:, 0], df.iloc[:, 1])
    vm_lb, km_lb = k.fit_lineweaver_burk(df.iloc[:, 0], df.iloc[:, 1])
    st.markdown(
        f"**Non-linear fit:** Vmax = {vm:.1f} ± {svm:.1f}, Km = {kmf:.2f} ± {skm:.2f}  \n"
        f"**Lineweaver-Burk (linear):** Vmax = {vm_lb:.1f}, Km = {km_lb:.2f}"
    )
    sx = np.linspace(0.1, df.iloc[:, 0].max() * 1.1, 300)
    f2 = go.Figure()
    f2.add_trace(go.Scatter(x=df.iloc[:, 0], y=df.iloc[:, 1], mode="markers", name="Data"))
    f2.add_trace(go.Scatter(x=sx, y=k.michaelis_menten(sx, vm, kmf), name="Non-linear fit"))
    f2.add_trace(go.Scatter(x=sx, y=k.michaelis_menten(sx, vm_lb, km_lb), name="Lineweaver-Burk fit", line=dict(dash="dash")))
    f2.update_layout(xaxis_title="[S] (mM)", yaxis_title="v (µM/min)")
    st.plotly_chart(f2, use_container_width=True)
