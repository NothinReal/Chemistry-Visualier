import math
import streamlit as st
import plotly.graph_objects as go

# ---------- ELEMENT DATA (allowed symbols) ----------
ELEMENT_DATA = {
    "H":  {"name": "Hydrogen", "Z": 1,  "color": "#FFFFFF", "radius": 0.25},
    "C":  {"name": "Carbon",   "Z": 6,  "color": "#444444", "radius": 0.35},
    "N":  {"name": "Nitrogen", "Z": 7,  "color": "#3050F8", "radius": 0.33},
    "O":  {"name": "Oxygen",   "Z": 8,  "color": "#FF0D0D", "radius": 0.33},
    "F":  {"name": "Fluorine", "Z": 9,  "color": "#90E050", "radius": 0.30},
    "Cl": {"name": "Chlorine", "Z": 17, "color": "#1FF01F", "radius": 0.35},
    "Br": {"name": "Bromine",  "Z": 35, "color": "#A62929", "radius": 0.37},
    "I":  {"name": "Iodine",   "Z": 53, "color": "#940094", "radius": 0.39},
    "S":  {"name": "Sulfur",   "Z": 16, "color": "#FFFF30", "radius": 0.34},
    "P":  {"name": "Phosphorus","Z": 15, "color": "#FF8000", "radius": 0.36},
}
ALLOWED_ELEMENTS = sorted(ELEMENT_DATA.keys())

def get_element_style(symbol):
    return ELEMENT_DATA.get(symbol, {"color": "#BBBBBB", "radius": 0.3, "name": symbol, "Z": None})


# ---------- BENZENE REFLECTIONS (with type classification) ----------
BENZENE_REFLECTIONS = [
    {"name": "Plane through carbons C1–C4", "perm": [0,5,4,3,2,1], "angle": 0.0},
    {"name": "Plane through carbons C2–C5", "perm": [2,1,0,5,4,3], "angle": math.pi/3},
    {"name": "Plane through carbons C3–C6", "perm": [4,3,2,1,0,5], "angle": 2*math.pi/3},
    {"name": "Plane through bonds (C1–C2) & (C4–C5)", "perm": [1,0,5,4,3,2], "angle": math.pi/6},
    {"name": "Plane through bonds (C2–C3) & (C5–C6)", "perm": [3,2,1,0,5,4], "angle": math.pi/2},
    {"name": "Plane through bonds (C3–C4) & (C6–C1)", "perm": [5,4,3,2,1,0], "angle": 5*math.pi/6},
]


def classify_benzene_reflection(ref):
    perm = ref["perm"]
    fixed = [i for i in range(6) if perm[i] == i]
    if fixed:
        return "through_atoms", fixed
    else:
        return "through_bonds", []


def mapping_pairs_from_perm(perm):
    """Return mapping pairs and fixed indices for a permutation representing reflection."""
    pairs = []
    fixed = []
    seen = set()
    n = len(perm)
    for i in range(n):
        j = perm[i]
        if i == j:
            fixed.append(i)
            seen.add(i)
        else:
            a, b = min(i,j), max(i,j)
            if (a,b) not in seen:
                pairs.append((a,b))
                seen.add((a,b))
    return fixed, pairs


def detect_benzene_pos_all(substituents):
    """Return list of plane dicts with classification and mapping pairs."""
    planes = []
    if len(substituents) != 6:
        return planes
    for ref in BENZENE_REFLECTIONS:
        perm = ref["perm"]
        if all(substituents[i] == substituents[perm[i]] for i in range(6)):
            ptype, fixed = classify_benzene_reflection(ref)
            fixed_idxs, pairs = mapping_pairs_from_perm(perm)
            plane = {
                "name": ref["name"],
                "perm": perm,
                "angle": ref["angle"],
                "ptype": ptype,
                "fixed": fixed_idxs,
                "pairs": pairs,
            }
            planes.append(plane)
    return planes


def build_benzene_substituted(substituents):
    R_c = 1.4
    R_x = 2.3
    atoms = []
    bonds = []
    for i in range(6):
        angle = 2*math.pi*i/6.0
        atoms.append({"symbol": "C", "label": f"C{i+1}", "xyz": (R_c*math.cos(angle), R_c*math.sin(angle), 0.0)})
    for i, sym in enumerate(substituents):
        angle = 2*math.pi*i/6.0
        atoms.append({"symbol": sym, "label": f"{sym}{i+1}", "xyz": (R_x*math.cos(angle), R_x*math.sin(angle), 0.0)})
        bonds.append((i, 6+i))
    for i in range(6):
        bonds.append((i, (i+1)%6))
    return atoms, bonds


# ---------- TRIGONAL planar reflections (classification) ----------
TRIGONAL_PLANES = [
    {"name": "Plane through ligand 1", "perm": [0,2,1], "angle": 0.0},
    {"name": "Plane through ligand 2", "perm": [2,1,0], "angle": 2*math.pi/3},
    {"name": "Plane through ligand 3", "perm": [1,0,2], "angle": 4*math.pi/3},
]


def detect_trigonal_pos_all(subs):
    planes = []
    if len(subs) != 3:
        return planes
    for ref in TRIGONAL_PLANES:
        perm = ref["perm"]
        if all(subs[i] == subs[perm[i]] for i in range(3)):
            fixed, pairs = mapping_pairs_from_perm(perm)
            ptype = "through_ligand" if fixed else "through_bond_plane"
            planes.append({"name": ref["name"], "perm": perm, "angle": ref["angle"], "ptype": ptype, "fixed": fixed, "pairs": pairs})
    return planes


def build_trigonal_molecule(central, subs):
    atoms = [{"symbol": central, "label": central, "xyz": (0.0,0.0,0.0)}]
    bonds = []
    R = 1.4
    for i, sym in enumerate(subs):
        angle = 2*math.pi*i/3.0
        atoms.append({"symbol": sym, "label": f"{sym}{i+1}", "xyz": (R*math.cos(angle), R*math.sin(angle), 0.0)})
        bonds.append((0, i+1))
    return atoms, bonds


# ---------- LINEAR reflections ----------

def detect_linear_pos_all(subs):
    planes = []
    if len(subs) != 2:
        return planes
    # If substituents same, infinite planes; show one example
    if subs[0] == subs[1]:
        # plane type: any containing axis
        fixed, pairs = mapping_pairs_from_perm([0,1,2]) if False else ([], [(1,2)])
        planes.append({"name": "Any plane containing molecular axis (example shown)", "perm": [2,1,0], "angle": 0.0, "ptype": "axis_planes", "fixed": fixed, "pairs": pairs})
    return planes


def build_linear_molecule(central, subs):
    d=1.4
    atoms=[{"symbol": central, "label": central, "xyz": (0.0,0.0,0.0)}, {"symbol": subs[0], "label": f"{subs[0]}1", "xyz": (-d,0.0,0.0)}, {"symbol": subs[1], "label": f"{subs[1]}2", "xyz": (d,0.0,0.0)}]
    bonds=[(0,1),(0,2)]
    return atoms, bonds


# ---------- 3D FIGURE HELPERS (pos + viewer) ----------

def make_3d_molecule_figure(atoms, bonds, lone_pairs=None):
    if lone_pairs is None:
        lone_pairs = []
    fig = go.Figure()
    xs, ys, zs, texts, colors, sizes = [], [], [], [], [], []
    for a in atoms:
        x,y,z = a["xyz"]
        style = get_element_style(a["symbol"])
        xs.append(x); ys.append(y); zs.append(z); texts.append(a["label"]); colors.append(style["color"]); sizes.append(style["radius"]*20)
    fig.add_trace(go.Scatter3d(x=xs, y=ys, z=zs, mode="markers+text", text=texts, textposition="top center", marker=dict(size=sizes, color=colors), name="Atoms"))
    for i,j in bonds:
        xi,yi,zi = atoms[i]["xyz"]; xj,yj,zj = atoms[j]["xyz"]
        fig.add_trace(go.Scatter3d(x=[xi,xj], y=[yi,yj], z=[zi,zj], mode="lines", line=dict(width=6), hoverinfo="skip", showlegend=False))
    if lone_pairs:
        lpx=[lp["xyz"][0] for lp in lone_pairs]; lpy=[lp["xyz"][1] for lp in lone_pairs]; lpz=[lp["xyz"][2] for lp in lone_pairs]
        fig.add_trace(go.Scatter3d(x=lpx,y=lpy,z=lpz,mode="markers",marker=dict(size=8,symbol="circle-open"),name="Lone pairs"))
    all_x = xs + ([lp["xyz"][0] for lp in lone_pairs] if lone_pairs else [])
    all_y = ys + ([lp["xyz"][1] for lp in lone_pairs] if lone_pairs else [])
    all_z = zs + ([lp["xyz"][2] for lp in lone_pairs] if lone_pairs else [])
    if all_x:
        max_range = max(max(all_x)-min(all_x), max(all_y)-min(all_y), max(all_z)-min(all_z))
    else:
        max_range = 2.0
    pad = max_range*0.6
    xm = (max(all_x)+min(all_x))/2 if all_x else 0.0
    ym = (max(all_y)+min(all_y))/2 if all_y else 0.0
    zm = (max(all_z)+min(all_z))/2 if all_z else 0.0
    fig.update_layout(scene=dict(xaxis=dict(range=[xm-pad,xm+pad], title="x"), yaxis=dict(range=[ym-pad,ym+pad], title="y"), zaxis=dict(range=[zm-pad,zm+pad], title="z"), aspectmode="data"), margin=dict(l=0,r=0,b=0,t=30), showlegend=True)
    return fig


def make_3d_pos_figure(atoms, bonds, plane_angles=None, show_horizontal=False):
    if plane_angles is None:
        plane_angles = []
    fig = make_3d_molecule_figure(atoms, bonds)
    L = 3.0; H = 2.0
    for ang in plane_angles:
        vx = math.cos(ang)*L; vy = math.sin(ang)*L
        points = [(vx,vy,H),(vx,vy,-H),(-vx,-vy,-H),(-vx,-vy,H)]
        px=[p[0] for p in points]; py=[p[1] for p in points]; pz=[p[2] for p in points]
        fig.add_trace(go.Mesh3d(x=px,y=py,z=pz,i=[0,0],j=[1,2],k=[2,3],opacity=0.20,name="Vertical POS", hoverinfo="skip"))
    if show_horizontal:
        px=[-L,-L,L,L]; py=[-L,L,L,-L]; pz=[0.0,0.0,0.0,0.0]
        fig.add_trace(go.Mesh3d(x=px,y=py,z=pz,i=[0,0],j=[1,2],k=[2,3],opacity=0.12,name="Horizontal POS (z=0)", hoverinfo="skip"))
    return fig


# ---------- STREAMLIT APP (POS explorer + viewer) ----------
st.set_page_config(page_title="Chem POS Explorer (full POS summary)", layout="wide")
st.title("🧪 Chem POS Explorer — Full POS summary")
st.caption("Shows all POS types and maps atom pairs for each detected plane. Only real atoms allowed.")

tab_pos, tab_view = st.tabs(["POS Explorer", "3D Molecule Viewer"])

with tab_pos:
    col_left, col_right = st.columns([2.4, 1.6])
    with col_right:
        st.subheader("Settings")
        geom = st.selectbox("Choose shape", ["Benzene ring (6)", "Trigonal planar (3)", "Linear (2)"])
        show_h = st.checkbox("Show horizontal plane (molecular plane)", value=True)
        st.markdown("---")
        if geom == "Benzene ring (6)":
            st.markdown("Positions 1→6 (1 = rightmost carbon, CCW)")
            s = [st.selectbox(f"Pos {i+1}", ALLOWED_ELEMENTS, index=ALLOWED_ELEMENTS.index("H")) for i in range(6)]
            planes = detect_benzene_pos_all(s)
            plane_angles = [p["angle"] for p in planes]
            atoms, bonds = build_benzene_substituted(s)
        elif geom == "Trigonal planar (3)":
            central = st.selectbox("Central atom", ALLOWED_ELEMENTS, index=ALLOWED_ELEMENTS.index("B"))
            subs = [st.selectbox(f"Ligand {i+1}", ALLOWED_ELEMENTS, index=ALLOWED_ELEMENTS.index("F")) for i in range(3)]
            planes = detect_trigonal_pos_all(subs)
            plane_angles = [p["angle"] for p in planes]
            atoms, bonds = build_trigonal_molecule(central, subs)
        else:
            central = st.selectbox("Central atom", ALLOWED_ELEMENTS, index=ALLOWED_ELEMENTS.index("C"))
            left = st.selectbox("Left ligand", ALLOWED_ELEMENTS, index=ALLOWED_ELEMENTS.index("O"))
            right = st.selectbox("Right ligand", ALLOWED_ELEMENTS, index=ALLOWED_ELEMENTS.index("O"))
            subs = [left, right]
            planes = detect_linear_pos_all(subs)
            plane_angles = [p["angle"] for p in planes]
            atoms, bonds = build_linear_molecule(central, subs)

        # SUMMARY PANEL: TOTAL POS counts & breakdown
        st.markdown("---")
        st.subheader("POS summary")
        total = len(planes) + (1 if show_h else 0 if not show_h else 0)
        # breakdown counts by ptype
        counts = {}
        for p in planes:
            counts[p["ptype"]] = counts.get(p["ptype"], 0) + 1
        st.write(f"Total detected planes shown: **{len(planes)}** (vertical) + horizontal shown: **{show_h}**")
        if counts:
            st.write("Breakdown by type:")
            for k,v in counts.items():
                st.write(f"- {k}: {v}")
        else:
            st.write("No vertical POS detected.")

        st.markdown("### Detected planes and atom mappings")
        if not planes:
            st.info("No vertical planes. Check pattern or try showing only horizontal plane.")
        else:
            for idx, p in enumerate(planes, start=1):
                st.markdown(f"**{idx}. {p['name']}** — type: `{p['ptype']}`")
                if p['fixed']:
                    st.write(f"Fixed positions (on plane): {', '.join(str(i+1) for i in p['fixed'])}")
                if p['pairs']:
                    st.write("Paired positions (reflected into each other):")
                    for a,b in p['pairs']:
                        st.write(f"- position {a+1} ⇄ position {b+1}")

    with col_left:
        fig = make_3d_pos_figure(atoms, bonds, plane_angles=plane_angles, show_horizontal=show_h)
        st.plotly_chart(fig, use_container_width=True)

with tab_view:
    col_l, col_r = st.columns([2.4,1.6])
    with col_r:
        st.subheader("Choose molecule to view")
        mol = st.selectbox("Molecule", ["Water (H2O)", "Methane (CH4)", "Carbon dioxide (CO2)", "Benzene (C6H6)"])
        data = {
            "Water (H2O)": {"desc": "Bent ~104.5°","atoms":[{"symbol":"O","label":"O","xyz":(0,0,0)},{"symbol":"H","label":"H1","xyz":(0.96,0,0.28)},{"symbol":"H","label":"H2","xyz":(-0.96,0,0.28)}],"bonds":[(0,1),(0,2)],"lone_pairs":[{"label":"LP1","xyz":(0,0.9,-0.2)},{"label":"LP2","xyz":(0,-0.9,-0.2)}]},
            "Methane (CH4)": {"desc":"Tetrahedral","atoms":[{"symbol":"C","label":"C","xyz":(0,0,0)},{"symbol":"H","label":"H1","xyz":(1,1,1)},{"symbol":"H","label":"H2","xyz":(1,-1,-1)},{"symbol":"H","label":"H3","xyz":(-1,1,-1)},{"symbol":"H","label":"H4","xyz":(-1,-1,1)}],"bonds":[(0,1),(0,2),(0,3),(0,4)],"lone_pairs":[]},
            "Carbon dioxide (CO2)": {"desc":"Linear O=C=O","atoms":[{"symbol":"O","label":"O1","xyz":(-1.2,0,0)},{"symbol":"C","label":"C","xyz":(0,0,0)},{"symbol":"O","label":"O2","xyz":(1.2,0,0)}],"bonds":[(0,1),(1,2)],"lone_pairs":[]},
            "Benzene (C6H6)": {"desc":"Planar benzene","atoms":[],"bonds":[],"lone_pairs":[]},
        }[mol]
        if mol == "Benzene (C6H6)":
            benz = build_benzene_substituted(["H"]*6)
            data = {"desc":"Planar benzene","atoms":benz[0],"bonds":benz[1],"lone_pairs":[]}
        st.markdown("### Description")
        st.write(data["desc"])
    with col_l:
        figv = make_3d_molecule_figure(data["atoms"], data["bonds"], data.get("lone_pairs", []))
        st.plotly_chart(figv, use_container_width=True)
