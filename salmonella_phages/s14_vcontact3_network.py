#!/usr/bin/env python3
"""Run from the phage project folder with python3 s14_vcontact3_network.py.

Relative paths are resolved from the working directory. Use --help for overrides.
"""
import argparse, os
from pathlib import Path
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# -------------------- helpers --------------------

def detect_weight_key(G):
    for _, _, d in G.edges(data=True):
        for k in ("weight", "score", "similarity", "shared_genes"):
            if k in d:
                return k
    return None

def sparsify_edges(G, keep_frac=0.4, weight_key=None):
    if keep_frac >= 0.999 or weight_key is None:
        return G
    edges = [
        (u, v, float(d.get(weight_key, 1.0)))
        for u, v, d in G.edges(data=True)
        if not pd.isna(d.get(weight_key))
    ]
    if not edges:
        return G
    edges.sort(key=lambda x: x[2], reverse=True)
    k = max(1, int(np.ceil(len(edges) * keep_frac)))
    keep = {(u, v) for u, v, _ in edges[:k]}
    H = nx.Graph()
    H.add_nodes_from(G.nodes(data=True))
    for u, v in keep:
        if G.has_edge(u, v):
            H.add_edge(u, v, **G[u][v])
    return H

def build_family_label(G, df=None):
    label = {}
    for n in G.nodes():
        fam = None
        if df is not None and n in df.index:
            for c in ("family_reference", "family_prediction", "Family", "family"):
                if c in df.columns:
                    val = df.loc[n, c]
                    if pd.notna(val):
                        s = str(val).strip()
                        if s and s != "Unassigned":
                            fam = s
                            break
        if not fam:
            for key in ("family_prediction", "family_reference"):
                val = G.nodes[n].get(key)
                if val:
                    s = str(val).strip()
                    if s and s != "Unassigned":
                        fam = s
                        break
        if not fam:
            fam = "Novel"
        label[n] = fam
    return label

def bright_palette_filtered():
    """
    Bright palette from tab10 + Set1 + Dark2,
    removing obvious browns and very dark purples.
    """
    # tab10
    base = [
        "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728",
        "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
        "#bcbd22", "#17becf",
    ]
    # Set1
    base += [
        "#e41a1c", "#377eb8", "#4daf4a", "#984ea3",
        "#ff7f00", "#ffff33", "#a65628", "#f781bf", "#999999",
    ]
    # Dark2
    base += [
        "#1b9e77", "#d95f02", "#7570b3", "#e7298a",
        "#66a61e", "#e6ab02", "#a6761d", "#666666",
    ]

    remove = {
        "#8c564b",  # brown
        "#a65628",  # brown
        "#a6761d",  # brown
        "#7570b3",  # dark purple
        "#984ea3",  # dark purple
    }
    return [c for c in base if c.lower() not in remove]

def pastel_palette():
    # Set3 + Pastel1 + Pastel2 (original v2plus_bright style)
    return (list(plt.cm.Set3.colors) +
            list(plt.cm.Pastel1.colors) +
            list(plt.cm.Pastel2.colors))

def build_cmap(
    families_all,
    se_fams,
    family_sizes,
    se_color,
    legend_fams,
    initial_colors=None,
    big_thresh=30,
):
    """
    Colour map rules:

    - Use bright colours first (no repeats).
      After bright exhausted, assign pastels.
    - initial_colors: fixed overrides (e.g. SE family lime, Anderson fuchsia).
    - SE families + big families (size >= big_thresh) get priority for bright colours.
    - No bright colour is reused for different families.
    - '__ACCENT__' is reserved for SE nodes (teal circles).
    """
    fams = sorted(set(families_all))
    se_fams = list(se_fams or [])
    legend_fams = list(legend_fams or [])
    bright = bright_palette_filtered()
    pastel = pastel_palette()

    cmap = dict(initial_colors or {})

    # track which bright colours are already used
    used_bright = {c for c in cmap.values() if c in bright}
    bright_idx = 0
    pastel_idx = 0

    def next_bright():
        nonlocal bright_idx
        while bright_idx < len(bright) and bright[bright_idx] in used_bright:
            bright_idx += 1
        if bright_idx < len(bright):
            col = bright[bright_idx]
            bright_idx += 1
            used_bright.add(col)
            return col
        return None  # no bright left

    def next_pastel():
        nonlocal pastel_idx
        if not pastel:
            return "#CCCCCC"
        col = pastel[pastel_idx % len(pastel)]
        pastel_idx += 1
        return col

    # priority sets
    big_fams = {fam for fam, sz in family_sizes.items() if sz >= big_thresh}
    priority_fams = []
    # SE families first
    priority_fams.extend(se_fams)
    # then legend families
    for fam in legend_fams:
        if fam not in priority_fams:
            priority_fams.append(fam)
    # then other big families
    for fam in sorted(big_fams):
        if fam not in priority_fams:
            priority_fams.append(fam)

    # 1) assign bright colours to priority families that don't have a colour yet
    for fam in priority_fams:
        if fam not in cmap:
            col = next_bright()
            if col is None:
                col = next_pastel()
            cmap[fam] = col

    # 2) assign colours to all remaining families:
    # still try to use unused bright colours first, then pastels
    for fam in fams:
        if fam in cmap:
            continue
        col = next_bright()
        if col is None:
            col = next_pastel()
        cmap[fam] = col

    # 3) accent for SE nodes
    cmap["__ACCENT__"] = se_color
    return cmap

# -------------------- main --------------------

def main():
    exports = Path("13_vcontact3") / "exports"
    resources = Path("plotting_resources") / "vcontact3_network"
    ap = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="vConTACT3 network: bright-first palette, pastel background, teal SE nodes"
    )
    ap.add_argument("--graph", "-g", default=exports / "networks" / "part1.graphml", help="Network GraphML")
    ap.add_argument("--assignments", "-a", default=exports / "final_assignments.csv", help="Taxonomy assignments")
    ap.add_argument("--prefix", "-p", default="SE",
                    help="Prefix used to detect SE phages (e.g. 'SE')")
    ap.add_argument("--edge_keep", type=float, default=0.4)
    ap.add_argument("--layout", choices=["spring", "kk"], default="spring")
    ap.add_argument("--dpi", type=int, default=300)

    # figure + legend layout
    ap.add_argument("--fig_w", type=float, default=13.0)
    ap.add_argument("--fig_h", type=float, default=9.5)
    ap.add_argument("--legend_bottom", action="store_true")
    ap.add_argument("--legend_ncol", type=int, default=3)
    ap.add_argument(
        "--legend_pad_y", type=float, default=-0.12,
        help="Legend vertical anchor (negative pulls legend below plot)"
    )
    ap.add_argument(
        "--show_legend", action="store_true",
        help="If set, draw legend (default: no legend)."
    )

    # colours & zoom
    ap.add_argument("--legend_file", default=resources / "legend_families.txt", help="Family labels")
    ap.add_argument(
        "--legend_colors", default=resources / "legend_colors.tsv",
        help="TSV: <family>\\t<hexColor>; can override colours for any families"
    )
    ap.add_argument(
        "--zoom_percent", type=float, default=96.0,
        help="Visual crop (0 disables)"
    )
    ap.add_argument("--edge_grey", default="#EFEFEF", help="Edge colour")
    ap.add_argument(
        "--se_teal", default="#18CFCF",
        help="Accent colour for SE nodes (teal circles)"
    )

    # SE whitelist / exclusion options
    ap.add_argument(
        "--keep_se", nargs="+", default=None,
        help="Whitelist of SE node IDs to keep (others removed from graph)."
    )
    ap.add_argument(
        "--exclude_se_from_highlight", nargs="+", default=None,
        help="SE node IDs that should NOT be drawn as teal SE phages (they stay as small nodes)."
    )

    ap.add_argument(
        "--full_network", action="store_true",
        help="If set, plot full vConTACT3 network instead of SE ego-network."
    )

    ap.add_argument("--out", "-o",
                    default=exports / "networks" / "vcontact3_network.png",
                    help="PNG path (PDF and SVG are saved alongside it)")
    args = ap.parse_args()
    for path in (args.graph, args.assignments, args.legend_file, args.legend_colors):
        if path and not Path(path).is_file():
            ap.error(f"Missing file: {path} (working directory: {Path.cwd()})")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)

    # --- load network ---
    G0 = nx.read_graphml(args.graph)
    total_nodes = G0.number_of_nodes()
    total_edges = G0.number_of_edges()
    print(f"[INFO] Full graph: {total_nodes} nodes, {total_edges} edges")

    if args.full_network:
        # use full graph (only sparsified later)
        G = G0.copy()
        seeds = [n for n in G if str(n).startswith(args.prefix)]
        print(f"[INFO] Using full network. SE seeds present: {len(seeds)}")
    else:
        # SE ego network (radius = 1 hop)
        seeds = [n for n in G0 if str(n).startswith(args.prefix)]
        keep = set(seeds)
        for s in seeds:
            keep.update(G0.neighbors(s))
        G = G0.subgraph(keep).copy()
        sub_nodes = G.number_of_nodes()
        sub_edges = G.number_of_edges()
        if total_nodes > 0 and total_edges > 0:
            perc_nodes = 100.0 * sub_nodes / total_nodes
            perc_edges = 100.0 * sub_edges / total_edges
        else:
            perc_nodes = perc_edges = 0.0
        print(
            f"[INFO] SE ego-network (radius 1): {sub_nodes} nodes, {sub_edges} edges "
            f"({perc_nodes:.1f}% of nodes, {perc_edges:.1f}% of edges)"
        )

    # optional SE whitelist (remove SE outside this set from the graph)
    if args.keep_se:
        keep_set = set(args.keep_se)
        se_all = [n for n in G if str(n).startswith(args.prefix)]
        drop_se = [n for n in se_all if n not in keep_set]
        if drop_se:
            G.remove_nodes_from(drop_se)
            G.remove_nodes_from([n for n, d in list(G.degree()) if d == 0])

    # taxonomy
    df = None
    if os.path.exists(args.assignments):
        df = pd.read_csv(args.assignments)
        if "Virus" in df.columns:
            df = df.set_index("Virus")
        elif "Genome" in df.columns:
            df = df.set_index("Genome")

    fam_label = build_family_label(G, df)

    # SE nodes & families
    exclude_se = set(args.exclude_se_from_highlight or [])
    se_nodes = [
        n for n in G
        if str(n).startswith(args.prefix) and n not in exclude_se
    ]
    others = [n for n in G if n not in se_nodes]
    se_fams = sorted({fam_label[n] for n in se_nodes}) if se_nodes else []

    # family sizes (for "big" families)
    family_sizes = {}
    for n in G.nodes():
        fam = fam_label[n]
        family_sizes[fam] = family_sizes.get(fam, 0) + 1

    # legend families (from file, but then restricted to SE families)
    legend_fams_dict = {}
    if args.legend_file and os.path.exists(args.legend_file):
        with open(args.legend_file) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if "(" in line and line.endswith(")"):
                    base, note = line.split("(", 1)
                    base, note = base.strip(), note.strip(") ")
                    legend_fams_dict[base] = f"{base} ({note})"
                else:
                    legend_fams_dict[line] = line

    if se_fams:
        if legend_fams_dict:
            legend_fams_dict = {
                fam: legend_fams_dict.get(fam, fam)
                for fam in se_fams
            }
        else:
            legend_fams_dict = {fam: fam for fam in se_fams}

    legend_fams = sorted(legend_fams_dict.keys())

    # colour overrides from legend_colors.tsv
    file_color_override = {}
    if args.legend_colors and os.path.exists(args.legend_colors):
        with open(args.legend_colors) as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if "\t" in s:
                    fam, hexcol = s.split("\t")[:2]
                else:
                    parts = s.split()
                    if len(parts) < 2:
                        continue
                    fam, hexcol = parts[0], parts[1]
                file_color_override[fam.strip()] = hexcol.strip()

    # --- hard-coded overrides for some SE families (by SE ID -> family) ---
    special_se_hex = {
        "SE08": "#D4F66B",  # lime
        "SE36": "#D4F66B",
        "SE37": "#D4F66B",
        "SE45": "#D4F66B",
        "SE16": "#F49E89",  # coral
        "SE29": "#E7C466",  # gold
        "SE27": "#37ABB4",  # cyan
    }

    special_fam_colors = {}
    for se_id, col in special_se_hex.items():
        if se_id in fam_label:
            fam = fam_label[se_id]
            special_fam_colors[fam] = col

    # Andersonviridae internal family name (legend adds "(Andersonviridae)" only)
    anderson_internal = "novel_family_5_of_novel_order_61_of_Caudoviricetes"
    special_fam_colors[anderson_internal] = "#FF00A8"  # fuchsia

    # initial colours: file overrides + our special SE family colours + Anderson fuchsia
    initial_colors = dict(file_color_override)
    for fam, col in special_fam_colors.items():
        initial_colors[fam] = col

    # sparsify for drawing
    weight_key = detect_weight_key(G)
    G = sparsify_edges(G, keep_frac=args.edge_keep, weight_key=weight_key)

    # layout (fixed seed for reproducibility)
    pos = (
        nx.kamada_kawai_layout(G) if args.layout == "kk"
        else nx.spring_layout(G, seed=42, k=0.6,
                              weight=weight_key, iterations=50)
    )

    # colours
    families_all = [fam_label[n] for n in G.nodes()]
    cmap = build_cmap(
        families_all=families_all,
        se_fams=se_fams,
        family_sizes=family_sizes,
        se_color=args.se_teal,
        legend_fams=legend_fams,
        initial_colors=initial_colors,
        big_thresh=30,
    )

    # --- main plot only ---
    plt.figure(figsize=(args.fig_w, args.fig_h), dpi=args.dpi)
    ax = plt.gca()

    nx.draw_networkx_edges(
        G, pos, ax=ax, width=0.28, alpha=0.14, edge_color=args.edge_grey
    )

    other_colors = [cmap.get(fam_label[n], "#E2DFF5") for n in others]
    nx.draw_networkx_nodes(
        G, pos, nodelist=others, node_size=45,
        node_color=other_colors, linewidths=0, alpha=0.95, ax=ax
    )
    nx.draw_networkx_nodes(
        G, pos, nodelist=se_nodes, node_size=230,
        node_color=[cmap["__ACCENT__"]] * len(se_nodes),
        linewidths=0.9, edgecolors="#333333", ax=ax
    )

    # legend: SE + only SE-families (only if --show_legend)
    handles = []
    if se_nodes:
        handles.append(
            Line2D(
                [], [], marker="o", linestyle="None",
                markersize=8, markerfacecolor=cmap["__ACCENT__"],
                markeredgecolor="black", label=f"{args.prefix} phages"
            )
        )

    if legend_fams_dict:
        for fam in sorted(legend_fams_dict):
            if fam in cmap:
                handles.append(
                    Patch(facecolor=cmap[fam], edgecolor="black",
                          label=legend_fams_dict[fam])
                )

    if args.show_legend and handles:
        if args.legend_bottom:
            ax.legend(
                handles=handles,
                title="Family (reference / novel)",
                loc="lower center",
                fontsize=8,
                title_fontsize=9,
                frameon=True,
                ncol=args.legend_ncol,
                bbox_to_anchor=(0.5, args.legend_pad_y),
            )
        else:
            ax.legend(
                handles=handles,
                title="Family (reference / novel)",
                loc="upper right",
                fontsize=8,
                title_fontsize=9,
                frameon=True,
            )

    ax.set_axis_off()

    # visual crop
    if args.zoom_percent and 0 < args.zoom_percent < 100 and pos:
        coords = np.array(list(pos.values()))
        cx, cy = coords.mean(axis=0)
        dists = np.sqrt((coords[:, 0] - cx) ** 2 + (coords[:, 1] - cy) ** 2)
        cutoff = np.percentile(dists, args.zoom_percent)
        keep_nodes = [n for n, (x, y) in pos.items()
                      if ((x - cx) ** 2 + (y - cy) ** 2) ** 0.5 <= cutoff]
        xs = [pos[n][0] for n in keep_nodes]
        ys = [pos[n][1] for n in keep_nodes]
        if xs and ys:
            mx, Mx = min(xs), max(xs)
            my, My = min(ys), max(ys)
            pad_x = 0.08 * (Mx - mx if Mx > mx else 1.0)
            pad_y = 0.08 * (My - my if My > my else 1.0)
            ax.set_xlim(mx - pad_x, Mx + pad_x)
            ax.set_ylim(my - pad_y, My + pad_y)

    plt.tight_layout()
    plt.savefig(args.out, dpi=args.dpi, facecolor="white")
    root, _ = os.path.splitext(args.out)
    plt.savefig(root + ".pdf", dpi=args.dpi, facecolor="white")
    plt.savefig(root + ".svg", facecolor="white")
    print(f"[OK] Saved main: {args.out}, {root}.pdf and {root}.svg")

if __name__ == "__main__":
    main()

