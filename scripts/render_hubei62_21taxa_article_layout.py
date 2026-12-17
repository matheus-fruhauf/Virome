#!/usr/bin/env python3
"""Render the final RdRP tree without inferring or altering its topology.

Produces title-free PNG, SVG and PDF output with black branches and ordinary
text, red study labels, blue reference labels and a 0.1 substitutions/site
scale bar. The tree and the label manifest are taken from the input files.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42})
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties


def tree_utilities():
    path = Path(__file__).resolve().parent / "utils" / "root_mrbayes_midpoint.py"
    spec = importlib.util.spec_from_file_location("virome_tree_support", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_labels(path, names):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"sequence_id", "label", "role"}.issubset(reader.fieldnames or []):
            raise ValueError("Label TSV requires sequence_id, label and role columns")
        rows = {}
        for row in reader:
            name, label, role = (row.get(key, "").strip() for key in ("sequence_id", "label", "role"))
            if name in rows:
                raise ValueError(f"Duplicate label identifier: {name}")
            if not name or not label or role not in {"study", "reference", "other"}:
                raise ValueError("Each label needs an identifier, text and role study/reference/other")
            rows[name] = {"label": label, "role": role}
    if set(rows) != set(names):
        missing, extra = sorted(set(names) - set(rows)), sorted(set(rows) - set(names))
        raise ValueError(f"Label and tree identifiers differ; missing={missing}, extra={extra}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree", type=Path, help="Final midpoint-rooted Newick display tree")
    parser.add_argument("labels", type=Path, help="TSV with sequence_id, label, role")
    parser.add_argument("output_prefix", type=Path)
    parser.add_argument("--support-tree", type=Path,
                        help="Original consensus to supply support by matching unrooted splits")
    parser.add_argument("--expected-taxa", type=int, default=21)
    parser.add_argument("--width-mm", type=float, default=180)
    parser.add_argument("--height-mm", type=float)
    parser.add_argument("--label-fontsize", type=float, default=9.5, help="Points")
    parser.add_argument("--support-fontsize", type=float, default=8, help="Points")
    parser.add_argument("--scale", type=float, default=0.1, help="Substitutions per site")
    parser.add_argument("--font-family", default="DejaVu Sans")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    try:
        if any(not math.isfinite(value) or value <= 0 for value in
               (args.width_mm, args.label_fontsize, args.support_fontsize, args.scale)):
            raise ValueError("Dimensions, fonts and scale must be finite positive numbers")
        util = tree_utilities()
        tree = util.read_tree(args.tree)
        names = util.tip_names(tree)
        if len(names) != args.expected_taxa:
            raise ValueError(f"Expected {args.expected_taxa} tips, found {len(names)}")
        if len(names) < 3:
            raise ValueError("At least three tree tips are required")
        for node in tree.find_clades():
            if node is tree.root and node.branch_length is None:
                continue
            if node.branch_length is None or not math.isfinite(node.branch_length) or node.branch_length < 0:
                raise ValueError("Finite nonnegative branch lengths are required")
        labels = read_labels(args.labels, names)
        supports = util.support_by_split(tree)
        if args.support_tree:
            source = util.read_tree(args.support_tree)
            if util.tip_names(source) != names or util.nontrivial_splits(source) != util.nontrivial_splits(tree):
                raise ValueError("Support-source tips or unrooted topology do not match the display tree")
            supports = util.support_by_split(source)
        if any(value < 0 or value > 1 for value in supports.values()):
            raise ValueError("This RdRP renderer expects posterior support between 0 and 1")

        outputs = {ext: Path(str(args.output_prefix) + "." + ext)
                   for ext in ("png", "svg", "pdf", "render.json")}
        protected = {args.tree.resolve(), args.labels.resolve()}
        if args.support_tree:
            protected.add(args.support_tree.resolve())
        if any(path.resolve() in protected for path in outputs.values()):
            raise ValueError("An output path would overwrite an input")
        if not args.overwrite and any(path.exists() for path in outputs.values()):
            raise ValueError("An output already exists; choose another prefix or explicitly use --overwrite")
        args.output_prefix.parent.mkdir(parents=True, exist_ok=True)

        ordered = tree.get_terminals()  # Retain input traversal order; do not ladderize.
        height = args.height_mm if args.height_mm is not None else max(95.0, 7.0 * (len(ordered) - 1) + 25.0)
        if not math.isfinite(height) or height <= 30:
            raise ValueError("Figure height must exceed 30 mm")
        fig = plt.figure(figsize=(args.width_mm / 25.4, height / 25.4), dpi=300)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(0, args.width_mm)
        ax.set_ylim(0, height)
        ax.set_axis_off()
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        left, right, label_gap = 4.0, 3.0, 1.5
        top, bottom = height - 5.0, 18.0
        y = {tip: top - i * (top - bottom) / (len(ordered) - 1) for i, tip in enumerate(ordered)}
        for node in tree.find_clades(order="postorder"):
            if not node.is_terminal():
                y[node] = sum(y[child] for child in node.clades) / len(node.clades)
        depths = tree.depths()
        root_depth = depths[tree.root]
        distance = {node: value - root_depth for node, value in depths.items()}
        if max(distance[tip] for tip in ordered) <= 0:
            raise ValueError("Tree has no positive root-to-tip distance")

        factors = []
        for tip in ordered:
            row = labels[tip.name]
            weight = "bold" if row["role"] != "other" else "normal"
            prop = FontProperties(family=args.font_family, size=args.label_fontsize, weight=weight)
            text_px = renderer.get_text_width_height_descent(row["label"], prop, False)[0]
            available = args.width_mm - right - left - label_gap - text_px * 25.4 / fig.dpi
            if available <= 0:
                raise ValueError(f"Label does not fit figure width: {row['label']}")
            if distance[tip] > 0:
                factors.append(available / distance[tip])
        factor = min(factors) * 0.99
        if args.scale * factor > args.width_mm - left - right:
            raise ValueError("Scale bar exceeds figure width; select a smaller --scale")
        x = {node: left + distance[node] * factor for node in depths}
        seen_support = set()
        support_labels = []
        edge_number = 0
        for node in tree.find_clades(order="preorder"):
            if node.is_terminal():
                continue
            children_y = [y[child] for child in node.clades]
            line, = ax.plot([x[node], x[node]], [min(children_y), max(children_y)],
                            color="#000000", linewidth=0.7, solid_capstyle="butt")
            line.set_gid(f"branch-vertical-{edge_number}")
            edge_number += 1
            for child in node.clades:
                line, = ax.plot([x[node], x[child]], [y[child], y[child]],
                                color="#000000", linewidth=0.7, solid_capstyle="butt")
                line.set_gid(f"branch-horizontal-{edge_number}")
                edge_number += 1
                if child.is_terminal():
                    continue
                descendants = frozenset(tip.name for tip in child.get_terminals())
                key = util.split_key(descendants, names)
                value = supports.get(key)
                if value is None or key in seen_support:
                    continue
                seen_support.add(key)  # A split cut by the display root is labeled once.
                span = x[child] - x[node]
                if span < 6.0:
                    prop = FontProperties(family=args.font_family, size=args.support_fontsize)
                    label_mm = renderer.get_text_width_height_descent(f"{value:.2f}", prop, False)[0] * 25.4 / fig.dpi
                    if x[node] - 0.7 - label_mm >= 1.0:
                        tx, ha = x[node] - 0.7, "right"
                    else:
                        tx, ha = x[child] + 0.7, "left"
                else:
                    tx, ha = (x[node] + x[child]) / 2, "center"
                text = ax.text(tx, y[child] + 0.9, f"{value:.2f}", ha=ha, va="bottom",
                               color="#000000", fontsize=args.support_fontsize, family=args.font_family)
                text.set_gid(f"support-{len(support_labels)}")
                support_labels.append({"split": list(key), "posterior": value})

        colors = {"other": "#000000", "study": "#c62828", "reference": "#1565c0"}
        for tip in ordered:
            row = labels[tip.name]
            color = colors[row["role"]]
            ax.plot(x[tip], y[tip], marker="o", markersize=2.4, color=color, linestyle="none")
            text = ax.text(x[tip] + label_gap, y[tip], row["label"], ha="left", va="center",
                           color=color, fontsize=args.label_fontsize, family=args.font_family,
                           fontweight="bold" if row["role"] != "other" else "normal")
            text.set_gid("tip-" + str(ordered.index(tip) + 1))

        scale_y, scale_end = 10.0, left + args.scale * factor
        ax.plot([left, scale_end], [scale_y, scale_y], color="#000000", linewidth=0.8)
        for pos in (left, scale_end):
            ax.plot([pos, pos], [scale_y - 1.0, scale_y + 1.0], color="#000000", linewidth=0.8)
        ax.text(left, 3.0, f"{args.scale:g} substitutions/site", ha="left", va="center",
                color="#000000", fontsize=args.label_fontsize, family=args.font_family)
        for ext in ("png", "svg", "pdf"):
            fig.savefig(outputs[ext], dpi=300, facecolor="white")
        plt.close(fig)
        audit = {
            "input_tree": args.tree.name,
            "input_tree_sha256": hashlib.sha256(args.tree.read_bytes()).hexdigest(),
            "label_manifest_sha256": hashlib.sha256(args.labels.read_bytes()).hexdigest(),
            "support_source_sha256": hashlib.sha256(args.support_tree.read_bytes()).hexdigest() if args.support_tree else None,
            "tip_count": len(names),
            "topology_operation": "none; original traversal order and branch lengths retained",
            "midpoint_rooting_performed": False,
            "branches_and_ordinary_text": "#000000",
            "study_labels": "#c62828",
            "reference_labels": "#1565c0",
            "width_mm": args.width_mm, "height_mm": height,
            "label_fontsize_pt": args.label_fontsize,
            "support_fontsize_pt": args.support_fontsize,
            "scale_substitutions_per_site": args.scale,
            "support_labels": support_labels,
            "titles_subtitles_footer": "omitted; describe methods in the manuscript legend",
            "note": "Inspect label/support placement on the actual final tree before submission."
        }
        outputs["render.json"].write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        for output in outputs.values():
            print(output)
    except (OSError, ValueError) as error:
        parser.exit(2, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
