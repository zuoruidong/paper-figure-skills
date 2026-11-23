#!/usr/bin/env python3
"""Build two- or three-ring PPI networks as Cytoscape Web CX2 files.

This is a rendering utility, not a PPI inference method. Supply an existing
edge table and declare how it was derived in ``--source``.

Edge input accepts either:
  source<TAB>target<TAB>score
or STRING API columns:
  preferredName_A<TAB>preferredName_B<TAB>score

Two-ring example:
  python build_ppi_rings.py --edges edges.tsv --out ppi.cx2 \
    --rings 2 --inner-count 5 --name "PPI two-ring"

Three-ring example:
  python build_ppi_rings.py --edges edges.tsv --out ppi.cx2 \
    --rings 3 --inner-count 4 --middle-count 7 --name "PPI three-ring"

The script writes a local CX2 with preset coordinates and styles. Ring position
is a visual hierarchy, not evidence of regulation, causality, or transfer.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path
from typing import Iterable


TIMEPOINTS = ("4h", "3d", "2w", "8w")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--edges", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--rings", choices=(2, 3), type=int, default=2)
    p.add_argument("--inner-count", type=int, default=5)
    p.add_argument("--middle-count", type=int, default=7)
    p.add_argument(
        "--core-genes",
        default="",
        help="Comma-separated genes fixed to the inner ring.",
    )
    p.add_argument("--node-data", type=Path)
    p.add_argument("--inner-radius", type=float)
    p.add_argument("--middle-radius", type=float)
    p.add_argument("--outer-radius", type=float)
    p.add_argument("--inner-diameter", type=float)
    p.add_argument("--middle-diameter", type=float)
    p.add_argument("--outer-diameter", type=float)
    p.add_argument("--edge-color")
    p.add_argument("--edge-style", choices=("solid", "dashed", "dotted"))
    p.add_argument("--name", default="PPI ring network")
    p.add_argument("--description", default="")
    p.add_argument("--source", default="")
    p.add_argument("--organism", default="")
    p.add_argument("--string-version", default="")
    p.add_argument("--minimum-score", default="")
    return p.parse_args()


def read_delimited(path: Path) -> list[dict[str, str]]:
    sample = path.read_text(encoding="utf-8")[:4096]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,")
    except csv.Error as exc:
        raise ValueError("Input table must be tab- or comma-delimited") from exc
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, dialect=dialect))


def read_edges(path: Path) -> tuple[list[dict[str, float | str]], Counter[str]]:
    rows = read_delimited(path)
    if not rows:
        raise ValueError("Edge table is empty")
    string_format = "preferredName_A" in rows[0]
    if not string_format and not {"source", "target"}.issubset(rows[0]):
        raise ValueError(
            "Edge table needs source/target or STRING preferredName_A/B columns"
        )

    edges: list[dict[str, float | str]] = []
    degree: Counter[str] = Counter()
    for row in rows:
        a = row["preferredName_A"] if string_format else row["source"]
        b = row["preferredName_B"] if string_format else row["target"]
        a, b = a.strip(), b.strip()
        if not a or not b:
            continue
        try:
            score = float(row.get("score") or 1.0)
        except ValueError as exc:
            raise ValueError(f"Non-numeric edge score: {row.get('score')}") from exc
        edges.append({"source": a, "target": b, "score": score})
        degree[a] += 1
        degree[b] += 1
    return edges, degree


def read_node_data(path: Path | None) -> dict[str, dict[str, str]]:
    if path is None:
        return {}
    rows = read_delimited(path)
    return {
        row["symbol"]: row
        for row in rows
        if row.get("symbol")
    }


def defaults(args: argparse.Namespace) -> dict[str, object]:
    if args.rings == 2:
        values = {
            "radii": {
                "inner": 185.0,
                "outer": 315.0,
            },
            "diameters": {
                "inner": 86.0,
                "outer": 58.0,
            },
            "colors": {
                "inner": "#D73027",
                "outer": "#F28E2B",
            },
            "label_colors": {
                "inner": "#FFFFFF",
                "outer": "#3A2100",
            },
            "border_colors": {
                "inner": "#8B1A1A",
                "outer": "#A64200",
            },
            "edge_color": "#E7B416",
            "edge_style": "dashed",
        }
    else:
        values = {
            "radii": {
                "inner": 95.0,
                "middle": 205.0,
                "outer": 320.0,
            },
            "diameters": {
                "inner": 86.0,
                "middle": 60.0,
                "outer": 42.0,
            },
            "colors": {
                "inner": "#D73027",
                "middle": "#F28E2B",
                "outer": "#F6DF86",
            },
            "label_colors": {
                "inner": "#FFFFFF",
                "middle": "#3A2100",
                "outer": "#4D4A3A",
            },
            "border_colors": {
                "inner": "#941C1C",
                "middle": "#A94E00",
                "outer": "#B89B42",
            },
            "edge_color": "#7D8589",
            "edge_style": "solid",
        }

    for ring in values["radii"]:
        radius = getattr(args, f"{ring}_radius")
        if radius is not None:
            values["radii"][ring] = radius
        diameter = getattr(args, f"{ring}_diameter")
        if diameter is not None:
            values["diameters"][ring] = diameter
    if args.edge_color:
        values["edge_color"] = args.edge_color
    if args.edge_style:
        values["edge_style"] = args.edge_style

    ordered_radii = list(values["radii"].values())
    if any(radius <= 0 for radius in ordered_radii):
        raise ValueError("All ring radii must be positive")
    if any(a >= b for a, b in zip(ordered_radii, ordered_radii[1:])):
        raise ValueError("Ring radii must increase from inner to outer")
    if any(size <= 0 for size in values["diameters"].values()):
        raise ValueError("All node diameters must be positive")
    return values


def assign_rings(
    args: argparse.Namespace, degree: Counter[str]
) -> tuple[dict[str, str], dict[str, list[str]]]:
    ranked = [
        gene
        for gene, _ in sorted(degree.items(), key=lambda item: (-item[1], item[0]))
    ]
    if args.core_genes.strip():
        inner = [
            gene.strip()
            for gene in args.core_genes.split(",")
            if gene.strip()
        ]
        missing = set(inner) - set(ranked)
        if missing:
            raise ValueError(f"Core genes absent from edges: {sorted(missing)}")
        remaining = [gene for gene in ranked if gene not in set(inner)]
    else:
        if args.inner_count <= 0:
            raise ValueError("--inner-count must be positive")
        inner = ranked[: args.inner_count]
        remaining = ranked[args.inner_count :]

    if args.rings == 2:
        groups = {"inner": inner, "outer": remaining}
    else:
        if args.middle_count <= 0:
            raise ValueError("--middle-count must be positive")
        if args.middle_count >= len(remaining):
            raise ValueError("Three-ring layout needs at least one outer node")
        groups = {
            "inner": inner,
            "middle": remaining[: args.middle_count],
            "outer": remaining[args.middle_count :],
        }
    if any(not names for names in groups.values()):
        raise ValueError("Every ring must contain at least one node")

    ring = {
        gene: ring_name
        for ring_name, genes in groups.items()
        for gene in genes
    }
    return ring, groups


def continuous_map(values: Iterable[float], low: float, high: float) -> list[dict]:
    vals = list(values)
    minimum, maximum = min(vals), max(vals)
    if minimum == maximum:
        maximum = minimum + 1e-9
    return [
        {
            "max": minimum,
            "maxVPValue": low,
            "includeMin": False,
            "includeMax": True,
        },
        {
            "min": minimum,
            "max": maximum,
            "minVPValue": low,
            "maxVPValue": high,
            "includeMin": True,
            "includeMax": True,
        },
        {
            "min": maximum,
            "minVPValue": high,
            "includeMin": False,
            "includeMax": False,
        },
    ]


def discrete_map(attribute: str, values: dict[str, object]) -> dict:
    return {
        "type": "DISCRETE",
        "definition": {
            "attribute": attribute,
            "map": [{"v": key, "vp": value} for key, value in values.items()],
        },
    }


def style_aspect(
    style: dict[str, object], edges: list[dict[str, float | str]]
) -> dict:
    sans = {
        "FONT_FAMILY": "Arial",
        "FONT_STYLE": "normal",
        "FONT_WEIGHT": "normal",
    }
    bold = {
        "FONT_FAMILY": "Arial",
        "FONT_STYLE": "normal",
        "FONT_WEIGHT": "bold",
    }
    center = {
        "HORIZONTAL_ALIGN": "center",
        "VERTICAL_ALIGN": "center",
        "HORIZONTAL_ANCHOR": "center",
        "VERTICAL_ANCHOR": "center",
        "MARGIN_X": 0,
        "MARGIN_Y": 0,
        "JUSTIFICATION": "center",
    }
    radii = style["radii"]
    font_sizes = (
        {"inner": 13, "outer": 11}
        if len(radii) == 2
        else {"inner": 13, "middle": 11, "outer": 9}
    )
    label_widths = (
        {"inner": 110, "outer": 90}
        if len(radii) == 2
        else {"inner": 110, "middle": 100, "outer": 80}
    )
    return {
        "default": {
            "network": {"NETWORK_BACKGROUND_COLOR": "#FFFFFF"},
            "node": {
                "NODE_BORDER_COLOR": "#777777",
                "NODE_BORDER_STYLE": "solid",
                "NODE_BORDER_OPACITY": 1,
                "NODE_BORDER_WIDTH": 1.5,
                "NODE_BACKGROUND_COLOR": "#F6DF86",
                "NODE_HEIGHT": 42,
                "NODE_WIDTH": 42,
                "NODE_LABEL": "",
                "NODE_LABEL_COLOR": "#333333",
                "NODE_LABEL_FONT_FACE": bold,
                "NODE_LABEL_FONT_SIZE": 9,
                "NODE_LABEL_OPACITY": 1,
                "NODE_LABEL_POSITION": center,
                "NODE_LABEL_ROTATION": 0,
                "NODE_LABEL_MAX_WIDTH": 100,
                "NODE_BACKGROUND_OPACITY": 1,
                "NODE_SELECTED_PAINT": "#6A51A3",
                "NODE_SHAPE": "ellipse",
                "NODE_VISIBILITY": "element",
                "NODE_Z_LOCATION": 0,
            },
            "edge": {
                "EDGE_LABEL": "",
                "EDGE_LABEL_COLOR": "#222222",
                "EDGE_LABEL_FONT_FACE": sans,
                "EDGE_LABEL_FONT_SIZE": 9,
                "EDGE_LABEL_OPACITY": 1,
                "EDGE_LABEL_ROTATION": 0,
                "EDGE_LABEL_MAX_WIDTH": 100,
                "EDGE_LINE_STYLE": style["edge_style"],
                "EDGE_OPACITY": 0.5,
                "EDGE_SELECTED_PAINT": "#6A51A3",
                "EDGE_SOURCE_ARROW_COLOR": style["edge_color"],
                "EDGE_SOURCE_ARROW_SHAPE": "none",
                "EDGE_LINE_COLOR": style["edge_color"],
                "EDGE_TARGET_ARROW_COLOR": style["edge_color"],
                "EDGE_TARGET_ARROW_SHAPE": "none",
                "EDGE_VISIBILITY": "element",
                "EDGE_WIDTH": 1.0,
                "EDGE_Z_LOCATION": 0,
            },
        },
        "nodeMapping": {
            "NODE_BACKGROUND_COLOR": discrete_map("ring", style["colors"]),
            "NODE_LABEL_COLOR": discrete_map("ring", style["label_colors"]),
            "NODE_BORDER_COLOR": discrete_map("ring", style["border_colors"]),
            "NODE_HEIGHT": discrete_map("ring", style["diameters"]),
            "NODE_WIDTH": discrete_map("ring", style["diameters"]),
            "NODE_LABEL_FONT_SIZE": discrete_map("ring", font_sizes),
            "NODE_LABEL_MAX_WIDTH": discrete_map("ring", label_widths),
            "NODE_LABEL": {
                "type": "PASSTHROUGH",
                "definition": {"attribute": "label"},
            },
        },
        "edgeMapping": {
            "EDGE_WIDTH": {
                "type": "CONTINUOUS",
                "definition": {
                    "attribute": "score",
                    "map": continuous_map(
                        [float(edge["score"]) for edge in edges], 0.7, 2.2
                    ),
                },
            }
        },
    }


def cx2_document(
    *,
    args: argparse.Namespace,
    nodes: list[dict[str, object]],
    edges: list[dict[str, float | str]],
    style: dict[str, object],
) -> list[dict]:
    node_ids = {str(node["id"]): index + 1 for index, node in enumerate(nodes)}
    node_attributes = [
        "label",
        "degree",
        "ring",
        "mean_log2FC",
        *[f"log2FC_{tp}" for tp in TIMEPOINTS],
    ]
    node_types = {
        "label": {"d": "string"},
        "degree": {"d": "integer"},
        "ring": {"d": "string"},
        "mean_log2FC": {"d": "double"},
        **{f"log2FC_{tp}": {"d": "double"} for tp in TIMEPOINTS},
    }
    cx_nodes = [
        {
            "id": node_ids[str(node["id"])],
            "x": round(float(node["x"]), 6),
            "y": round(float(node["y"]), 6),
            "v": {key: node[key] for key in node_attributes},
        }
        for node in nodes
    ]
    cx_edges = [
        {
            "id": index,
            "s": node_ids[str(edge["source"])],
            "t": node_ids[str(edge["target"])],
            "v": {
                "name": f"{edge['source']} (pp) {edge['target']}",
                "interaction": "pp",
                "score": edge["score"],
            },
        }
        for index, edge in enumerate(edges, start=1)
    ]
    return [
        {"CXVersion": "2.0", "hasFragments": False},
        {
            "metaData": [
                {"name": "attributeDeclarations", "elementCount": 1},
                {"name": "networkAttributes", "elementCount": 1},
                {"name": "nodes", "elementCount": len(cx_nodes)},
                {"name": "edges", "elementCount": len(cx_edges)},
                {"name": "visualProperties", "elementCount": 1},
                {"name": "nodeBypasses", "elementCount": 0},
                {"name": "edgeBypasses", "elementCount": 0},
                {"name": "visualEditorProperties", "elementCount": 1},
                {"name": "cyHiddenAttributes", "elementCount": 1},
            ]
        },
        {
            "attributeDeclarations": [
                {
                    "networkAttributes": {
                        "name": {"d": "string"},
                        "description": {"d": "string"},
                        "organism": {"d": "string"},
                        "source": {"d": "string"},
                        "STRING version": {"d": "string"},
                        "STRING minimum combined score": {"d": "string"},
                    },
                    "nodes": node_types,
                    "edges": {
                        "interaction": {"d": "string"},
                        "name": {"d": "string"},
                        "score": {"d": "double"},
                    },
                }
            ]
        },
        {
            "networkAttributes": [
                {
                    "name": args.name,
                    "description": args.description,
                    "organism": args.organism,
                    "source": args.source,
                    "STRING version": args.string_version,
                    "STRING minimum combined score": args.minimum_score,
                }
            ]
        },
        {"nodes": cx_nodes},
        {"edges": cx_edges},
        {"visualProperties": [style_aspect(style, edges)]},
        {"nodeBypasses": []},
        {"edgeBypasses": []},
        {
            "visualEditorProperties": [
                {
                    "properties": {
                        "nodeSizeLocked": True,
                        "arrowColorMatchesEdge": False,
                        "tableDisplayConfiguration": {
                            "nodeTable": {
                                "columnConfiguration": [
                                    {"attributeName": name, "visible": True}
                                    for name in node_attributes
                                ]
                            },
                            "edgeTable": {
                                "columnConfiguration": [
                                    {"attributeName": name, "visible": True}
                                    for name in ("interaction", "name", "score")
                                ]
                            },
                        },
                    }
                }
            ]
        },
        {"cyHiddenAttributes": [{"n": "layoutAlgorithm", "v": "Preset"}]},
        {"status": [{"error": "", "success": True}]},
    ]


def main() -> None:
    args = parse_args()
    style = defaults(args)
    edges, degree = read_edges(args.edges)
    ring, groups = assign_rings(args, degree)
    node_data = read_node_data(args.node_data)

    nodes: list[dict[str, object]] = []
    for gene in sorted(degree):
        row = node_data.get(gene, {})
        values: dict[str, object] = {
            "id": gene,
            "label": row.get("label") or gene,
            "degree": degree[gene],
            "ring": ring[gene],
            "mean_log2FC": (
                float(row["mean_log2FC"]) if row.get("mean_log2FC") else None
            ),
        }
        for tp in TIMEPOINTS:
            values[f"log2FC_{tp}"] = (
                float(row[f"log2FC_{tp}"])
                if row.get(f"log2FC_{tp}")
                else None
            )
        nodes.append(values)

    by_id = {str(node["id"]): node for node in nodes}
    for ring_name, names in groups.items():
        radius = float(style["radii"][ring_name])
        for index, gene in enumerate(names):
            angle = -math.pi / 2 + 2 * math.pi * index / len(names)
            by_id[gene]["x"] = 700.0 + radius * math.cos(angle)
            by_id[gene]["y"] = 400.0 + radius * math.sin(angle)

    data = cx2_document(args=args, nodes=nodes, edges=edges, style=style)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")

    print(
        json.dumps(
            {
                "output": str(args.out),
                "rings": args.rings,
                "nodes": len(nodes),
                "edges": len(edges),
                "ring_counts": {
                    key: len(value) for key, value in groups.items()
                },
                "radii": style["radii"],
                "inner_genes": groups["inner"],
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
