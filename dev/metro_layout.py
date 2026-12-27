"""Place the sections of the metro map close together, and keep one order of the lines.

nf-metro puts the sections in columns, so one wide section makes gaps in the other rows. After the turn
into the last row it also draws the lines in the wrong order. This script measures the map and writes the
corrections into its last line (%%metro edits). They are calculated again each time, so the map can change.
It runs in `dev/nfdev metro`.
"""

import sys
import warnings
from importlib.metadata import version
from pathlib import Path

from nf_metro import api
from nf_metro.edits import edits_from_json_list, snapshot_geometry
from nf_metro.edits.embed import embed_edits, strip_embedded_edits
from nf_metro.themes import resolve_theme


# Space between the boxes. The titles stand above the boxes, so the rows need more
COLUMN_GAP = 32
ROW_GAP = 56


def turns(shape, moved):
    """The lines that turn from one row into the next, moved with the sections at both ends.

    The ports are fixed as well. Otherwise nf-metro takes the shortest way through the sections.
    """
    edits, fixed = [], set()
    for name, route in shape["routes"].items():
        if not route["inter_section"]:
            continue
        first, second = (shape["ports"][route[end]]["section"] for end in ("source", "target"))
        points = route["points"]
        if len(points) != 4 or shape["sections"][first]["grid"]["row"] == shape["sections"][second]["grid"]["row"]:
            continue
        # The turn keeps its distance to the section that is further out
        outer = max if points[1][0] > points[0][0] else min
        near = outer((first, points[0][0]), (second, points[3][0]), key=lambda end: end[1])[0]
        (x1, y1), (x2, y2), out = moved[first], moved[second], moved[near][0]
        after = [[points[0][0] + x1, points[0][1] + y1], [points[1][0] + out, points[1][1] + y1], [points[2][0] + out, points[2][1] + y2], [points[3][0] + x2, points[3][1] + y2]]
        edits.append({"op": "route_shape", "route": name, "before": points, "after": after})
        for port, (x, y) in ((route["source"], moved[first]), (route["target"], moved[second])):
            if port not in fixed:
                fixed.add(port)
                now = shape["ports"][port]
                edits.append({"op": "move_port", "port": port, "before": [now["x"], now["y"]], "after": [now["x"] + x, now["y"] + y]})
    return edits


def close_together(shape):
    """New places of all sections and of the legend, and the sections of the last row.

    The first two rows end at the same right edge, where the lines turn. The second and the last row start at the same left edge.
    """
    box = {name: section["bbox"] for name, section in shape["sections"].items()}
    rows = {}
    for name in sorted(box, key=lambda name: box[name]["x"]):
        rows.setdefault(shape["sections"][name]["grid"]["row"], []).append(name)
    rows = [rows[number] for number in sorted(rows)]
    width = [sum(box[name]["w"] for name in row) + COLUMN_GAP * (len(row) - 1) for row in rows]
    left = min(box[name]["x"] for name in rows[-1])
    right = left + width[1]
    top = min(box[name]["y"] for name in rows[0])
    edits = []
    for row, x in zip(rows, (right - width[0], left, left), strict=True):
        old = min(box[name]["y"] for name in row)
        for name in row:
            now = box[name]
            edits.append({"op": "move_section", "section": name, "before": [now["x"], now["y"]], "after": [x, now["y"] - old + top]})
            x += now["w"] + COLUMN_GAP
        top += max(box[name]["y"] + box[name]["h"] for name in row) - old + ROW_GAP
    edits += turns(shape, {edit["section"]: [new - old for new, old in zip(edit["after"], edit["before"], strict=True)] for edit in edits})
    # The last row leaves space for the legend at its end
    legend = shape["legends"]["legend"]
    edits.append({"op": "move_legend", "legend": "legend", "before": [legend["x"], legend["y"]], "after": [right - legend["w"], top - ROW_GAP - legend["h"]]})
    edits.append({"op": "fit_canvas", "canvas": "canvas", "before": False, "after": True})
    return rows[-1], edits


def wrong_order(shape, sections, lines):
    """Bundles in these sections whose lines are not in the order of the legend."""
    home = {name: place["section"] for kind in ("stations", "ports", "junctions") for name, place in shape[kind].items()}
    found = []
    for name, bundle in shape["bundles"].items():
        route = shape["routes"][next(iter(bundle["routes"].values()))]
        right = [line for line in lines if line in bundle["lines"]]
        if home.get(route["source"]) in sections and home.get(route["target"]) in sections and bundle["lines"] != right:
            found.append({"op": "bundle_order", "bundle": name, "before": bundle["lines"], "after": right})
    return found


def main(path):
    warnings.simplefilter("ignore")
    source = strip_embedded_edits(path.read_text())
    graph = api.prepare_graph(source)
    plan = api.editable_engine_plan(graph, resolve_theme(graph))
    shape = snapshot_geometry(plan)
    last_row, moves = close_together(shape)
    result = api.render_editable(plan, moves + wrong_order(shape, last_row, list(graph.lines)), include_baseline=False)
    problems = [str(one) for name in ("skipped", "drifted", "rule_warnings") for one in result[name]]
    problems += [f"the lines of {one['bundle']} are not in order" for one in wrong_order(result["geometry"], last_row, list(graph.lines))]
    if problems:
        sys.exit("ERROR: the map could not be arranged. " + "; ".join(problems))
    path.write_text(embed_edits(source, edits_from_json_list(result["edits"]), version("nf-metro")))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
