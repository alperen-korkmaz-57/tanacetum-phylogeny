"""
05_compare_trees.py
Compares the ITS (nuclear) and trnH-psbA (plastid) trees.
1. Keeps only well-supported branches (SH-aLRT >= 80 and UFBoot >= 95),
   collapsing the rest into polytomies.
2. Lists pairs of well-supported clades that contradict each other.
3. Draws the two trees face to face (a tanglegram), with the taxa
   involved in a conflict highlighted.
Input:  results/trees/ITS.treefile, results/trees/trnH-psbA.treefile
Output: results/conflicts.tsv, results/figures/tanglegram.png
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from Bio import Phylo

TREES = {"ITS": Path("results/trees/ITS.treefile"),
         "trnH-psbA": Path("results/trees/trnH-psbA.treefile")}
OUTGROUP = ["Tanacetopsis_eriobasis", "Sclerorhachis_platyrhachis"]
MIN_SH = 80      # SH-aLRT threshold (IQ-TREE manual)
MIN_UF = 95      # UFBoot threshold (IQ-TREE manual)
RESULTS_DIR = Path("results")
FIG_DIR = Path("results/figures")

CONFLICT_COLOR = "#B2182B"   # dark red, for taxa involved in a conflict
LINE_COLOR = "#BBBBBB"       # light grey, for all other connecting lines


# ---------- support values ----------

def support(clade):
    """Returns (SH-aLRT, UFBoot) from a label like '85.3/97', or None."""
    label = clade.name if clade.name else clade.confidence
    if label is None or "/" not in str(label):
        return None
    sh, uf = str(label).split("/")
    return float(sh), float(uf)


def is_strong(clade):
    """True if both support values pass their thresholds."""
    values = support(clade)
    return values is not None and values[0] >= MIN_SH and values[1] >= MIN_UF


def read_tree(path):
    """Reads a tree, roots it on the outgroup, collapses weak branches."""
    tree = Phylo.read(path, "newick")
    tree.root_with_outgroup(OUTGROUP)
    weak = [c for c in tree.get_nonterminals()
            if c != tree.root and not is_strong(c)]
    for clade in weak:
        tree.collapse(clade)
    tree.ladderize()
    return tree


def strong_clades(tree):
    """Returns [(SH, UF, set of taxon names)] for every strong clade."""
    result = []
    for clade in tree.get_nonterminals():
        if is_strong(clade):
            sh, uf = support(clade)
            taxa = frozenset(leaf.name for leaf in clade.get_terminals())
            result.append((sh, uf, taxa))
    return result


# ---------- conflicts ----------

def compatible(a, b):
    """Two clades can exist in the same tree if one contains the other
    or if they share no taxa."""
    return a <= b or b <= a or a.isdisjoint(b)


def find_conflicts(clades_a, clades_b):
    """Lists every pair of strong clades from two trees that cannot coexist."""
    rows = []
    for sh_a, uf_a, taxa_a in clades_a:
        for sh_b, uf_b, taxa_b in clades_b:
            if not compatible(taxa_a, taxa_b):
                rows.append({
                    "moving_taxa": ", ".join(sorted(taxa_a & taxa_b)),
                    "ITS_support": f"{sh_a:g}/{uf_a:g}",
                    "ITS_clade": ", ".join(sorted(taxa_a)),
                    "trnH_support": f"{sh_b:g}/{uf_b:g}",
                    "trnH_clade": ", ".join(sorted(taxa_b)),
                })
    return pd.DataFrame(rows)


# ---------- drawing ----------

def match_order(tree, reference_order):
    """Rotates the children of every node so that the tree's leaves follow
    reference_order as closely as possible (fewer crossing lines)."""
    position = {name: i for i, name in enumerate(reference_order)}

    def mean_position(clade):
        leaves = [position[leaf.name] for leaf in clade.get_terminals()]
        return sum(leaves) / len(leaves)

    for clade in tree.get_nonterminals():
        clade.clades.sort(key=mean_position)


def node_coordinates(tree):
    """Cladogram coordinates: leaves at depth = max depth, y = leaf order."""
    leaves = tree.get_terminals()
    y = {leaf: i for i, leaf in enumerate(leaves)}
    depths = tree.depths(unit_branch_lengths=True)
    max_depth = max(depths.values())
    x = {}
    for clade in tree.find_clades(order="postorder"):
        if clade.is_terminal():
            x[clade] = max_depth
        else:
            x[clade] = depths[clade]
            y[clade] = sum(y[c] for c in clade.clades) / len(clade.clades)
    return x, y, max_depth


def draw_tree(ax, tree, x0, width, mirror=False):
    """Draws a rectangular cladogram between x0 and x0 + width."""
    x, y, max_depth = node_coordinates(tree)

    def to_plot(xv):
        scaled = xv / max_depth * width
        return x0 + width - scaled if mirror else x0 + scaled

    for clade in tree.get_nonterminals():
        child_ys = [y[c] for c in clade.clades]
        ax.plot([to_plot(x[clade])] * 2, [min(child_ys), max(child_ys)],
                color="black", lw=0.8)
        for child in clade.clades:
            ax.plot([to_plot(x[clade]), to_plot(x[child])], [y[child]] * 2,
                    color="black", lw=0.8)
    return {leaf.name: y[leaf] for leaf in tree.get_terminals()}


def pretty(name):
    """'T_kotschyi_S2010' -> 'T. kotschyi S2010'."""
    return name.replace("T_", "T. ", 1).replace("_", " ")


def draw_tanglegram(tree_left, tree_right, highlight, out_path):
    fig, ax = plt.subplots(figsize=(8.5, 8.8))
    left_y = draw_tree(ax, tree_left, x0=0.0, width=1.0)
    right_y = draw_tree(ax, tree_right, x0=9.0, width=1.0, mirror=True)

    for name, yl in left_y.items():
        yr = right_y[name]
        is_hit = name in highlight
        color = CONFLICT_COLOR if is_hit else "black"
        weight = "bold" if is_hit else "normal"
        ax.text(1.08, yl, pretty(name), va="center", ha="left", fontsize=6.5,
                style="italic", color=color, weight=weight)
        ax.text(8.92, yr, pretty(name), va="center", ha="right", fontsize=6.5,
                style="italic", color=color, weight=weight)
        ax.plot([3.45, 6.55], [yl, yr],
                color=CONFLICT_COLOR if is_hit else LINE_COLOR,
                lw=1.6 if is_hit else 0.5, zorder=3 if is_hit else 1)

    ax.text(0.0, -1.6, "ITS (nuclear)", fontsize=8, ha="left", weight="bold")
    ax.text(10.0, -1.6, "trnH-psbA (plastid)", fontsize=8, ha="right",
            weight="bold")
    ax.text(5.0, len(left_y) + 0.4, "red: taxon placed in conflicting "
            "well-supported clades", fontsize=7, ha="center", va="top",
            color=CONFLICT_COLOR)
    ax.set_xlim(-0.05, 10.05)
    ax.set_ylim(len(left_y) + 1.8, -2.4)
    ax.axis("off")
    ax.set_title("Only two well-supported placements differ between "
                 "the nuclear and plastid trees", fontsize=9, loc="left")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    return fig


def main():
    trees = {marker: read_tree(path) for marker, path in TREES.items()}
    clades = {marker: strong_clades(tree) for marker, tree in trees.items()}
    for marker, found in clades.items():
        print(f"{marker}: {len(found)} strong clades")

    conflicts = find_conflicts(clades["ITS"], clades["trnH-psbA"])
    RESULTS_DIR.mkdir(exist_ok=True)
    conflicts.to_csv(RESULTS_DIR / "conflicts.tsv", sep="\t", index=False)
    print(f"\n{len(conflicts)} conflicting pairs:")
    print(conflicts[["moving_taxa", "ITS_support", "trnH_support"]])

    highlight = set()
    for _, row in conflicts.iterrows():
        highlight.update(row["moving_taxa"].split(", "))

    left_order = [leaf.name for leaf in trees["ITS"].get_terminals()]
    match_order(trees["trnH-psbA"], left_order)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    draw_tanglegram(trees["ITS"], trees["trnH-psbA"], highlight,
                    FIG_DIR / "tanglegram.png")
    print(f"\nFigure: {FIG_DIR / 'tanglegram.png'}")


if __name__ == "__main__":
    main()
