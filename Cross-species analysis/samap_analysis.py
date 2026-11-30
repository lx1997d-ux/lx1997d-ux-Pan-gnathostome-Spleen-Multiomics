#!/usr/bin/env python3
"""Fit SAMap, export mapping scores and visualize cross-species alignments."""
import argparse
from pathlib import Path
from itertools import combinations


def species_ids(value):
    ids = value.split("_")
    if len(ids) < 2 or len(ids) != len(set(ids)) or any(
        len(x) != 2 or not x.isalnum() or not x.isascii() for x in ids
    ):
        raise argparse.ArgumentTypeError("Supply distinct two-character IDs separated by underscores.")
    return ids


def fit(args):
    from samap.mapping import SAMAP
    from samap.utils import save_samap

    files = {sp: str(args.h5ad / f"{sp}.h5ad") for sp in args.species}
    for filename in files.values():
        if not Path(filename).is_file():
            raise FileNotFoundError(filename)
    for a, b in combinations(sorted(args.species), 2):
        for x, y in [(a, b), (b, a)]:
            path = args.maps / f"{a}{b}" / f"{x}_to_{y}.txt"
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError(f"Missing or empty filtered BLAST map: {path}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    sm = SAMAP(files, f_maps=str(args.maps) + "/")
    sm.run()
    save_samap(sm, str(args.out))


def adjacent_links(matrix, order, threshold):
    """Original Sankey rule: threshold, deduplicate and retain adjacent species."""
    import numpy as np
    import pandas as pd

    if not matrix.index.is_unique or not matrix.columns.is_unique or set(matrix.index) != set(matrix.columns):
        raise ValueError("Mapping scores must have identical unique row and column labels.")
    matrix = matrix.loc[matrix.index, matrix.index]
    values = matrix.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Mapping scores must be finite and nonnegative.")
    if not np.allclose(values, values.T, rtol=1e-7, atol=1e-10):
        raise ValueError("Asymmetric mapping scores: verify the original score direction before plotting.")
    depth = {sp: i for i, sp in enumerate(order)}
    nodes = list(matrix.index)
    node_depth = {node: depth[node.split('_', 1)[0]] for node in nodes}
    keep = np.triu((values >= threshold) & (values > 0), k=1)
    rows = []
    for i, j in zip(*np.nonzero(keep)):
        a, b = nodes[i], nodes[j]
        if abs(node_depth[a] - node_depth[b]) != 1:
            continue
        if node_depth[a] > node_depth[b]:
            a, b = b, a
        rows.append((a, b, values[i, j]))
    return pd.DataFrame(rows, columns=["source", "target", "Value"]), node_depth


def plot(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scanpy as sc
    from samap.analysis import get_mapping_scores, GenePairFinder
    from samap.utils import load_samap

    if args.threshold is not None and not 0 <= args.threshold <= 1:
        raise ValueError("Alignment threshold must be between 0 and 1.")
    args.out.mkdir(parents=True, exist_ok=True)
    sm = load_samap(str(args.model))
    if set(args.species) != set(sm.sams):
        raise ValueError("Species IDs do not match the saved SAMap object.")
    keys = {sp: args.celltype for sp in args.species}
    for sp in args.species:
        adata = sm.sams[sp].adata
        if args.celltype not in adata.obs or "X_umap_samap" not in adata.obsm:
            raise ValueError(f"Missing cell-type annotation or SAMap UMAP for {sp}.")
        adata.obsm["X_umap"] = adata.obsm["X_umap_samap"]
        fig, ax = plt.subplots(figsize=(8, 7))
        sc.pl.umap(adata, color=args.celltype, ax=ax, show=False)
        fig.savefig(args.out / f"{sp}_umap.png", dpi=600, bbox_inches="tight")
        plt.close(fig)
    prefix = "_".join(args.species)
    _, matrix = get_mapping_scores(sm, keys, n_top=0)
    matrix.to_csv(args.out / f"{prefix}_MappingTable.tsv", sep="\t")
    gene_pairs = GenePairFinder(sm, keys=keys).find_all(thr=0.05)
    gene_pairs.to_csv(args.out / f"{prefix}_genepairs.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(9, 8))
    sc.pl.umap(sm.samap.adata, color="species", ax=ax, show=False)
    fig.savefig(args.out / f"{prefix}_umap.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    if args.threshold is None:
        return

    links, depths = adjacent_links(matrix, args.species, args.threshold)
    links.to_csv(args.out / f"{prefix}_sankey_links.tsv", sep="\t", index=False)
    if links.empty:
        print("No adjacent-species links at this threshold; Sankey plot skipped.")
        return
    # depth_map is provided by the SAMap-compatible HoloViews fork.
    import holoviews as hv
    hv.extension("bokeh", logo=False)
    hv.output(size=100)

    def adjust_range(p, _):
        p.handles['plot'].sizing_mode = 'scale_width'
        p.handles['plot'].x_range.start = -600
        p.handles['plot'].x_range.end = 1500

    sankey = hv.Sankey(links, kdims=["source", "target"], vdims=["Value"]).opts(
        cmap="Colorblind", label_position="outer", edge_line_width=0,
        show_values=False, node_padding=4, depth_map=depths, node_alpha=1.0,
        node_width=20, node_sort=True, frame_height=1000, frame_width=1200,
        bgcolor="snow", apply_ranges=True, hooks=[adjust_range]
    )
    hv.save(sankey, filename=str(args.out / f"{prefix}_{args.threshold}.sankey.html"), fmt="html")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    run = sub.add_parser("fit", help="Run SAMap with filtered reciprocal BLAST maps")
    run.add_argument("--species", type=species_ids, required=True)
    run.add_argument("--h5ad", type=Path, required=True)
    run.add_argument("--maps", type=Path, required=True)
    run.add_argument("--out", type=Path, required=True)
    run.set_defaults(func=fit)
    draw = sub.add_parser("plot", help="Export mapping scores and plots from a trusted saved model")
    draw.add_argument("--species", type=species_ids, required=True, help="Species in Sankey order")
    draw.add_argument("--model", type=Path, required=True)
    draw.add_argument("--threshold", type=float, help="Generate the Sankey plot at this score threshold")
    draw.add_argument("--celltype", default="celltype")
    draw.add_argument("--out", type=Path, required=True)
    draw.set_defaults(func=plot)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
