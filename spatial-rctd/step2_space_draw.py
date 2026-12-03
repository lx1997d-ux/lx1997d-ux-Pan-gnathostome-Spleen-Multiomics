#!/usr/bin/env python3
"""Plot precomputed RCTD weights on a spatial AnnData object."""

import argparse
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True, help="Spatial H5AD")
    parser.add_argument("--weights", type=Path, required=True, help="Tab-delimited RCTD weights (.tsv or text .xls)")
    parser.add_argument("--show-celltype", "--show_celltype", required=True,
                        help="Comma-separated cell types")
    parser.add_argument("--out", type=Path, required=True, help="Output stem without extension")
    parser.add_argument("--coords-key", default="X_spatial", help="Coordinate key in obsm")
    parser.add_argument("--library-id", help="Library to use when uns['spatial'] has several")
    parser.add_argument("--size", type=float, default=1.0)
    background = parser.add_mutually_exclusive_group()
    background.add_argument("--reference", type=Path, help="H5AD supplying spatial scale metadata")
    background.add_argument("--image", "--plt_path", type=Path, help="Aligned tissue image")
    parser.add_argument("--scale", type=float, help="Override the hires scale factor")
    parser.add_argument("--spot-diameter", type=float, help="Override the full-resolution spot diameter")
    return parser.parse_args()


def main():
    args = parse_args()

    import matplotlib as mpl

    mpl.use("Agg")

    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import scanpy as sc
    from cell2location.plt import plot_spatial
    from PIL import Image

    selected = [label.strip() for label in args.show_celltype.split(",") if label.strip()]
    if not 1 <= len(selected) == len(set(selected)) <= 7:
        raise ValueError("Supply one to seven distinct cell types for the overlay.")

    adata = sc.read_h5ad(args.adata)
    weights = pd.read_csv(args.weights, sep="\t", dtype={"id": str})
    metadata_columns = {"id", "x", "y", "new.ident"}
    if "id" not in weights or weights["id"].isna().any() or weights["id"].duplicated().any():
        raise ValueError("The weights table must have a unique, nonempty id for every row.")

    columns = [
        name for name in weights.columns
        if name not in metadata_columns and not name.startswith("Unnamed:")
    ]
    missing = [name for name in selected if name not in columns]
    if missing:
        raise ValueError(f"Cell types missing from the weights table: {', '.join(missing)}")

    matched = weights.set_index("id")[columns].apply(pd.to_numeric).reindex(adata.obs_names)
    has_weights = np.isfinite(matched.to_numpy()).all(axis=1)
    if not has_weights.any():
        raise ValueError("No H5AD spots matched complete RCTD weights by barcode.")
    adata = adata[has_weights].copy()
    for name in columns:
        adata.obs[name] = matched.loc[adata.obs_names, name]
    print(f"Plotting {adata.n_obs} matched spots.")

    coords_key = args.coords_key
    if coords_key == "X_spatial" and coords_key not in adata.obsm:
        coords_key = "spatial"
    if coords_key not in adata.obsm:
        raise ValueError(f"No spatial coordinates found under obsm[{coords_key!r}].")
    coords = np.asarray(adata.obsm[coords_key], dtype=float)
    if coords.shape != (adata.n_obs, 2) or not np.isfinite(coords).all():
        raise ValueError("Spatial coordinates must be an N × 2 matrix of finite x/y values.")
    adata.obsm["spatial"] = coords

    source = sc.read_h5ad(args.reference) if args.reference else adata
    libraries = source.uns.get("spatial", {})
    library_id = args.library_id or next(iter(libraries), "tissue")
    if libraries and library_id not in libraries:
        raise ValueError(f"Spatial library {library_id!r} not found.")

    factors = {} if args.image else libraries.get(library_id, {}).get("scalefactors", {})
    scale = args.scale if args.scale is not None else factors.get("tissue_hires_scalef", 1.0)
    diameter = (
        args.spot_diameter if args.spot_diameter is not None
        else factors.get("spot_diameter_fullres", 0.5)
    )
    if not np.isfinite([args.size, scale, diameter]).all() or min(args.size, scale, diameter) <= 0:
        raise ValueError("Size, scale and spot diameter must be finite and positive.")

    images = {}
    if args.image:
        with Image.open(args.image) as image:
            images["hires"] = np.asarray(image.convert("RGB"))
    adata.uns["spatial"] = {
        library_id: {
            "images": images,
            "scalefactors": {
                "tissue_hires_scalef": scale,
                "spot_diameter_fullres": diameter,
            },
        }
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context({"axes.facecolor": "black", "figure.figsize": (6, 7)}):
        panels = sc.pl.spatial(
            adata, img_key="hires" if args.image else None,
            library_id=library_id, scale_factor=scale if args.image else None,
            cmap="magma", color=columns, size=args.size, ncols=4,
            show=False, return_fig=True,
        )
    panels.savefig(f"{args.out}_all_celltypes.pdf", dpi=600, bbox_inches="tight", pad_inches=0)
    plt.close(panels)

    with mpl.rc_context({"figure.figsize": (15, 15)}):
        overlay = plot_spatial(
            adata=adata, color=selected, labels=selected, show_img=bool(args.image),
            style="dark_background" if args.image else "fast",
            max_color_quantile=0.992, circle_diameter=args.size,
            colorbar_position="right",
        )
    extension, dpi = ("png", 600) if args.image else ("pdf", 1000)
    overlay.savefig(f"{args.out}.{extension}", dpi=dpi, bbox_inches="tight", pad_inches=0)
    plt.close(overlay)


if __name__ == "__main__":
    main()
