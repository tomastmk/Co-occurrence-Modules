from pathlib import Path

import polars as pl


def project_modules(communities_path: Path, clusters_path: Path, output_path: Path):
    communities: pl.LazyFrame = pl.scan_csv(
        communities_path, has_header=True, separator="\t"
    )
    clusters: pl.LazyFrame = pl.scan_csv(
        clusters_path, has_header=True, separator="\t")

    modules: pl.LazyFrame = (
        communities.join(clusters, on="cluster_n", how="inner")
        .group_by("plasmid_name")
        .agg(pl.col("gene_n"))
    )

    modules.sink_csv(output_path, include_header=True, separator="\t")
