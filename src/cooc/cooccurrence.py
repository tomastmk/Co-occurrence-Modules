"""A module for creating coocurence graph."""

from pathlib import Path

import polars as pl


def tsv_cluster_reader(clustering_path: Path, output_path: Path, min_freq: int = 0):

    # Numbering clusters and splitting genome and gene_n
    clusters_lf: pl.LazyFrame = (
        pl.scan_csv(clustering_path, separator="\t", has_header=True)
        .with_columns(
            (pl.col("centroid") != pl.col("centroid").shift())
            .fill_null(True)
            .cum_sum()
            .alias("cluster_n")
        )
        .with_columns(
            gene_n=(
                pl.col("member")
                .cast(pl.Utf8)
                .str.replace(
                    r"^.*_", ""
                )  # Indo pela esquerda, tudo antes do primeiro underline
                .cast(pl.Int64)
            ),
            plasmid_name=(
                pl.col("member")
                .cast(pl.Utf8)
                .str.replace(
                    r"_[^_]*$", ""
                )  # Indo pela direita, tudo depois do primeiro underline
                .cast(pl.Categorical)
            ),
        )
    )

    # Genes by genome
    clusters_lf: pl.LazyFrame = clusters_lf.with_columns(
        pl.col("plasmid_name").count().over(
            "plasmid_name").alias("genes_by_genome")
    )

    # Getting frequency of each cluster
    clusters_size: pl.LazyFrame = clusters_lf.group_by(
        "cluster_n", maintain_order=True
    ).len()

    # Filtering small clusters
    min_freq_cluster: pl.LazyFrame = clusters_size.filter(
        pl.col("len") >= min_freq)

    cooc_lf = clusters_lf.join(
        min_freq_cluster.select("cluster_n"), on="cluster_n", how="semi"
    ).drop(["centroid", "member"])

    # Cooccurrence calc
    cooc_lf = cooc_lf.join(cooc_lf, on="plasmid_name", suffix="_2").filter(
        pl.col("cluster_n") < pl.col("cluster_n_2")
    )

    cooc_lf = (
        cooc_lf.with_columns(lin_dist=abs(
            pl.col("gene_n") - pl.col("gene_n_2")))
        .with_columns(
            dist=(
                pl.min_horizontal(
                    pl.col("lin_dist"),
                    abs(pl.col("lin_dist") - pl.col("genes_by_genome")),
                )
            )
        )
        .with_columns(exp_dist=(1 - pl.col("dist")).exp())
    )

    cooc_lf = (
        cooc_lf.with_columns(lin_dist=abs(
            pl.col("gene_n") - pl.col("gene_n_2")))
        .with_columns(
            dist=(
                pl.min_horizontal(
                    pl.col("lin_dist"),
                    abs(pl.col("lin_dist") - pl.col("genes_by_genome")),
                )
            )
        )
        .with_columns(exp_dist=(1 - pl.col("dist")).exp())
    )
    cooc_lf.select(
        ["plasmid_name", "cluster_n", "cluster_n_2", "dist", "gene_n", "gene_n_2"]
    ).sink_csv(output_path, separator="\t", include_header=True)
    result = cooc_lf.group_by("cluster_n", "cluster_n_2").agg(
        pl.col("exp_dist").mean())

    result.sink_csv(output_path, separator="\t", include_header=True)
