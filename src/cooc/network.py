from pathlib import Path

import igraph as ig
import leidenalg as leiden
import polars as pl


def cut_edges(lf: pl.LazyFrame, cutoff: float) -> pl.LazyFrame:
    return lf.filter(pl.col("exp_dist") >= cutoff)


def df_to_graph(graph_path: Path, cutoff: float) -> ig.Graph:

    graph_lf = pl.scan_csv(graph_path, has_header=True, delimiter="\t")
    graph_lf = cut_edges(graph_lf, cutoff)
    graph_df = graph_lf.collect()

    edges = graph_df.select("cluster_n", "cluster_n_2").rows()
    weights = graph_df.select("exp_dist").to_series().to_list()

    # Cria o grafo não direcionado
    g = ig.Graph.TupleList(edges, weights=True, directed=False)
    g.es["weight"] = weights

    return g


def find_communities(
    g: ig.Graph, resolution: float, output_path: str, memberId: dict
) -> leiden.VertexPartition.ModularityVertexPartition:

    partitions = leiden.find_partition(
        g,
        leiden.RBConfigurationVertexPartition,
        weights=g.es["weight"] if "weight" in g.es.attributes() else None,
        resolution_parameter=resolution,
    )

    return partitions


def export_communities(
    g: ig.Graph,
    communities: leiden.VertexPartition.ModularityVertexPartition,
    output_path: Path,
) -> None:
    with open(output_path, "w", encoding="utf-8") as file:
        file.write("cluster_n\tcommunity_n\n")

        for community_n, community in enumerate(communities):
            ids = [g.vs[idx]["name"] for idx in community]

            file.writelines(
                f"{cluster_n}\t{community_n}\n" for cluster_n in ids)
