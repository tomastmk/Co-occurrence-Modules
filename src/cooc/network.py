import argparse
import sys

import igraph as ig
import leidenalg as leiden
import polars as pl
from tqdm import tqdm

def cut_edges(g: ig.Graph, cutoff: float) -> None:
    edges_remove = g.es.select(weight_lt=cutoff)
    g.delete_edges(edges_remove)



def df_to_graph(df: pl.DataFrame) -> ig.Graph:

    colunas = df.columns

    edges = df.select(colunas[0], colunas[1]).rows()
    weights = df.select(colunas[2]).to_series().to_list()

    # Cria o grafo não direcionado
    g = ig.Graph.TupleList(edges, weights=True, directed=False)
    g.es["weight"] = weights

    return g
    

def find_communities(g: ig.Graph, resolution: float, output_path: str, memberId: dict) -> None:


    part = leiden.find_partition(
        g,
        leiden.RBConfigurationVertexPartition,
        weights=g.es["weight"] if "weight" in g.es.attributes() else None,
        resolution_parameter=resolution,
    )

    # Export
    with open(f"{output_path}.tsv", "w", encoding="utf-8") as file:
        file.write("id\tgene_n\tcommunity_n\n")

        for i, community in enumerate(part):
            ids = [g.vs[idx]["name"] for idx in community]
            

            for number in ids:

                protein = memberId[number]

                replicon, gene_n = protein.split("_")
                file.write(f"{replicon}\t{gene_n}\t{i}\n")


