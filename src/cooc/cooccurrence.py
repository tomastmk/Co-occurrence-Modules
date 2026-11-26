"""A module for creating coocurence graph."""

import argparse
import sys
import time
from array import array
from collections import defaultdict
from functools import partial
from math import exp, sqrt
from multiprocessing import Pool

import polars as pl


def frequency(cluster_path: str, max_cluster: int):
    """Calcula frequência de cada família de genes.
    Parameters
    ----------
    cluster_path : str
        cluster_path
    max_cluster : int
        max_cluster
    """
    counts = array("I", [0]) * (max_cluster + 1)

    with open(cluster_path, encoding="utf-8") as file:
        next(file) # jump header

        for line in file:
            
            values = line.rstrip().split("\t", 1)[1]
            
            for v in values.split(","):
            
                counts[int(v)] += 1

    return counts





    frequency = calculate_frequency(args.o + "_cluster_sequence.tsv", n_clusters)


    matrix = serializado(args.o + "_cluster_sequence.tsv", frequency, int(args.mg))

    df = pairmetrics_to_polars(matrix, frequency)



class PairMetrics:
    """
    Classe criada representar uma sequência de valores para um determinado par
    """

    def __init__(self):
        # Contagem de quantas genomas possuem o par de genes
        self.cooccurrence_count: int = 0
        # Menor distância entre os genes no genoma
        self.min_dist: int = None
        # Soma dos resultados da métrica de distância exponencial
        self.sum_exp: float = 0

    def add_dist(self, dist):
        """Salva a distância fornecida somente se ele for menor que a anterior.

        Parameters
        ----------
        dist :
            distânica de genes
        """
        if self.min_dist is None or self.min_dist > dist:
            self.min_dist = dist

    def merge(self, other):
        """Une dois objetos do tipo PairMetrics, somando seus atributos.

        Parameters
        ----------
        other :
            outro objeto do tipo PairMetrics
        """
        self.cooccurrence_count += other.cooccurrence_count
        self.sum_exp += other.sum_exp


def calculate_genome_cooccurrence(
    genome: list[int],
    freq: list[int],
    circular: bool = True,
    MIN_FREQ: int = 0,
):
    """Calcula a coocorrência de ints em uma lista de ints.

    Parameters
    ----------
    genome : list[int]
        genome
    max_dist : int
        Distância máxima para considerar vizinhos
    freq : list[int]
        Lista com frequência total de cada int
    circular : bool
        Se a lista é circular ou não
    MIN_FREQ : int
        Valor mínimo de frequência para considerar coocorrência
    """

    cooc_table: defaultdict[frozenset[int], PairMetrics] = defaultdict(PairMetrics)
    length: int = len(genome)


    for pos1, gene1 in enumerate(genome):
        
        lin_dist: int = 0  # Distância sem considerar circularidade do genoma


        for pos2, gene2 in enumerate(genome[pos1 + 1 :]):

            if freq[gene1] < MIN_FREQ or freq[gene2] < MIN_FREQ:
                continue  # Evita calcular pares com pouca frequência
            
            if gene1 == gene2:
                continue # Evita calcular pares da mesma família

            lin_dist += 1

            if circular:
                dist: int = min(lin_dist, length - lin_dist)
            else:
                dist: int = lin_dist

            pair_index: frozenset[int] = frozenset((gene1, gene2))
            cooc_table[pair_index].add_dist(dist)

    for pair in cooc_table:
        dist = cooc_table[pair].min_dist

        if dist is None:
            continue  # Não coocorreu

        cooc_table[pair].cooccurrence_count += 1
        cooc_table[pair].sum_exp += exp(1 - dist)
        cooc_table[pair].min_dist = None # Restarts count

    return cooc_table


