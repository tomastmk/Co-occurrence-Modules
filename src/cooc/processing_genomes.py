"""
Script simples para predição de genes de procariotas de dados metagenômicos
"""

import subprocess
from pathlib import Path
import argparse
import sys
from multiprocessing.pool import ThreadPool

from Bio import SeqIO, SeqRecord
from pyrodigal import GeneFinder

global GENE_FINDER
GENE_FINDER: GeneFinder = GeneFinder(meta=True)


def predict_genes(genome_sequence: SeqRecord.SeqRecord) -> tuple[str, str]:
    """Função que recebe uma sequência e retorna uma tupla, contendo o id e uma lista com todos genes.

    Parameters
    ----------
    genome_sequence : SeqRecord.SeqRecord
        genome_sequence

    Returns
    -------
    tuple[str,str]

    """
    return genome_sequence.id, GENE_FINDER.find_genes(
        genome_sequence.seq._data.decode()
    )






SCRIPT_DIR = Path(__file__).parent / "scripts"


def cluster_protein_families(
    clust_type: str
    input_file: str,
    output_dir: str,
    mem_limit: str,
    identity: int,
    coverage: int,
    dmnd_db: str,
    temp_dir: str
):

    script = SCRIPT_DIR / "protein_clustering.sh"

    subprocess.run(
        [
            "bash",
            str(script),
            clust_type,
            input_file,
            output_dir,
            mem_limit,
            str(identity),
            str(coverage),
            dmnd_db,
            temp_dir
        ],
        check=True,
    )

    return output_dir
