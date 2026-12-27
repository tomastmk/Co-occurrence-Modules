from array import array
from multiprocessing.pool import Pool, ThreadPool
from pathlib import Path

from Bio import SeqIO
from cooccurrence import calculate_genome_cooccurrence
from processing_genomes import (
    cluster_protein_families,
    frequency,
    predict_genes,
    tsv_cluster_reader,
)


def run_pipeline(
    input_fasta: Path,
    output_dir: Path,
    n_process: int,
    n_threads: int,
    num_seq: int,
    mem_limit: str,
    identity: str,
    mutual_coverage: str,
    clust_type: str = "deepclust",
):
    """Run the complete analysis pipeline from a multi-FASTA file."""

    temp_dir: Path = output_dir / "temp"
    genes_fasta: Path = output_dir / "predicted_genes.faa"
    proteins_fasta: Path = output_dir / "predicted_proteins.faa"

    # Gene prediction
    data_iterator: SeqIO.FastaIO.FastaIterator = SeqIO.parse(input_fasta, "fasta")

    proteins_file = open(proteins_fasta, "w", encoding="utf-8")
    genes_file = open(genes_fasta, "w", encoding="utf-8")

    with ThreadPool(n_threads) as pool:
        chunksize: int = max(1, num_seq // (n_threads * 4))
        sequence_iterator = pool.imap(predict_genes, data_iterator, chunksize=chunksize)
        for sequence in sequence_iterator:
            genome_id = sequence[0]
            predicted_genes = sequence[1]

            predicted_genes.write_genes(genes_file, genome_id)

        predicted_genes.write_translations(proteins_file, genome_id, include_stop=False)

    genes_file.close()
    proteins_file.close()

    # Clustering
    cluster_protein_families(
        clust_type,
        proteins_file,
        output_dir,
        mem_limit,
        identity,
        mutual_coverage,
        temp_dir,
    )

    # Cooccurrence
    n_clusters: int = tsv_cluster_reader(clustering_path, output_dir)
    frequency_list: array = frequency(file, n_clusters)

    with Pool(n_process) as pool:
        calculate_genome_cooccurrence(genome, freq, circular, min_freq)
