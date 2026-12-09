# ----------------------------------------------------------------------------
# Copyright (c) 2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------
import subprocess
from typing import Iterator

import biom
import pandas as pd
import scipy.sparse as sp

from q2_types.genome_data import (
    GenomeData,
    OrthologAnnotationDirFmt,
    Orthologs,
    SeedOrthologDirFmt,
    OrthologFileFmt,
)
from q2_types.reference_db import EggnogRefDirFmt
from q2_types.sample_data import SampleData


def _annotate_seed_orthologs_runner(
    seed_ortholog, eggnog_db, sample_label, output_loc, db_in_memory, num_cpus
):
    # at this point instead of being able to specify the type of target
    # orthologs, we want to annotate _all_.

    cmds = [
        "emapper.py",
        "-m",
        "no_search",
        "--annotate_hits_table",
        str(seed_ortholog),
        "--data_dir",
        str(eggnog_db),
        "-o",
        str(sample_label),
        "--output_dir",
        str(output_loc),
        "--cpu",
        str(num_cpus),
    ]
    if db_in_memory:
        cmds.append("--dbmem")

    subprocess.run(cmds, check=True, cwd=str(output_loc))


def _eggnog_annotate(
    eggnog_hits: SeedOrthologDirFmt,
    db: EggnogRefDirFmt,
    db_in_memory: bool = False,
    num_cpus: int = 1,
) -> OrthologAnnotationDirFmt:

    eggnog_db_fp = db.path

    result = OrthologAnnotationDirFmt()

    # run analysis
    for relpath, obj_path in eggnog_hits.seed_orthologs.iter_views(OrthologFileFmt):
        sample_label = str(relpath).rsplit(r".", 2)[0]

        _annotate_seed_orthologs_runner(
            seed_ortholog=obj_path,
            eggnog_db=eggnog_db_fp,
            sample_label=sample_label,
            output_loc=result,
            db_in_memory=db_in_memory,
            num_cpus=num_cpus,
        )

    return result


def map_eggnog(
    ctx, eggnog_hits, db, db_in_memory=False, num_cpus=1, num_partitions=None
):
    _eggnog_annotate = ctx.get_action("annotate", "_eggnog_annotate")

    # GenomeData[Orthologs] results from ortholog search on coassembled contigs
    # so there is no need to partition; in the future, when we support annotation
    # of GenomeData[DNASequence], we should consider parallelizing this too
    if eggnog_hits.type <= GenomeData[Orthologs]:
        (annotation,) = _eggnog_annotate(eggnog_hits, db, db_in_memory, num_cpus)
        return annotation

    collate_annotations = ctx.get_action("types", "collate_ortholog_annotations")

    if eggnog_hits.type <= SampleData[Orthologs]:
        partition_method = ctx.get_action("types", "partition_orthologs")
    else:
        raise NotImplementedError()

    (partitioned_orthologs,) = partition_method(eggnog_hits, num_partitions)

    annotations = []
    for orthologs in partitioned_orthologs.values():
        (annotation,) = _eggnog_annotate(orthologs, db, db_in_memory, num_cpus)
        annotations.append(annotation)

    (collated_annotations,) = collate_annotations(annotations)
    return collated_annotations


# number of rows of an annotation table that are read into memory at once -
# annotation tables can contain millions of rows so they are never read in full
CHUNK_SIZE = 500_000


def _split(values: pd.Series) -> pd.Series:
    """Splits comma-separated values into separate rows (repeating the index)."""
    return values.str.split(",").explode()


def _extract_kegg_pathways(values: pd.Series) -> pd.Series:
    """Splits KEGG pathways into separate rows, keeping only the "map" IDs."""
    # every pathway is listed twice, as "koXXXXX" and as "mapXXXXX"
    values = _split(values)
    return values[values.str.startswith("map")]


# this dictionary contains all the supported annotation types
# each value represents a tuple of:
# 1. original annotation column name (as it appears in the annotation table)
# 2. function which will process the entire column (a pd.Series indexed by
#   query ID) and expand its values into a new series with a single annotation
#   value per row - the query ID is repeated for every value extracted from it
extraction_methods = {
    # multi-letter categories (e.g., "KT") are split into single letters
    "cog": ("COG_category", lambda x: x.map(list).explode()),
    # the "ko:" prefix is removed from every KEGG ortholog
    "kegg_ko": ("KEGG_ko", lambda x: _split(x).str[3:]),
    "kegg_pathway": ("KEGG_Pathway", _extract_kegg_pathways),
    "kegg_module": ("KEGG_Module", _split),
    "kegg_reaction": ("KEGG_Reaction", _split),
    "brite": ("BRITE", _split),
    "caz": ("CAZy", _split),
    "ec": ("EC", _split),
}


def _filter(data: pd.DataFrame, max_evalue: float, min_score: float) -> pd.DataFrame:
    return data[(data["evalue"] <= max_evalue) & (data["score"] >= min_score)]


def _read_annotations(
    fp: str, column: str, max_evalue: float, min_score: float
) -> Iterator[pd.DataFrame]:
    """
    Reads an annotation table in chunks of CHUNK_SIZE rows.

    Only the query IDs (used as the index), e-values, scores and the requested
    annotation column are read. Every chunk is filtered by e-value and score
    before it is yielded.

    Args:
        fp (str): Path to the annotation table.
        column (str): The annotation column to read.
        max_evalue (float): Maximum e-value of the hits to keep.
        min_score (float): Minimum score of the hits to keep.

    Yields:
        pd.DataFrame: Filtered chunks of the annotation table.

    Raises:
        ValueError: If no rows were left after filtering the entire table.
    """
    # skip the first 4 rows as they contain comments; the name of the first
    # (query ID) column needs to be known to select it together with the others
    query_col = pd.read_csv(fp, sep="\t", skiprows=4, nrows=0).columns[0]
    reader = pd.read_csv(
        fp,
        sep="\t",
        skiprows=4,
        index_col=query_col,
        usecols=[query_col, "evalue", "score", column],
        dtype={query_col: str, column: str},
        chunksize=CHUNK_SIZE,
    )

    rows_kept = 0
    with reader:
        for chunk in reader:
            # strip trailing comment rows (footer)
            chunk = chunk[~chunk.index.str.startswith("##")]
            chunk = _filter(chunk, max_evalue, min_score)
            rows_kept += len(chunk)
            yield chunk

    if rows_kept == 0:
        raise ValueError(
            "E-value/score filtering resulted in an empty table - "
            "please adjust your thresholds and try again."
        )


def _extract_generic(data: pd.DataFrame, column: str, func: callable) -> pd.DataFrame:
    """
    Counts annotation values per contig.

    Expands the values of the specified annotation column using the provided
    function, removes empty or dash values and counts how many times each
    annotation value was assigned to the genes of every contig. Contig IDs
    are derived from the query (gene) IDs by removing the gene number.

    Args:
        data (pd.DataFrame): The input annotation DataFrame, indexed by
            query ID.
        column (str): The annotation column in the DataFrame to extract.
        func (callable): The function used to expand the column into a series
            with a single annotation value per row.

    Returns:
        pd.DataFrame: Counts in a long format, i.e., one row per contig and
            annotation value pair, with "contig_id", "annotation_value" and
            "count" columns. Pairs with a count of zero are not included.
    """
    values = func(data[column].dropna())

    # drop empties/dashes and any remaining missing values
    values = values[values.notna() & ~values.isin(("", "-"))]

    # query IDs have the form <contig ID>_<gene number>
    contig_ids = values.index.str.rsplit("_", n=1).str[0]

    return (
        pd.DataFrame({"contig_id": contig_ids, "annotation_value": values.to_numpy()})
        .value_counts(sort=False)
        .reset_index()
    )


def _count_annotations(
    fp: str, column: str, func: callable, max_evalue: float, min_score: float
) -> pd.DataFrame:
    """
    Counts annotation values per contig in a single annotation table.

    The table is processed in chunks (see `_read_annotations`) so that only
    the counts, and never the entire table, need to be kept in memory.

    Args:
        fp (str): Path to the annotation table.
        column (str): The annotation column to extract.
        func (callable): The function used to expand the column into a series
            with a single annotation value per row.
        max_evalue (float): Maximum e-value of the hits to keep.
        min_score (float): Minimum score of the hits to keep.

    Returns:
        pd.DataFrame: Counts in a long format (see `_extract_generic`).
    """
    counts = [
        _extract_generic(chunk, column, func)
        for chunk in _read_annotations(fp, column, max_evalue, min_score)
    ]
    if len(counts) == 1:
        return counts[0]

    # genes from the same contig may end up in two consecutive chunks,
    # in which case their partial counts need to be added up
    return (
        pd.concat(counts, ignore_index=True)
        .groupby(["contig_id", "annotation_value"], sort=False)["count"]
        .sum()
        .reset_index()
    )


def _check_unique_contigs(counts: pd.DataFrame):
    """Ensures that no contig ID occurs in more than one annotation table."""
    # contig IDs become sample IDs of the per-contig table, so counts of
    # different contigs sharing the same ID would get mixed up
    contig_ids = counts[["genome_id", "contig_id"]].drop_duplicates()["contig_id"]
    duplicated = contig_ids[contig_ids.duplicated()].unique()
    if len(duplicated) > 0:
        raise ValueError(
            "Contig IDs need to be unique across all the annotation tables. "
            f"{len(duplicated)} contig ID(s) were found in more than one "
            f"table, e.g.: {', '.join(sorted(duplicated)[:5])}."
        )


def _get_genome_counts(counts: pd.DataFrame, genome_ids: list) -> pd.DataFrame:
    """
    Builds a genome x annotation value table from long-format counts.

    Genomes without any annotation values are kept as rows of zeros. As there
    are far fewer genomes than contigs, this table is kept as a dense DataFrame.
    """
    genome_counts = (
        counts.groupby(["genome_id", "annotation_value"])["count"]
        .sum()
        .unstack(fill_value=0)
        .reindex(genome_ids, fill_value=0)
    )
    genome_counts.index.name = "id"
    return genome_counts


def _get_feature_map(counts: pd.DataFrame) -> dict:
    """Maps every annotation value to the list of contigs it was found in."""
    # every contig-annotation value pair occurs only once per table and contig
    # IDs are unique across tables, so the contig lists contain no duplicates
    return counts.groupby("annotation_value")["contig_id"].agg(list).to_dict()


def _get_contig_counts(counts: pd.DataFrame) -> biom.Table:
    """
    Builds a sparse contig x annotation value table from long-format counts.
    """
    # biom tables are oriented as observations x samples - here, annotation
    # values are the observations and contigs are the samples
    #
    # pd.factorize gives every unique ID an integer code (0, 1, ..., n-1)
    # which becomes its row (annotation value) or column (contig) position in
    # the matrix; the unique IDs are returned in the order of those positions
    # (sorted alphabetically), so they can be used directly as biom table IDs
    annotation_idx, annotation_ids = pd.factorize(counts["annotation_value"], sort=True)
    contig_idx, contig_ids = pd.factorize(counts["contig_id"], sort=True)

    # build the matrix in the coordinate (COO) format, i.e., from
    # (count, (row, column)) triplets, one per non-zero cell, and convert it
    # to the compressed sparse row (CSR) format, which biom uses internally
    matrix = sp.coo_matrix(
        (counts["count"].to_numpy(dtype=float), (annotation_idx, contig_idx)),
        shape=(len(annotation_ids), len(contig_ids)),
    ).tocsr()

    return biom.Table(matrix, observation_ids=annotation_ids, sample_ids=contig_ids)


def extract_annotations(
    ortholog_annotations: OrthologAnnotationDirFmt,
    annotation: str,
    max_evalue: float = 1.0,
    min_score: float = 0.0,
) -> (pd.DataFrame, dict, biom.Table):
    extract_method = extraction_methods.get(annotation)
    if not extract_method:
        raise NotImplementedError(f"Annotation '{annotation}' not supported.")
    else:
        col, func = extract_method

    # counts from all the tables are collected in a single long-format table
    # (one row per genome, contig and annotation value), holding only non-zero
    # counts - all three outputs are then derived from it
    genome_ids, counts = [], []
    for _id, fp in ortholog_annotations.annotation_dict().items():
        table_counts = _count_annotations(fp, col, func, max_evalue, min_score)
        table_counts["genome_id"] = _id
        genome_ids.append(_id)
        counts.append(table_counts)
    counts = pd.concat(counts, ignore_index=True)

    _check_unique_contigs(counts)

    return (
        _get_genome_counts(counts, genome_ids),
        _get_feature_map(counts),
        _get_contig_counts(counts),
    )
