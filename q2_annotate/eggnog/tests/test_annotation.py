# ----------------------------------------------------------------------------
# Copyright (c) 2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------
import filecmp
from unittest.mock import MagicMock, patch

import biom
import pandas as pd
import pandas.testing as pdt
import qiime2
import scipy.sparse as sp
from qiime2.plugin import Properties
from qiime2.plugin.testing import TestPluginBase

from q2_annotate.eggnog import _eggnog_annotate, extract_annotations
from q2_annotate.eggnog.annotation import (
    _filter,
    extraction_methods,
    _extract_generic,
    _read_annotations,
    _count_annotations,
    _check_unique_contigs,
    _get_genome_counts,
    _get_feature_map,
    _get_contig_counts,
    map_eggnog,
)

from q2_types.feature_map import FeatureMap, FunctionToContigs
from q2_types.feature_table import FeatureTable, Frequency
from q2_types.genome_data import (
    GenomeData,
    NOG,
    OrthologAnnotationDirFmt,
    SeedOrthologDirFmt,
    OrthologFileFmt,
)
from q2_types.reference_db import EggnogRefDirFmt


class TestAnnotate(TestPluginBase):
    package = "q2_annotate.eggnog.tests"

    def setUp(self):
        super().setUp()
        self.eggnog_db = EggnogRefDirFmt(self.get_data_path("eggnog_db/"), mode="r")
        self.eggnog_db_artifact = qiime2.Artifact.import_data(
            "ReferenceDB[Eggnog]", self.get_data_path("eggnog_db/")
        )
        self.eggnog_annotate = self.plugin.pipelines["map_eggnog"]
        self._eggnog_annotate = self.plugin.methods["_eggnog_annotate"]

    def test_small_good_hits(self):
        seed_orthologs = SeedOrthologDirFmt(self.get_data_path("good_hits/"), mode="r")

        obs_obj = _eggnog_annotate(eggnog_hits=seed_orthologs, db=self.eggnog_db)

        exp_fp = self.get_data_path("expected/test_output.emapper.annotations")
        exp = OrthologFileFmt(exp_fp, mode="r").view(pd.DataFrame)

        objs = list(obs_obj.annotations.iter_views(OrthologFileFmt))
        self.assertEqual(len(objs), 1)
        df = objs[0][1].view(pd.DataFrame)
        pdt.assert_frame_equal(df, exp)

    def test_eggnog_annotate_parallel(self):
        orthologs = qiime2.Artifact.import_data(
            "SampleData[Orthologs % Properties('contigs')]",
            self.get_data_path("good_hits/"),
        )

        with self.test_config:
            (parallel,) = self.eggnog_annotate.parallel(
                orthologs, self.eggnog_db_artifact
            )._result()

        (single,) = self._eggnog_annotate(
            eggnog_hits=orthologs, db=self.eggnog_db_artifact
        )

        parallel = parallel.view(OrthologAnnotationDirFmt)
        single = single.view(OrthologAnnotationDirFmt)

        compare_dir = filecmp.dircmp(parallel.path, single.path)
        self.assertEqual(len(compare_dir.common), 1)

        # TODO: add exact file comparison

    def test_genome_hits_bypass_partitioning(self):
        orthologs = qiime2.Artifact.import_data(
            "GenomeData[Orthologs % Properties('contigs')]",
            self.get_data_path("good_hits/"),
        )
        annotate_action = MagicMock(return_value=("annotations",))
        ctx = MagicMock()
        ctx.get_action.return_value = annotate_action

        annotations = map_eggnog(
            ctx,
            orthologs,
            self.eggnog_db_artifact,
            db_in_memory=True,
            num_cpus=3,
            num_partitions=2,
        )

        self.assertEqual(annotations, "annotations")
        ctx.get_action.assert_called_once_with("annotate", "_eggnog_annotate")
        annotate_action.assert_called_once_with(
            orthologs, self.eggnog_db_artifact, True, 3
        )

    def test_genome_hits_pipeline(self):
        orthologs = qiime2.Artifact.import_data(
            "GenomeData[Orthologs % Properties('contigs')]",
            self.get_data_path("good_hits/"),
        )
        (annotations,) = self.eggnog_annotate(
            orthologs, self.eggnog_db_artifact, num_partitions=2
        )

        self.assertEqual(annotations.type, GenomeData[NOG % Properties("contigs")])
        result = annotations.view(OrthologAnnotationDirFmt)
        result.validate()
        outputs = list(result.annotations.iter_views(OrthologFileFmt))
        self.assertEqual(len(outputs), 1)
        expected = OrthologFileFmt(
            self.get_data_path("expected/test_output.emapper.annotations"), "r"
        ).view(pd.DataFrame)
        pdt.assert_frame_equal(outputs[0][1].view(pd.DataFrame), expected)


class TestAnnotationExtraction(TestPluginBase):
    package = "q2_annotate.eggnog.tests"

    def setUp(self):
        super().setUp()
        self.eggnog_ftf = pd.DataFrame(
            data={
                "ortholog1": [2, 0, 1, 10],
                "ortholog2": [0, 0, 1, 7],
                "ortholog3": [5, 2, 1, 0],
                "ortholog4": [1, 0, 1, 0],
                "ortholog5": [1, 3, 0, 9],
            },
            index=[
                "b9b4ab71-8e5f-48d7-bb23-df2726df1393",
                "62e07985-2556-435c-9e02-e7f94b8df07d",
                "1e9ffc02-0847-4f2c-b1e2-3965a4a78b15",
                "ab4f5ff0-45a1-41c9-9711-620765d5e92c",
            ],
        )
        self.mags_tpm = pd.DataFrame(
            data={
                "b9b4ab71-8e5f-48d7-bb23-df2726df1393": [0, 150.0, 10.0],
                "62e07985-2556-435c-9e02-e7f94b8df07d": [20.5, 15.0, 0.01],
                "1e9ffc02-0847-4f2c-b1e2-3965a4a78b15": [10.0, 1.5, 20.0],
                "ab4f5ff0-45a1-41c9-9711-620765d5e92c": [0.5, 0, 15.0],
            },
            index=["sample1", "sample2", "sample3"],
        )
        self.annotations = OrthologAnnotationDirFmt(
            self.get_data_path("annotations/"), mode="r"
        )
        self.annotation_fp = self.get_data_path(
            "annotations/1e9ffc02-0847-4f2c-b1e2-3965a4a78b15.emapper.annotations"
        )
        self.annotation_df = pd.read_csv(
            self.annotation_fp,
            sep="\t",
            skiprows=4,
            index_col=0,
        ).iloc[:-3, :]
        self.df = pd.DataFrame(
            {
                "evalue": [0, 0.1, 0.2, 0.3],
                "score": [400.0, 300.0, 200.0, 100.0],
                "column": ["val1", "val2", "val3", "val4"],
            },
            index=["s1", "s2", "s3", "s4"],
        )

    @staticmethod
    def _to_long(counts: dict) -> pd.DataFrame:
        """Converts {contig: {annotation: count}} to long-format counts."""
        return pd.DataFrame(
            [
                (contig_id, annotation_value, count)
                for contig_id, contig_counts in counts.items()
                for annotation_value, count in contig_counts.items()
            ],
            columns=["contig_id", "annotation_value", "count"],
        ).astype({"contig_id": object, "annotation_value": object, "count": int})

    def assertCountsEqual(self, obs: pd.DataFrame, exp: pd.DataFrame):
        """Compares long-format counts, ignoring the order of the rows."""
        sort_by = ["contig_id", "annotation_value"]
        pd.testing.assert_frame_equal(
            obs.sort_values(sort_by).reset_index(drop=True),
            exp.sort_values(sort_by).reset_index(drop=True),
        )

    def test_extract_annotations(self):
        obs_ft, obs_map, obs_ct = extract_annotations(
            ortholog_annotations=self.annotations, annotation="cog"
        )
        exp_ft = pd.DataFrame(
            data={
                "A": [1, 0, 7, 0],
                "F": [1, 2, 0, 5],
                "L": [2, 0, 9, 3],
            },
            index=pd.Index(
                [
                    "1e9ffc02-0847-4f2c-b1e2-3965a4a78b15",
                    "62e07985-2556-435c-9e02-e7f94b8df07d",
                    "ab4f5ff0-45a1-41c9-9711-620765d5e92c",
                    "b9b4ab71-8e5f-48d7-bb23-df2726df1393",
                ],
                name="id",
            ),
        )
        exp_ft.columns.name = "annotation_value"
        pd.testing.assert_frame_equal(obs_ft, exp_ft)

        exp_map = {
            "L": [
                "k141_150804",
                "k141_150805",
                "k141_150808",
                "k141_150809",
                "k141_150810",
            ],
            "F": ["k141_150804", "k141_150806", "k141_150810"],
            "A": ["k141_150804", "k141_150808", "k141_150809"],
        }
        self.assertEqual(obs_map.keys(), exp_map.keys())
        for k, v in obs_map.items():
            self.assertListEqual(sorted(v), sorted(exp_map[k]))

        # the per-contig table is sparse and has contigs as samples
        # and annotation values as observations (features)
        self.assertIsInstance(obs_ct, biom.Table)
        self.assertTrue(sp.issparse(obs_ct.matrix_data))
        self.assertEqual(obs_ct.nnz, 11)
        exp_ct = pd.DataFrame(
            data={
                "A": [1, 0, 0, 6, 1, 0],
                "F": [1, 0, 2, 0, 0, 5],
                "L": [1, 1, 0, 6, 3, 3],
            },
            dtype="float",
            index=[
                "k141_150804",
                "k141_150805",
                "k141_150806",
                "k141_150808",
                "k141_150809",
                "k141_150810",
            ],
        )
        pd.testing.assert_frame_equal(obs_ct.to_dataframe(dense=True).T, exp_ct)

    def test_extract_annotations_action(self):
        annotations = qiime2.Artifact.import_data(
            "GenomeData[NOG]", self.get_data_path("annotations/")
        )
        action = self.plugin.methods["extract_annotations"]
        obs_ft, obs_map, obs_ct = action(annotations, "kegg_ko")

        self.assertEqual(obs_ft.type, FeatureTable[Frequency])
        self.assertEqual(obs_map.type, FeatureMap[FunctionToContigs])
        self.assertEqual(obs_ct.type, FeatureTable[Frequency])

        # the sparse table should survive the round trip through the artifact
        exp_ft, exp_map, exp_ct = extract_annotations(self.annotations, "kegg_ko")
        pd.testing.assert_frame_equal(
            obs_ft.view(pd.DataFrame),
            exp_ft.astype(float),
            check_names=False,
        )
        self.assertDictEqual(obs_map.view(dict), exp_map)
        pd.testing.assert_frame_equal(
            obs_ct.view(biom.Table).to_dataframe(dense=True),
            exp_ct.to_dataframe(dense=True),
        )

    def test_extract_annotations_not_implemented(self):
        with self.assertRaisesRegex(
            NotImplementedError, "Annotation 'hello' not supported."
        ):
            extract_annotations(
                ortholog_annotations=self.annotations, annotation="hello"
            )

    def test_extract_annotations_no_values(self):
        annotations = OrthologAnnotationDirFmt(
            self.get_data_path("contig-annotations/"), mode="r"
        )
        # none of the genes in these tables have an EC number assigned
        obs_ft, obs_map, obs_ct = extract_annotations(
            ortholog_annotations=annotations, annotation="ec"
        )

        # genomes without any annotation values are kept as rows of zeros
        self.assertListEqual(obs_ft.index.tolist(), ["c2_e4", "c2_e5"])
        self.assertTupleEqual(obs_ft.shape, (2, 0))
        self.assertDictEqual(obs_map, {})
        self.assertTupleEqual(obs_ct.shape, (0, 0))

    def test_extract_annotations_filter_empty(self):
        with self.assertRaisesRegex(ValueError, " resulted in an empty table"):
            extract_annotations(
                ortholog_annotations=self.annotations,
                annotation="cog",
                min_score=10000.0,
            )

    def test_extract_annotations_duplicated_contigs(self):
        annotations = MagicMock()
        annotations.annotation_dict.return_value = {
            "genome1": self.annotation_fp,
            "genome2": self.annotation_fp,
        }
        with self.assertRaisesRegex(
            ValueError,
            r"2 contig ID\(s\) were found in more than one table, "
            r"e.g.: k141_150804, k141_150805.",
        ):
            extract_annotations(ortholog_annotations=annotations, annotation="cog")

    def test_read_annotations(self):
        obs = pd.concat(_read_annotations(self.annotation_fp, "EC", 1.0, 0.0))

        # only the required columns are read and the footer is removed
        exp = self.annotation_df[["evalue", "score", "EC"]]
        pd.testing.assert_frame_equal(obs, exp)

    def test_read_annotations_in_chunks(self):
        with patch("q2_annotate.eggnog.annotation.CHUNK_SIZE", 3):
            obs = list(_read_annotations(self.annotation_fp, "EC", 1.0, 0.0))

        # 4 genes + 3 footer rows are read in chunks of 3 rows
        self.assertListEqual([len(chunk) for chunk in obs], [3, 1, 0])
        exp = self.annotation_df[["evalue", "score", "EC"]]
        pd.testing.assert_frame_equal(pd.concat(obs), exp)

    def test_read_annotations_filter(self):
        obs = pd.concat(_read_annotations(self.annotation_fp, "EC", 0.005, 1800.0))
        self.assertListEqual(obs.index.tolist(), ["k141_150804_2"])

    def test_read_annotations_filter_empty(self):
        with self.assertRaisesRegex(ValueError, " resulted in an empty table"):
            list(_read_annotations(self.annotation_fp, "EC", 0.1, 5000.0))

    def test_count_annotations(self):
        col, func = extraction_methods["brite"]
        exp = self._to_long(
            {
                "k141_150804": {
                    "ko00000": 3,
                    "ko00001": 1,
                    "ko00002": 1,
                    "ko01000": 3,
                    "ko02048": 1,
                    "ko03032": 1,
                    "ko03036": 1,
                    "ko03400": 1,
                },
                "k141_150805": {"ko00000": 1, "ko01000": 1, "ko03400": 1},
            }
        )

        obs = _count_annotations(self.annotation_fp, col, func, 1.0, 0.0)
        self.assertCountsEqual(obs, exp)

        # genes of k141_150804 are split across chunks - their counts
        # need to be added up
        with patch("q2_annotate.eggnog.annotation.CHUNK_SIZE", 1):
            obs = _count_annotations(self.annotation_fp, col, func, 1.0, 0.0)
        self.assertCountsEqual(obs, exp)

    def test_extract_generic(self):
        obs = _extract_generic(
            self.annotation_df, "EC", lambda x: x.str.split(".").explode()
        )
        exp = self._to_long(
            {
                "k141_150804": {"12": 1, "3": 2, "4": 1, "5": 2, "6": 2},
                "k141_150805": {"12": 1, "3": 1, "4": 1, "6": 1},
            }
        )
        self.assertCountsEqual(obs, exp)

    def test_extract_cog(self):
        col, func = extraction_methods["cog"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long(
            {"k141_150804": {"A": 1, "F": 1, "L": 1}, "k141_150805": {"L": 1}}
        )
        self.assertCountsEqual(obs, exp)

    def test_extract_cog_multiple_categories(self):
        _, func = extraction_methods["cog"]
        obs = func(pd.Series(["KT", "S"], index=["c1_1", "c2_1"]))
        exp = pd.Series(["K", "T", "S"], index=["c1_1", "c1_1", "c2_1"], dtype=object)
        pd.testing.assert_series_equal(obs, exp)

    def test_extract_kegg_ko(self):
        col, func = extraction_methods["kegg_ko"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long(
            {
                "k141_150804": {"K01955": 1, "K02621": 1, "K16898": 1},
                "k141_150805": {"K03722": 1},
            }
        )
        self.assertCountsEqual(obs, exp)

    def test_extract_kegg_pathway(self):
        col, func = extraction_methods["kegg_pathway"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long(
            {"k141_150804": {"map00240": 1, "map00250": 1, "map01100": 1}}
        )
        self.assertCountsEqual(obs, exp)

    def test_extract_kegg_module(self):
        col, func = extraction_methods["kegg_module"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long({"k141_150804": {"M00051": 1}})
        self.assertCountsEqual(obs, exp)

    def test_extract_kegg_reaction(self):
        col, func = extraction_methods["kegg_reaction"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long(
            {
                "k141_150804": {
                    "R00256": 1,
                    "R00575": 1,
                    "R01395": 1,
                    "R10948": 1,
                    "R10949": 1,
                }
            }
        )
        self.assertCountsEqual(obs, exp)

    def test_extract_brite(self):
        col, func = extraction_methods["brite"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long(
            {
                "k141_150804": {
                    "ko00000": 3,
                    "ko00001": 1,
                    "ko00002": 1,
                    "ko01000": 3,
                    "ko02048": 1,
                    "ko03032": 1,
                    "ko03036": 1,
                    "ko03400": 1,
                },
                "k141_150805": {"ko00000": 1, "ko01000": 1, "ko03400": 1},
            }
        )
        self.assertCountsEqual(obs, exp)

    def test_extract_caz(self):
        col, func = extraction_methods["caz"]
        obs = _extract_generic(self.annotation_df, col, func)
        self.assertCountsEqual(obs, self._to_long({}))

    def test_extract_ec(self):
        col, func = extraction_methods["ec"]
        obs = _extract_generic(self.annotation_df, col, func)
        exp = self._to_long(
            {
                "k141_150804": {"3.6.4.12": 1, "6.3.5.5": 1},
                "k141_150805": {"3.6.4.12": 1},
            }
        )
        self.assertCountsEqual(obs, exp)

    def test_filter(self):
        obs = _filter(self.df, 0.2, 300.0)
        exp = pd.DataFrame(
            {"evalue": [0.0, 0.1], "score": [400.0, 300.0], "column": ["val1", "val2"]},
            index=["s1", "s2"],
        )
        pd.testing.assert_frame_equal(obs, exp)

    def test_check_unique_contigs(self):
        counts = pd.DataFrame(
            {
                "contig_id": ["c1", "c1", "c2"],
                "annotation_value": ["A", "B", "A"],
                "count": [1, 2, 1],
                "genome_id": ["g1", "g1", "g2"],
            }
        )
        # the same contig can have many annotation values within one table
        _check_unique_contigs(counts)

        counts.loc[2, "contig_id"] = "c1"
        with self.assertRaisesRegex(ValueError, r"1 contig ID\(s\) .* e.g.: c1."):
            _check_unique_contigs(counts)

    def test_get_genome_counts(self):
        counts = pd.DataFrame(
            {
                "contig_id": ["c1", "c1", "c2", "c3"],
                "annotation_value": ["A", "B", "A", "C"],
                "count": [1, 2, 1, 4],
                "genome_id": ["g1", "g1", "g1", "g2"],
            }
        )
        obs = _get_genome_counts(counts, ["g1", "g2", "g3"])

        exp = pd.DataFrame(
            {"A": [2, 0, 0], "B": [2, 0, 0], "C": [0, 4, 0]},
            index=pd.Index(["g1", "g2", "g3"], name="id"),
        )
        exp.columns.name = "annotation_value"
        pd.testing.assert_frame_equal(obs, exp)

    def test_get_feature_map(self):
        counts = pd.DataFrame(
            {
                "contig_id": ["c1", "c1", "c2", "c3"],
                "annotation_value": ["A", "B", "A", "C"],
                "count": [1, 2, 1, 4],
                "genome_id": ["g1", "g1", "g1", "g2"],
            }
        )
        obs = _get_feature_map(counts)
        exp = {"A": ["c1", "c2"], "B": ["c1"], "C": ["c3"]}
        self.assertDictEqual(obs, exp)

    def test_get_contig_counts(self):
        counts = pd.DataFrame(
            {
                "contig_id": ["c2", "c1", "c1", "c3"],
                "annotation_value": ["A", "B", "A", "C"],
                "count": [1, 2, 1, 4],
                "genome_id": ["g1", "g1", "g1", "g2"],
            }
        )
        obs = _get_contig_counts(counts)

        # contigs are samples, annotation values are observations
        self.assertListEqual(list(obs.ids(axis="sample")), ["c1", "c2", "c3"])
        self.assertListEqual(list(obs.ids(axis="observation")), ["A", "B", "C"])
        # only the non-zero counts are stored
        self.assertTrue(sp.issparse(obs.matrix_data))
        self.assertEqual(obs.nnz, 4)

        exp = pd.DataFrame(
            {"c1": [1.0, 2.0, 0.0], "c2": [1.0, 0.0, 0.0], "c3": [0.0, 0.0, 4.0]},
            index=["A", "B", "C"],
        )
        pd.testing.assert_frame_equal(obs.to_dataframe(dense=True), exp)

    def test_get_contig_counts_empty(self):
        obs = _get_contig_counts(self._to_long({}))
        self.assertTupleEqual(obs.shape, (0, 0))
