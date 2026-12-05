"""Regression checks for foundation-model AL through the standard launcher."""
import json
import pickle
import subprocess
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np
import yaml
from rdkit import Chem

from enerzymette.altoolkit import alignment, batch_size
from enerzymette.altoolkit.launcher import active_learning_launcher
from tests import test_al_presimulation_integration as fixtures


class TrainingWorkflowTests(unittest.TestCase):
    def workspace(self, directory):
        paths, pretrain, output, scratch = fixtures.ActiveLearningPresimulationIntegrationTests()._make_workspace(directory)
        launcher = active_learning_launcher(
            output, scratch, None, "sammt", paths["simulation"], paths["extraction"], paths["annotation"],
            paths["training"], 2, pretrain_path=pretrain, initial_xyz_path=str(Path(directory) / "seed.xyz"))
        launcher._get_model_config()
        return launcher

    def test_inference_config_always_has_splitter(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            seed = Path(launcher.pretrain_path) / "config.yaml"
            config = yaml.safe_load(seed.read_text())
            config.setdefault("Trainer", {}).pop("Splitter", None)
            seed.write_text(yaml.safe_dump(config))
            launcher._get_model_config()
            path = Path(directory) / "predict.yaml"
            launcher._make_model_config(0, str(path))
            splitter = yaml.safe_load(path.read_text())["Trainer"]["Splitter"]
            self.assertEqual(splitter["parts"], ["training", "validation"])

    def test_failed_md_with_partial_trajectory_is_not_marked_complete(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            fake = fixtures._FakeEnerzyme()

            def failed_md(command, **kwargs):
                # The fake writes a trajectory before returning a failed process.
                fake(command, **kwargs)
                return mock.Mock(wait=lambda: 1, args=command)

            with mock.patch("enerzymette.altoolkit.launcher.subprocess.Popen", side_effect=failed_md):
                with self.assertRaises(subprocess.CalledProcessError):
                    launcher.launch()
            self.assertFalse(Path(launcher._get_simulation_path(0)[4]).exists())

    def test_internal_calculator_md_restarts_from_prepared_structure(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            launcher.n_presimulation_steps_per_iteration = 8
            fake = fixtures._FakeEnerzyme()
            failed = False
            simulations, trainings = [], []

            def run(command, **kwargs):
                nonlocal failed
                process = fake(command, **kwargs)
                if command[1] == "train":
                    trainings.append(command)
                if command[1] == "simulate":
                    self.assertNotIn("-cp", command)
                    simulations.append(command)
                    cfg = Path(command[command.index("-c") + 1])
                    if cfg.parent.name.endswith("-1_md") and cfg.name == "simulation.yaml" and not failed:
                        failed = True
                        return mock.Mock(wait=lambda: 1, args=command)
                return process

            with mock.patch("enerzymette.altoolkit.launcher.subprocess.Popen", side_effect=run):
                with self.assertRaises(subprocess.CalledProcessError):
                    launcher.launch()
                paths = launcher._get_simulation_path(1)
                prepared = Path(paths[5]).read_bytes()
                equilibrated = Path(paths[7]).read_bytes()
                self.assertTrue(Path(paths[8]).exists())
                launcher.launch()
            self.assertEqual(fake.presim_methods, ["standard_restrained_md"])
            self.assertEqual(len(trainings), 2)
            self.assertEqual(Path(paths[5]).read_bytes(), prepared)
            self.assertEqual(Path(paths[7]).read_bytes(), equilibrated)
            self.assertTrue(Path(paths[4]).exists())
            self.assertEqual(len(list(Path(launcher.output_path).glob("*-1_md.interrupted-*"))), 1)

    def test_grouped_rounds_start_empty_and_accumulate_current_labels(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            launcher.workflow_config = {"split_by": "source_frame", "split_seed": 114514}
            (Path(launcher.pretrain_path) / "training_set.pkl").write_bytes(pickle.dumps([{"old": True}] * 75))
            (Path(launcher.pretrain_path) / "validation_set.pkl").write_bytes(pickle.dumps([{"old": True}] * 13))
            for iteration in range(2):
                extraction_dir, sdf, *_ = launcher._get_extraction_path(iteration)
                Path(extraction_dir).mkdir()
                writer = Chem.SDWriter(sdf)
                rows = []
                for index in range(20):
                    molecule = Chem.MolFromSmiles("C")
                    molecule.SetIntProp("source_frame", index // 2)
                    writer.write(molecule)
                    rows.append({"index": index, "iteration": iteration})
                writer.close()
                annotation, _ = launcher._get_annotation_path(iteration)
                Path(annotation).parent.mkdir()
                Path(annotation).write_bytes(pickle.dumps(rows))
                train_dir, _, training_path, validation_path, _ = launcher._get_training_path(iteration)
                Path(train_dir).mkdir()
                launcher._merge_dataset(iteration)
                training = pickle.loads(Path(training_path).read_bytes())
                validation = pickle.loads(Path(validation_path).read_bytes())
                self.assertEqual((len(training), len(validation)), (16 * (iteration + 1), 4 * (iteration + 1)))
                for previous in range(iteration + 1):
                    train_frames = {row["index"] // 2 for row in training if row["iteration"] == previous}
                    valid_frames = {row["index"] // 2 for row in validation if row["iteration"] == previous}
                    self.assertTrue(train_frames.isdisjoint(valid_frames))
                report = json.loads((Path(train_dir) / "split.json").read_text())
                self.assertEqual(report["previous_training"], 16 * iteration)

    def test_incomplete_epoch_resumes_local_checkpoint(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            folder, config_path, training, validation, completed = launcher._get_training_path(0)
            folder = Path(folder)
            folder.mkdir()
            Path(training).write_bytes(pickle.dumps([{}]))
            Path(validation).write_bytes(pickle.dumps([{}]))
            model = folder / launcher._get_model_str(1)
            model.mkdir()
            (model / "model_last.pth").write_text("checkpoint")
            with mock.patch("enerzymette.altoolkit.launcher.checkpoint_finished", return_value=False), \
                 mock.patch("enerzymette.altoolkit.launcher.subprocess.Popen", side_effect=fixtures._FakeEnerzyme()):
                launcher._training_step(0)
            config = yaml.safe_load(Path(config_path).read_text())
            self.assertEqual(config["Trainer"]["resume"], 2)
            self.assertFalse(config["Trainer"]["refresh_patience"])
            self.assertEqual(config["Modelhub"]["internal_FFs"]["FF01"]["pretrain_path"], str(model))
            self.assertTrue(Path(completed).exists())

    def test_interruption_after_publication_only_finishes_marker(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            folder, _, _, _, completed = launcher._get_training_path(0)
            Path(folder).mkdir()
            (Path(folder) / "training_succeeded").touch()
            (Path(launcher.output_path) / launcher._get_model_str(1)).mkdir()
            with mock.patch("enerzymette.altoolkit.launcher.subprocess.Popen") as run:
                launcher._training_step(0)
                run.assert_not_called()
            self.assertTrue(Path(completed).exists())

    def test_completed_checkpoint_is_published_without_more_updates(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            folder, _, training, validation, completed = launcher._get_training_path(0)
            folder = Path(folder)
            folder.mkdir()
            for path in (training, validation):
                Path(path).write_bytes(pickle.dumps([{}]))
            model = folder / launcher._get_model_str(1)
            model.mkdir()
            (model / "model_last.pth").touch()
            with mock.patch("enerzymette.altoolkit.launcher.checkpoint_finished", return_value=True), \
                 mock.patch("enerzymette.altoolkit.launcher.subprocess.Popen") as run:
                launcher._training_step(0)
                run.assert_not_called()
            self.assertTrue(Path(completed).exists())

    def test_full_loop_propagates_alignment_and_selected_batches(self):
        with tempfile.TemporaryDirectory() as directory:
            launcher = self.workspace(directory)
            path = Path(launcher.training_config_path)
            config = yaml.safe_load(path.read_text())
            config["ActiveLearning"] = {"energy_alignment": {}, "auto_batch_size": {"initial": 32}}
            path.write_text(yaml.safe_dump(config))
            report = {"model_key": "FF01", "atomic_energy": str(Path(directory) / "aligned.csv")}

            def align(config, *args):
                alignment.apply_alignment(config, report)
                return report

            with mock.patch.object(alignment, "align_first_round", side_effect=align) as fit, \
                 mock.patch.object(batch_size, "select", return_value={"batch_size": 41, "inference_batch_size": 10}) as size, \
                 mock.patch("enerzymette.altoolkit.launcher.subprocess.Popen", side_effect=fixtures._FakeEnerzyme()):
                launcher.launch()
                self.assertEqual(fit.call_count, 1)
                self.assertEqual(size.call_count, 2)
                launcher.launch()
                self.assertEqual(fit.call_count, 1)
                self.assertEqual(size.call_count, 2)
            for iteration in range(2):
                cfg = yaml.safe_load(Path(launcher._get_training_path(iteration)[1]).read_text())
                self.assertEqual(cfg["Trainer"]["batch_size"], 41)
                self.assertEqual(cfg["Trainer"]["inference_batch_size"], 10)
                self.assertEqual(cfg["Datahub"]["global_transforms"]["atomic_energy"], report["atomic_energy"])
            self.assertTrue((Path(launcher.output_path) / "active_learning_completed.json").exists())

    def test_alignment_fits_training_offsets_once(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            refs = root / "native.csv"
            refs.write_text("atom_type,atomic_energy\nH,-0.5\nHe,-2.8\n")
            config = {"Datahub": {"transforms": {"atomic_energy": str(refs)},
                                  "global_transforms": {"atomic_energy": str(refs)}},
                      "Modelhub": {"internal_FFs": {"FF": {"active": True,
                                   "build_params": {"charge_shift_ha": 0.0}}}}}
            features = [{"N": 2, "Za": [1, 1], "Q": 0},
                        {"N": 1, "Za": [2], "Q": 0},
                        {"N": 1, "Za": [1], "Q": 1}]
            with mock.patch.object(alignment, "training_predictions", return_value=(features, np.array([.2, .3, .3]))) as predict:
                report = alignment.align_first_round(config, root, {"charge_shift_parameter": "charge_shift_ha"})
                self.assertEqual(report["training_samples"], 3)
                self.assertAlmostEqual(report["element_offsets"]["H"], .1)
                self.assertAlmostEqual(report["element_offsets"]["He"], .3)
                self.assertAlmostEqual(report["charge_shift"], .2)
                self.assertAlmostEqual(report["aligned_energy_mae"], 0)
                alignment.align_first_round(config, root, {"charge_shift_parameter": "charge_shift_ha"})
                self.assertEqual(predict.call_count, 1)
            self.assertEqual(config["Datahub"]["transforms"]["atomic_energy"], report["atomic_energy"])
            self.assertEqual(refs.read_text(), "atom_type,atomic_energy\nH,-0.5\nHe,-2.8\n")

    def test_batch_search_finds_boundary_and_reuses_result(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            datasets = {}
            for mode, count in [("training", 100), ("validation", 10)]:
                path = root / (mode + ".pkl")
                path.write_bytes(pickle.dumps([{}] * count))
                datasets[mode] = {"data_path": str(path)}
            config = root / "train.yaml"
            config.write_text(yaml.safe_dump({"Datahub": {"datasets": datasets}}))

            def run(command, **kwargs):
                mode, size, path = command[-4], int(command[-3]), Path(command[-2])
                fits = size <= {"training": 41, "validation": 10}[mode]
                if fits:
                    path.write_text(json.dumps({"status": "passed"}))
                return mock.Mock(returncode=0 if fits else batch_size.OOM_EXIT)

            with mock.patch.object(batch_size.subprocess, "run", side_effect=run) as execute:
                result = batch_size.select(config, root, {"initial": 32, "memory_fraction": .9})
                self.assertEqual(result["batch_size"], 41)
                self.assertEqual(result["inference_batch_size"], 10)
                calls = execute.call_count
                self.assertEqual(batch_size.select(config, root, {}), result)
                self.assertEqual(execute.call_count, calls)


if __name__ == "__main__":
    unittest.main()
