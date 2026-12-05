"""First-round composition and charge offsets using the Enerzyme model interface."""
from contextlib import ExitStack
import copy
import csv
import io
import json
from pathlib import Path
import tempfile

import numpy as np
import yaml
from ase.data import atomic_numbers

from .state import atomic_write, write_json


def apply_alignment(config, report):
    data = config["Datahub"]
    for name in ("transforms", "global_transforms"):
        if name in data and data[name] is not None:
            data[name]["atomic_energy"] = report["atomic_energy"]
    parameter = report.get("charge_shift_parameter")
    if parameter:
        config["Modelhub"]["internal_FFs"][report["model_key"]]["build_params"][parameter] = report["charge_shift"]


def training_predictions(config):
    from enerzyme.train import FFTrain

    cfg = copy.deepcopy(config)
    cfg["Trainer"].update(resume=0, inference_batch_size=1, num_workers=1)
    cfg["Metric"] = {}
    with tempfile.TemporaryDirectory(prefix="enerzymette-align-") as directory, ExitStack() as handles:
        path = Path(directory) / "alignment.yaml"
        path.write_text(yaml.safe_dump(cfg))
        job = FFTrain(str(path), directory)
        for hub in job.datahub.datahubs.values():
            handles.callback(hub.file.close)
        ff = next(iter(job.modelhub.models["FF"].values()))
        trainer = ff.trainer
        model = ff.model.to(device=trainer.device, dtype=trainer.dtype)
        trainer.load_state_dict(model, pretrain_path=ff.pretrain_path, inference=True, strict=True)
        dataset = ff._init_partition()["training"]
        result = trainer.predict(model, dataset, ff.loss_terms, directory, None, load_model=False)
        # Restore large absolute-energy references in float64, so float32
        # cancellation does not contaminate the small fitted theory offsets.
        for key in ("y_truth", "y_pred"):
            result[key]["E"] = np.asarray(result[key]["E"], dtype=np.float64)
            ff.datahub.transform.inverse_transform(result[key])
        residuals = np.asarray(result["y_truth"]["E"], dtype=float).reshape(-1) - np.asarray(result["y_pred"]["E"], dtype=float).reshape(-1)
        features = [dataset[index][0] for index in range(len(dataset))]
        return features, residuals


def align_first_round(config, directory, options):
    directory = Path(directory)
    marker = directory / "energy_alignment.json"
    if marker.exists():
        report = json.loads(marker.read_text())
        apply_alignment(config, report)
        return report

    models = config["Modelhub"]["internal_FFs"]
    active = [key for key, value in models.items() if value.get("active", False)]
    if len(active) != 1:
        raise ValueError("Energy alignment requires exactly one active internal force field")
    model_key = active[0]
    charge_parameter = options.get("charge_shift_parameter")
    if charge_parameter and charge_parameter not in models[model_key].get("build_params", {}):
        raise ValueError(f"Energy alignment parameter {charge_parameter} is absent from build_params")
    transforms = config["Datahub"].get("global_transforms") or config["Datahub"].get("transforms", {})
    with open(transforms["atomic_energy"]) as stream:
        references = list(csv.DictReader(stream))
    elements = [atomic_numbers[row["atom_type"]] for row in references]
    features, residuals = training_predictions(config)
    design = []
    for row in features:
        atoms = np.asarray(row["Za"])[:int(row["N"])]
        counts = [int((atoms == number).sum()) for number in elements]
        if sum(counts) != len(atoms):
            raise ValueError("The atomic-energy reference table omits a training element")
        if charge_parameter:
            counts.append(float(np.asarray(row["Q"]).item()))
        design.append(counts)
    design = np.asarray(design, dtype=float)
    if len(design) != len(residuals) or not len(design) or not np.isfinite(residuals).all():
        raise ValueError("Invalid training energies for theory alignment")
    coefficients, _, rank, singular = np.linalg.lstsq(design, residuals, rcond=None)
    for row, shift in zip(references, coefficients[:len(elements)]):
        row["atomic_energy"] = float(row["atomic_energy"]) + float(shift)
    target = directory / "aligned_atomic_energy.csv"
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(references[0]))
    writer.writeheader()
    writer.writerows(references)
    atomic_write(target, stream.getvalue().encode())
    report = {"model_key": model_key, "atomic_energy": str(target.resolve()),
              "source": "round 1 training split", "training_samples": len(residuals),
              "rank": int(rank), "columns": design.shape[1], "singular_values": singular.tolist(),
              "element_offsets": dict(zip([row["atom_type"] for row in references], coefficients[:len(elements)].tolist())),
              "raw_energy_mae": float(np.abs(residuals).mean()),
              "aligned_energy_mae": float(np.abs(residuals - design @ coefficients).mean())}
    if charge_parameter:
        report.update(charge_shift_parameter=charge_parameter,
                      charge_shift=float(models[model_key]["build_params"][charge_parameter]) + float(coefficients[-1]))
    write_json(marker, report)
    apply_alignment(config, report)
    return report
