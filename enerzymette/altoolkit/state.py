"""Atomic state files and grouped acquisition splits."""
import json
import os
from pathlib import Path
import tempfile

import numpy as np


def atomic_write(path, data):
    path = Path(path)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def write_json(path, value):
    atomic_write(path, json.dumps(value, indent=2, allow_nan=False).encode())


def split_by_source_frame(rows, sdf_path, training_ratio, seed):
    from rdkit import Chem

    frames = []
    for molecule in Chem.SDMolSupplier(str(sdf_path), sanitize=False, removeHs=False):
        if molecule is None or not molecule.HasProp("source_frame"):
            raise ValueError("Grouped AL splitting requires source_frame on every extracted fragment")
        frames.append(molecule.GetIntProp("source_frame"))
    unique_frames = np.unique(frames)
    if len(unique_frames) < 2 or not 0 < training_ratio < 1:
        raise ValueError("Grouped AL splitting needs at least two frames and a ratio between 0 and 1")
    n_validation = min(len(unique_frames) - 1, max(1, round(len(unique_frames) * (1 - training_ratio))))
    validation_frames = set(np.random.default_rng(seed).choice(unique_frames, n_validation, replace=False).tolist())
    training, validation, seen = [], [], set()
    for row in rows:
        index = int(row["index"])
        if index in seen or not 0 <= index < len(frames):
            raise ValueError(f"Invalid or duplicate annotated fragment index {index}")
        seen.add(index)
        (validation if frames[index] in validation_frames else training).append(row)
    if not training or not validation:
        raise ValueError("Successful annotations must cover both training and validation frames")
    report = {"frames": len(unique_frames), "queried": len(frames), "labeled": len(rows),
              "validation_frames": sorted(validation_frames), "seed": seed}
    return training, validation, report


def checkpoint_finished(checkpoint, trainer):
    """Recognize an epoch completed before an interrupted process could return."""
    import torch

    state = torch.load(checkpoint, map_location="cpu", weights_only=False, mmap=True)
    epoch, best_epoch = state.get("epoch"), state.get("best_epoch")
    if epoch is None:
        return False
    return (epoch + 1 >= trainer.get("max_epochs", 1000)
            or (best_epoch is not None and epoch - best_epoch >= trainer.get("patience", 50)))
