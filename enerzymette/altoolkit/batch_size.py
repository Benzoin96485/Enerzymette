"""Measure train/validation batch capacity under a configurable CUDA memory limit."""
from contextlib import ExitStack
import json
import pickle
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import yaml

from .state import write_json

OOM_EXIT = 86


def probe(config, mode, size, output_path, memory_fraction):
    import torch
    from enerzyme.train import FFTrain
    from enerzyme.tasks.optimizer import get_optimizer

    torch.cuda.set_per_process_memory_fraction(memory_fraction)
    cfg = yaml.safe_load(Path(config).read_text())
    cfg["Trainer"].update(num_workers=1, resume=0)
    with tempfile.TemporaryDirectory(prefix="enerzymette-batch-") as tmp, ExitStack() as handles:
        temporary = Path(tmp)
        config_path = temporary / "probe.yaml"
        config_path.write_text(yaml.safe_dump(cfg))
        job = FFTrain(str(config_path), str(temporary))
        for hub in job.datahub.datahubs.values():
            handles.callback(hub.file.close)
        ff = next(iter(job.modelhub.models["FF"].values()))
        trainer = ff.trainer
        model = ff.model.to(device=trainer.device, dtype=trainer.dtype)
        trainer.load_state_dict(model, pretrain_path=ff.pretrain_path, inference=True, strict=True)
        partitions = ff._init_partition()
        data = partitions[mode]
        cutoff = getattr(getattr(model, "backbone", model), "cutoff", float("inf"))
        costs = []
        atom_counts = []
        # Rank the actual partition order, which the splitter can shuffle.
        for index in range(len(data)):
            features = data[index][0]
            positions = np.asarray(features["Ra"])[:int(features["N"])]
            squared = ((positions[:, None] - positions[None, :]) ** 2).sum(-1)
            costs.append(int(((squared < cutoff ** 2) & (squared > 0)).sum()) + len(positions))
            atom_counts.append(len(positions))
        indices = np.argsort(costs)[::-1][:size]
        assert len(indices) == size
        batch = trainer.decorate_batch_input([data[int(i)] for i in indices])
        optimizer_config = cfg["Trainer"]["Optimizer"]
        optimizer = get_optimizer(optimizer_config["name"], model,
                                  {k: v for k, v in optimizer_config.items() if k != "name"})
        if mode == "validation":
            # Validation runs while the training optimizer and gradients remain resident.
            model.train()
            warm_inputs, warm_targets = trainer.to_device(
                trainer.decorate_batch_input([partitions["training"][0]]))
            warm_output = model(warm_inputs)
            warm_loss = sum(term(warm_output, warm_targets) for term in ff.loss_terms.values())
            warm_loss.backward()
            optimizer.step()
            del warm_inputs, warm_targets, warm_output, warm_loss
        model.train(mode == "training")
        torch.cuda.reset_peak_memory_stats()
        for _ in range(2):
            inputs, targets = trainer.to_device(batch)
            output = model(inputs)
            loss = sum(term(output, targets) for term in ff.loss_terms.values())
            if not torch.isfinite(loss).item():
                raise FloatingPointError("Nonfinite loss during batch capacity check")
            if mode == "training":
                optimizer.zero_grad(set_to_none=True)
                loss.backward()
                if not all(torch.isfinite(p.grad).all().item() for p in model.parameters() if p.grad is not None):
                    raise FloatingPointError("Nonfinite gradient during batch capacity check")
                optimizer.step()
        torch.cuda.synchronize()
        write_json(output_path, {"mode": mode, "batch_size": size,
                                 "peak_allocated_GiB": torch.cuda.max_memory_allocated() / 2**30,
                                 "peak_reserved_GiB": torch.cuda.max_memory_reserved() / 2**30,
                                 "total_GPU_GiB": torch.cuda.get_device_properties(0).total_memory / 2**30,
                                 "atom_count": sum(atom_counts[int(i)] for i in indices),
                                 "steps": 2, "loss": float(loss.detach()), "status": "passed"})


def select(config, work, options):
    config, work = Path(config), Path(work)
    result_path = work / "batch-size.json"
    if result_path.exists():
        return json.loads(result_path.read_text())
    cfg = yaml.safe_load(config.read_text())
    initial = int(options.get("initial", 32))
    memory_fraction = float(options.get("memory_fraction", 0.90))
    if initial < 1 or not 0 < memory_fraction <= 1:
        raise ValueError("Batch search requires initial >= 1 and 0 < memory_fraction <= 1")
    result = {"memory_fraction": memory_fraction, "method": "largest fragments, two full updates"}
    for mode, key in [("training", "batch_size"), ("validation", "inference_batch_size")]:
        rows = pickle.loads(Path(cfg["Datahub"]["datasets"][mode]["data_path"]).read_bytes())
        maximum = len(rows)
        if not maximum:
            raise ValueError(f"Empty {mode} dataset")

        def fits(size):
            name = f"batch-probe-{mode}-{size}"
            output = work / (name + ".json")
            if output.exists():
                return json.loads(output.read_text())["status"] == "passed"
            with (work / (name + ".log")).open("w") as log:
                completed = subprocess.run([sys.executable, "-m", "enerzymette.altoolkit.batch_size", "probe", str(config), mode,
                                            str(size), str(output), str(memory_fraction)], stdout=log, stderr=subprocess.STDOUT)
            if completed.returncode == OOM_EXIT:
                write_json(output, {"batch_size": size, "mode": mode, "status": "memory_limit"})
                return False
            completed.check_returncode()
            print(f"Batch capacity passed: {mode} size {size}", flush=True)
            return True

        low, high = 0, maximum + 1
        candidate = min(initial, maximum)
        while fits(candidate):
            low = candidate
            if candidate == maximum:
                break
            candidate = min(candidate * 2, maximum)
        else:
            high = candidate
        while high - low > 1:
            candidate = (high + low) // 2
            if fits(candidate):
                low = candidate
            else:
                high = candidate
        if low == 0:
            raise RuntimeError(f"Even batch size 1 exceeds the memory budget for {mode}")
        result[key] = low
    write_json(result_path, result)
    return result


if __name__ == "__main__":
    import torch

    if len(sys.argv) != 7 or sys.argv[1] != "probe":
        raise SystemExit("Batch probes are launched by the active-learning workflow")
    try:
        probe(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], float(sys.argv[6]))
    except torch.OutOfMemoryError:
        sys.exit(OOM_EXIT)
