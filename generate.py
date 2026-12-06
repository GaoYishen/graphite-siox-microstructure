"""Rebuild the four-phase voxel geometry from the supplied ellipsoids."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage


def build(config, particles):
    n = config["grid_size"]
    shape = (n, n, n)
    phase = np.zeros(shape, dtype=np.uint8)
    particle_id = np.zeros(shape, dtype=np.int16)
    grid = np.indices(shape).transpose(1, 2, 3, 0) + 0.5
    scale = n / config["template_grid_size"]
    for label, count in [(3, config["siox_voxels"]), (1, config["graphite_voxels"])]:
        metric = np.full(shape, np.inf)
        owner = np.zeros_like(particle_id)
        for p in particles:
            if p["phase"] != label:
                continue
            center = np.array(p["center_voxel"]) * scale
            axes = np.array(p["semiaxes_voxel"]) * scale
            local = (grid - center) @ np.array(p["rotation"])
            distance = np.sum((local / axes) ** 2, axis=-1)
            closer = distance < metric
            metric[closer] = distance[closer]
            owner[closer] = p["id"]
        available = np.flatnonzero(phase.ravel() == 0)
        ranked = np.argsort(metric.ravel()[available], kind="stable")
        selected = available[ranked[:count]]
        phase.ravel()[selected] = label
        particle_id.ravel()[selected] = owner.ravel()[selected]

    # Fill enclosed voids, then grow CBD while keeping the remaining pores connected.
    six = ndimage.generate_binary_structure(3, 1)
    regions, _ = ndimage.label(phase == 0, structure=six)
    sizes = np.bincount(regions.ravel())
    sizes[0] = 0
    phase[(regions != 0) & (regions != sizes.argmax())] = 2
    remaining = config["cbd_voxels"] - np.count_nonzero(phase == 2)
    if remaining < 0:
        raise ValueError("Closed void volume exceeds CBD target")
    front = ndimage.binary_dilation(phase != 0, structure=six) & (phase == 0)
    offsets = np.argwhere(six) - 1
    offsets = offsets[np.any(offsets != 0, axis=1)]
    rng = np.random.default_rng(config["cbd_seed"])
    while remaining:
        candidates = np.argwhere(front)
        if not len(candidates):
            raise ValueError("No connected-pore growth candidate remains")
        pos = candidates[rng.integers(len(candidates))]
        index = tuple(pos)
        front[index] = False
        lo = np.maximum(pos - 1, 0)
        hi = np.minimum(pos + 2, n)
        start = lo - (pos - 1)
        patch = np.zeros((3, 3, 3), dtype=bool)
        patch[tuple(map(slice, start, start + hi - lo))] = phase[tuple(map(slice, lo, hi))] == 0
        patch[1, 1, 1] = False
        local, _ = ndimage.label(patch, structure=six)
        neighbors = local[tuple((offsets + 1).T)]
        if len(np.unique(neighbors[neighbors != 0])) != 1:
            continue
        phase[index] = 2
        remaining -= 1
        for neighbor in pos + offsets:
            if np.all(neighbor >= 0) and np.all(neighbor < n) and phase[tuple(neighbor)] == 0:
                front[tuple(neighbor)] = True
    return phase, particle_id


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--verify", type=Path, help="Compare with an archived reference NPZ")
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    particles = json.loads((args.config.parent / config["particles"]).read_text(encoding="utf-8"))
    phase, ids = build(config, particles)
    if args.verify:
        with np.load(args.verify, allow_pickle=False) as ref:
            for name, field in [("phase", phase), ("particle_id", ids)]:
                expected = ref[name]
                if expected.shape != field.shape or expected.dtype != field.dtype:
                    raise ValueError(f"{name}: reference shape or type differs")
                count = np.count_nonzero(field != expected)
                print(f"{name}: {count} mismatched voxels out of {field.size}")
                if count:
                    raise ValueError(f"{name} differs from reference")
    for label, name in enumerate(["pore", "graphite", "CBD", "SiOx"]):
        count = np.count_nonzero(phase == label)
        print(f"{name}: {count} voxels ({100 * count / phase.size:.6f}%)")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("wb") as stream:
        np.savez_compressed(stream, phase=phase, particle_id=ids)


if __name__ == "__main__":
    main()
