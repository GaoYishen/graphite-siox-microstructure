# Graphite–SiOx four-phase microstructure

Rebuild the synthetic negative-electrode geometry used in Figure 13 from its 102 archived ellipsoids. The 0.5C, 1C and 3C cases share this geometry. The cube is 12 µm on each side, with 32 × 32 × 32 voxels at a pitch of 0.375 µm.

## Run the Figure 13 example

From the repository root with Python 3:

```sh
python -m pip install -r requirements.txt
python generate.py --config examples/fig13/config.json --output output/fig13.npz --verify examples/fig13/reference.npz
```

The generator uses the centers, semiaxes and rotations in `ellipsoids.json`. The coordinates and semiaxes are in units of the original 20-cell template grid. The model rescales them to the final grid, ranks voxel centers by normalized ellipsoidal radius, and assigns SiOx first and graphite second to meet the specified phase volumes. The closest ellipsoid of the same phase supplies the particle ID. Stable sorting resolves equal distances at a phase threshold. Enclosed voids are filled with carbon–binder domain (CBD); seeded CBD growth then preserves face connectivity in the remaining pore space.

## Output and reference

Both NPZ arrays are indexed as `[x, y, z]`. `phase` is uint8. `particle_id` is int16, with zero in CBD and pores. For the archived mesh, the one-based bulk element number is one plus the C-order flat index. The supplied particle template fixes the realization. The seed controls CBD growth.

| Phase label | Phase | Voxels | Particle count |
|---:|---|---:|---:|
| 0 | Pore electrolyte | 8192 | — |
| 1 | Graphite | 17952 | 70 |
| 2 | CBD | 3277 | — |
| 3 | SiOx | 3347 | 32 |

The optional verifier compares both generated arrays, voxel by voxel, to `reference.npz`, copied from the frozen GEOM32P25C geometry. The reference is used only after generation. An exact match prints zero differences for each array. The phase field was also checked against the bulk element sets in the three final Figure 13 inputs. This release contains the geometry generator and reproducibility example; it runs without Abaqus.
