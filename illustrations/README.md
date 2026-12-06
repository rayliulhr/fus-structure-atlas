# Three RNA-bound protein structures

These images were drawn with PyMOL from experimental coordinates deposited in the Protein Data Bank (PDB). Blue ribbons show protein. Gold ribbons and sticks show RNA. Each view shows only the regions in that deposited complex. The images use separate scales across entries. Their apparent sizes cannot be compared directly.

| FUS | TDP-43 | hnRNP A1 |
| --- | --- | --- |
| ![Blue FUS RNA recognition motif bound to a gold U1 RNA stem loop](previews/6SNJ-0.webp) | ![Two blue TDP-43 RNA recognition motifs bound to gold RNA](previews/4BS2-0.webp) | ![Blue first RNA recognition motif of hnRNP A1 bound to gold RNA](previews/5MPG-0.webp) |
| [PDB 6SNJ](https://www.rcsb.org/structure/6SNJ) · [Study](https://doi.org/10.1038/s41467-020-20191-3) | [PDB 4BS2](https://www.rcsb.org/structure/4BS2) · [Study](https://doi.org/10.1038/nsmb.2698) | [PDB 5MPG](https://www.rcsb.org/structure/5MPG) · [Study](https://doi.org/10.7554/eLife.25736) |

Each deposition contains an ensemble of solution NMR models. The script selects the **first deposited model** for consistency. One model cannot show the range of conformations in the ensemble. Rotating the image changes only the viewing angle. Neither color nor orientation encodes confidence, affinity or disease relevance. The atlas computes residue coverage separately from these illustrations.

## Rebuild the images

Run these commands from this directory. Rendering is optional and uses a separate environment from the numerical analysis. The verified environment was CPython 3.13.3 on Apple silicon macOS, with the packages pinned in [requirements.txt](requirements.txt) and libwebp 1.6.0. PyMOL wheel availability depends on the operating system and Python version.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python views.py --all-views --strict
```

The script downloads [6SNJ](https://files.rcsb.org/download/6SNJ.cif), [4BS2](https://files.rcsb.org/download/4BS2.cif) and [5MPG](https://files.rcsb.org/download/5MPG.cif) from RCSB PDB. The files were checked on December 6, 2026. [Coordinate hashes](coordinates.sha256) pin the exact mmCIF bytes. If a deposition changes, the script stops. To reuse a matching archived copy, place the three uppercase-ID files in `generated/` and add `--offline`. Only the three initial views are included in [previews](previews/). Downloads and regenerated images stay in the ignored `generated/` directory by default.

- Use `python3 views.py --fetch-only` to verify the bundled previews and obtain and check the coordinates with the Python standard library alone.
- Omit `--all-views` to save only the initial images. All four angles are still rendered to calculate a common scale for that entry.
- Use `--strict` to require regenerated initial views to match the [preview hashes](previews.sha256). Different PyMOL builds, image codecs and hardware may change bytes. Without this flag, the script reports any difference so you can compare the images visually. Input verification always runs.
- Use `--output PATH` to choose another cache and output directory. The script writes images there without replacing the bundled previews.

## Display choices

[The rendering code](views.py) retains protein and nucleic acid polymers and removes hydrogens, solvent and other nonpolymer components. It applies PyMOL's automatic orientation, then turns the view about x, y and z in that order. These choices make the RNA and protein visible together. The starting rotations in degrees are (18, 158, -18) for 6SNJ, (-20, 15, 12) for 4BS2 and (10, 174, 18) for 5MPG. The four file suffixes 0, 1, 2 and 3 correspond to additional y rotations of 0°, 90°, 180° and 270°.

Each view is ray-traced with an orthographic camera on a transparent 1450 × 1450 pixel canvas. The script checks for clipping, crops to visible pixels and applies one common reduction factor per entry to fit all four views within 1080 × 900 pixels. Pillow uses Lanczos resampling and writes WebP at quality 91, method 5. The pictures are independent renderings of public coordinates. AI assistance was used for coding and documentation.

## Compare the FUS fold and surface

[paired_views.py](paired_views.py) shows model 1 of [PDB 6SNJ](https://www.rcsb.org/structure/6SNJ) twice. The blue FUS RNA recognition motif switches from a ribbon to a molecular surface. The gold U1 RNA stem loop, camera, scale and crop stay fixed so you can compare the same part of the complex in both images.

From this directory, use the environment above and run `.venv/bin/python paired_views.py --strict`. The script checks the 6SNJ coordinates against [coordinates.sha256](coordinates.sha256) and writes `generated/fus-fold.webp` and `generated/fus-surface.webp`. Add `--offline` to reuse a cached `generated/6SNJ.cif`. The strict check compares both files with the reference hashes in the script. If rendering varies across systems, omit `--strict` to report both hashes for comparison.
