# ART-1.0 refactored — Python port of the ART zebrafish reconstruction pipeline

A Python reimplementation of the **Acoustofluidic Rotational Tweezing (ART)**
3D reconstruction code from:

> Hu, X., Zhao, S., Luo, Z. *et al.* **Acoustofluidic Rotational Tweezing
> Enables High-Speed Contactless Morphological Phenotyping of Zebrafish
> Larvae.** *Nature Communications* **12**, 2325 (2021).
> DOI: [10.1038/s41467-021-21373-3](https://doi.org/10.1038/s41467-021-21373-3)

A zebrafish larva is acoustically spun about its long axis inside a
microfluidic chamber while a single side-view camera records a video. Each
frame is one silhouette from a different rotation angle. The classic
*shape-from-silhouette* / *visual hull* technique then carves a 3D voxel grid:
every voxel is projected into every silhouette, and voxels that land inside
the foreground in (almost) all views are kept. Marching cubes turns the
result into a triangle mesh of the larva.

The original MATLAB implementation from the authors lives in
[`reference/ART-1.0/`](reference/ART-1.0/). This repository is a faithful,
cleaned-up Python port that reproduces the same mesh.

## Reconstruction quality

The Python port produces a mesh that matches the MATLAB original to within
6 triangles out of ~4,700 (0.1% — numerical edge cases in the meshing
library, not algorithmic differences).

| | Python port | MATLAB original |
|---|---|---|
| Triangles | 4,738 | 4,732 |

![side-by-side comparison](examples/comparison/side_by_side.png)

## Install

```bash
pip install -r requirements.txt
```

Requires Python 3.9+, NumPy, OpenCV, SciPy, scikit-image, matplotlib.

## Usage

Run the reconstruction on the sample video that ships with the original ART
code:

```bash
python src/cli.py --stl out.stl --save render.png
```

CLI flags:

- `--video PATH` — input AVI (defaults to `reference/ART-1.0/ART-1.0/SampleVideo.avi`)
- `--stl PATH` — write a binary STL of the reconstructed mesh
- `--save PATH` — write a PNG render of the mesh
- `--no-show` — skip the interactive matplotlib window

You can also call the pipeline directly from Python:

```python
from src.art_reconstruct import reconstruct
verts, faces, iso, fn, max_votes = reconstruct("path/to/video.avi")
```

## Repository layout

```
src/                    # Python port (algorithm + CLI)
reference/ART-1.0/      # Original MATLAB code from the paper authors
docs/
  algorithm.md          # Line-by-line walkthrough of the algorithm
  paper-notes.md        # Notes parsed from the Nature Comms paper
examples/
  matlab/               # MATLAB reference output (STL + render)
  python/               # Python port output (STL + render)
  comparison/           # Side-by-side comparison figures
scripts/
  compare_stl.py        # Reproduces the comparison wireframe figure
```

See [`docs/algorithm.md`](docs/algorithm.md) for a full walkthrough of the
pipeline stages (video decode → silhouettes → virtual cameras → voxel
voting → marching cubes).

## License

Python port: MIT (see [`LICENSE`](LICENSE)).
MATLAB code in `reference/ART-1.0/`: licensed by its original authors.
