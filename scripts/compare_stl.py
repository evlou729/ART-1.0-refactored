"""Render python_reconstruction.stl and matlab_reconstruction.stl side-by-side."""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def read_stl(path):
    with open(path, "rb") as f:
        f.read(80)
        n = int(np.frombuffer(f.read(4), dtype=np.uint32)[0])
        dtype = np.dtype([
            ("n", np.float32, 3), ("v0", np.float32, 3),
            ("v1", np.float32, 3), ("v2", np.float32, 3),
            ("attr", np.uint16),
        ])
        rec = np.frombuffer(f.read(), dtype=dtype, count=n)
    return np.stack([rec["v0"], rec["v1"], rec["v2"]], axis=1)


def render(ax, tris, title, bounds):
    mesh = Poly3DCollection(
        tris, facecolor=(1, 1, 1, 0), edgecolor=(0.2, 0.2, 0.2, 0.5), linewidth=0.2
    )
    ax.add_collection3d(mesh)
    mins, maxs = bounds
    ax.set_xlim(mins[0], maxs[0])
    ax.set_ylim(mins[1], maxs[1])
    ax.set_zlim(mins[2], maxs[2])
    ax.set_box_aspect((maxs - mins))
    ax.view_init(elev=-36, azim=-28)
    ax.set_axis_off()
    ax.set_title(title)


def main():
    repo = Path(__file__).parent.parent
    py_tris = read_stl(repo / "examples" / "python" / "reconstruction.stl")
    mat_tris = read_stl(repo / "examples" / "matlab" / "reconstruction.stl")

    all_pts = np.vstack([py_tris.reshape(-1, 3), mat_tris.reshape(-1, 3)])
    bounds = (all_pts.min(axis=0), all_pts.max(axis=0))

    fig = plt.figure(figsize=(14, 6))
    ax1 = fig.add_subplot(121, projection="3d")
    render(ax1, py_tris, f"Python port  ({len(py_tris)} triangles)", bounds)
    ax2 = fig.add_subplot(122, projection="3d")
    render(ax2, mat_tris, f"MATLAB original  ({len(mat_tris)} triangles)", bounds)
    plt.tight_layout()
    out = repo / "examples" / "comparison" / "wireframe.png"
    plt.savefig(out, dpi=150, bbox_inches="tight")
    print(f"saved {out}")


if __name__ == "__main__":
    main()
