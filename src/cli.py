"""CLI for the ART reconstruction pipeline: run the algorithm, save STL/PNG, or display."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from art_reconstruct import reconstruct


def write_stl(path, verts, faces):
    """Binary STL writer. Per-triangle normals from vertex winding."""
    tris = verts[faces].astype(np.float32)
    v0, v1, v2 = tris[:, 0], tris[:, 1], tris[:, 2]
    n = np.cross(v1 - v0, v2 - v0)
    nl = np.linalg.norm(n, axis=1, keepdims=True)
    n = np.divide(n, nl, where=nl > 0, out=np.zeros_like(n)).astype(np.float32)
    dtype = np.dtype([
        ("n", np.float32, 3), ("v0", np.float32, 3),
        ("v1", np.float32, 3), ("v2", np.float32, 3),
        ("attr", np.uint16),
    ])
    rec = np.zeros(len(faces), dtype=dtype)
    rec["n"], rec["v0"], rec["v1"], rec["v2"] = n, v0, v1, v2
    with open(path, "wb") as f:
        f.write(b"\0" * 80)
        f.write(np.uint32(len(faces)).tobytes())
        f.write(rec.tobytes())


def show_mesh(verts, faces, title="ART reconstruction", save_path=None, interactive=True):
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")
    mesh = Poly3DCollection(
        verts[faces], alpha=0.3, facecolor=(0.5, 0.5, 0.5), edgecolor="none"
    )
    ax.add_collection3d(mesh)
    mins, maxs = verts.min(axis=0), verts.max(axis=0)
    ax.set_xlim(mins[0], maxs[0])
    ax.set_ylim(mins[1], maxs[1])
    ax.set_zlim(mins[2], maxs[2])
    ax.set_box_aspect((maxs - mins))
    ax.view_init(elev=-36, azim=-28)
    ax.set_axis_off()
    plt.title(title)
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches="tight")
        print(f"  saved render to {save_path}")
    if interactive:
        plt.show()
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="ART-1.0 Python port")
    parser.add_argument(
        "--video",
        default=str(Path(__file__).parent.parent / "reference" / "ART-1.0" / "ART-1.0" / "SampleVideo.avi"),
    )
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--save", default=None, help="path to write a PNG render of the mesh")
    parser.add_argument("--stl", default=None, help="path to write a binary STL of the mesh")
    args = parser.parse_args()

    print(f"reading {args.video}")
    verts, faces, iso, fn, maxv = reconstruct(args.video)
    print(f"  {fn} frames, max votes={maxv}/{fn}, iso_value={iso:.2f}")
    print(f"  {len(verts):,} verts, {len(faces):,} faces")

    if args.stl:
        write_stl(args.stl, verts, faces)
        print(f"  wrote STL to {args.stl}")
    if args.save or not args.no_show:
        show_mesh(verts, faces, save_path=args.save, interactive=not args.no_show)


if __name__ == "__main__":
    main()
