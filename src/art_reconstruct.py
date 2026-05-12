"""Python port of the ART-1.0 zebrafish 3D reconstruction pipeline (algorithm only).

Original MATLAB: Hu et al., "Acoustofluidic Rotational Tweezing Enables
High-Speed Contactless Morphological Phenotyping of Zebrafish Larvae",
Nat. Commun. 2021.

Stages (one function each, matching AlgorithmExplanation.txt):
    video       -> inverted grayscale frame stack    (video_process)
    frames      -> clean binary silhouettes          (silhouette_create)
    geometry    -> one camera per frame on a circle  (build_projection_matrices)
    voxel grid  -> candidate 3D points               (initialize_voxels)
    voting      -> visual hull                       (create_visual_hull)
    iso         -> triangle mesh via marching cubes  (reconstruct_mesh)

Use `reconstruct(video_path)` for the end-to-end pipeline.
"""
from __future__ import annotations

import cv2
import numpy as np
from scipy.ndimage import binary_fill_holes
from skimage.measure import marching_cubes
from skimage.morphology import remove_small_objects


# --- VideoProcess.m --------------------------------------------------------
def video_process(filename: str) -> np.ndarray:
    """Read AVI, invert every frame, return (H, W, N) float64 stack."""
    cap = cv2.VideoCapture(str(filename))
    if not cap.isOpened():
        raise FileNotFoundError(f"could not open video: {filename}")
    frames = []
    while True:
        ok, frame = cap.read()
        if not ok:
            break
        if frame.ndim == 3:
            frame = cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY)
        frames.append(255.0 - frame.astype(np.float64))
    cap.release()
    if not frames:
        raise RuntimeError(f"no frames decoded from {filename}")
    return np.stack(frames, axis=-1)


# --- SilhouetteCreate.m ----------------------------------------------------
def silhouette_create(images: np.ndarray) -> np.ndarray:
    """Threshold + small-blob removal + hole fill. Returns (H, W, N) bool."""
    T = images.max() * 0.1
    H, W, N = images.shape
    silhouettes = np.zeros((H, W, N), dtype=bool)
    for i in range(N):
        bw = images[:, :, i] > T
        bw = remove_small_objects(bw, max_size=29)  # == MATLAB bwareaopen(_, 30)
        bw = binary_fill_holes(bw)
        silhouettes[:, :, i] = bw
    return silhouettes


# --- Camera block of Main.m -----------------------------------------------
def build_projection_matrices(fn: int) -> np.ndarray:
    """fn virtual cameras spaced evenly around the X axis. Returns (fn, 3, 4)."""
    t = np.array([0.0, 4.10e-3, 51.40e-3])
    K = np.array([
        [19339.4071176550, 0.0,              0.0],
        [0.0,              19243.0650033993, 0.0],
        [0.0,              0.0,              1.0],
    ])
    theta = np.linspace(0.0, 2.0 * np.pi, fn)
    M = np.empty((fn, 3, 4))
    for i, th in enumerate(theta):
        R = np.array([
            [1.0,         0.0,         0.0],
            [0.0,  np.cos(th),  np.sin(th)],
            [0.0, -np.sin(th),  np.cos(th)],
        ])
        M[i] = K @ np.hstack([R, t[:, None]])
    return M


# --- InitializeVoxels.m ---------------------------------------------------
def initialize_voxels(xlim, ylim, zlim, voxel_size):
    """Closed-interval 3D grid. Returns pts (N,3) in (x,y,z) order and grid_shape."""
    # +1 because both endpoints are kept: nx steps along x -> nx+1 grid points.
    nx = int(round((xlim[1] - xlim[0]) / voxel_size[0])) + 1
    ny = int(round((ylim[1] - ylim[0]) / voxel_size[1])) + 1
    nz = int(round((zlim[1] - zlim[0]) / voxel_size[2])) + 1
    xs = np.linspace(xlim[0], xlim[1], nx)
    ys = np.linspace(ylim[0], ylim[1], ny)
    zs = np.linspace(zlim[0], zlim[1], nz)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    return pts, (nx, ny, nz)


# --- CreateVisualHull.m ---------------------------------------------------
def create_visual_hull(silhouettes: np.ndarray, pts: np.ndarray, M: np.ndarray) -> np.ndarray:
    """For each voxel, count how many silhouettes contain its projection."""
    H, W, fn = silhouettes.shape
    N = pts.shape[0]
    pts_h = np.vstack([pts.T, np.ones(N)])              # (4, N) homogeneous coords
    votes = np.zeros(N, dtype=np.int32)
    for i in range(fn):
        p2 = M[i] @ pts_h                                # (3, N)
        with np.errstate(divide="ignore", invalid="ignore"):
            u = np.ceil(p2[0] / p2[2]).astype(np.int64) - 1   # MATLAB ceil -> 0-based col
            v = np.ceil(p2[1] / p2[2]).astype(np.int64) - 1   # MATLAB ceil -> 0-based row
        valid = (p2[2] != 0) & (u >= 0) & (u < W) & (v >= 0) & (v < H)
        votes[valid] += silhouettes[v[valid], u[valid], i].astype(np.int32)
    return votes


# --- isosurface + iso_value rule from Main.m ------------------------------
def reconstruct_mesh(votes, grid_shape, voxel_size, origin):
    """Vote volume -> isosurface via marching cubes. Returns (verts, faces, iso_value)."""
    volume = votes.reshape(grid_shape)                       # axes are (x, y, z)
    maxv = float(volume.max())
    iso_value = maxv - round((maxv / 100.0) * 5) - 1.5       # Main.m line 45 verbatim
    verts, faces, _, _ = marching_cubes(
        volume, level=iso_value, spacing=tuple(voxel_size)
    )
    return verts + np.asarray(origin), faces, iso_value


# --- End-to-end pipeline --------------------------------------------------
def reconstruct(video_path):
    """Run the full ART pipeline. Returns (verts, faces, iso_value, fn, max_votes)."""
    voxel_size = np.array([0.5, 0.5, 0.5]) * 1e-4
    xlim, ylim, zlim = (0.0, 52e-4), (-15e-4, 15e-4), (-15e-4, 15e-4)

    images = video_process(video_path)
    fn = images.shape[2]
    silhouettes = silhouette_create(images)
    M = build_projection_matrices(fn)
    pts, grid_shape = initialize_voxels(xlim, ylim, zlim, voxel_size)
    votes = create_visual_hull(silhouettes, pts, M)
    verts, faces, iso = reconstruct_mesh(
        votes, grid_shape, voxel_size, origin=(xlim[0], ylim[0], zlim[0])
    )
    return verts, faces, iso, fn, int(votes.max())
