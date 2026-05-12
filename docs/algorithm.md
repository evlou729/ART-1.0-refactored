================================================================================
ART (Acoustofluidic Rotational Tweezing) – 3D Reconstruction Code Walkthrough
Paper: Acoustofluidic Rotational Tweezing Enables High-Speed Contactless
       Morphological Phenotyping of Zebrafish Larvae (Nat. Commun. 2021)
================================================================================

OVERVIEW
--------
A zebrafish larva is acoustically spun about its long axis in a microfluidic
chamber while a single side-view camera records a video. Each frame is one
silhouette taken from a different rotation angle. The code uses the classic
"shape-from-silhouette" / visual hull technique: it carves a 3D voxel grid by
projecting every voxel into every silhouette and counting how often the voxel
lands inside the foreground. Voxels that are "inside" the silhouette in (almost)
all views are kept; the rest are discarded. A marching-cubes isosurface is then
extracted from this volume to produce a 3D mesh of the larva.

The pipeline has 4 stages, executed by Main.m:
  1. VideoProcess.m       – read AVI, invert frames
  2. SilhouetteCreate.m   – threshold + clean → binary silhouettes
  3. InitializeVoxels.m   – build a 3D grid of candidate points
     Main.m camera block – build one virtual camera per frame on a circle
     CreateVisualHull.m  – project each voxel into each silhouette, vote
     ConvertVoxelList2Voxel3D.m – reshape the vote list into a 3D array
  4. isosurface + patch   – marching cubes → triangle mesh → display

================================================================================
Main.m  (driver)
================================================================================
1-3   close/clear/clc           Clean slate: close figures, clear workspace, clear console.

--- Section 1: load video, build silhouettes ---
5     filename='SampleVideo.avi'  Name of the input video (one rotation of the larva).
6     [images,fn]=VideoProcess(filename)  Decode video → inverted grayscale stack
                                          'images' (HxWxN) and frame count 'fn'.
7     silhouettes=SilhouetteCreate(images,fn)  Turn each frame into a clean binary mask.
8-11  for i=1:fn ... imagesc(silhouettes(:,:,i)); pause(0.01)
                                  Live preview of every silhouette (sanity check).

--- Section 2: build the calibrated virtual cameras ---
14    t=[0; 4.10e-3; 51.40e-3]   Camera translation vector (meters): the camera sits
                                  ~51 mm in front of the rotation axis with a small
                                  vertical offset. Same physical camera for every frame.
15-17 K=[19339.4..; ...]         3x3 intrinsic matrix (focal length in px units, 0
                                  skew, principal point at origin) calibrated with the
                                  MATLAB Camera Calibrator app.
18    theta=linspace(0,2*pi,fn)  Assumed rotation angles: the larva spins through a
                                  full 360° turn evenly across the fn frames. Because
                                  the FISH rotates and the CAMERA is fixed, this is
                                  mathematically equivalent to the camera rotating
                                  around a still fish.
19    R1=zeros(3,3,fn)           Pre-allocate the per-frame rotation matrices.
20    vSet=viewSet               MATLAB Computer Vision Toolbox container that holds
                                  one camera pose per frame (used later for plotting).
21-28 for i=1:fn ... end         For each frame:
22       R1(:,:,i)=[1 0 0; 0 cosθ sinθ; 0 -sinθ cosθ]
                                  Rotation about the X axis by theta(i): models the
                                  larva spinning around its head-to-tail axis.
23       M(:,:,i)=K*[R1 t]       Full 3x4 projection matrix for frame i
                                  (world points → pixel coords). This is the only
                                  thing CreateVisualHull actually needs.
24       pos(:,i)= [R1 t]*[0;0;0;1]
                                  Origin of the world expressed in camera coords;
                                  saved but not used downstream.
25-26    orientation=R1;  location=-R1.'*t
                                  Convert the (R,t) world-to-camera convention to the
                                  (orientation, location) world-coords convention
                                  that viewSet expects.
27       vSet=addView(vSet,i,...)  Register that camera pose.
29    camPoses=poses(vSet)       Table of all camera poses (informational).

--- Section 3: build the voxel grid that will be carved ---
32    voxel_size=[0.5 0.5 0.5]*1e-4   50 µm cubic voxels.
33    xlim=[0 52]*1e-4                ~5.2 mm along the larva (head→tail).
34    ylim=[-15 15]*1e-4              ~3 mm wide.
35    zlim=[-15 15]*1e-4              ~3 mm tall.
36    [voxels, voxel3Dx, voxel3Dy, voxel3Dz, voxels_number]=InitializeVoxels(...)
                                       Returns:
                                         voxels      – Nx4 list, columns 1-3 = (x,y,z),
                                                       column 4 will hold a vote count.
                                         voxel3D[xyz] – 3D meshgrids of coords for
                                                        isosurface().
                                         voxels_number – grid dims (#voxels per axis).

--- Section 4: vote / carve and extract surface ---
39    [voxels_voted]=CreateVisualHull(silhouettes, voxels, M)
                                       For every voxel and every frame, project the
                                       voxel into that frame's silhouette and add 1
                                       to column 4 if it lands on a white pixel.
40    voxels_voted1=reshape(voxels_voted(:,4), size(voxel3Dx))
                                       (Computed but only used for inspection.)
41    maxv=max(voxels_voted(:))        (Overwritten on line 44; effectively dead.)

44    maxv=max(voxels_voted(:,4))      The highest vote count any voxel achieved
                                       (≈ fn if any voxel was inside every silhouette).
45    iso_value=maxv-round(((maxv)/100)*5)-1.5
                                       Threshold for "inside the visual hull": keep
                                       voxels that were inside the silhouette in ≥95%
                                       of frames (with a small -1.5 cushion to be
                                       tolerant to a couple of bad frames).
46    [voxel3D]=ConvertVoxelList2Voxel3D(voxels_number, voxel_size, voxels_voted)
                                       Reshape the Nx4 vote list into a (Y,X,Z) 3D
                                       array of vote counts, ordered to match the
                                       meshgrids from InitializeVoxels.
47    [faces, verts, colors]=isosurface(voxel3Dx, voxel3Dy, voxel3Dz, voxel3D, iso_value, voxel3Dz)
                                       MARCHING CUBES: extract the triangle mesh of
                                       the iso_value level set of the vote volume.
                                       The 6th argument tells isosurface to use the
                                       z coordinate as a per-vertex color value.
48-53 figure(2); patch(...); axis equal/tight/off; view(-28,-36)
                                       Display the reconstructed 3D zebrafish as a
                                       semi-transparent gray mesh.

================================================================================
VideoProcess.m   (frame stack loader)
================================================================================
1   function [images,fn]=VideoProcess(filename)
3   video1=VideoReader(filename)       Open the AVI.
4   numFrames=video1.NumberOfFrames    Count frames.
5-6 FrameReadNum=numFrames; fn=numFrames    Read all of them.
7   for k=1:FrameReadNum
8      frame=255-read(video1,k)        Read frame k and INVERT it. The larva is
                                       dark on a bright background in the raw
                                       video; after inverting, the larva is bright
                                       and easy to threshold.
9      frame=double(frame)             Cast uint8 → double for later math.
10     images(:,:,k)=frame             Stack into a HxWxN volume.

================================================================================
SilhouetteCreate.m   (binary mask creation)
================================================================================
3   T=max(max(max(images)))*0.1        Global threshold = 10% of the brightest pixel
                                       across the whole stack. Robust to lighting
                                       drift because it's normalized to the data.
4-10 for i=1:fn
5      silhouettes(:,:,i) = images(:,:,i)>T
                                       Threshold each frame → preliminary binary mask.
6      bw(:,:,i)=silhouettes(:,:,i)    Copy.
7      bw_open=bwareaopen(bw(:,:,i),30)
                                       Remove connected components <30 pixels (dust,
                                       sensor noise, debris in the chamber).
8      bw_fill=imfill(bw_open,'holes') Fill interior holes (eye, swim bladder,
                                       reflections inside the body) so the silhouette
                                       is the full body outline.
9      contour(:,:,i)=bwperim(bw_fill) Pixel boundary of the cleaned silhouette
                                       (computed but not used downstream; kept for
                                       inspection / paper figures).
10     silhouettes(:,:,i)=bw_fill      Store the clean filled silhouette.

================================================================================
InitializeVoxels.m   (build the candidate voxel grid)
================================================================================
4-6  voxels_number(k) = |lim(2)-lim(1)| / voxel_size(k)
                                       Number of voxel steps along each axis.
7    voxels_number_act = voxels_number + 1     # of grid points = #intervals + 1.
8    total_number = prod(voxels_number_act)    Total voxel count.
10   voxel = ones(round(total_number),4)       Pre-allocate Nx4. Column 4 starts
                                                at 1 and will be overwritten with 0
                                                then incremented in CreateVisualHull.
12-17 sx..ez = the 6 axis limits.
19-35 x_step,y_step,z_step                     Step direction per axis (signed) so
                                                the grid is filled in the right order.
                                                Note line 31 uses sz>ez (rather than
                                                ez>sz); with the values from Main.m
                                                this just sets z_step to a negative
                                                voxel size, which matches the
                                                ez:z_step:sz loop on line 43.
37-39 meshgrid(...)                            Produces the 3D coordinate arrays
                                                voxel3Dx/y/z that isosurface() needs.
                                                Note the z range is given as
                                                ez:z_step:sz, i.e. from +z down to -z;
                                                this is the SAME ordering as the
                                                triple-for-loop below, which is what
                                                makes the later reshape come out
                                                aligned with the meshgrid.
41-50 triple for-loop                          Fill voxel(l,1:3) with the (x,y,z) of
                                                every grid point. Outer loop is z,
                                                middle is x, inner is y – this exact
                                                ordering is reproduced in
                                                ConvertVoxelList2Voxel3D so the
                                                vote list reshapes back correctly.

================================================================================
CreateVisualHull.m   (the visual-hull voting / carving step)
================================================================================
3   object_points3D = [x; y; z; 1] for every voxel.
                                       Homogeneous coordinates of all voxel centers,
                                       arranged as a 4xN matrix for fast projection.
4   voxels(:,4) = 0                    Reset vote counter to zero.

6   for i = 1:size(params,3)           Loop over every camera/frame:
7      M = params(:,:,i)               Pull this frame's 3x4 projection matrix.
9      points2D = M * object_points3D  Project all voxels in one matrix multiply
                                       → homogeneous image coords (3xN).
10     object_points_cam = ceil(points2D ./ [pts3; pts3; pts3])
                                       Perspective divide (divide rows 1,2,3 by row 3)
                                       and round up to integer pixel coords.
11     object_points_cam(object_points_cam<=0) = 1
                                       Clamp negative/zero pixel indices to 1 so
                                       sub2ind doesn't crash. Such voxels lie outside
                                       the camera image and will simply read pixel
                                       (1,1) of the silhouette (which is background
                                       = 0), contributing nothing to the vote.

14     img_size = size(silhouettes)
15-18  ind1=find(...>img_size(1)); object_points_cam(:,ind1)=1
       ind1=find(...>img_size(2)); object_points_cam(:,ind1)=1
                                       Same clamping for the upper image bounds –
                                       any out-of-frame voxel is redirected to
                                       pixel (1,1) and contributes 0.

21     ind = sub2ind(img_size(1:2), row=y, col=x)
                                       Convert (row,col) pixel coords into linear
                                       indices into the silhouette image.
22     cur_silhouette = silhouettes(:,:,i)
23     img_val = cur_silhouette(uint32(ind))
                                       Look up the silhouette value (0 or 1) at the
                                       projected pixel for every voxel.
24     voxels(...,4) = voxels(...,4) + img_val(:)
                                       Increment the vote column by these 0/1 values.
                                       After all frames, voxels(:,4) holds, for each
                                       voxel, the number of silhouettes that consider
                                       it "inside". This is the visual hull, encoded
                                       as a vote field rather than a hard mask.

================================================================================
ConvertVoxelList2Voxel3D.m   (Nx4 list  →  3D vote array)
================================================================================
3-7  sx,ex,sy,ey = symmetric bounds in x,y (line 3-7 ignore Main's xlim and assume
     a centered grid in x,y; for the supplied parameters the grid sizes match).
8-9  sz=0; ez = voxels_number(3)*voxel_size(3)
                                       z runs from 0 up to the configured z extent.
10   voxels_number = voxels_number+1   Convert intervals → grid-point counts.
11   voxel3D = zeros([Ny Nx Nz])       Pre-allocate the 3D vote array. MATLAB array
                                       order is (rows=y, cols=x, slices=z) which is
                                       what isosurface expects.

13-28 triple for-loop                  Mirror image of the loop in InitializeVoxels:
                                       outer z (high→low), middle x, inner y. At each
                                       step l, copy voxel(l,4) (the vote count) into
                                       voxel3D(y1,x1,z1). The matching loop order is
                                       what guarantees the 3D array lines up with the
                                       meshgrids voxel3Dx/y/z used by isosurface().

================================================================================
Putting it all together
================================================================================
• Imaging model: one fixed camera + a fish spinning at constant speed = a virtual
  multi-view camera setup with one camera per frame, all on a common circle.
• Silhouette extraction: invert → global threshold → small-blob removal → fill holes.
• Visual hull: every voxel that projects inside the silhouette in (almost) every
  view is kept. The "almost" is set by iso_value = 0.95 * maxv − 1.5.
• Surface: marching cubes (isosurface) on the resulting vote volume produces the
  triangle mesh shown in figure(2).

That mesh is the 3D morphology of the zebrafish larva used downstream in the
paper for phenotype measurement.
