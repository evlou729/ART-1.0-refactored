% Headless wrapper for Main.m: runs the full pipeline and writes figure(2)
% to a PNG so the MATLAB reconstruction can be compared to the Python port.
% Output paths resolve relative to this script's location -> examples/matlab/
% in the repo root.
script_dir = fileparts(mfilename('fullpath'));
out_dir = fullfile(script_dir, '..', '..', '..', 'examples', 'matlab');

Main_R2025b;
drawnow;
exportgraphics(figure(2), fullfile(out_dir, 'reconstruction.png'), 'Resolution', 150);
fprintf('saved reconstruction.png\n');

% Export the mesh as a binary STL. isosurface returns faces as 1-based
% indices into verts, which is exactly what triangulation()/stlwrite() expect.
TR = triangulation(faces, verts);
stlwrite(TR, fullfile(out_dir, 'reconstruction.stl'));
fprintf('saved reconstruction.stl (%d triangles)\n', size(faces,1));
