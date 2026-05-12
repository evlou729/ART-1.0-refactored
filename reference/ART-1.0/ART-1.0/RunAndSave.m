% Headless wrapper for Main.m: runs the full pipeline and writes figure(2)
% to a PNG so the MATLAB reconstruction can be compared to the Python port.
Main_R2025b;
drawnow;
exportgraphics(figure(2), ...
    'C:\Users\evely\Downloads\IVSonance\matlab_reconstruction.png', ...
    'Resolution', 150);
fprintf('saved matlab_reconstruction.png\n');

% Export the mesh as a binary STL. isosurface returns faces as 1-based
% indices into verts, which is exactly what triangulation()/stlwrite() expect.
TR = triangulation(faces, verts);
stlwrite(TR, 'C:\Users\evely\Downloads\IVSonance\matlab_reconstruction.stl');
fprintf('saved matlab_reconstruction.stl (%d triangles)\n', size(faces,1));
