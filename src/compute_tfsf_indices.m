function [i0, i1, j0, j1] = compute_tfsf_indices(lengthMAX, widthMAX, ...
                                PML_layers, length_AIR, TFSFBndryOffset)
%COMPUTE_TFSF_INDICES  Compute TF/SF boundary grid indices.
%
%   [i0, i1, j0, j1] = compute_tfsf_indices(lengthMAX, widthMAX, ...
%                           PML_layers, length_AIR, TFSFBndryOffset)
%
%   Inputs:
%     lengthMAX        - Total grid rows (including PML)
%     widthMAX         - Total grid cols (including PML)
%     PML_layers       - Number of PML layers on each side
%     length_AIR       - Number of rows in the air (problem) region
%     TFSFBndryOffset  - Fractional offset from UPML boundary (e.g. 0.08)
%
%   Outputs:
%     i0, i1  - Left / right column boundaries of TF/SF box
%     j0, j1  - Bottom / top row boundaries of TF/SF box

offset = lengthMAX * TFSFBndryOffset;
if offset - round(offset) > 0
    i0 = round(offset) + 0.5;
else
    i0 = round(offset) - 0.5;
end

i1 = PML_layers + i0 + (length_AIR - 2*i0);
i0 = PML_layers + i0;
j0 = i0;
j1 = i1;
end
