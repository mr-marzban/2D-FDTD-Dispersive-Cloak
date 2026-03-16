function [iw, jw] = select_tfsf_corner(phii, i0, i1, j0, j1)
%SELECT_TFSF_CORNER  Choose the TF/SF corner first struck by the wave.
%
%   [iw, jw] = select_tfsf_corner(phii, i0, i1, j0, j1)
%
%   Inputs:
%     phii        - Incident angle in radians (adjusted: -90+phiAngle)
%     i0, i1      - Left / right column limits of TF/SF region
%     j0, j1      - Bottom / top row limits of TF/SF region
%
%   Outputs:
%     iw, jw      - Grid indices of the first-struck TF/SF corner

phideg = phii * 180 / pi;

if phideg > 0 && phideg <= 90
    iw = i0;  jw = j0;
elseif phideg >= 90 && phideg < 180
    iw = i1;  jw = j0;
elseif phideg >= 180 && phideg < 270
    iw = i1;  jw = j1;
else
    iw = i0;  jw = j1;
end
end
