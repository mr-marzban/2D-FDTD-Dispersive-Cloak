function [kx_Hx, sigmax_Hx, ky_Bx, sigmay_Bx, ...
          ky_Hy, sigmay_Hy, kx_Hy, sigmax_Hy, ...
          kx_Dz, sigmax_Dz, ky_Ez, sigmay_Ez] = ...
    compute_upml_params(lengthMAX, widthMAX, PML_layers, ...
                        length_AIR, width_AIR, dx, dy, g, sigma0, sigma)
%COMPUTE_UPML_PARAMS  Compute UPML (Uniaxial PML) stretching parameters.
%
%   Generates the position-dependent conductivity and stretching-factor
%   matrices for the Anisotropic PML (UPML) proposed by Gedney (1996)
%   [Ref 11 in paper].  Graded with a geometric profile (factor g).
%
%   Inputs:
%     lengthMAX, widthMAX - Full grid dimensions (air + 2*PML)
%     PML_layers          - Number of PML cells on each face
%     length_AIR, width_AIR - Air-region dimensions
%     dx, dy              - Spatial step sizes [m]
%     g                   - Geometric grading base (e.g. 1.3)
%     sigma0              - Base conductivity
%     sigma               - Interior conductivity map (lengthMAX x widthMAX)
%
%   Outputs:
%     kx_Hx, sigmax_Hx    - x-stretching for Hx / Bx
%     ky_Bx, sigmay_Bx    - y-stretching for Bx
%     ky_Hy, sigmay_Hy    - y-stretching for Hy / By
%     kx_Hy, sigmax_Hy    - x-stretching for Hy
%     kx_Dz, sigmax_Dz    - x-stretching for Dz
%     ky_Ez, sigmay_Ez    - y-stretching for Ez

const = g ^ (1/dx);

% --- Allocate ----------------------------------------------------------
kx_Hx    = ones(lengthMAX+1, widthMAX);   sigmax_Hx = zeros(lengthMAX+1, widthMAX);
ky_Bx    = ones(lengthMAX+1, widthMAX);   sigmay_Bx = zeros(lengthMAX+1, widthMAX);
ky_Hy    = ones(lengthMAX,   widthMAX+1); sigmay_Hy = zeros(lengthMAX,   widthMAX+1);
kx_Hy    = ones(lengthMAX,   widthMAX+1); sigmax_Hy = zeros(lengthMAX,   widthMAX+1);
kx_Dz    = ones(lengthMAX,   widthMAX);   sigmax_Dz = zeros(lengthMAX,   widthMAX);
ky_Ez    = ones(lengthMAX,   widthMAX);   sigmay_Ez = ones(lengthMAX,    widthMAX);

% --- kx_Hx, sigmax_Hx -------------------------------------------------
for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX
        if col > PML_layers && col <= widthMAX - PML_layers
            sigmax_Hx(row,col) = 0;  kx_Hx(row,col) = 1;
            if row >= PML_layers+1 && row <= PML_layers+length_AIR+1
                sigmax_Hx(row,col) = (sigma(min(row,lengthMAX),col) + ...
                                      sigma(max(row-1,1),col)) / 2;
            end
        elseif col <= PML_layers
            x = (PML_layers - col)*dx + dx/2;
            sigmax_Hx(row,col) = const^x * sigma0;
            kx_Hx(row,col)     = const^x;
        else
            x = (col - PML_layers - width_AIR - 1)*dx + dx/2;
            sigmax_Hx(row,col) = const^x * sigma0;
            kx_Hx(row,col)     = const^x;
        end
    end
end

% --- ky_Bx, sigmay_Bx -------------------------------------------------
for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX
        if row <= PML_layers + 1
            y = (PML_layers + 1 - row)*dy;
            sigmay_Bx(row,col) = const^y * sigma0;
            ky_Bx(row,col)     = const^y;
        elseif row >= PML_layers + length_AIR + 1
            y = (row - PML_layers - length_AIR - 1)*dy;
            sigmay_Bx(row,col) = const^y * sigma0;
            ky_Bx(row,col)     = const^y;
        else
            sigmay_Bx(row,col) = 0;  ky_Bx(row,col) = 1;
            if col >= PML_layers+1 && col <= PML_layers+width_AIR
                sigmay_Bx(row,col) = (sigma(min(row,lengthMAX),col) + ...
                                      sigma(max(row-1,1),col)) / 2;
            end
        end
    end
end

% --- ky_Hy, sigmay_Hy -------------------------------------------------
for row = 1 : lengthMAX
    for col = 1 : widthMAX + 1
        if row <= PML_layers
            y = (PML_layers - row)*dy + dy/2;
            sigmay_Hy(row,col) = const^y * sigma0;
            ky_Hy(row,col)     = const^y;
        elseif row >= PML_layers + length_AIR + 1
            y = (row - PML_layers - length_AIR - 1)*dy + dy/2;
            sigmay_Hy(row,col) = const^y * sigma0;
            ky_Hy(row,col)     = const^y;
        else
            sigmay_Hy(row,col) = 0;  ky_Hy(row,col) = 1;
            if col >= PML_layers+1 && col <= PML_layers+width_AIR+1
                sigmay_Hy(row,col) = (sigma(row, min(col,widthMAX)) + ...
                                      sigma(row, max(col-1,1))) / 2;
            end
        end
    end
end

% --- kx_Hy, sigmax_Hy -------------------------------------------------
for row = 1 : lengthMAX
    for col = 1 : widthMAX + 1
        if col <= PML_layers + 1
            x = (PML_layers + 1 - col)*dx;
            sigmax_Hy(row,col) = const^x * sigma0;
            kx_Hy(row,col)     = const^x;
        elseif col >= PML_layers + width_AIR + 1
            x = (col - PML_layers - width_AIR - 1)*dx;
            sigmax_Hy(row,col) = const^x * sigma0;
            kx_Hy(row,col)     = const^x;
        else
            sigmax_Hy(row,col) = 0;  kx_Hy(row,col) = 1;
            if row >= PML_layers+1 && row <= PML_layers+length_AIR
                sigmax_Hy(row,col) = (sigma(row, min(col,widthMAX)) + ...
                                      sigma(row, max(col-1,1))) / 2;
            end
        end
    end
end

% --- kx_Dz, sigmax_Dz -------------------------------------------------
for row = 1 : lengthMAX
    for col = 1 : widthMAX
        if col > PML_layers && col <= widthMAX - PML_layers
            sigmax_Dz(row,col) = 0;  kx_Dz(row,col) = 1;
            if row >= PML_layers+1 && row <= PML_layers+length_AIR
                sigmax_Dz(row,col) = sigma(row,col);
            end
        elseif col <= PML_layers
            x = (PML_layers - col)*dx + dx/2;
            sigmax_Dz(row,col) = const^x * sigma0;
            kx_Dz(row,col)     = const^x;
        else
            x = (col - PML_layers - width_AIR - 1)*dx + dx/2;
            sigmax_Dz(row,col) = const^x * sigma0;
            kx_Dz(row,col)     = const^x;
        end
    end
end

% --- ky_Ez, sigmay_Ez -------------------------------------------------
for row = 1 : lengthMAX
    for col = 1 : widthMAX
        if row <= PML_layers
            y = (PML_layers - row)*dy + dy/2;
            sigmay_Ez(row,col) = const^y * sigma0;
            ky_Ez(row,col)     = const^y;
        elseif row >= PML_layers + length_AIR + 1
            y = (row - PML_layers - length_AIR - 1)*dy + dy/2;
            sigmay_Ez(row,col) = const^y * sigma0;
            ky_Ez(row,col)     = const^y;
        else
            sigmay_Ez(row,col) = 0;  ky_Ez(row,col) = 1;
            if col >= PML_layers+1 && col <= PML_layers+width_AIR
                sigmay_Ez(row,col) = sigma(row,col);
            end
        end
    end
end
end
