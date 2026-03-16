function [A_1, A_2, A_3, B_1, B_2, B_3, F_1, F_2, F_3, ...
          a_1_Hx, a_2_Hx, a_3_Hx, b_1_Hx, b_2_Hx, b_3_Hx, d_1_Hx, d_2_Hx, ...
          e_1_Hy, e_2_Hy, e_3_Hy, f_1_Hy, f_2_Hy, f_3_Hy, g_1_Hy, g_2_Hy, ...
          wpm_2, PhiMat, epsiloneZ, mur_R, mur_Phi] = ...
    compute_cloak_coefficients(lengthMAX, widthMAX, R1, R2, dx, ...
                               plasmonicFrequency, sigma0, dt, mu_o)
%COMPUTE_CLOAK_COEFFICIENTS  Pre-compute dispersive cloak FDTD update coefficients.
%
%   Implements the radially-dependent Drude dispersive FDTD coefficients
%   for a cylindrical electromagnetic cloak as described in:
%     Argyropoulos, Zhao & Hao, IEEE TAP 57(5), 2009  [Ref 13 in paper]
%     Yang et al., Appl. Math. Lett. 88 (2019) 171-178  [Eq. 2.3]
%
%   The cloak occupies the annular region R1 < r < R2.
%   Material parameters follow the ideal (perfect) cloak model (Eq. 2.4):
%     mu_r   = (r - R1) / r
%     mu_phi = r / (r - R1)
%     eps_z  = (R2/(R2-R1))^2 * (r-R1)/r
%
%   Inputs:
%     lengthMAX        - Total grid rows
%     widthMAX         - Total grid columns
%     R1               - Inner cloak radius [m]
%     R2               - Outer cloak radius [m]
%     dx               - Spatial step size [m]
%     plasmonicFrequency - Drude plasma frequency [rad/s]
%     sigma0           - Base conductivity for graded PML / loss
%     dt               - Time step [s]
%     mu_o             - Permeability of free space [H/m]
%
%   Outputs:
%     A_1..A_3, B_1..B_3, F_1..F_3  - Intermediate dispersion matrices
%     a_*_Hx, b_*_Hx, d_*_Hx        - Hx update coefficients
%     e_*_Hy, f_*_Hy, g_*_Hy        - Hy update coefficients
%     wpm_2     - Square of position-dependent plasma frequency
%     PhiMat    - Local azimuthal angle at each cell [rad]
%     epsiloneZ - Relative permittivity z-component
%     mur_R     - Relative permeability radial component
%     mur_Phi   - Relative permeability azimuthal component

% Initialise all output matrices to free-space values
A_1 = ones(lengthMAX, widthMAX);  A_2 = ones(lengthMAX, widthMAX);  A_3 = ones(lengthMAX, widthMAX);
B_1 = ones(lengthMAX, widthMAX);  B_2 = ones(lengthMAX, widthMAX);  B_3 = ones(lengthMAX, widthMAX);
F_1 = ones(lengthMAX, widthMAX);  F_2 = ones(lengthMAX, widthMAX);  F_3 = ones(lengthMAX, widthMAX);

a_1_Hx = zeros(lengthMAX, widthMAX);  a_2_Hx = zeros(lengthMAX, widthMAX);  a_3_Hx = zeros(lengthMAX, widthMAX);
b_1_Hx = zeros(lengthMAX, widthMAX);  b_2_Hx = zeros(lengthMAX, widthMAX);  b_3_Hx = zeros(lengthMAX, widthMAX);
d_1_Hx = zeros(lengthMAX, widthMAX);  d_2_Hx = zeros(lengthMAX, widthMAX);

e_1_Hy = zeros(lengthMAX, widthMAX);  e_2_Hy = zeros(lengthMAX, widthMAX);  e_3_Hy = zeros(lengthMAX, widthMAX);
f_1_Hy = zeros(lengthMAX, widthMAX);  f_2_Hy = zeros(lengthMAX, widthMAX);  f_3_Hy = zeros(lengthMAX, widthMAX);
g_1_Hy = zeros(lengthMAX, widthMAX);  g_2_Hy = zeros(lengthMAX, widthMAX);

wpm_2    = zeros(lengthMAX, widthMAX);
PhiMat   = zeros(lengthMAX, widthMAX);
epsiloneZ = ones(lengthMAX, widthMAX);
mur_R    = ones(lengthMAX, widthMAX);
mur_Phi  = ones(lengthMAX, widthMAX);

C_1 = 1 / (mu_o * dt^2);
C_2 = 2 / (mu_o * dt^2);
C_3 = 1 / (mu_o * dt^2);

for row = 1 : lengthMAX
    for col = 1 : widthMAX

        r2 = (row - lengthMAX/2)^2 + (col - widthMAX/2)^2;

        if r2 <= (R2/dx)^2 && r2 > (R1/dx)^2
            % --- Inside cloak annulus ------------------------------------
            PhiMat(row,col) = -acot((col - widthMAX/2) / (row - widthMAX/2));
            phi = PhiMat(row,col);

            r = sqrt(r2);   % normalised radius in grid cells

            mur_R(row,col)   = (r - R1/dx) / r;
            mur_Phi(row,col) = 1 / mur_R(row,col);
            epsiloneZ(row,col) = ((R2/dx) / ((R2/dx) - (R1/dx)))^2 * ...
                                  (r - R1/dx) / r;

            wpm_2(row,col) = (1 - mur_R(row,col)) * plasmonicFrequency^2;

            wp2 = wpm_2(row,col);
            mu  = mur_Phi(row,col);

            % Dispersion matrices (Eq. 2.3 & surrounding definitions)
            F_3(row,col) = (sin(phi)^2 + mu*cos(phi)^2)/dt^2 + wp2*sin(phi)^2/4;
            F_2(row,col) = (2*sin(phi)^2 + 2*mu*cos(phi)^2)/dt^2 - wp2*sin(phi)^2/2;
            F_1(row,col) = (sin(phi)^2 + mu*cos(phi)^2)/dt^2 + wp2*sin(phi)^2/4;

            B_3(row,col) = sin(phi)*cos(phi)*((1 - mu)/dt^2 + wp2/4);
            B_2(row,col) = sin(phi)*cos(phi)*((2 - 2*mu)/dt^2 - wp2/2);
            B_1(row,col) = sin(phi)*cos(phi)*((1 - mu)/dt^2 + wp2/4);

            A_3(row,col) = (mu*sin(phi)^2 + cos(phi)^2)/dt^2 + wp2*cos(phi)^2/4;
            A_2(row,col) = (2*mu*sin(phi)^2 + 2*cos(phi)^2)/dt^2 - wp2*cos(phi)^2/2;
            A_1(row,col) = (mu*sin(phi)^2 + cos(phi)^2)/dt^2 + wp2*cos(phi)^2/4;

            % Hx update coefficients
            g_2_Hy(row,col) = B_3(row,col) - A_3(row,col)*B_1(row,col)/A_1(row,col);
            g_1_Hy(row,col) = B_2(row,col) - A_2(row,col)*B_1(row,col)/A_1(row,col);

            f_3_Hy(row,col) = F_3(row,col) - B_3(row,col)*B_1(row,col)/A_1(row,col);
            f_2_Hy(row,col) = F_2(row,col) - B_1(row,col)*B_2(row,col)/A_1(row,col);
            f_1_Hy(row,col) = F_1(row,col) - B_1(row,col)^2/A_1(row,col);

            e_3_Hy(row,col) = B_1(row,col)*C_3 / A_1(row,col);
            e_2_Hy(row,col) = B_1(row,col)*C_2 / A_1(row,col);
            e_1_Hy(row,col) = B_1(row,col)*C_1 / A_1(row,col);

            d_2_Hx(row,col) = B_3(row,col) - B_1(row,col)*F_3(row,col)/F_1(row,col);
            d_1_Hx(row,col) = B_2(row,col) - B_1(row,col)*F_2(row,col)/F_1(row,col);

            b_3_Hx(row,col) = A_3(row,col) - B_1(row,col)*B_3(row,col)/F_1(row,col);
            b_2_Hx(row,col) = A_2(row,col) - B_1(row,col)*B_2(row,col)/F_1(row,col);
            b_1_Hx(row,col) = A_1(row,col) - B_1(row,col)^2/F_1(row,col);

            a_3_Hx(row,col) = B_1(row,col)*C_3 / F_1(row,col);
            a_2_Hx(row,col) = B_1(row,col)*C_2 / F_1(row,col);
            a_1_Hx(row,col) = B_1(row,col)*C_1 / F_1(row,col);

        else
            % --- Outside cloak (free space) ------------------------------
            PhiMat(row,col) = atan((col - widthMAX/2) / (row - widthMAX/2));
        end
    end
end
end
