function Ez_2 = update_Ez(Ez_1, Ez_3, Dz_2, Dz_1, Dz_3, ky_Ez, eps_o, dt, ...
                           lengthMAX, widthMAX, R1, R2, dx, wpm_2)
%UPDATE_EZ  Advance the Ez field by one time step.
%
%   Uses the dispersive Drude update inside the cloak annulus (relating
%   Dz to Ez via the plasma frequency wpm_2) and the standard UPML
%   constitutive relation outside.

Ez_2 = Ez_1;

for row = 1 : lengthMAX
    for col = 1 : widthMAX

        r2 = (row - lengthMAX/2)^2 + (col - widthMAX/2)^2;

        if r2 < (R2/dx)^2 && r2 > (R1/dx)^2
            % --- Dispersive Drude update inside cloak --------------------
            wp2 = wpm_2(row, col);
            C1_EZ = 1/(dt^2 * eps_o);
            C2_EZ = 2/(dt^2 * eps_o);
            C3_EZ = 1/(dt^2 * eps_o);
            C4_EZ = 2/dt^2 - wp2/2;
            C5_EZ = 1/dt^2 + wp2/4;
            C6_EZ = 1/dt^2 + wp2/4;

            Ez_2(row,col) = (C1_EZ/C6_EZ)*Dz_2(row,col) ...
                          - (C2_EZ/C6_EZ)*Dz_1(row,col) ...
                          + (C3_EZ/C6_EZ)*Dz_3(row,col) ...
                          + (C4_EZ/C6_EZ)*Ez_1(row,col) ...
                          - (C5_EZ/C6_EZ)*Ez_3(row,col);

        elseif r2 <= (R1/dx)^2
            % --- Perfect conductor interior of cloak ----------------------
            Ez_2(row,col) = 0;

        else
            % --- Free-space / UPML update ---------------------------------
            ky = ky_Ez(row,col);
            Ez_2(row,col) = Ez_1(row,col) ...
                          + (1/(ky*eps_o))*Dz_2(row,col) ...
                          + (-1/(ky*eps_o))*Dz_1(row,col);
        end
    end
end
end
