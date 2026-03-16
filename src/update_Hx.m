function Hx_2 = update_Hx(Hx_1, Hx_3, Hy_1, Hy_3, Bx_2, Bx_1, Bx_3, By_2, By_1, By_3, ...
                           b_1_Hx, b_2_Hx, b_3_Hx, d_1_Hx, d_2_Hx, ...
                           a_1_Hx, a_2_Hx, a_3_Hx, C_1, C_2, C_3, ...
                           kx_Hx, mu_o, lengthMAX, widthMAX, R1, R2, dx)
%UPDATE_HX  Advance the Hx field by one time step.
%
%   Uses the dispersive FDTD update (Eq. 2.3) inside the cloak annulus
%   and a standard UPML update outside.

Hx_2 = Hx_1;

for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX

        r2 = (row - lengthMAX/2)^2 + (col - widthMAX/2)^2;

        if r2 <= (R2/dx)^2 && r2 > (R1/dx)^2
            % --- Dispersive cloak update (Eq. 2.3, first equation) -------
            Hx_2(row,col) = (b_2_Hx(row,col)/b_1_Hx(row,col)) * Hx_1(row,col) ...
                          - (b_3_Hx(row,col)/b_1_Hx(row,col)) * Hx_3(row,col) ...
                          + (d_1_Hx(row,col)/b_1_Hx(row,col)) * Hy_1(row,col) ...
                          - (d_2_Hx(row,col)/b_1_Hx(row,col)) * Hy_3(row,col) ...
                          + (C_1/b_1_Hx(row,col)) * Bx_2(row,col) ...
                          - (C_2/b_1_Hx(row,col)) * Bx_1(row,col) ...
                          + (C_3/b_1_Hx(row,col)) * Bx_3(row,col) ...
                          - (a_1_Hx(row,col)/b_1_Hx(row,col)) * By_2(row,col) ...
                          + (a_2_Hx(row,col)/b_1_Hx(row,col)) * By_1(row,col) ...
                          - (a_3_Hx(row,col)/b_1_Hx(row,col)) * By_3(row,col);

        elseif r2 <= (R1/dx)^2
            Hx_2(row,col) = 0;

        else
            % --- Free-space / UPML update ---------------------------------
            k = kx_Hx(row,col);
            Hx_2(row,col) = (k/mu_o)*Bx_2(row,col) + (-k/mu_o)*Bx_1(row,col) + Hx_1(row,col);
        end
    end
end
end
