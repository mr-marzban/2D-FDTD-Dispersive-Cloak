function Dz_2 = update_Dz(Dz_1, Hy_2, Hx_2, kx_Dz, dt, dx, dy, ...
                           lengthMAX, widthMAX, R1, R2, ~, ...
                           i0, i1, j0, j1, iw, jw, kinc, Hinc, phii)
%UPDATE_DZ  Advance the Dz field by one time step.
%
%   Applies the UPML-modified curl of H to update Dz, plus TF/SF
%   consistency corrections on all four sides of the TF/SF boundary.

Dz_2 = Dz_1;

for row = 1 : lengthMAX
    for col = 1 : widthMAX

        C1 = dt / kx_Dz(row,col);

        dHy = Hy_2(row, col+1) - Hy_2(row, col);
        dHx = Hx_2(row, col)   - Hx_2(row+1, col);

        Dz_2(row,col) = (C1/dy)*dHy - (C1/dx)*dHx + Dz_1(row,col);

        cc1 = 0; cc2 = 0; cc3 = 0; cc4 = 0;

        if col == i0+0.5 && row >= lengthMAX-j1+0.5 && row <= lengthMAX-j0+0.5
            ip = i0 - 0.5;  jp = lengthMAX - row + 0.5;
            D  = kinc' * [ip-iw; jp-jw];
            m0 = 1 + floor(D+1.5);  m1 = m0+1;
            Hp = (Hinc(m0)-Hinc(m1))*(D+1.5-floor(D+1.5)) + Hinc(m0);
            cc1 = -(C1/dx)*Hp*(-cos(phii));

        elseif col == i1+0.5 && row >= lengthMAX-j1+0.5 && row <= lengthMAX-j0+0.5
            ip = i1 + 1.5;  jp = lengthMAX - row + 0.5;
            D  = kinc' * [ip-iw; jp-jw];
            m0 = 1 + floor(D+1.5);  m1 = m0+1;
            Hp = (Hinc(m0)-Hinc(m1))*(D+1.5-floor(D+1.5)) + Hinc(m0);
            cc2 = (C1/dx)*Hp*(-cos(phii));

        elseif row == lengthMAX-j1+0.5 && col >= i0+0.5 && col <= i1+0.5
            ip = col - 0.5;  jp = j1 + 0.5;
            D  = kinc' * [ip-iw; jp-jw];
            m0 = 1 + floor(D+1.5);  m1 = m0+1;
            Hp = (Hinc(m0)-Hinc(m1))*(D+1.5-floor(D+1.5)) + Hinc(m0);
            cc3 = -(C1/dy)*Hp*sin(phii);

        elseif row == lengthMAX-j0+0.5 && col >= i0+0.5 && col <= i1+0.5
            ip = col - 0.5;  jp = j0 - 0.5;
            D  = kinc' * [ip-iw; jp-jw];
            m0 = 1 + floor(D+1.5);  m1 = m0+1;
            Hp = (Hinc(m0)-Hinc(m1))*(D+1.5-floor(D+1.5)) + Hinc(m0);
            cc3 = (C1/dy)*Hp*sin(phii);
        end

        r2 = (row - lengthMAX/2)^2 + (col - widthMAX/2)^2;
        if r2 <= (R1/dx)^2       % dx passed as 4th positional (unused ~)
            Dz_2(row,col) = 0;
        else
            Dz_2(row,col) = Dz_2(row,col) + cc1 + cc2 + cc3 + cc4;
        end
    end
end
end
