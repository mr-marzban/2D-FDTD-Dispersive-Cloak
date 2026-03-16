function Bx_2 = update_Bx(Bx_1, Ez_1, ky_Bx, dt, dy, ...
                           lengthMAX, widthMAX, R1, R2, dx, sigma, ...
                           i0, i1, j0, j1, iw, jw, kinc, Einc)
%UPDATE_BX  Advance the Bx field by one time step.
%
%   Applies the UPML-modified curl of E to update Bx, including the
%   TF/SF consistency corrections on the horizontal TF/SF boundaries.

Bx_2 = Bx_1;

for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX

        r2 = (row - lengthMAX/2)^2 + (col - widthMAX/2)^2;

        if r2 <= (R2/dx)^2 && r2 > (R1/dx)^2
            C1 = 1;
            C2 = dt;
        else
            C1 = 1;
            C2 = dt / ky_Bx(row, col);
        end

        % Curl of E
        if row == 1
            dEz = -Ez_1(row, col);
        elseif row == lengthMAX + 1
            dEz = Ez_1(row-1, col);
        else
            dEz = Ez_1(row-1, col) - Ez_1(row, col);
        end

        % TF/SF consistency corrections (top and bottom boundaries)
        cc1 = 0;  cc2 = 0;
        if row == lengthMAX - j1 + 0.5 && col >= i0 + 0.5 && col <= i1 + 0.5
            ip = col - 0.5;  jp = j1;
            D  = kinc' * [ip - iw; jp - jw];
            m0 = 3 + floor(D);  m1 = m0 + 1;
            Ep = (Einc(m0) - Einc(m1))*(D - floor(D)) + Einc(m0);
            cc1 = -(C2/dy) * Ep;
        elseif row == lengthMAX - j0 + 1.5 && col >= i0 + 0.5 && col <= i1 + 0.5
            ip = col - 0.5;  jp = j0;
            D  = kinc' * [ip - iw; jp - jw];
            m0 = 3 + floor(D);  m1 = m0 + 1;
            Ep = (Einc(m0) - Einc(m1))*(D - floor(D)) + Einc(m0);
            cc2 = (C2/dy) * Ep;
        end

        if r2 <= (R1/dx)^2
            Bx_2(row, col) = 0;
        else
            Bx_2(row, col) = C1*Bx_1(row,col) - (C2/dy)*dEz + cc1 + cc2;
        end
    end
end
end
