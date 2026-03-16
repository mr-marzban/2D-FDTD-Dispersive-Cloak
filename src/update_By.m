function By_2 = update_By(By_1, Ez_1, dt, dx, ~, ...
                          lengthMAX, widthMAX, R1, R2, dxx, ...
                          i0, i1, j0, j1, iw, jw, kinc, Einc, phii)
%UPDATE_BY  Advance the By field by one time step.
%
%   Applies the curl of E to update By, including TF/SF corrections
%   on the left and right vertical boundaries of the TF/SF region.

By_2 = By_1;

for row = 1 : lengthMAX
    for col = 1 : widthMAX + 1

        r2 = (row - lengthMAX/2)^2 + (col - widthMAX/2)^2;

        if r2 <= (R2/dxx)^2 && r2 > (R1/dxx)^2
            C1 = 1;
            C2 = dt;
        else
            C1 = 1;
            C2 = dt;
        end

        % Curl of E
        if col == 1
            dEz = Ez_1(row, col);
        elseif col == widthMAX + 1
            dEz = -Ez_1(row, col-1);
        else
            dEz = Ez_1(row, col) - Ez_1(row, col-1);
        end

        % TF/SF corrections (left and right boundaries)
        cc1 = 0;  cc2 = 0;
        if col == i0 + 0.5 && row >= lengthMAX-j1+0.5 && row <= lengthMAX-j0+0.5
            ip = i0;  jp = lengthMAX - row + 0.5;
            D  = kinc' * [ip - iw; jp - jw];
            m0 = 3 + floor(D);  m1 = m0 + 1;
            Ep = (Einc(m0) - Einc(m1))*(D - floor(D)) + Einc(m0);
            cc1 = -(C2/dx)*Ep;
        elseif col == i1 + 1.5 && row >= lengthMAX-j1+1.5 && row <= lengthMAX-j0+0.5
            ip = i1;  jp = lengthMAX - row + 0.5;
            D  = kinc' * [ip - iw; jp - jw];
            m0 = 3 + floor(D);  m1 = m0 + 1;
            Ep = (Einc(m0) - Einc(m1))*(D - floor(D)) + Einc(m0);
            cc2 = (C2/dx)*Ep;
        end

        By_2(row, col) = C1*By_1(row,col) + (C2/dx)*dEz + cc1 + cc2;
    end
end
end
