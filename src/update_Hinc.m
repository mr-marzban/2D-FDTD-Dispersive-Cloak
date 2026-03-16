function [Hinc, Hincbc1, Hincbc2] = update_Hinc(Hinc, Einc, Hincbc1, Hincbc2, ...
                                                 tH, AuxFDTDSize, dt, vp_rat, mu_o, d)
%UPDATE_HINC  Update the auxiliary 1-D incident H field and apply ABC.
%
%   Advances the 1-D auxiliary FDTD used for TF/SF plane-wave injection.
%   An analytical absorbing boundary condition is applied at the far end.
%
%   Inputs / Outputs: Hinc, Hincbc1, Hincbc2 are updated in place.

for i = 1 : AuxFDTDSize - 1
    Hinc(i) = Hinc(i) + ((dt/vp_rat) / (mu_o*d)) * (Einc(i) - Einc(i+1));
end

% Analytical absorbing boundary condition
if tH <= 2
    Hinc(AuxFDTDSize) = 0;
    if tH == 1
        Hincbc1 = Hinc(AuxFDTDSize - 1);
    else
        Hincbc2 = Hinc(AuxFDTDSize - 1);
    end
else
    if mod(tH, 2)
        Hinc(AuxFDTDSize) = Hincbc1;
        Hincbc1 = Hinc(AuxFDTDSize - 1);
    else
        Hinc(AuxFDTDSize) = Hincbc2;
        Hincbc2 = Hinc(AuxFDTDSize - 1);
    end
end
end
