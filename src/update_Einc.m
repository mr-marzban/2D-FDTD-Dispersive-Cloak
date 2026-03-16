function Einc = update_Einc(Einc, Hinc, AuxFDTDSize, dt, vp_rat, eps_o, d, ...
                             frequency, time, t0, thow)
%UPDATE_EINC  Advance the auxiliary 1-D incident E field and inject source.
%
%   Propagates the 1-D auxiliary FDTD E field and injects a Gaussian
%   modulated cosine at the first node (hard source, Eq. 2.6).

for i = 2 : AuxFDTDSize
    Einc(i) = Einc(i) + ((dt/vp_rat) / (eps_o*d)) * (Hinc(i-1) - Hinc(i));
end

% Hard Gaussian source (Eq. 2.6)
Einc(1) = cos(2*pi*frequency*(time - t0)*dt) * ...
          exp(-0.5 * (((time - t0)*dt) / (thow*dt))^2);
end
