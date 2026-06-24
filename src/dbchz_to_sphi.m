function sphi = dbchz_to_sphi(L_dBc_per_Hz)
%DBCHZ_TO_SPHI Convert single-sideband phase noise to phase PSD.
%   Sphi is returned in rad^2/Hz.
sphi = 2 .* 10.^(L_dBc_per_Hz ./ 10);
end
