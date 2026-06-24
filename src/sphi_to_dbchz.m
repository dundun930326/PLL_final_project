function L_dBc_per_Hz = sphi_to_dbchz(sphi)
%SPHI_TO_DBCHZ Convert phase PSD in rad^2/Hz to dBc/Hz.
validateattributes(sphi, {'numeric'}, {'real', 'nonnegative'});
L_dBc_per_Hz = 10 .* log10(sphi ./ 2);
end
