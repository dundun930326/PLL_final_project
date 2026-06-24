function Gm_required = gm_for_target_ugbw(f_target, H_PD_double, Z_LF, Kvco_rad_per_s_per_V, N)
%GM_FOR_TARGET_UGBW Calculate Gm needed for a target open-loop UGBW.
arguments
    f_target (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    H_PD_double (1,:) double {mustBeFinite}
    Z_LF (1,:) double {mustBeFinite}
    Kvco_rad_per_s_per_V (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
    N (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
end

if numel(H_PD_double) ~= numel(f_target) || numel(Z_LF) ~= numel(f_target)
    error('gm_for_target_ugbw:SizeMismatch', ...
        'f_target, H_PD_double, and Z_LF must have the same number of elements.');
end

s_target = 1j .* 2*pi .* f_target;
loopWithoutGm = H_PD_double .* Z_LF .* Kvco_rad_per_s_per_V ./ (s_target .* N);
Gm_required = 1 ./ abs(loopWithoutGm);
end
