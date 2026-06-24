function interpolatedNoiseDbcPerHz = interpolate_phase_noise_logfreq(sourceFreqHz, ...
    sourceNoiseDbcPerHz, targetFreqHz)
%INTERPOLATE_PHASE_NOISE_LOGFREQ Interpolate phase noise linearly versus log10(offset frequency).
arguments
    sourceFreqHz (:,1) double {mustBeReal, mustBeFinite, mustBePositive}
    sourceNoiseDbcPerHz (:,1) double {mustBeReal, mustBeFinite}
    targetFreqHz (:,1) double {mustBeReal, mustBeFinite, mustBePositive}
end

if numel(sourceFreqHz) ~= numel(sourceNoiseDbcPerHz)
    error('interpolate_phase_noise_logfreq:SizeMismatch', ...
        'sourceFreqHz and sourceNoiseDbcPerHz must have the same length.');
end

[sourceFreqHz, sortIdx] = sort(sourceFreqHz(:));
sourceNoiseDbcPerHz = sourceNoiseDbcPerHz(sortIdx);
[sourceFreqHz, uniqueIdx] = unique(sourceFreqHz, 'stable');
sourceNoiseDbcPerHz = sourceNoiseDbcPerHz(uniqueIdx);

interpolatedNoiseDbcPerHz = interp1(log10(sourceFreqHz), sourceNoiseDbcPerHz, ...
    log10(targetFreqHz(:)), 'linear', 'extrap');
end
