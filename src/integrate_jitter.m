function [jitterSeconds, integratedPhaseVariance] = integrate_jitter(freqHz, sphi, foutHz, integrationRangeHz)
%INTEGRATE_JITTER Integrate phase PSD and convert phase variance to RMS jitter.
arguments
    freqHz (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    sphi (1,:) double {mustBeReal, mustBeFinite, mustBeNonnegative}
    foutHz (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
    integrationRangeHz (1,2) double {mustBeReal, mustBeFinite, mustBePositive}
end

if numel(freqHz) ~= numel(sphi)
    error('integrate_jitter:SizeMismatch', 'freqHz and sphi must have the same number of elements.');
end

if any(diff(freqHz) <= 0)
    error('integrate_jitter:FrequencyOrder', 'freqHz must be strictly increasing.');
end

if integrationRangeHz(1) >= integrationRangeHz(2)
    error('integrate_jitter:InvalidRange', 'integrationRangeHz must be [fmin fmax] with fmin < fmax.');
end

if integrationRangeHz(1) < freqHz(1) || integrationRangeHz(2) > freqHz(end)
    error('integrate_jitter:RangeOutsideFrequencyVector', ...
        'Integration range must be inside the frequency vector.');
end

mask = freqHz >= integrationRangeHz(1) & freqHz <= integrationRangeHz(2);
freqIntegrated = freqHz(mask);
sphiIntegrated = sphi(mask);

if freqIntegrated(1) > integrationRangeHz(1)
    freqIntegrated = [integrationRangeHz(1), freqIntegrated];
    sphiIntegrated = [interp1(freqHz, sphi, integrationRangeHz(1), 'linear'), sphiIntegrated];
end

if freqIntegrated(end) < integrationRangeHz(2)
    freqIntegrated = [freqIntegrated, integrationRangeHz(2)];
    sphiIntegrated = [sphiIntegrated, interp1(freqHz, sphi, integrationRangeHz(2), 'linear')];
end

integratedPhaseVariance = trapz(freqIntegrated, sphiIntegrated);
jitterSeconds = sqrt(integratedPhaseVariance) ./ (2*pi*foutHz);
end
