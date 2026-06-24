function trace = resolve_vco_noise_trace(dataPath, mode, targetFreqHz)
%RESOLVE_VCO_NOISE_TRACE Load VCO phase-noise trace for a requested mode.
arguments
    dataPath (1,:) char
    mode (1,:) char
    targetFreqHz (:,1) double {mustBeReal, mustBeFinite, mustBePositive} = []
end

switch lower(mode)
    case 'updated_model'
        csvPath = fullfile(dataPath, 'VCO_new.csv');
        [freqHz, noiseDbcPerHz] = read_phase_noise_csv(csvPath);
        label = 'VCO free-running';
    case 'old_simplified'
        csvPath = fullfile(dataPath, 'VCO.csv');
        [freqHz, noiseDbcPerHz] = read_phase_noise_csv(csvPath);
        label = 'Old simplified model';
    case 'digitized_measured'
        paperTrace = build_reference_paper_vco_trace();
        freqHz = paperTrace.FreqHz;
        noiseDbcPerHz = paperTrace.NoiseDbcPerHz;
        label = paperTrace.Label;
        csvPath = '';
    otherwise
        error('resolve_vco_noise_trace:UnknownMode', ...
            'Unknown VCO noise mode %s.', mode);
end

if ~isempty(targetFreqHz)
    noiseDbcPerHz = interpolate_phase_noise_logfreq(freqHz(:), noiseDbcPerHz(:), targetFreqHz(:));
    freqHz = targetFreqHz(:);
end

trace = struct('Label', label, 'FreqHz', freqHz(:), 'NoiseDbcPerHz', noiseDbcPerHz(:), ...
    'Mode', mode, 'CsvPath', csvPath);
end
