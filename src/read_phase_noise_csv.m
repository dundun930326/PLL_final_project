function [freqHz, noiseValue] = read_phase_noise_csv(csvPath)
%READ_PHASE_NOISE_CSV Load two-column phase-noise CSV data.
arguments
    csvPath (1,:) char
end

noiseTable = readtable(csvPath, 'VariableNamingRule', 'preserve');
if all(ismember({'frequency_Hz', 'phase_noise_dBc_per_Hz'}, ...
        noiseTable.Properties.VariableNames))
    freqHz = noiseTable.frequency_Hz;
    noiseValue = noiseTable.phase_noise_dBc_per_Hz;
else
    data = readmatrix(csvPath);
    if isempty(data) || size(data, 2) < 2
        error('read_phase_noise_csv:CsvHasNoData', ...
            'CSV file has no usable two-column data: %s', csvPath);
    end
    data = data(:, 1:2);
    data = data(all(isfinite(data), 2), :);
    freqHz = data(:, 1);
    noiseValue = data(:, 2);
end
[freqHz, sortIdx] = sort(freqHz(:));
noiseValue = noiseValue(sortIdx);
[freqHz, uniqueIdx] = unique(freqHz, 'stable');
noiseValue = noiseValue(uniqueIdx);
end
