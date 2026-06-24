function scenario = calc_combined_output_phase_noise(params, freqHz, dataPath, dividerCsvPath, vcoNoiseMode)
%CALC_COMBINED_OUTPUT_PHASE_NOISE Compute contributor and total output phase noise.
arguments
    params struct
    freqHz (:,1) double {mustBeReal, mustBeFinite, mustBePositive}
    dataPath (1,:) char
    dividerCsvPath (1,:) char
    vcoNoiseMode (1,:) char = 'updated_model'
end

tf = pll_transfer_functions_with_isolation(freqHz.', params);
vcoTrace = resolve_vco_noise_trace(dataPath, vcoNoiseMode);
contributors = makeContributor('Reference', ...
    fullfile(dataPath, 'ref_noise.csv'), 'phase', tf.Href(:), [], 1);
contributors(end + 1) = makeContributor('RBUF', ...
    fullfile(dataPath, 'RBUF.csv'), 'phase', tf.Hrbuf(:), [], 1);
contributors(end + 1) = makeContributor('DSPD', ...
    resolveNoiseCsv(dataPath, {'dspd_noise.csv', 'DSPD.csv'}), ...
    'dspd_voltage', tf.Href(:), tf.H_PD_double(:), 1);
contributors(end + 1) = makeContributor('Gm', ...
    fullfile(dataPath, 'gm.csv'), 'gm_current', tf.Href(:), ...
    tf.H_PD_double(:), 1 ./ params.Gm.^2);
contributors(end + 1) = makeContributor('VCO', ...
    vcoTrace.CsvPath, 'phase', tf.Hvco(:), [], 1);
contributors(end + 1) = makeContributor('Divider', ...
    dividerCsvPath, 'phase', tf.Hdiv(:), [], 1);
contributors(end + 1) = makeContributor('Prescaler', ...
    fullfile(dataPath, 'Prescaler.csv'), 'phase', tf.Hdiv(:) ./ 40, [], 1);

outputSphi = zeros(numel(freqHz), numel(contributors));
for idx = 1:numel(contributors)
    [noiseFreqHz, noiseValue] = read_phase_noise_csv(contributors(idx).CsvPath);
    switch contributors(idx).NoiseKind
        case 'phase'
            inputSphi = dbchz_to_sphi(noiseValue);
        case {'dspd_voltage', 'gm_current'}
            pdTransferAtNoiseFreq = interpolateTransferFunction(freqHz, ...
                contributors(idx).PdTransferFunction, noiseFreqHz);
            voltagePsd = noiseValue .* contributors(idx).InputNoiseScale;
            inputSphi = voltagePsd ./ abs(pdTransferAtNoiseFreq).^2;
        otherwise
            error('calc_combined_output_phase_noise:UnknownNoiseKind', ...
                'Unknown noise kind %s for %s.', contributors(idx).NoiseKind, ...
                contributors(idx).Name);
    end
    inputSphiOnGrid = interp1(log10(noiseFreqHz), inputSphi, log10(freqHz), ...
        'linear', 'extrap');
    outputSphi(:, idx) = abs(contributors(idx).TransferFunction).^2 .* inputSphiOnGrid;
end

totalSphi = sum(outputSphi, 2);
[totalJitter40M, totalVariance40M] = integrate_jitter(freqHz, totalSphi, ...
    params.fout, [1e4, 4e7]);
[totalJitter100M, totalVariance100M] = integrate_jitter(freqHz, totalSphi, ...
    params.fout, [1e4, 1e8]);

scenario = struct();
scenario.freqHz = freqHz;
scenario.foutHz = params.fout;
scenario.dividerCsvPath = dividerCsvPath;
scenario.vcoNoiseMode = vcoNoiseMode;
scenario.transferFunctions = tf;
scenario.contributors = contributors;
scenario.outputSphi = outputSphi;
scenario.totalSphi = totalSphi;
scenario.totalJitter40MSeconds = totalJitter40M;
scenario.totalJitter40MFs = totalJitter40M * 1e15;
scenario.totalPhaseVariance40M = totalVariance40M;
scenario.totalJitter100MSeconds = totalJitter100M;
scenario.totalJitter100MFs = totalJitter100M * 1e15;
scenario.totalPhaseVariance100M = totalVariance100M;
end

function contributor = makeContributor(name, csvPath, noiseKind, transferFunction, ...
    pdTransferFunction, inputNoiseScale)
contributor = struct();
contributor.Name = name;
contributor.CsvPath = csvPath;
contributor.NoiseKind = noiseKind;
contributor.TransferFunction = transferFunction;
contributor.PdTransferFunction = pdTransferFunction;
contributor.InputNoiseScale = inputNoiseScale;
end

function csvPath = resolveNoiseCsv(dataPath, candidates)
csvPath = fullfile(dataPath, candidates{1});
for idx = 1:numel(candidates)
    candidatePath = fullfile(dataPath, candidates{idx});
    if exist(candidatePath, 'file') == 2
        fileInfo = dir(candidatePath);
        if ~isempty(fileInfo) && fileInfo.bytes > 0
            csvPath = candidatePath;
            return;
        end
    end
end
end

function transferAtTarget = interpolateTransferFunction(freqHz, transferFunction, targetFreqHz)
logFreq = log10(freqHz(:));
logTarget = log10(targetFreqHz(:));
transferAtTarget = interp1(logFreq, real(transferFunction(:)), logTarget, ...
    'linear', 'extrap') + 1j .* interp1(logFreq, imag(transferFunction(:)), ...
    logTarget, 'linear', 'extrap');
end
