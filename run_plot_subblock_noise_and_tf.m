clear;
close all;
clc;

projectRoot = fileparts(mfilename('fullpath'));
srcPath = fullfile(projectRoot, 'src');
dataPath = fullfile(projectRoot, 'data');
subblockRoot = fullfile(projectRoot, 'results', 'subblocks');
outputRoot = fullfile(projectRoot, 'results', 'Output');
addpath(srcPath);

params = struct();
params.fout = 20e9;
params.fref = 250e6;
params.N = params.fout / params.fref;
params.Gm = 100e-6;
params.Kvco_Hz_per_V = 120e6;
params.Kvco_rad_per_s_per_V = 2*pi*params.Kvco_Hz_per_V;
params.SR_R = 30e9;
params.KPD_double = params.SR_R / (pi*params.fref);
params.Cmaster = 100e-15;
params.Cslave = 40e-15;
params.loopFilter = struct('R1', 1e3, 'C1', 350e-12, 'C2', 3.77e-12, ...
    'Riso', 7.5e3, 'Ciso', 0.5e-12);

assert(abs(params.N - params.fout / params.fref) < 1e-12, ...
    'N must equal fout/fref.');

freqHz = logspace(4, 8, 1601);
tf = pll_transfer_functions_with_isolation(freqHz, params);
metrics = calc_loop_metrics(freqHz, tf.openLoopGain);

subblocks = defineSubblocks(dataPath, subblockRoot, params, tf);
ensureSubblockFolders(subblocks);
if ~exist(outputRoot, 'dir')
    mkdir(outputRoot);
end

for idx = 1:numel(subblocks)
    subblocks(idx) = plotInputNoiseIfCsvExists(subblocks(idx));
    subblocks(idx) = plotTransferFunction(freqHz, subblocks(idx));
    subblocks(idx) = plotOutputNoiseIfCsvExists(freqHz, subblocks(idx));
end

outputSummary = writeCombinedOutputNoise(outputRoot, params, subblocks);
writeSummary(fullfile(subblockRoot, 'subblock_plot_summary.txt'), params, tf, ...
    metrics, freqHz, subblocks, outputSummary);
writePdTransferFunctionSummary(fullfile(subblockRoot, 'DSPD', ...
    'dspd_pd_transfer_function_summary.txt'), params, tf, freqHz);
fprintf('Subblock plotting complete. Summary: %s\n', ...
    fullfile(subblockRoot, 'subblock_plot_summary.txt'));

function subblocks = defineSubblocks(dataPath, subblockRoot, params, tf)
subblocks = struct( ...
    'Name', {}, ...
    'Folder', {}, ...
    'CsvPath', {}, ...
    'ValueColumn', {}, ...
    'NoiseKind', {}, ...
    'PdTransferFunction', {}, ...
    'InputYAxis', {}, ...
    'InputTitle', {}, ...
    'InputPng', {}, ...
    'InputReferredYAxis', {}, ...
    'InputReferredTitle', {}, ...
    'InputReferredPng', {}, ...
    'TransferTitle', {}, ...
    'TransferPng', {}, ...
    'OutputTitle', {}, ...
    'OutputPng', {}, ...
    'TransferFunction', {}, ...
    'OutputTransferFunction', {}, ...
    'InputNoiseScale', {}, ...
    'CsvExisted', {}, ...
    'InputPlotGenerated', {}, ...
    'InputPlotNote', {}, ...
    'InputReferredPlotGenerated', {}, ...
    'InputReferredPlotNote', {}, ...
    'TransferPlotGenerated', {}, ...
    'OutputPlotGenerated', {}, ...
    'OutputPlotNote', {}, ...
    'OutputFreqHz', {}, ...
    'OutputSphiRad2PerHz', {}, ...
    'OutputJitter10kTo40MSeconds', {}, ...
    'OutputJitter10kTo100MSeconds', {}, ...
    'OutputPhaseVariance10kTo40M', {}, ...
    'OutputPhaseVariance10kTo100M', {});

subblocks(end + 1) = makeSubblock('Reference', subblockRoot, fullfile(dataPath, 'ref_noise.csv'), ...
    'phase_noise_dBc_per_Hz', 'phase', 'Phase Noise (dBc/Hz)', ...
    'Reference Input Noise', 'reference_input_noise.png', ...
    'Reference Noise to Output Phase', 'reference_transfer_function.png', ...
    'Reference Output Phase Noise', 'reference_output_noise.png', tf.Href);
subblocks(end + 1) = makeSubblock('RBUF', subblockRoot, fullfile(dataPath, 'RBUF.csv'), ...
    'phase_noise_dBc_per_Hz', 'phase', 'Phase Noise (dBc/Hz)', ...
    'RBUF Input Noise', 'rbuf_input_noise.png', ...
    'RBUF Noise to Output Phase', 'rbuf_transfer_function.png', ...
    'RBUF Output Phase Noise', 'rbuf_output_noise.png', tf.Hrbuf);
subblocks(end + 1) = makeSubblock('DSPD', subblockRoot, ...
    resolveNoiseCsv(dataPath, {'dspd_noise.csv', 'DSPD.csv'}), ...
    'voltage_noise_V2_per_Hz', 'dspd_voltage', 'Voltage Noise (V^2/Hz)', ...
    'DSPD Output Voltage Noise', 'dspd_output_voltage_noise.png', ...
    'DSPD Input Phase Noise to Output Phase', 'dspd_transfer_function.png', ...
    'DSPD Output-Referred Phase Noise', 'dspd_output_referred_phase_noise.png', ...
    tf.Href);
subblocks(end).InputReferredYAxis = 'Input-Referred Phase Noise (dBc/Hz)';
subblocks(end).InputReferredTitle = 'DSPD Input-Referred Phase Noise';
subblocks(end).InputReferredPng = fullfile(subblocks(end).Folder, ...
    'dspd_input_referred_phase_noise.png');
subblocks(end).PdTransferFunction = tf.H_PD_double;
subblocks(end + 1) = makeSubblock('Gm', subblockRoot, fullfile(dataPath, 'gm.csv'), ...
    'current_noise_A2_per_Hz', 'gm_current', 'Current Noise (A^2/Hz)', ...
    'Gm Output Current Noise', 'gm_output_current_noise.png', ...
    'Gm Noise to Output Phase', 'gm_transfer_function.png', ...
    'Gm Output-Referred Phase Noise', 'gm_output_referred_phase_noise.png', ...
    tf.Href);
subblocks(end).InputReferredYAxis = 'Input-Referred Phase Noise (dBc/Hz)';
subblocks(end).InputReferredTitle = 'Gm Input-Referred Phase Noise';
subblocks(end).InputReferredPng = fullfile(subblocks(end).Folder, ...
    'gm_input_referred_phase_noise.png');
subblocks(end).PdTransferFunction = tf.H_PD_double;
subblocks(end).InputNoiseScale = 1 ./ params.Gm.^2;
subblocks(end + 1) = makeSubblock('Divider', subblockRoot, ...
    fullfile(dataPath, 'DIV.csv'), ...
    'phase_noise_dBc_per_Hz', 'phase', 'Phase Noise (dBc/Hz)', ...
    'Divider Input-Referred Noise', 'divider_input_referred_noise.png', ...
    'Divider Noise to Output Phase', 'divider_transfer_function.png', ...
    'Divider Output Phase Noise', 'divider_output_noise.png', tf.Hdiv);
subblocks(end + 1) = makeSubblock('Prescaler', subblockRoot, fullfile(dataPath, 'Prescaler.csv'), ...
    'phase_noise_dBc_per_Hz', 'phase', 'Phase Noise (dBc/Hz)', ...
    'Prescaler Input-Referred Noise', 'prescaler_input_referred_noise.png', ...
    'Prescaler Noise to Output Phase', 'prescaler_transfer_function.png', ...
    'Prescaler Output Phase Noise', 'prescaler_output_noise.png', tf.Hdiv ./ 40);
subblocks(end + 1) = makeSubblock('VCO', subblockRoot, fullfile(dataPath, 'VCO.csv'), ...
    'phase_noise_dBc_per_Hz', 'phase', 'Phase Noise (dBc/Hz)', ...
    'VCO Free-Running Noise', 'vco_free_running_noise.png', ...
    'VCO Free-Running Phase Noise to Output Phase', 'vco_transfer_function.png', ...
    'VCO Output Phase Noise', 'vco_output_noise.png', tf.Hvco);
end

function subblock = makeSubblock(name, subblockRoot, csvPath, valueColumn, noiseKind, ...
    inputYAxis, inputTitle, inputPng, transferTitle, transferPng, outputTitle, ...
    outputPng, transferFunction)
subblock = struct();
subblock.Name = name;
subblock.Folder = fullfile(subblockRoot, name);
subblock.CsvPath = csvPath;
subblock.ValueColumn = valueColumn;
subblock.NoiseKind = noiseKind;
subblock.PdTransferFunction = [];
subblock.InputYAxis = inputYAxis;
subblock.InputTitle = inputTitle;
subblock.InputPng = fullfile(subblock.Folder, inputPng);
subblock.InputReferredYAxis = '';
subblock.InputReferredTitle = '';
subblock.InputReferredPng = '';
subblock.TransferTitle = transferTitle;
subblock.TransferPng = fullfile(subblock.Folder, transferPng);
subblock.OutputTitle = outputTitle;
subblock.OutputPng = fullfile(subblock.Folder, outputPng);
subblock.TransferFunction = transferFunction;
subblock.OutputTransferFunction = transferFunction;
subblock.InputNoiseScale = 1;
subblock.CsvExisted = false;
subblock.InputPlotGenerated = false;
subblock.InputPlotNote = 'not generated';
subblock.InputReferredPlotGenerated = false;
subblock.InputReferredPlotNote = 'not applicable';
subblock.TransferPlotGenerated = false;
subblock.OutputPlotGenerated = false;
subblock.OutputPlotNote = 'not generated';
subblock.OutputFreqHz = [];
subblock.OutputSphiRad2PerHz = [];
subblock.OutputJitter10kTo40MSeconds = NaN;
subblock.OutputJitter10kTo100MSeconds = NaN;
subblock.OutputPhaseVariance10kTo40M = NaN;
subblock.OutputPhaseVariance10kTo100M = NaN;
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

function ensureSubblockFolders(subblocks)
for idx = 1:numel(subblocks)
    if ~exist(subblocks(idx).Folder, 'dir')
        mkdir(subblocks(idx).Folder);
    end
end
end

function subblock = plotInputNoiseIfCsvExists(subblock)
subblock.CsvExisted = exist(subblock.CsvPath, 'file') == 2;
if ~subblock.CsvExisted
    warning('run_plot_subblock_noise_and_tf:MissingCsv', ...
        'CSV not found for %s: %s. Creating missing-data noise plot without fake data.', ...
        subblock.Name, subblock.CsvPath);
    plotMissingData(subblock.InputTitle, subblock.Name, subblock.CsvPath, subblock.InputPng);
    subblock.InputPlotGenerated = true;
    subblock.InputPlotNote = 'missing CSV placeholder; no fake noise data plotted';
    if strlength(string(subblock.InputReferredPng)) > 0
        plotMissingData(subblock.InputReferredTitle, subblock.Name, ...
            subblock.CsvPath, subblock.InputReferredPng);
        subblock.InputReferredPlotGenerated = true;
        subblock.InputReferredPlotNote = ...
            'missing CSV placeholder; no input-referred noise calculated';
    end
    return;
end

[frequencyHz, noiseValue] = readNoiseCsv(subblock.CsvPath, subblock.ValueColumn);
plotLogX(frequencyHz(:), noiseValue(:), subblock.InputYAxis, ...
    subblock.InputTitle, subblock.InputPng);
subblock.InputPlotGenerated = true;
subblock.InputPlotNote = 'real CSV data plotted';
end

function subblock = plotTransferFunction(freqHz, subblock)
magnitudeDb = 20 .* log10(abs(subblock.TransferFunction));
plotLogX(freqHz(:), magnitudeDb(:), 'Magnitude (dB)', ...
    subblock.TransferTitle, subblock.TransferPng);
subblock.TransferPlotGenerated = true;
end

function subblock = plotOutputNoiseIfCsvExists(freqHz, subblock)
if ~subblock.CsvExisted
    plotMissingData(subblock.OutputTitle, subblock.Name, subblock.CsvPath, subblock.OutputPng);
    subblock.OutputPlotGenerated = true;
    subblock.OutputPlotNote = 'missing CSV placeholder; no output noise calculated';
    return;
end

[noiseFreqHz, noiseValue] = readNoiseCsv(subblock.CsvPath, subblock.ValueColumn);
outputTransferAtNoiseFreq = interpolateTransferFunction(freqHz, ...
    subblock.OutputTransferFunction, noiseFreqHz);

switch subblock.NoiseKind
    case 'phase'
        inputPsd = dbchz_to_sphi(noiseValue);
        outputPsd = abs(outputTransferAtNoiseFreq).^2 .* inputPsd;
        outputNoise = sphi_to_dbchz(outputPsd);
        outputYAxis = 'Output Phase Noise (dBc/Hz)';
    case 'voltage'
        outputPsd = abs(outputTransferAtNoiseFreq).^2 .* noiseValue;
        outputNoise = sphi_to_dbchz(outputPsd);
        outputYAxis = 'Output Phase Noise (dBc/Hz)';
    case 'dspd_voltage'
        pdTransferAtNoiseFreq = interpolateTransferFunction(freqHz, ...
            subblock.PdTransferFunction, noiseFreqHz);
        voltagePsd = noiseValue .* subblock.InputNoiseScale;
        inputPsd = voltagePsd ./ abs(pdTransferAtNoiseFreq).^2;
        assert(all(inputPsd >= 0), ...
            'DSPD input-referred phase PSD must be non-negative.');
        plotLogX(noiseFreqHz(:), sphi_to_dbchz(inputPsd(:)), ...
            subblock.InputReferredYAxis, subblock.InputReferredTitle, ...
            subblock.InputReferredPng);
        subblock.InputReferredPlotGenerated = true;
        subblock.InputReferredPlotNote = ...
            'DSPD V^2/Hz divided by |H_PD_double|^2';
        outputPsd = abs(outputTransferAtNoiseFreq).^2 .* inputPsd;
        outputNoise = sphi_to_dbchz(outputPsd);
        outputYAxis = 'Output Phase Noise (dBc/Hz)';
    case 'gm_current'
        pdTransferAtNoiseFreq = interpolateTransferFunction(freqHz, ...
            subblock.PdTransferFunction, noiseFreqHz);
        voltagePsd = noiseValue .* subblock.InputNoiseScale;
        inputPsd = voltagePsd ./ abs(pdTransferAtNoiseFreq).^2;
        assert(all(inputPsd >= 0), ...
            'Gm input-referred phase PSD must be non-negative.');
        plotLogX(noiseFreqHz(:), sphi_to_dbchz(inputPsd(:)), ...
            subblock.InputReferredYAxis, subblock.InputReferredTitle, ...
            subblock.InputReferredPng);
        subblock.InputReferredPlotGenerated = true;
        subblock.InputReferredPlotNote = ...
            'Gm A^2/Hz divided by Gm^2, then divided by |H_PD_double|^2';
        outputPsd = abs(outputTransferAtNoiseFreq).^2 .* inputPsd;
        outputNoise = sphi_to_dbchz(outputPsd);
        outputYAxis = 'Output Phase Noise (dBc/Hz)';
    otherwise
        error('run_plot_subblock_noise_and_tf:UnknownNoiseKind', ...
            'Unknown noise kind %s for %s.', subblock.NoiseKind, subblock.Name);
end

assert(all(isfinite(outputNoise)), 'Output noise for %s must be finite.', subblock.Name);
plotLogX(noiseFreqHz(:), outputNoise(:), outputYAxis, ...
    subblock.OutputTitle, subblock.OutputPng);
[subblock.OutputJitter10kTo40MSeconds, subblock.OutputPhaseVariance10kTo40M] = ...
    integrateOutputJitter(noiseFreqHz, outputPsd, 20e9, [1e4, 4e7]);
[subblock.OutputJitter10kTo100MSeconds, subblock.OutputPhaseVariance10kTo100M] = ...
    integrateOutputJitter(noiseFreqHz, outputPsd, 20e9, [1e4, 1e8]);
subblock.OutputFreqHz = noiseFreqHz(:);
subblock.OutputSphiRad2PerHz = outputPsd(:);
subblock.OutputPlotGenerated = true;
if strcmp(subblock.NoiseKind, 'dspd_voltage')
    subblock.OutputPlotNote = ...
        'DSPD V^2/Hz referred to phase by |H_PD_double|^2, then multiplied by |H_ref|^2';
elseif strcmp(subblock.NoiseKind, 'gm_current')
    subblock.OutputPlotNote = ...
        'Gm A^2/Hz divided by Gm^2, referred to phase by |H_PD_double|^2, then multiplied by |H_ref|^2';
else
    subblock.OutputPlotNote = 'real CSV data multiplied by transfer function';
end
end

function [jitterSeconds, phaseVariance] = integrateOutputJitter(freqHz, sphi, foutHz, rangeHz)
if isempty(freqHz) || rangeHz(1) < min(freqHz) || rangeHz(2) > max(freqHz)
    jitterSeconds = NaN;
    phaseVariance = NaN;
    return;
end

mask = freqHz >= rangeHz(1) & freqHz <= rangeHz(2);
freqIntegrated = freqHz(mask);
sphiIntegrated = sphi(mask);

if freqIntegrated(1) > rangeHz(1)
    freqIntegrated = [rangeHz(1); freqIntegrated];
    sphiIntegrated = [interp1(freqHz, sphi, rangeHz(1), 'linear'); sphiIntegrated];
end

if freqIntegrated(end) < rangeHz(2)
    freqIntegrated = [freqIntegrated; rangeHz(2)];
    sphiIntegrated = [sphiIntegrated; interp1(freqHz, sphi, rangeHz(2), 'linear')];
end

phaseVariance = trapz(freqIntegrated, sphiIntegrated);
jitterSeconds = sqrt(phaseVariance) ./ (2*pi*foutHz);
end

function [frequencyHz, noiseValue] = readNoiseCsv(csvPath, valueColumn)
noiseTable = readtable(csvPath, 'VariableNamingRule', 'preserve');
if all(ismember({'frequency_Hz', valueColumn}, noiseTable.Properties.VariableNames))
    frequencyHz = noiseTable.frequency_Hz;
    noiseValue = noiseTable.(valueColumn);
else
    data = readmatrix(csvPath);
    if isempty(data) || size(data, 2) < 2
        error('run_plot_subblock_noise_and_tf:CsvHasNoData', ...
            'CSV file has no usable two-column data: %s', csvPath);
    end
    data = data(:, 1:2);
    data = data(all(isfinite(data), 2), :);
    frequencyHz = data(:, 1);
    noiseValue = data(:, 2);
end

validateattributes(frequencyHz, {'numeric'}, {'vector', 'real', 'finite', 'positive'});
validateattributes(noiseValue, {'numeric'}, {'vector', 'real', 'finite'});
[frequencyHz, sortIdx] = sort(frequencyHz(:));
noiseValue = noiseValue(sortIdx);
[frequencyHz, uniqueIdx] = unique(frequencyHz, 'stable');
noiseValue = noiseValue(uniqueIdx);
if any(diff(frequencyHz) <= 0)
    error('run_plot_subblock_noise_and_tf:FrequencyOrder', ...
        'Frequency values in %s must be strictly increasing.', csvPath);
end
end

function transferAtTarget = interpolateTransferFunction(freqHz, transferFunction, targetFreqHz)
logFreq = log10(freqHz(:));
logTarget = log10(targetFreqHz(:));
transferAtTarget = interp1(logFreq, real(transferFunction(:)), logTarget, ...
    'linear', 'extrap') + 1j .* interp1(logFreq, imag(transferFunction(:)), ...
    logTarget, 'linear', 'extrap');
end

function outputSummary = writeCombinedOutputNoise(outputRoot, params, subblocks)
realIdx = find(arrayfun(@(item) ~isempty(item.OutputFreqHz), subblocks));
outputSummary = struct();
outputSummary.WrotePlot = false;
outputSummary.WrotePaperStylePlot = false;
outputSummary.WroteCsv = false;
outputSummary.WroteSummary = false;
outputSummary.PlotPath = fullfile(outputRoot, 'combined_output_phase_noise.png');
outputSummary.PaperStylePlotPath = fullfile(outputRoot, ...
    'combined_output_phase_noise_zoomed_paper_style.png');
outputSummary.CsvPath = fullfile(outputRoot, 'combined_output_phase_noise.csv');
outputSummary.SummaryPath = fullfile(outputRoot, 'combined_output_phase_noise_summary.txt');

if isempty(realIdx)
    return;
end

commonFreqHz = logspace(4, 8, 401).';

contributorNames = strings(1, numel(realIdx));
contributorSphi = zeros(numel(commonFreqHz), numel(realIdx));
for idx = 1:numel(realIdx)
    current = subblocks(realIdx(idx));
    contributorNames(idx) = string(current.Name);
    contributorSphi(:, idx) = interp1(log10(current.OutputFreqHz), ...
        current.OutputSphiRad2PerHz, log10(commonFreqHz), 'linear', 'extrap');
end

totalSphi = sum(contributorSphi, 2);
outputTable = table(commonFreqHz, 'VariableNames', {'offset_Hz'});
for idx = 1:numel(contributorNames)
    outputTable.(sprintf('out_%s_dBc_per_Hz', contributorNames(idx))) = ...
        sphi_to_dbchz(contributorSphi(:, idx));
end
outputTable.out_total_dBc_per_Hz = sphi_to_dbchz(totalSphi);
outputTable.out_total_rad2_per_Hz = totalSphi;
writetable(outputTable, outputSummary.CsvPath);
outputSummary.WroteCsv = true;

plotCombinedOutputNoise(commonFreqHz, contributorNames, contributorSphi, ...
    totalSphi, outputSummary.PlotPath);
outputSummary.WrotePlot = true;
plotCombinedOutputNoisePaperStyle(commonFreqHz, contributorNames, contributorSphi, ...
    totalSphi, outputSummary.PaperStylePlotPath);
outputSummary.WrotePaperStylePlot = true;

writeCombinedOutputSummary(outputSummary.SummaryPath, params, subblocks(realIdx), ...
    commonFreqHz, contributorNames, totalSphi);
outputSummary.WroteSummary = true;
end

function plotCombinedOutputNoise(freqHz, contributorNames, contributorSphi, totalSphi, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
hold(axesHandle, 'on');
for idx = 1:numel(contributorNames)
    semilogx(axesHandle, freqHz, sphi_to_dbchz(contributorSphi(:, idx)), ...
        'LineWidth', 2.6, 'Color', contributorColor(contributorNames(idx), idx));
end
semilogx(axesHandle, freqHz, sphi_to_dbchz(totalSphi), 'k', 'LineWidth', 3.4);
configureBuiltinGrid(axesHandle);
xlabel(axesHandle, 'Offset Frequency (Hz)', 'Color', 'k', 'FontSize', 24);
ylabel(axesHandle, 'Output Phase Noise (dBc/Hz)', 'Color', 'k', 'FontSize', 24);
title(axesHandle, 'Combined PLL Output Phase Noise', 'Color', 'k', 'FontSize', 28);
legendEntries = [cellstr(contributorNames), {'Total'}];
legendHandle = legend(axesHandle, legendEntries, 'Location', 'southwest', ...
    'Interpreter', 'none', 'FontSize', 22);
configureLegend(legendHandle);
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function plotCombinedOutputNoisePaperStyle(freqHz, contributorNames, contributorSphi, ...
    totalSphi, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
hold(axesHandle, 'on');
for idx = 1:numel(contributorNames)
    semilogx(axesHandle, freqHz, sphi_to_dbchz(contributorSphi(:, idx)), ...
        'LineWidth', 3.4, ...
        'Color', contributorColor(contributorNames(idx), idx), ...
        'LineStyle', contributorLineStyle(contributorNames(idx)));
end
semilogx(axesHandle, freqHz, sphi_to_dbchz(totalSphi), 'k', ...
    'LineWidth', 4.6, 'LineStyle', '-');
configureBuiltinGrid(axesHandle);
ylim(axesHandle, [-160 -105]);
xlabel(axesHandle, 'Offset Frequency (Hz)', 'Color', 'k', ...
    'FontSize', 30, 'FontWeight', 'bold');
ylabel(axesHandle, 'Output Phase Noise (dBc/Hz)', 'Color', 'k', ...
    'FontSize', 30, 'FontWeight', 'bold');
legendEntries = [cellstr(contributorNames), {'Total'}];
legendHandle = legend(axesHandle, legendEntries, 'Location', 'northeast', ...
    'Interpreter', 'none', 'FontSize', 24, 'FontWeight', 'bold', ...
    'NumColumns', 3);
configureLegend(legendHandle);
axesHandle.FontWeight = 'bold';
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function writeCombinedOutputSummary(summaryPath, params, realSubblocks, freqHz, ...
    contributorNames, totalSphi)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_plot_subblock_noise_and_tf:CombinedSummaryOpenFailed', ...
        'Could not open combined output summary file: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Combined PLL Output Phase Noise Summary\n');
fprintf(summaryFile, '=======================================\n\n');
fprintf(summaryFile, 'fout = %.6g Hz\n', params.fout);
fprintf(summaryFile, 'Integration ranges: 10 kHz to 40 MHz, 10 kHz to 100 MHz\n\n');
for idx = 1:numel(realSubblocks)
    fprintf(summaryFile, '%s output jitter 10 kHz to 40 MHz = %.6e s = %.3f fs\n', ...
        realSubblocks(idx).Name, realSubblocks(idx).OutputJitter10kTo40MSeconds, ...
        realSubblocks(idx).OutputJitter10kTo40MSeconds*1e15);
    fprintf(summaryFile, '%s output jitter 10 kHz to 100 MHz = %.6e s = %.3f fs\n', ...
        realSubblocks(idx).Name, realSubblocks(idx).OutputJitter10kTo100MSeconds, ...
        realSubblocks(idx).OutputJitter10kTo100MSeconds*1e15);
end

[totalJitter40M, totalVariance40M] = integrateOutputJitter(freqHz, totalSphi, ...
    params.fout, [1e4, 4e7]);
[totalJitter100M, totalVariance100M] = integrateOutputJitter(freqHz, totalSphi, ...
    params.fout, [1e4, 1e8]);
fprintf(summaryFile, '\nTotal output jitter 10 kHz to 40 MHz = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    totalJitter40M, totalJitter40M*1e15, totalVariance40M);
fprintf(summaryFile, 'Total output jitter 10 kHz to 100 MHz = %.6e s = %.3f fs, variance %.6e rad^2\n\n', ...
    totalJitter100M, totalJitter100M*1e15, totalVariance100M);

fprintf(summaryFile, 'Contributors in combined plot:\n');
for idx = 1:numel(contributorNames)
    fprintf(summaryFile, '- %s\n', contributorNames(idx));
end
end

function plotLogX(freqHz, yValue, yLabelText, plotTitle, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
set(fig, 'DefaultTextColor', 'black', 'DefaultAxesColor', 'white', ...
    'DefaultAxesXColor', 'black', 'DefaultAxesYColor', 'black');
semilogx(axesHandle, freqHz, yValue, 'k', 'LineWidth', 2.6);
configureBuiltinGrid(axesHandle);
xlabel(axesHandle, 'Offset Frequency (Hz)', 'Color', 'k', 'FontSize', 24);
ylabel(axesHandle, yLabelText, 'Color', 'k', 'FontSize', 24);
title(axesHandle, plotTitle, 'Color', 'k', 'FontSize', 28);
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function colorValue = contributorColor(contributorName, fallbackIdx)
name = char(string(contributorName));
switch lower(name)
    case 'reference'
        colorValue = [0.20 0.68 1.00];
    case 'vco'
        colorValue = [0.95 0.04 0.04];
    case 'gm'
        colorValue = [0.00 0.72 0.18];
    case 'rbuf'
        colorValue = [1.00 0.42 0.00];
    case 'dspd'
        colorValue = [1.00 0.84 0.00];
    case 'divider'
        colorValue = [0.00 0.86 0.90];
    case 'prescaler'
        colorValue = [1.00 0.00 0.62];
    otherwise
        palette = [0.58 0.00 1.00; 0.00 0.55 1.00; 1.00 0.20 0.00];
        colorValue = palette(mod(fallbackIdx - 1, size(palette, 1)) + 1, :);
end
end

function lineStyle = contributorLineStyle(contributorName)
name = char(string(contributorName));
switch lower(name)
    case {'rbuf', 'divider'}
        lineStyle = '--';
    case {'prescaler', 'dspd'}
        lineStyle = '-.';
    otherwise
        lineStyle = '-';
end
end

function configureBuiltinGrid(axesHandle)
grid(axesHandle, 'on');
grid(axesHandle, 'minor');
axesHandle.XGrid = 'on';
axesHandle.YGrid = 'on';
axesHandle.XMinorGrid = 'on';
axesHandle.YMinorGrid = 'on';
axesHandle.GridLineStyle = '-';
axesHandle.MinorGridLineStyle = ':';
axesHandle.GridColor = [0.38 0.38 0.38];
axesHandle.MinorGridColor = [0.68 0.68 0.68];
axesHandle.GridAlpha = 0.60;
axesHandle.MinorGridAlpha = 0.38;
axesHandle.LineWidth = 1.00;
axesHandle.Layer = 'top';
axesHandle.FontSize = 22;
end

function configureLegend(legendHandle)
legendHandle.Color = 'white';
legendHandle.TextColor = 'black';
legendHandle.EdgeColor = [0.35 0.35 0.35];
legendHandle.LineWidth = 1.00;
end

function plotMissingData(plotTitle, subblockName, csvPath, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
axis(axesHandle, 'off');
title(axesHandle, plotTitle, 'Color', 'k', 'FontSize', 28);
message = sprintf(['CSV missing for %s\n\nExpected file:\n%s\n\n' ...
    'No fake data was plotted.'], subblockName, csvPath);
text(axesHandle, 0.5, 0.5, message, 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'Color', 'k', 'FontSize', 18, 'Interpreter', 'none');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function writeSummary(summaryPath, params, tf, metrics, freqHz, subblocks, outputSummary)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_plot_subblock_noise_and_tf:SummaryOpenFailed', ...
        'Could not open summary file for writing: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'PLL Subblock Noise and Transfer Function Plot Summary\n');
fprintf(summaryFile, '====================================================\n\n');
fprintf(summaryFile, 'PLL Parameters:\n');
fprintf(summaryFile, 'fout = %.6g Hz\n', params.fout);
fprintf(summaryFile, 'fref = %.6g Hz\n', params.fref);
fprintf(summaryFile, 'N = %.12g\n', params.N);
fprintf(summaryFile, 'Gm = %.6g A/V\n', params.Gm);
fprintf(summaryFile, 'KPD_double = %.6g V/rad\n', params.KPD_double);
fprintf(summaryFile, 'SR_R = %.6g V/s\n', params.SR_R);
fprintf(summaryFile, 'Cmaster = %.6g F\n', params.Cmaster);
fprintf(summaryFile, 'Cslave = %.6g F\n', params.Cslave);
fprintf(summaryFile, 'tau_PD = %.6g s\n', tf.tau_PD);
fprintf(summaryFile, 'f_PD_pole = %.6g Hz\n', tf.f_PD_pole);
fprintf(summaryFile, 'Kvco = %.6g Hz/V = %.6g rad/s/V\n', ...
    params.Kvco_Hz_per_V, tf.Kvco_rad_per_sec_per_V);
fprintf(summaryFile, ['Loop filter R1 = %.6g ohm, C1 = %.6g F, C2 = %.6g F, ' ...
    'Riso = %.6g ohm, Ciso = %.6g F\n'], ...
    params.loopFilter.R1, params.loopFilter.C1, params.loopFilter.C2, ...
    params.loopFilter.Riso, params.loopFilter.Ciso);
fprintf(summaryFile, 'Loop filter fz = %.6g Hz, fp = %.6g Hz, fiso = %.6g Hz\n', ...
    tf.fz, tf.fp, tf.fiso);
fprintf(summaryFile, 'UGBW = %.6g Hz\n', metrics.UGBW_Hz);
fprintf(summaryFile, 'phase margin = %.6g deg\n', metrics.phaseMargin_deg);
fprintf(summaryFile, 'closed-loop 3-dB bandwidth = %.6g Hz\n', ...
    metrics.closedLoop3dB_Hz);
fprintf(summaryFile, 'closed-loop peaking = %.6g dB\n', ...
    metrics.closedLoopPeakMagnitude_dB);
fprintf(summaryFile, 'Frequency vector = %.6g Hz to %.6g Hz, %d points\n\n', ...
    freqHz(1), freqHz(end), numel(freqHz));

fprintf(summaryFile, 'Subblocks:\n');
for idx = 1:numel(subblocks)
    fprintf(summaryFile, '- %s\n', subblocks(idx).Name);
end
fprintf(summaryFile, '\n');

for idx = 1:numel(subblocks)
    current = subblocks(idx);
    fprintf(summaryFile, '%s\n', current.Name);
    fprintf(summaryFile, 'Input CSV path: %s\n', current.CsvPath);
    fprintf(summaryFile, 'CSV existed: %s\n', logicalToText(current.CsvExisted));
    fprintf(summaryFile, 'Input spectrum generated: %s\n', ...
        logicalToText(current.InputPlotGenerated));
    fprintf(summaryFile, 'Input spectrum note: %s\n', current.InputPlotNote);
    if strlength(string(current.InputReferredPng)) > 0
        fprintf(summaryFile, 'Input-referred spectrum generated: %s\n', ...
            logicalToText(current.InputReferredPlotGenerated));
        fprintf(summaryFile, 'Input-referred spectrum note: %s\n', ...
            current.InputReferredPlotNote);
    end
    fprintf(summaryFile, 'Transfer-function plot generated: %s\n', ...
        logicalToText(current.TransferPlotGenerated));
    fprintf(summaryFile, 'Output spectrum generated: %s\n', ...
        logicalToText(current.OutputPlotGenerated));
    fprintf(summaryFile, 'Output spectrum note: %s\n', current.OutputPlotNote);
    if isfinite(current.OutputJitter10kTo40MSeconds)
        fprintf(summaryFile, 'Output jitter 10 kHz to 40 MHz: %.6e s = %.3f fs\n', ...
            current.OutputJitter10kTo40MSeconds, ...
            current.OutputJitter10kTo40MSeconds*1e15);
        fprintf(summaryFile, 'Output jitter 10 kHz to 100 MHz: %.6e s = %.3f fs\n', ...
            current.OutputJitter10kTo100MSeconds, ...
            current.OutputJitter10kTo100MSeconds*1e15);
    end
    fprintf(summaryFile, 'Input spectrum PNG: %s\n', current.InputPng);
    if strlength(string(current.InputReferredPng)) > 0
        fprintf(summaryFile, 'Input-referred spectrum PNG: %s\n', ...
            current.InputReferredPng);
    end
    fprintf(summaryFile, 'Transfer-function PNG: %s\n', current.TransferPng);
    fprintf(summaryFile, 'Output spectrum PNG: %s\n\n', current.OutputPng);
end

fprintf(summaryFile, 'Combined Output:\n');
fprintf(summaryFile, 'Combined plot generated: %s\n', logicalToText(outputSummary.WrotePlot));
fprintf(summaryFile, 'Paper-style combined plot generated: %s\n', ...
    logicalToText(outputSummary.WrotePaperStylePlot));
fprintf(summaryFile, 'Combined CSV generated: %s\n', logicalToText(outputSummary.WroteCsv));
fprintf(summaryFile, 'Combined summary generated: %s\n', logicalToText(outputSummary.WroteSummary));
fprintf(summaryFile, 'Combined plot PNG: %s\n', outputSummary.PlotPath);
fprintf(summaryFile, 'Paper-style combined plot PNG: %s\n', ...
    outputSummary.PaperStylePlotPath);
fprintf(summaryFile, 'Combined CSV: %s\n', outputSummary.CsvPath);
fprintf(summaryFile, 'Combined summary: %s\n', outputSummary.SummaryPath);
end

function writePdTransferFunctionSummary(summaryPath, params, tf, freqHz)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_plot_subblock_noise_and_tf:PdSummaryOpenFailed', ...
        'Could not open PD transfer-function summary file: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));

checkFreqHz = [1e6 10e6 100e6];
pdMagnitude = interp1(freqHz, abs(tf.H_PD_double), checkFreqHz, 'linear');
pdMagnitudeDb = 20 .* log10(pdMagnitude);

fprintf(summaryFile, 'Double-Sampling PD Transfer Function Summary\n');
fprintf(summaryFile, '============================================\n\n');
fprintf(summaryFile, 'Convention:\n');
fprintf(summaryFile, ['H_PD_double includes KPD_double, so the open-loop transfer ' ...
    'function does not multiply by another Kpd.\n\n']);
fprintf(summaryFile, 'fREF = %.6g Hz\n', params.fref);
fprintf(summaryFile, 'KPD_double = %.6g V/rad\n', params.KPD_double);
fprintf(summaryFile, 'SR_R = %.6g V/s\n', params.SR_R);
fprintf(summaryFile, 'Cmaster = %.6g F\n', params.Cmaster);
fprintf(summaryFile, 'Cslave = %.6g F\n', params.Cslave);
fprintf(summaryFile, 'tau_PD = %.6g s\n', tf.tau_PD);
fprintf(summaryFile, 'f_PD_pole = %.6g Hz\n\n', tf.f_PD_pole);

for idx = 1:numel(checkFreqHz)
    fprintf(summaryFile, '|H_PD_double(j2pi*%.6g Hz)| = %.6g V/rad (%.3f dB)\n', ...
        checkFreqHz(idx), pdMagnitude(idx), pdMagnitudeDb(idx));
end
end

function textValue = logicalToText(value)
if value
    textValue = 'yes';
else
    textValue = 'no';
end
end
