clear;
close all;
clc;

projectRoot = fileparts(mfilename('fullpath'));
srcPath = fullfile(projectRoot, 'src');
dataPath = fullfile(projectRoot, 'data');
outputRoot = fullfile(projectRoot, 'results', 'Output');
addpath(srcPath);

if ~exist(outputRoot, 'dir')
    mkdir(outputRoot);
end

params = struct();
params.fout = 20e9;
params.fref = 250e6;
params.N = params.fout / params.fref;
params.Gm = 100e-6;
params.Kvco_Hz_per_V = 120e6;
params.SR_R = 30e9;
params.KPD_double = params.SR_R / (pi*params.fref);
params.Cmaster = 100e-15;
params.Cslave = 40e-15;
params.loopFilter = struct('R1', 1e3, 'C1', 350e-12, 'C2', 3.77e-12, ...
    'Riso', 7.5e3, 'Ciso', 0.5e-12);

freqHz = logspace(4, 8, 401).';
tf = pll_transfer_functions_with_isolation(freqHz.', params);
vcoTrace = resolve_vco_noise_trace(dataPath, 'updated_model');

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
    fullfile(dataPath, 'DIV.csv'), ...
    'phase', tf.Hdiv(:), [], 1);
contributors(end + 1) = makeContributor('Prescaler', ...
    fullfile(dataPath, 'Prescaler.csv'), 'phase', tf.Hdiv(:) ./ 40, [], 1);

outputSphi = zeros(numel(freqHz), numel(contributors));
for idx = 1:numel(contributors)
    [noiseFreqHz, noiseValue] = readNoiseCsv(contributors(idx).CsvPath);
    switch contributors(idx).NoiseKind
        case 'phase'
            inputSphi = dbchz_to_sphi(noiseValue);
        case 'dspd_voltage'
            pdTransferAtNoiseFreq = interpolateTransferFunction(freqHz, ...
                contributors(idx).PdTransferFunction, noiseFreqHz);
            voltagePsd = noiseValue .* contributors(idx).InputNoiseScale;
            inputSphi = voltagePsd ./ abs(pdTransferAtNoiseFreq).^2;
        case 'gm_current'
            pdTransferAtNoiseFreq = interpolateTransferFunction(freqHz, ...
                contributors(idx).PdTransferFunction, noiseFreqHz);
            voltagePsd = noiseValue .* contributors(idx).InputNoiseScale;
            inputSphi = voltagePsd ./ abs(pdTransferAtNoiseFreq).^2;
        otherwise
            error('run_combined_output_noise_plot:UnknownNoiseKind', ...
                'Unknown noise kind %s for %s.', contributors(idx).NoiseKind, ...
                contributors(idx).Name);
    end
    inputSphiOnGrid = interp1(log10(noiseFreqHz), inputSphi, log10(freqHz), ...
        'linear', 'extrap');
    outputSphi(:, idx) = abs(contributors(idx).TransferFunction).^2 .* ...
        inputSphiOnGrid;
end

totalSphi = sum(outputSphi, 2);
writeCombinedCsv(fullfile(outputRoot, 'combined_output_phase_noise.csv'), ...
    freqHz, contributors, outputSphi, totalSphi);
plotCombinedOutput(fullfile(outputRoot, 'combined_output_phase_noise.png'), ...
    freqHz, contributors, outputSphi, totalSphi);
plotCombinedOutputPaperStyle(fullfile(outputRoot, ...
    'combined_output_phase_noise_zoomed_paper_style.png'), ...
    freqHz, contributors, outputSphi, totalSphi);
writeCombinedSummary(fullfile(outputRoot, 'combined_output_phase_noise_summary.txt'), ...
    params.fout, freqHz, contributors, outputSphi, totalSphi);

fprintf('Combined output phase-noise plot complete.\n');
fprintf('Output folder: %s\n', outputRoot);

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

function [freqHz, noiseValue] = readNoiseCsv(csvPath)
noiseTable = readtable(csvPath, 'VariableNamingRule', 'preserve');
if all(ismember({'frequency_Hz', 'phase_noise_dBc_per_Hz'}, ...
        noiseTable.Properties.VariableNames))
    freqHz = noiseTable.frequency_Hz;
    noiseValue = noiseTable.phase_noise_dBc_per_Hz;
else
    data = readmatrix(csvPath);
    if isempty(data) || size(data, 2) < 2
        error('run_combined_output_noise_plot:CsvHasNoData', ...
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

function transferAtTarget = interpolateTransferFunction(freqHz, transferFunction, targetFreqHz)
logFreq = log10(freqHz(:));
logTarget = log10(targetFreqHz(:));
transferAtTarget = interp1(logFreq, real(transferFunction(:)), logTarget, ...
    'linear', 'extrap') + 1j .* interp1(logFreq, imag(transferFunction(:)), ...
    logTarget, 'linear', 'extrap');
end

function writeCombinedCsv(outputPath, freqHz, contributors, outputSphi, totalSphi)
outputTable = table(freqHz, 'VariableNames', {'offset_Hz'});
for idx = 1:numel(contributors)
    outputTable.(sprintf('out_%s_dBc_per_Hz', contributors(idx).Name)) = ...
        sphi_to_dbchz(outputSphi(:, idx));
end
outputTable.out_total_dBc_per_Hz = sphi_to_dbchz(totalSphi);
outputTable.out_total_rad2_per_Hz = totalSphi;
writetable(outputTable, outputPath);
end

function plotCombinedOutput(outputPath, freqHz, contributors, outputSphi, totalSphi)
style = combined_output_plot_style();
fig = figure('Visible', 'off', 'Color', 'white', ...
    'Units', style.FigureUnits, 'Position', style.FigurePosition);
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
hold(axesHandle, 'on');
for idx = 1:numel(contributors)
    semilogx(axesHandle, freqHz, sphi_to_dbchz(outputSphi(:, idx)), ...
        'LineWidth', 2.6, 'Color', contributorColor(contributors(idx).Name, idx));
end
semilogx(axesHandle, freqHz, sphi_to_dbchz(totalSphi), 'k', 'LineWidth', 3.4);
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
xlabel(axesHandle, 'Offset Frequency (Hz)', 'Color', 'k', 'FontSize', 24);
ylabel(axesHandle, 'Output Phase Noise (dBc/Hz)', 'Color', 'k', 'FontSize', 24);
title(axesHandle, 'Combined PLL Output Phase Noise', 'Color', 'k', 'FontSize', 28);
legendEntries = [{contributors.Name}, {'Total'}];
legendHandle = legend(axesHandle, legendEntries, 'Location', 'southwest', ...
    'Interpreter', 'none', 'FontSize', 22);
configureLegend(legendHandle);
axesHandle.FontSize = 22;
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function plotCombinedOutputPaperStyle(outputPath, freqHz, contributors, outputSphi, totalSphi)
style = combined_output_plot_style();
fig = figure('Visible', 'off', 'Color', 'white', ...
    'Units', style.FigureUnits, 'Position', style.FigurePosition);
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
hold(axesHandle, 'on');
for idx = 1:numel(contributors)
    semilogx(axesHandle, freqHz, sphi_to_dbchz(outputSphi(:, idx)), ...
        'LineWidth', 3.4, ...
        'Color', contributorColor(contributors(idx).Name, idx), ...
        'LineStyle', contributorLineStyle(contributors(idx).Name));
end
semilogx(axesHandle, freqHz, sphi_to_dbchz(totalSphi), 'k', ...
    'LineWidth', 4.6, 'LineStyle', '-');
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
ylim(axesHandle, [-160 -105]);
xlabel(axesHandle, 'Offset Frequency (Hz)', 'Color', 'k', ...
    'FontSize', 30, 'FontWeight', 'bold');
ylabel(axesHandle, 'Output Phase Noise (dBc/Hz)', 'Color', 'k', ...
    'FontSize', 30, 'FontWeight', 'bold');
legendEntries = [{contributors.Name}, {'Total'}];
legendHandle = legend(axesHandle, legendEntries, 'Location', 'northeast', ...
    'Interpreter', 'none', 'FontSize', 24, 'FontWeight', 'bold', ...
    'NumColumns', 3);
configureLegend(legendHandle);
axesHandle.FontWeight = 'bold';
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function configureLegend(legendHandle)
legendHandle.Color = 'white';
legendHandle.TextColor = 'black';
legendHandle.EdgeColor = [0.35 0.35 0.35];
legendHandle.LineWidth = 1.00;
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

function writeCombinedSummary(summaryPath, foutHz, freqHz, contributors, outputSphi, totalSphi)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_combined_output_noise_plot:SummaryOpenFailed', ...
        'Could not open summary file: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Combined PLL Output Phase Noise Summary\n');
fprintf(summaryFile, '=======================================\n\n');
fprintf(summaryFile, 'fout = %.6g Hz\n', foutHz);
fprintf(summaryFile, 'Integration ranges: 10 kHz to 40 MHz and 10 kHz to 100 MHz\n\n');
for idx = 1:numel(contributors)
    [jitter40M, variance40M] = integrateJitter(freqHz, outputSphi(:, idx), ...
        foutHz, [1e4, 4e7]);
    [jitter100M, variance100M] = integrateJitter(freqHz, outputSphi(:, idx), ...
        foutHz, [1e4, 1e8]);
    fprintf(summaryFile, '%s output jitter 10 kHz to 40 MHz = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
        contributors(idx).Name, jitter40M, jitter40M*1e15, variance40M);
    fprintf(summaryFile, '%s output jitter 10 kHz to 100 MHz = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
        contributors(idx).Name, jitter100M, jitter100M*1e15, variance100M);
end
[totalJitter40M, totalVariance40M] = integrateJitter(freqHz, totalSphi, ...
    foutHz, [1e4, 4e7]);
[totalJitter100M, totalVariance100M] = integrateJitter(freqHz, totalSphi, ...
    foutHz, [1e4, 1e8]);
fprintf(summaryFile, '\nTotal output jitter 10 kHz to 40 MHz = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    totalJitter40M, totalJitter40M*1e15, totalVariance40M);
fprintf(summaryFile, 'Total output jitter 10 kHz to 100 MHz = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    totalJitter100M, totalJitter100M*1e15, totalVariance100M);
end

function [jitterSeconds, phaseVariance] = integrateJitter(freqHz, sphi, foutHz, rangeHz)
mask = freqHz >= rangeHz(1) & freqHz <= rangeHz(2);
phaseVariance = trapz(freqHz(mask), sphi(mask));
jitterSeconds = sqrt(phaseVariance) ./ (2*pi*foutHz);
end
