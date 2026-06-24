clear;
close all;
clc;

projectRoot = fileparts(mfilename('fullpath'));
resultsPath = fullfile(projectRoot, 'results');
dataPath = fullfile(projectRoot, 'data');

if ~exist(resultsPath, 'dir')
    mkdir(resultsPath);
end

if ~exist(dataPath, 'dir')
    mkdir(dataPath);
end

fref = 250e6;
offsetPointsHz = [1e3, 1e4, 1e5, 1e6, 1e7, 1e8];
phaseNoisePointsDbcHz = [-129.66, -147.92, -166.56, -171.49, -172.32, -172.45];

offsetHz = logspace(log10(1e4), log10(1e8), 401).';
phaseNoiseDbcHz = interpolatePhaseNoise(offsetHz, offsetPointsHz, phaseNoisePointsDbcHz);
phaseNoiseDbcHz = pinMeasuredGridPoints(offsetHz, phaseNoiseDbcHz, ...
    offsetPointsHz, phaseNoisePointsDbcHz);
sphiRad2PerHz = 2 .* 10.^(phaseNoiseDbcHz ./ 10);

assert(numel(offsetHz) == 401, 'Frequency grid must contain 401 points.');
assert(offsetHz(1) == 1e4 && offsetHz(end) == 1e8, ...
    'Frequency grid must span 10 kHz to 100 MHz.');
assert(all(isfinite(sphiRad2PerHz)) && all(sphiRad2PerHz >= 0), ...
    'Phase PSD must be finite and non-negative.');

resultTable = table(offsetHz, phaseNoiseDbcHz, sphiRad2PerHz, ...
    'VariableNames', {'f_Hz', 'L_ref_xo_dBcHz', 'Sphi_ref_xo_rad2_per_Hz'});
writetable(resultTable, fullfile(resultsPath, ...
    'reference_xo_spectrum_10k_100M.csv'));
writetable(resultTable, fullfile(dataPath, ...
    'reference_xo_spectrum_10k_100M.csv'));

workflowTable = table(offsetHz, phaseNoiseDbcHz, ...
    'VariableNames', {'frequency_Hz', 'phase_noise_dBc_per_Hz'});
writetable(workflowTable, fullfile(dataPath, 'ref_noise.csv'));

[jitter10kTo40M, variance10kTo40M] = integrateReferenceJitter( ...
    offsetHz, sphiRad2PerHz, fref, [1e4, 4e7]);
[jitter10kTo100M, variance10kTo100M] = integrateReferenceJitter( ...
    offsetHz, sphiRad2PerHz, fref, [1e4, 1e8]);

plotReferenceSpectrum(offsetHz, phaseNoiseDbcHz, offsetPointsHz, ...
    phaseNoisePointsDbcHz, fullfile(resultsPath, ...
    'reference_xo_spectrum_10k_100M.png'));

fprintf('Reference XO spectrum generated from measured 250-MHz XO phase-noise points.\n');
fprintf('Carrier frequency fref = %.6g Hz\n', fref);
fprintf('Grid: %.6g Hz to %.6g Hz, %d points\n', ...
    offsetHz(1), offsetHz(end), numel(offsetHz));
fprintf('Integrated reference jitter 10 kHz to 40 MHz: %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    jitter10kTo40M, jitter10kTo40M*1e15, variance10kTo40M);
fprintf('Integrated reference jitter 10 kHz to 100 MHz: %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    jitter10kTo100M, jitter10kTo100M*1e15, variance10kTo100M);
fprintf('Results CSV: %s\n', fullfile(resultsPath, ...
    'reference_xo_spectrum_10k_100M.csv'));
fprintf('Workflow CSV: %s\n', fullfile(dataPath, 'ref_noise.csv'));
fprintf('Figure: %s\n', fullfile(resultsPath, ...
    'reference_xo_spectrum_10k_100M.png'));

function phaseNoiseDbcHz = interpolatePhaseNoise(offsetHz, offsetPointsHz, phaseNoisePointsDbcHz)
phaseNoiseDbcHz = interp1(log10(offsetPointsHz), phaseNoisePointsDbcHz, ...
    log10(offsetHz), 'pchip');
belowRange = offsetHz < offsetPointsHz(1);
aboveRange = offsetHz > offsetPointsHz(end);
phaseNoiseDbcHz(belowRange) = phaseNoisePointsDbcHz(1);
phaseNoiseDbcHz(aboveRange) = phaseNoisePointsDbcHz(end);
end

function phaseNoiseDbcHz = pinMeasuredGridPoints(offsetHz, phaseNoiseDbcHz, ...
    offsetPointsHz, phaseNoisePointsDbcHz)
for idx = 1:numel(offsetPointsHz)
    [relativeError, gridIdx] = min(abs(offsetHz - offsetPointsHz(idx)) ./ offsetPointsHz(idx));
    if relativeError < 1e-10
        phaseNoiseDbcHz(gridIdx) = phaseNoisePointsDbcHz(idx);
    end
end
end

function [jitterSeconds, phaseVariance] = integrateReferenceJitter(freqHz, sphi, fref, rangeHz)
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
jitterSeconds = sqrt(phaseVariance) ./ (2*pi*fref);
end

function plotReferenceSpectrum(offsetHz, phaseNoiseDbcHz, offsetPointsHz, ...
    phaseNoisePointsDbcHz, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
set(fig, 'DefaultTextColor', 'black', 'DefaultAxesColor', 'white', ...
    'DefaultAxesXColor', 'black', 'DefaultAxesYColor', 'black');
semilogx(axesHandle, offsetHz, phaseNoiseDbcHz, 'k', 'LineWidth', 1.8);
hold(axesHandle, 'on');
semilogx(axesHandle, offsetPointsHz, phaseNoisePointsDbcHz, 'ko', ...
    'MarkerFaceColor', 'white', 'LineWidth', 1.2, 'MarkerSize', 6);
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
xlabel(axesHandle, 'Offset frequency (Hz)', 'Color', 'black');
ylabel(axesHandle, 'Phase noise (dBc/Hz)', 'Color', 'black');
title(axesHandle, '250 MHz Reference XO Phase Noise', 'Color', 'black');
legend(axesHandle, {'Interpolated spectrum', 'Measured points'}, ...
    'Location', 'southwest');
set(axesHandle, 'XScale', 'log');
xlim(axesHandle, [offsetHz(1), offsetHz(end)]);
axesHandle.Color = 'white';
axesHandle.XColor = 'black';
axesHandle.YColor = 'black';
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end
