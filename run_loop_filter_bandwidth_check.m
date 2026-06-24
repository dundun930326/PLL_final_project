clear;
close all;
clc;

projectRoot = fileparts(mfilename('fullpath'));
srcPath = fullfile(projectRoot, 'src');
resultsPath = fullfile(projectRoot, 'results');
addpath(srcPath);

if ~exist(resultsPath, 'dir')
    mkdir(resultsPath);
end

params = struct();
params.fout = 2.5e9;
params.fref = 250e6;
params.N = params.fout / params.fref;
params.KPD_double = 39.5;
params.Cmaster = 100e-15;
params.Cslave = 40e-15;
params.SR_R = params.KPD_double*pi*params.fref;
params.Kvco_Hz_per_V = 80e6;
params.Kvco_rad_per_s_per_V = 2*pi*params.Kvco_Hz_per_V;
params.loopFilter = struct('R1', 10e3, 'C1', 1e-9, 'C2', 30e-12);
params.Gm = 1e-3;

freqHz = logspace(3, 9, 4001);
tf = pll_transfer_functions(freqHz, params);
metrics = calc_loop_metrics(freqHz, tf.openLoopGain);
debugTable = makeUnityCrossingDebugTable(freqHz, tf.openLoopGain, metrics.UGBW_Hz);
writetable(debugTable, fullfile(resultsPath, 'loop_debug_unity_crossing.csv'));

targetUgbwHz = [1e6 3e6 5e6 10e6 20e6];
[targetHpd, targetZlf] = evalPdAndLoopFilterAtFrequency(targetUgbwHz, params);
targetGm = gm_for_target_ugbw(targetUgbwHz, targetHpd, targetZlf, ...
    tf.Kvco_rad_per_sec_per_V, params.N);
verifiedUgbwHz = zeros(size(targetUgbwHz));
verifiedPhaseMarginDeg = zeros(size(targetUgbwHz));

for idx = 1:numel(targetUgbwHz)
    paramsForTarget = params;
    paramsForTarget.Gm = targetGm(idx);
    targetTf = pll_transfer_functions(freqHz, paramsForTarget);
    targetMetrics = calc_loop_metrics(freqHz, targetTf.openLoopGain);
    verifiedUgbwHz(idx) = targetMetrics.UGBW_Hz;
    verifiedPhaseMarginDeg(idx) = targetMetrics.phaseMargin_deg;
end

bandwidthTable = table(targetUgbwHz(:), targetGm(:), verifiedUgbwHz(:), ...
    verifiedPhaseMarginDeg(:), ...
    'VariableNames', {'target_UGBW_Hz', 'Gm_required_A_per_V', ...
    'verified_UGBW_Hz', 'verified_phase_margin_deg'});
writetable(bandwidthTable, fullfile(resultsPath, 'loop_filter_bandwidth_table.csv'));

plotOpenLoopBode(freqHz, tf.openLoopGain, fullfile(resultsPath, ...
    'loop_filter_open_loop_bode.png'));
plotClosedLoopResponse(freqHz, tf.openLoopGain, params.N, fullfile(resultsPath, ...
    'loop_filter_closed_loop_response.png'));
writeBandwidthSummary(fullfile(resultsPath, 'loop_filter_bandwidth_summary.txt'), ...
    params, tf, metrics, bandwidthTable);

fprintf('Loop filter: Zlf = (1 + s*R1*C1) / (s*(C1 + C2 + s*R1*C1*C2))\n');
fprintf('R1 = %.6g ohm, C1 = %.6g F, C2 = %.6g F, Gm = %.6g A/V\n', ...
    params.loopFilter.R1, params.loopFilter.C1, params.loopFilter.C2, params.Gm);
fprintf('fz = %.6g Hz, fp = %.6g Hz\n', tf.fz, tf.fp);
fprintf('UGBW = %.6g Hz, PM = %.3f deg, closed-loop 3-dB BW = %.6g Hz\n', ...
    metrics.UGBW_Hz, metrics.phaseMargin_deg, metrics.closedLoop3dB_Hz);
fprintf('Raw phase at UGBW = %.3f deg, unity crossings = %d\n', ...
    metrics.rawPhaseAtUGBW_deg, metrics.unityCrossingCount);
fprintf('Results written under: %s\n', resultsPath);

function debugTable = makeUnityCrossingDebugTable(freqHz, Hopen, UGBW_Hz)
if ~isfinite(UGBW_Hz)
    debugTable = table();
    return;
end

[~, nearestIdx] = min(abs(log10(freqHz) - log10(UGBW_Hz)));
idxStart = max(1, nearestIdx - 8);
idxEnd = min(numel(freqHz), nearestIdx + 8);
idx = idxStart:idxEnd;
debugFreqHz = freqHz(idx).';
debugAbs = abs(Hopen(idx)).';
debugMagDb = 20*log10(debugAbs);
debugPhaseDeg = unwrap(angle(Hopen));
debugPhaseDeg = debugPhaseDeg(idx).' * 180/pi;
debugPmDeg = 180 + debugPhaseDeg;
debugTable = table(debugFreqHz, debugAbs, debugMagDb, debugPhaseDeg, debugPmDeg, ...
    'VariableNames', {'frequency_Hz', 'abs_Hopen', 'magnitude_dB', ...
    'phase_deg', 'PM_estimate_deg'});
end

function [Hpd, Zlf] = evalPdAndLoopFilterAtFrequency(freqHz, params)
w = 2*pi .* freqHz;
s = 1j .* w;
TREF = 1 / params.fref;
tauPd = params.Cslave / (params.Cmaster*params.fref);
R1 = params.loopFilter.R1;
C1 = params.loopFilter.C1;
C2 = params.loopFilter.C2;
sincArgument = w .* TREF ./ 2;
sincTerm = sin(sincArgument) ./ sincArgument;
sincTerm(sincArgument == 0) = 1;
Hpd = params.KPD_double .* (1 ./ (1 + s.*tauPd)) .* ...
    exp(-s.*TREF./2) .* sincTerm;
Zlf = (1 + s.*R1.*C1) ./ (s.*(C1 + C2 + s.*R1.*C1.*C2));
end

function plotOpenLoopBode(freqHz, Hopen, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
tiledlayout(fig, 2, 1);

axMag = nexttile;
semilogx(axMag, freqHz, 20*log10(abs(Hopen)), 'k', 'LineWidth', 1.4);
formatAxes(axMag);
ylabel(axMag, 'Magnitude (dB)', 'Color', 'k');
title(axMag, 'Open-Loop Response H_{open}', 'Color', 'k');

axPhase = nexttile;
semilogx(axPhase, freqHz, unwrap(angle(Hopen))*180/pi, 'k', 'LineWidth', 1.4);
formatAxes(axPhase);
xlabel(axPhase, 'Frequency (Hz)', 'Color', 'k');
ylabel(axPhase, 'Phase (deg)', 'Color', 'k');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function plotClosedLoopResponse(freqHz, Hopen, N, outputPath)
HrefNorm = (N .* Hopen ./ (1 + Hopen)) ./ N;
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
ax = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
semilogx(ax, freqHz, 20*log10(abs(HrefNorm)), 'k', 'LineWidth', 1.4);
formatAxes(ax);
xlabel(ax, 'Frequency (Hz)', 'Color', 'k');
ylabel(ax, 'Normalized Magnitude (dB)', 'Color', 'k');
title(ax, 'Closed-Loop Reference Response H_{ref}/N', 'Color', 'k');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function formatAxes(ax)
grid(ax, 'on');
ax.XScale = 'log';
ax.Color = 'white';
ax.XColor = 'black';
ax.YColor = 'black';
ax.GridColor = [0.75 0.75 0.75];
ax.MinorGridColor = [0.88 0.88 0.88];
ax.XMinorGrid = 'on';
ax.Box = 'on';
end

function writeBandwidthSummary(summaryPath, params, tf, metrics, bandwidthTable)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_loop_filter_bandwidth_check:SummaryOpenFailed', ...
        'Could not open summary file for writing.');
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Loop Filter Bandwidth Check\n');
fprintf(summaryFile, '===========================\n\n');
fprintf(summaryFile, 'Scope:\n');
fprintf(summaryFile, '- Total output phase noise was not calculated.\n');
fprintf(summaryFile, '- Integrated jitter was not calculated.\n');
fprintf(summaryFile, '- Simulink was not used.\n\n');
fprintf(summaryFile, 'Bandwidth Definitions:\n');
fprintf(summaryFile, '- Open-loop UGBW: frequency where abs(Hopen) crosses 1.\n');
fprintf(summaryFile, ['- Closed-loop reference-path 3-dB BW: frequency where abs(Href/N) ' ...
    'drops to 1/sqrt(2).\n']);
fprintf(summaryFile, '- In this report, UGBW is a diagnostic and closed-loop 3-dB BW is reported separately.\n\n');
fprintf(summaryFile, 'Loop Filter Expression:\n');
fprintf(summaryFile, 'Zlf = (1 + s*R1*C1) / (s*(C1 + C2 + s*R1*C1*C2))\n\n');
fprintf(summaryFile, 'PLL Parameters:\n');
fprintf(summaryFile, 'fout = %.6g Hz\n', params.fout);
fprintf(summaryFile, 'fref = %.6g Hz\n', params.fref);
fprintf(summaryFile, 'N = %.12g\n', params.N);
fprintf(summaryFile, 'KPD_double = %.6g V/rad\n', params.KPD_double);
fprintf(summaryFile, 'Cmaster = %.6g F\n', params.Cmaster);
fprintf(summaryFile, 'Cslave = %.6g F\n', params.Cslave);
fprintf(summaryFile, 'SR_R = %.6g V/s\n', params.SR_R);
fprintf(summaryFile, 'Kvco = %.6g Hz/V = %.6g rad/s/V\n', ...
    params.Kvco_Hz_per_V, tf.Kvco_rad_per_sec_per_V);
fprintf(summaryFile, 'R1 = %.6g ohm\n', params.loopFilter.R1);
fprintf(summaryFile, 'C1 = %.6g F\n', params.loopFilter.C1);
fprintf(summaryFile, 'C2 = %.6g F\n', params.loopFilter.C2);
fprintf(summaryFile, 'Gm = %.6g A/V\n\n', params.Gm);
fprintf(summaryFile, 'Loop Filter Zero/Pole:\n');
fprintf(summaryFile, 'wz = %.6g rad/s\n', tf.wz);
fprintf(summaryFile, 'fz = %.6g Hz\n', tf.fz);
fprintf(summaryFile, 'wp = %.6g rad/s\n', tf.wp);
fprintf(summaryFile, 'fp = %.6g Hz\n\n', tf.fp);
fprintf(summaryFile, 'Loop Metrics:\n');
fprintf(summaryFile, 'UGBW = %.6g Hz\n', metrics.UGBW_Hz);
fprintf(summaryFile, 'raw phase at UGBW = %.6g deg\n', metrics.rawPhaseAtUGBW_deg);
fprintf(summaryFile, 'phase margin = %.6g deg\n', metrics.phaseMargin_deg);
fprintf(summaryFile, 'unity-gain crossing count = %d\n', metrics.unityCrossingCount);
fprintf(summaryFile, 'unity-gain crossings Hz = ');
fprintf(summaryFile, '%.6g ', metrics.unityCrossingFrequencies_Hz);
fprintf(summaryFile, '\n');
fprintf(summaryFile, 'closed-loop 3-dB bandwidth = %.6g Hz\n', metrics.closedLoop3dB_Hz);
fprintf(summaryFile, 'closed-loop peak magnitude = %.6g (%.3f dB)\n\n', ...
    metrics.closedLoopPeakMagnitude, metrics.closedLoopPeakMagnitude_dB);
fprintf(summaryFile, 'Gm for Target UGBW:\n');
for idx = 1:height(bandwidthTable)
    fprintf(summaryFile, ['target %.6g Hz: Gm_required = %.6g A/V, ' ...
        'verified UGBW = %.6g Hz, verified PM = %.3f deg\n'], ...
        bandwidthTable.target_UGBW_Hz(idx), ...
        bandwidthTable.Gm_required_A_per_V(idx), ...
        bandwidthTable.verified_UGBW_Hz(idx), ...
        bandwidthTable.verified_phase_margin_deg(idx));
end
end
