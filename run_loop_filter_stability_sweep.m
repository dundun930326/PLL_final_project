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

baseParams = struct();
baseParams.fout = 2.5e9;
baseParams.fref = 250e6;
baseParams.N = baseParams.fout / baseParams.fref;
baseParams.KPD_double = 39.5;
baseParams.Cmaster = 100e-15;
baseParams.Cslave = 40e-15;
baseParams.SR_R = baseParams.KPD_double*pi*baseParams.fref;
baseParams.Kvco_Hz_per_V = 80e6;
baseParams.Kvco_rad_per_s_per_V = 2*pi*baseParams.Kvco_Hz_per_V;

freqHz = logspace(3, 9, 5001);
targetUgbwHz = [1e6 3e6 5e6 10e6];
R1Candidates = [2e3 5e3 10e3 20e3 50e3];
fzFactors = [1/20 1/12 1/8 1/5 1/3];
fpFactors = [3 5 8 10 15 20];

rows = [];
for targetIdx = 1:numel(targetUgbwHz)
    targetHz = targetUgbwHz(targetIdx);
    for rIdx = 1:numel(R1Candidates)
        R1 = R1Candidates(rIdx);
        for zIdx = 1:numel(fzFactors)
            fz = targetHz * fzFactors(zIdx);
            C1 = 1 / (2*pi*R1*fz);
            for pIdx = 1:numel(fpFactors)
                fp = targetHz * fpFactors(pIdx);
                if fp <= fz
                    continue;
                end
                C2 = 1 / (2*pi*R1*(fp - fz));
                params = baseParams;
                params.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
                params.Gm = 1;
                [targetHpd, targetZlf] = evalPdAndLoopFilterAtFrequency(targetHz, params);
                params.Gm = gm_for_target_ugbw(targetHz, targetHpd, targetZlf, ...
                    params.Kvco_rad_per_s_per_V, params.N);
                tf = pll_transfer_functions(freqHz, params);
                metrics = calc_loop_metrics(freqHz, tf.openLoopGain);
                actualErrorPct = 100 * abs(metrics.UGBW_Hz - targetHz) / targetHz;
                stable = metrics.phaseMargin_deg > 45 && ...
                    metrics.closedLoopPeakMagnitude_dB < 3 && ...
                    actualErrorPct <= 10;
                rows = appendSweepRow(rows, targetHz, R1, C1, C2, params.Gm, ...
                    tf.fz, tf.fp, metrics, actualErrorPct, stable);
            end
        end
    end
end

fullTable = struct2table(rows);
bestTable = selectBestCandidates(fullTable, targetUgbwHz);
writetable(fullTable, fullfile(resultsPath, 'loop_filter_stability_sweep_full.csv'));
writetable(bestTable, fullfile(resultsPath, 'loop_filter_stability_sweep_best.csv'));

handCheckTable = runHandCheckExample(baseParams, freqHz);
writetable(handCheckTable, fullfile(resultsPath, 'loop_filter_hand_check_10MHz.csv'));

plotPmVsUgbw(fullTable, bestTable, fullfile(resultsPath, ...
    'loop_filter_stability_sweep_pm_vs_ugbw.png'));
plotBestOpenLoop(bestTable, baseParams, freqHz, fullfile(resultsPath, ...
    'loop_filter_stability_sweep_best_bode.png'));
plotBestClosedLoop(bestTable, baseParams, freqHz, fullfile(resultsPath, ...
    'loop_filter_stability_sweep_best_closed_loop.png'));
writeStabilityDiagnosis(fullfile(resultsPath, 'loop_filter_stability_diagnosis.txt'), ...
    baseParams, handCheckTable, bestTable);

fprintf('Stability sweep complete. Candidates: %d, best rows: %d\n', ...
    height(fullTable), height(bestTable));
for idx = 1:height(bestTable)
    fprintf(['target %.6g Hz: R1=%.6g ohm C1=%.6g F C2=%.6g F ' ...
        'Gm=%.6g A/V UGBW=%.6g Hz PM=%.3f deg 3dB=%.6g Hz peak=%.3f dB\n'], ...
        bestTable.target_UGBW_Hz(idx), bestTable.R1_ohm(idx), ...
        bestTable.C1_F(idx), bestTable.C2_F(idx), bestTable.Gm_A_per_V(idx), ...
        bestTable.actual_UGBW_Hz(idx), bestTable.phase_margin_deg(idx), ...
        bestTable.closed_loop_3dB_Hz(idx), bestTable.closed_loop_peaking_dB(idx));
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

function rows = appendSweepRow(rows, targetHz, R1, C1, C2, Gm, fz, fp, metrics, errorPct, stable)
newRow = struct();
newRow.target_UGBW_Hz = targetHz;
newRow.R1_ohm = R1;
newRow.C1_F = C1;
newRow.C2_F = C2;
newRow.Gm_A_per_V = Gm;
newRow.fz_Hz = fz;
newRow.fp_Hz = fp;
newRow.actual_UGBW_Hz = metrics.UGBW_Hz;
newRow.UGBW_error_pct = errorPct;
newRow.raw_phase_at_UGBW_deg = metrics.rawPhaseAtUGBW_deg;
newRow.phase_margin_deg = metrics.phaseMargin_deg;
newRow.unity_crossing_count = metrics.unityCrossingCount;
newRow.closed_loop_3dB_Hz = metrics.closedLoop3dB_Hz;
newRow.closed_loop_peaking_dB = metrics.closedLoopPeakMagnitude_dB;
newRow.stable_candidate = stable;
if isempty(rows)
    rows = newRow;
else
    rows(end + 1) = newRow;
end
end

function bestTable = selectBestCandidates(fullTable, targetUgbwHz)
bestRows = fullTable([], :);
for idx = 1:numel(targetUgbwHz)
    targetRows = fullTable(fullTable.target_UGBW_Hz == targetUgbwHz(idx), :);
    stableRows = targetRows(targetRows.stable_candidate, :);
    if isempty(stableRows)
        candidateRows = targetRows;
    else
        candidateRows = stableRows;
    end
    pmPreference = abs(candidateRows.phase_margin_deg - 65);
    peakingPenalty = max(candidateRows.closed_loop_peaking_dB, 0);
    score = candidateRows.UGBW_error_pct + 0.2*pmPreference + 2*peakingPenalty;
    [~, bestIdx] = min(score);
    bestRows = [bestRows; candidateRows(bestIdx, :)]; %#ok<AGROW>
end
bestTable = bestRows;
end

function handCheckTable = runHandCheckExample(baseParams, freqHz)
params = baseParams;
targetHz = 10e6;
R1 = 10e3;
fz = 1e6;
fp = 50e6;
C1 = 1 / (2*pi*R1*fz);
C2 = 1 / (2*pi*R1*(fp - fz));
params.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
[targetHpd, targetZlf] = evalPdAndLoopFilterAtFrequency(targetHz, params);
params.Gm = gm_for_target_ugbw(targetHz, targetHpd, targetZlf, ...
    params.Kvco_rad_per_s_per_V, params.N);
tf = pll_transfer_functions(freqHz, params);
metrics = calc_loop_metrics(freqHz, tf.openLoopGain);
handCheckTable = table(targetHz, R1, C1, C2, params.Gm, tf.fz, tf.fp, ...
    metrics.UGBW_Hz, metrics.rawPhaseAtUGBW_deg, metrics.phaseMargin_deg, ...
    metrics.closedLoop3dB_Hz, metrics.closedLoopPeakMagnitude_dB, ...
    'VariableNames', {'target_UGBW_Hz', 'R1_ohm', 'C1_F', 'C2_F', ...
    'Gm_A_per_V', 'fz_Hz', 'fp_Hz', 'actual_UGBW_Hz', ...
    'raw_phase_at_UGBW_deg', 'phase_margin_deg', 'closed_loop_3dB_Hz', ...
    'closed_loop_peaking_dB'});
end

function plotPmVsUgbw(fullTable, bestTable, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
ax = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
semilogx(ax, fullTable.actual_UGBW_Hz, fullTable.phase_margin_deg, '.', ...
    'Color', [0.55 0.55 0.55]);
hold(ax, 'on');
semilogx(ax, bestTable.actual_UGBW_Hz, bestTable.phase_margin_deg, 'ko', ...
    'MarkerFaceColor', 'k', 'MarkerSize', 6);
yline(ax, 45, '--k', '45 deg');
yline(ax, 60, ':k', '60 deg');
formatAxes(ax);
xlabel(ax, 'Actual UGBW (Hz)', 'Color', 'k');
ylabel(ax, 'Phase Margin (deg)', 'Color', 'k');
title(ax, 'Loop Filter Stability Sweep: PM vs UGBW', 'Color', 'k');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function plotBestOpenLoop(bestTable, baseParams, freqHz, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
tiledlayout(fig, 2, 1);
axMag = nexttile;
hold(axMag, 'on');
axPhase = nexttile;
hold(axPhase, 'on');
for idx = 1:height(bestTable)
    params = paramsFromRow(baseParams, bestTable(idx, :));
    tf = pll_transfer_functions(freqHz, params);
    semilogx(axMag, freqHz, 20*log10(abs(tf.openLoopGain)), 'LineWidth', 1.2);
    semilogx(axPhase, freqHz, unwrap(angle(tf.openLoopGain))*180/pi, 'LineWidth', 1.2);
end
formatAxes(axMag);
formatAxes(axPhase);
ylabel(axMag, 'Magnitude (dB)', 'Color', 'k');
title(axMag, 'Best-Candidate Open-Loop Responses', 'Color', 'k');
xlabel(axPhase, 'Frequency (Hz)', 'Color', 'k');
ylabel(axPhase, 'Phase (deg)', 'Color', 'k');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function plotBestClosedLoop(bestTable, baseParams, freqHz, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
ax = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
hold(ax, 'on');
for idx = 1:height(bestTable)
    params = paramsFromRow(baseParams, bestTable(idx, :));
    tf = pll_transfer_functions(freqHz, params);
    HrefNorm = tf.openLoopGain ./ (1 + tf.openLoopGain);
    semilogx(ax, freqHz, 20*log10(abs(HrefNorm)), 'LineWidth', 1.2);
end
formatAxes(ax);
xlabel(ax, 'Frequency (Hz)', 'Color', 'k');
ylabel(ax, 'Normalized Magnitude (dB)', 'Color', 'k');
title(ax, 'Best-Candidate Closed-Loop Reference Responses', 'Color', 'k');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function params = paramsFromRow(baseParams, row)
params = baseParams;
params.loopFilter = struct('R1', row.R1_ohm, 'C1', row.C1_F, 'C2', row.C2_F);
params.Gm = row.Gm_A_per_V;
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

function writeStabilityDiagnosis(outputPath, baseParams, handCheckTable, bestTable)
summaryFile = fopen(outputPath, 'w');
if summaryFile < 0
    error('run_loop_filter_stability_sweep:SummaryOpenFailed', ...
        'Could not open stability diagnosis file.');
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Loop Filter Stability Diagnosis\n');
fprintf(summaryFile, '===============================\n\n');
fprintf(summaryFile, 'Scope:\n');
fprintf(summaryFile, '- Total output phase noise was not calculated.\n');
fprintf(summaryFile, '- Integrated jitter was not calculated.\n');
fprintf(summaryFile, '- Simulink was not used.\n\n');
fprintf(summaryFile, 'Previous design:\n');
fprintf(summaryFile, 'R1 = 10 kOhm, C1 = 1 nF, C2 = 30 pF, Gm = 1 mS\n');
fprintf(summaryFile, 'fz = 15.9 kHz and fp = 546 kHz place the loop-filter pole far below the observed 38.7 MHz UGBW.\n');
fprintf(summaryFile, ['When UGBW is much larger than fp, the loop has already accumulated ' ...
    'extra lag from the loop-filter high-frequency pole plus the VCO integrator, PD pole, sampling delay, and sinc droop. ' ...
    'That pushes the raw open-loop phase below -180 deg at unity gain, giving negative phase margin.\n']);
fprintf(summaryFile, ['This is consistent with a bad loop-filter/Gm choice rather than a KPD double-counting bug: ' ...
    'H_PD_double already includes KPD_double and the open-loop expression multiplies it once by Gm, Zlf, Kvco/s, and 1/N.\n\n']);
fprintf(summaryFile, 'Hand-check 10 MHz example:\n');
fprintf(summaryFile, 'R1 = %.6g ohm\n', handCheckTable.R1_ohm(1));
fprintf(summaryFile, 'C1 = %.6g F\n', handCheckTable.C1_F(1));
fprintf(summaryFile, 'C2 = %.6g F\n', handCheckTable.C2_F(1));
fprintf(summaryFile, 'Gm_required = %.6g A/V\n', handCheckTable.Gm_A_per_V(1));
fprintf(summaryFile, 'fz = %.6g Hz\n', handCheckTable.fz_Hz(1));
fprintf(summaryFile, 'fp = %.6g Hz\n', handCheckTable.fp_Hz(1));
fprintf(summaryFile, 'UGBW = %.6g Hz\n', handCheckTable.actual_UGBW_Hz(1));
fprintf(summaryFile, 'PM = %.6g deg\n', handCheckTable.phase_margin_deg(1));
fprintf(summaryFile, 'closed-loop 3-dB BW = %.6g Hz\n\n', handCheckTable.closed_loop_3dB_Hz(1));
fprintf(summaryFile, 'Best sweep candidates:\n');
for idx = 1:height(bestTable)
    fprintf(summaryFile, ['target %.6g Hz: R1=%.6g ohm, C1=%.6g F, C2=%.6g F, ' ...
        'Gm=%.6g A/V, fz=%.6g Hz, fp=%.6g Hz, UGBW=%.6g Hz, PM=%.3f deg, 3dB=%.6g Hz, peak=%.3f dB\n'], ...
        bestTable.target_UGBW_Hz(idx), bestTable.R1_ohm(idx), bestTable.C1_F(idx), ...
        bestTable.C2_F(idx), bestTable.Gm_A_per_V(idx), bestTable.fz_Hz(idx), ...
        bestTable.fp_Hz(idx), bestTable.actual_UGBW_Hz(idx), ...
        bestTable.phase_margin_deg(idx), bestTable.closed_loop_3dB_Hz(idx), ...
        bestTable.closed_loop_peaking_dB(idx));
end
fprintf(summaryFile, '\nBase PLL constants: fref=%.6g Hz, N=%.6g, KPD_double=%.6g V/rad, Kvco=%.6g rad/s/V.\n', ...
    baseParams.fref, baseParams.N, baseParams.KPD_double, baseParams.Kvco_rad_per_s_per_V);
end
