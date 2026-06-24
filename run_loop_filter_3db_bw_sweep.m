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
targetBwHzList = [1e6 3e6 5e6 10e6];
R1Candidates = [2e3 5e3 10e3 20e3 50e3];
fzFactors = [1/20 1/10 1/5 1/3];
fpFactors = [3 5 10 20];

rows = [];
for targetIdx = 1:numel(targetBwHzList)
    targetBwHz = targetBwHzList(targetIdx);
    for rIdx = 1:numel(R1Candidates)
        R1 = R1Candidates(rIdx);
        for zIdx = 1:numel(fzFactors)
            fz = targetBwHz * fzFactors(zIdx);
            C1 = 1 / (2*pi*R1*fz);
            for pIdx = 1:numel(fpFactors)
                fp = targetBwHz * fpFactors(pIdx);
                denominator = 2*pi*R1*C1*fp - 1;
                if denominator <= 0
                    continue;
                end
                C2 = C1 / denominator;
                if C2 <= 0
                    continue;
                end

                [GmRequired, actualUGBW, actualPM, actual3dB, peakingDb] = ...
                    gm_for_target_3db_bw(freqHz, baseParams, R1, C1, C2, targetBwHz);

                params = baseParams;
                params.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
                params.Gm = GmRequired;
                tf = pll_transfer_functions(freqHz, params);
                metrics = calc_loop_metrics(freqHz, tf.openLoopGain);
                bwErrorPct = abs(actual3dB - targetBwHz) / targetBwHz * 100;
                stable = isfinite(actualPM) && actualPM > 45 && peakingDb < 3;
                preferred = stable && actualPM > 60;
                practical = GmRequired >= 1e-8 && GmRequired <= 1e-2 && ...
                    C1 >= 1e-14 && C2 >= 1e-15;
                rows = appendSweepRow(rows, targetBwHz, R1, C1, C2, GmRequired, ...
                    tf.fz, tf.fp, actualUGBW, actualPM, actual3dB, peakingDb, ...
                    metrics.unityCrossingCount, bwErrorPct, stable, preferred, practical);
            end
        end
    end
end

fullTable = struct2table(rows);
bestTable = selectBest3dBCandidates(fullTable, targetBwHzList);
writetable(fullTable, fullfile(resultsPath, 'loop_filter_3db_bw_sweep_full.csv'));
writetable(bestTable, fullfile(resultsPath, 'loop_filter_3db_bw_sweep_best.csv'));

handCheckTable = runHandCheck10MHz(baseParams, freqHz);
writetable(handCheckTable, fullfile(resultsPath, 'loop_filter_3db_bw_hand_check_10MHz.csv'));

plotBestOpenLoop(bestTable, baseParams, freqHz, fullfile(resultsPath, ...
    'loop_filter_3db_bw_best_bode.png'));
plotBestClosedLoop(bestTable, baseParams, freqHz, fullfile(resultsPath, ...
    'loop_filter_3db_bw_best_closed_loop.png'));
write3dBSummary(fullfile(resultsPath, 'loop_filter_3db_bw_sweep_summary.txt'), ...
    baseParams, bestTable, handCheckTable);

fprintf('3-dB BW sweep complete. Candidates: %d, best rows: %d\n', ...
    height(fullTable), height(bestTable));
for idx = 1:height(bestTable)
    fprintf(['target BW %.6g Hz: R1=%.6g ohm C1=%.6g F C2=%.6g F ' ...
        'Gm=%.6g A/V BW3dB=%.6g Hz UGBW=%.6g Hz PM=%.3f deg peak=%.3f dB\n'], ...
        bestTable.target_3dB_BW_Hz(idx), bestTable.R1_ohm(idx), bestTable.C1_F(idx), ...
        bestTable.C2_F(idx), bestTable.Gm_A_per_V(idx), bestTable.actual_3dB_BW_Hz(idx), ...
        bestTable.actual_UGBW_Hz(idx), bestTable.phase_margin_deg(idx), ...
        bestTable.closed_loop_peaking_dB(idx));
end

function rows = appendSweepRow(rows, targetBwHz, R1, C1, C2, Gm, fz, fp, ...
    actualUGBW, actualPM, actual3dB, peakingDb, unityCrossingCount, bwErrorPct, ...
    stable, preferred, practical)
row = struct();
row.target_3dB_BW_Hz = targetBwHz;
row.actual_3dB_BW_Hz = actual3dB;
row.actual_UGBW_Hz = actualUGBW;
row.phase_margin_deg = actualPM;
row.closed_loop_peaking_dB = peakingDb;
row.R1_ohm = R1;
row.C1_F = C1;
row.C2_F = C2;
row.Gm_A_per_V = Gm;
row.fz_Hz = fz;
row.fp_Hz = fp;
row.unity_crossing_count = unityCrossingCount;
row.BW3dB_error_pct = bwErrorPct;
row.stable_candidate = stable;
row.preferred_candidate = preferred;
row.practical_values = practical;
if isempty(rows)
    rows = row;
else
    rows(end + 1) = row;
end
end

function bestTable = selectBest3dBCandidates(fullTable, targetBwHzList)
bestRows = fullTable([], :);
for idx = 1:numel(targetBwHzList)
    targetRows = fullTable(fullTable.target_3dB_BW_Hz == targetBwHzList(idx), :);
    inTolerance = targetRows.BW3dB_error_pct <= 10;
    preferred = targetRows.preferred_candidate & targetRows.practical_values & inTolerance;
    stable = targetRows.stable_candidate & targetRows.practical_values & inTolerance;

    if any(preferred)
        candidateRows = targetRows(preferred, :);
    elseif any(stable)
        candidateRows = targetRows(stable, :);
    elseif any(targetRows.stable_candidate & targetRows.practical_values)
        candidateRows = targetRows(targetRows.stable_candidate & targetRows.practical_values, :);
    else
        candidateRows = targetRows;
    end

    bwPenalty = candidateRows.BW3dB_error_pct;
    pmPenalty = max(0, 60 - candidateRows.phase_margin_deg);
    peakingPenalty = max(0, candidateRows.closed_loop_peaking_dB);
    practicalityPenalty = zeros(height(candidateRows), 1);
    practicalityPenalty(~candidateRows.practical_values) = 50;
    score = bwPenalty + 0.2*pmPenalty + 2*peakingPenalty + practicalityPenalty;
    [~, bestIdx] = min(score);
    bestRows = [bestRows; candidateRows(bestIdx, :)]; %#ok<AGROW>
end
bestTable = bestRows;
end

function handCheckTable = runHandCheck10MHz(baseParams, freqHz)
targetBwHz = 10e6;
R1 = 10e3;
C1 = 15.9e-12;
C2 = 318e-15;
[GmRequired, actualUGBW, actualPM, actual3dB, peakingDb] = ...
    gm_for_target_3db_bw(freqHz, baseParams, R1, C1, C2, targetBwHz);
params = baseParams;
params.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
params.Gm = GmRequired;
tf = pll_transfer_functions(freqHz, params);
handCheckTable = table(targetBwHz, GmRequired, actual3dB, actualUGBW, actualPM, ...
    peakingDb, tf.fz, tf.fp, R1, C1, C2, ...
    'VariableNames', {'target_3dB_BW_Hz', 'Gm_A_per_V', 'actual_3dB_BW_Hz', ...
    'actual_UGBW_Hz', 'phase_margin_deg', 'closed_loop_peaking_dB', ...
    'fz_Hz', 'fp_Hz', 'R1_ohm', 'C1_F', 'C2_F'});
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
title(axMag, 'Best Closed-Loop 3-dB BW Candidates: Open-Loop Responses', 'Color', 'k');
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
title(ax, 'Best Closed-Loop 3-dB BW Candidates: H_{ref}/N', 'Color', 'k');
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

function write3dBSummary(outputPath, baseParams, bestTable, handCheckTable)
summaryFile = fopen(outputPath, 'w');
if summaryFile < 0
    error('run_loop_filter_3db_bw_sweep:SummaryOpenFailed', ...
        'Could not open 3-dB BW sweep summary file.');
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Loop Filter 3-dB Bandwidth Sweep Summary\n');
fprintf(summaryFile, '========================================\n\n');
fprintf(summaryFile, 'Scope:\n');
fprintf(summaryFile, '- Total phase noise was not calculated.\n');
fprintf(summaryFile, '- Integrated jitter was not calculated.\n');
fprintf(summaryFile, '- Simulink was not used.\n\n');
fprintf(summaryFile, 'Bandwidth Definitions:\n');
fprintf(summaryFile, '- Open-loop UGBW: frequency where abs(Hopen) crosses 1.\n');
fprintf(summaryFile, '- Closed-loop reference-path 3-dB BW: frequency where abs(Href/N) drops to 1/sqrt(2).\n');
fprintf(summaryFile, '- The design target in this summary is closed-loop 3-dB BW, not UGBW.\n');
fprintf(summaryFile, '- UGBW is reported only as a diagnostic.\n\n');
fprintf(summaryFile, 'Best candidates by target 3-dB BW:\n');
for idx = 1:height(bestTable)
    fprintf(summaryFile, ['target %.6g Hz: actual BW3dB=%.6g Hz, UGBW=%.6g Hz, PM=%.3f deg, ' ...
        'peak=%.3f dB, R1=%.6g ohm, C1=%.6g F, C2=%.6g F, Gm=%.6g A/V, fz=%.6g Hz, fp=%.6g Hz\n'], ...
        bestTable.target_3dB_BW_Hz(idx), bestTable.actual_3dB_BW_Hz(idx), ...
        bestTable.actual_UGBW_Hz(idx), bestTable.phase_margin_deg(idx), ...
        bestTable.closed_loop_peaking_dB(idx), bestTable.R1_ohm(idx), ...
        bestTable.C1_F(idx), bestTable.C2_F(idx), bestTable.Gm_A_per_V(idx), ...
        bestTable.fz_Hz(idx), bestTable.fp_Hz(idx));
end
fprintf(summaryFile, '\nRecommended candidate for 10 MHz closed-loop 3-dB BW:\n');
best10 = bestTable(bestTable.target_3dB_BW_Hz == 10e6, :);
fprintf(summaryFile, 'R1 = %.6g ohm\n', best10.R1_ohm);
fprintf(summaryFile, 'C1 = %.6g F\n', best10.C1_F);
fprintf(summaryFile, 'C2 = %.6g F\n', best10.C2_F);
fprintf(summaryFile, 'Gm = %.6g A/V\n', best10.Gm_A_per_V);
fprintf(summaryFile, 'actual closed-loop 3-dB BW = %.6g Hz\n', best10.actual_3dB_BW_Hz);
fprintf(summaryFile, 'UGBW diagnostic = %.6g Hz\n', best10.actual_UGBW_Hz);
fprintf(summaryFile, 'phase margin = %.6g deg\n', best10.phase_margin_deg);
fprintf(summaryFile, 'closed-loop peaking = %.6g dB\n', best10.closed_loop_peaking_dB);
fprintf(summaryFile, 'acceptability: PM > 45 deg = %s, peaking < 3 dB = %s\n', ...
    yesNo(best10.phase_margin_deg > 45), yesNo(best10.closed_loop_peaking_dB < 3));
fprintf(summaryFile, '\nSpecific 10 MHz hand-check candidate:\n');
fprintf(summaryFile, 'R1 = %.6g ohm, C1 = %.6g F, C2 = %.6g F\n', ...
    handCheckTable.R1_ohm, handCheckTable.C1_F, handCheckTable.C2_F);
fprintf(summaryFile, 'Gm = %.6g A/V\n', handCheckTable.Gm_A_per_V);
fprintf(summaryFile, 'actual closed-loop 3-dB BW = %.6g Hz\n', handCheckTable.actual_3dB_BW_Hz);
fprintf(summaryFile, 'UGBW = %.6g Hz\n', handCheckTable.actual_UGBW_Hz);
fprintf(summaryFile, 'PM = %.6g deg\n', handCheckTable.phase_margin_deg);
fprintf(summaryFile, 'peaking = %.6g dB\n', handCheckTable.closed_loop_peaking_dB);
fprintf(summaryFile, 'fz = %.6g Hz, fp = %.6g Hz\n\n', handCheckTable.fz_Hz, handCheckTable.fp_Hz);
fprintf(summaryFile, 'Base PLL constants: fref=%.6g Hz, N=%.6g, KPD_double=%.6g V/rad, Kvco=%.6g rad/s/V.\n', ...
    baseParams.fref, baseParams.N, baseParams.KPD_double, baseParams.Kvco_rad_per_s_per_V);
end

function textValue = yesNo(value)
if value
    textValue = 'yes';
else
    textValue = 'no';
end
end
