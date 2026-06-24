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

targetBwHz = 10e6;
params = struct();
params.Kvco_Hz_per_V = 286e6;
params.Kvco_rad_per_s_per_V = 2*pi*params.Kvco_Hz_per_V;
params.fref = 250e6;
params.fout = 20e9;
params.N = 80;
params.KPD_double = 39.5;
params.Cmaster = 100e-15;
params.Cslave = 40e-15;
params.SR_R = params.KPD_double*pi*params.fref;

assert(abs(params.N - params.fout/params.fref) < 1e-12, ...
    'N must equal fout/fref.');

freqHz = logspace(3, 10, 7001);
R1Candidates = [2e3 5e3 10e3 20e3 50e3];
fzFactors = [1/20 1/10 1/5 1/3];
fpFactors = [3 5 10 20 50];

rows = [];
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
            if C2 <= 0 || ~isfinite(C2)
                continue;
            end

            [GmRequired, actualUGBW, actualPM, actual3dB, peakingDb] = ...
                gm_for_target_3db_bw(freqHz, params, R1, C1, C2, targetBwHz);

            trialParams = params;
            trialParams.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
            trialParams.Gm = GmRequired;
            tf = pll_transfer_functions(freqHz, trialParams);
            metrics = calc_loop_metrics(freqHz, tf.openLoopGain);
            bwErrorPct = abs(actual3dB - targetBwHz) / targetBwHz * 100;
            stable = isfinite(actualPM) && actualPM > 45;
            preferred = stable && actualPM > 60 && peakingDb < 3 && bwErrorPct <= 10;
            practical = C1 >= 1e-14 && C1 <= 10e-9 && C2 >= 1e-15 && ...
                C2 <= 1e-9 && GmRequired >= 1e-9 && GmRequired <= 1e-2;

            rows = appendCandidate(rows, targetBwHz, R1, C1, C2, GmRequired, ...
                tf.fz, tf.fp, actual3dB, actualUGBW, actualPM, ...
                metrics.rawPhaseAtUGBW_deg, peakingDb, metrics.unityCrossingCount, ...
                bwErrorPct, stable, preferred, practical);
        end
    end
end

candidatesTable = struct2table(rows);
recommended = selectRecommendedCandidate(candidatesTable);
writetable(candidatesTable, fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_candidates.csv'));

recommendedParams = params;
recommendedParams.loopFilter = struct('R1', recommended.R1_ohm, ...
    'C1', recommended.C1_F, 'C2', recommended.C2_F);
recommendedParams.Gm = recommended.Gm_A_per_V;
recommendedTf = pll_transfer_functions(freqHz, recommendedParams);

plotOpenLoop(freqHz, recommendedTf.openLoopGain, fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_bode.png'));
plotClosedLoop(freqHz, recommendedTf.openLoopGain, fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_closed_loop.png'));
writeSummary(fullfile(resultsPath, 'find_10MHz_3db_loop_design_summary.txt'), ...
    params, targetBwHz, recommended);

fprintf('Recommended 10 MHz closed-loop 3-dB design:\n');
fprintf('R1=%.6g ohm C1=%.6g F C2=%.6g F Gm=%.6g A/V\n', ...
    recommended.R1_ohm, recommended.C1_F, recommended.C2_F, recommended.Gm_A_per_V);
fprintf('BW3dB=%.6g Hz UGBW=%.6g Hz PM=%.3f deg peak=%.3f dB\n', ...
    recommended.actual_3dB_BW_Hz, recommended.actual_UGBW_Hz, ...
    recommended.phase_margin_deg, recommended.closed_loop_peaking_dB);

function rows = appendCandidate(rows, targetBwHz, R1, C1, C2, Gm, fz, fp, ...
    actual3dB, actualUGBW, actualPM, rawPhase, peakingDb, unityCount, bwErrorPct, ...
    stable, preferred, practical)
row = struct();
row.target_3dB_BW_Hz = targetBwHz;
row.actual_3dB_BW_Hz = actual3dB;
row.actual_UGBW_Hz = actualUGBW;
row.phase_margin_deg = actualPM;
row.raw_phase_at_UGBW_deg = rawPhase;
row.closed_loop_peaking_dB = peakingDb;
row.R1_ohm = R1;
row.C1_F = C1;
row.C2_F = C2;
row.Gm_A_per_V = Gm;
row.fz_Hz = fz;
row.fp_Hz = fp;
row.unity_crossing_count = unityCount;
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

function recommended = selectRecommendedCandidate(candidatesTable)
inTolerance = candidatesTable.BW3dB_error_pct <= 10;
preferred = candidatesTable.preferred_candidate & candidatesTable.practical_values & inTolerance;
stable = candidatesTable.stable_candidate & candidatesTable.practical_values & inTolerance;

if any(preferred)
    selection = candidatesTable(preferred, :);
elseif any(stable)
    selection = candidatesTable(stable, :);
elseif any(candidatesTable.stable_candidate & candidatesTable.practical_values)
    selection = candidatesTable(candidatesTable.stable_candidate & candidatesTable.practical_values, :);
else
    selection = candidatesTable;
end

bwPenalty = selection.BW3dB_error_pct;
pmPenalty = max(0, 65 - selection.phase_margin_deg);
peakingPenalty = max(0, selection.closed_loop_peaking_dB);
capPenalty = max(0, log10(selection.C1_F/1e-9)).^2 + ...
    max(0, log10(selection.C2_F/1e-12)).^2;
gmPenalty = max(0, log10(selection.Gm_A_per_V/100e-6)).^2;
score = bwPenalty + 0.15*pmPenalty + 2*peakingPenalty + 0.2*capPenalty + 0.1*gmPenalty;
[~, bestIdx] = min(score);
recommended = selection(bestIdx, :);
end

function plotOpenLoop(freqHz, Hopen, outputPath)
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
tiledlayout(fig, 2, 1);
axMag = nexttile;
semilogx(axMag, freqHz, 20*log10(abs(Hopen)), 'k', 'LineWidth', 1.4);
formatAxes(axMag);
ylabel(axMag, 'Magnitude (dB)', 'Color', 'k');
title(axMag, 'Recommended 10 MHz 3-dB Design: Open-Loop Response', 'Color', 'k');
axPhase = nexttile;
semilogx(axPhase, freqHz, unwrap(angle(Hopen))*180/pi, 'k', 'LineWidth', 1.4);
formatAxes(axPhase);
xlabel(axPhase, 'Frequency (Hz)', 'Color', 'k');
ylabel(axPhase, 'Phase (deg)', 'Color', 'k');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function plotClosedLoop(freqHz, Hopen, outputPath)
HrefNorm = Hopen ./ (1 + Hopen);
fig = figure('Visible', 'off', 'Color', 'white');
cleanup = onCleanup(@() close(fig));
ax = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
semilogx(ax, freqHz, 20*log10(abs(HrefNorm)), 'k', 'LineWidth', 1.4);
formatAxes(ax);
xlabel(ax, 'Frequency (Hz)', 'Color', 'k');
ylabel(ax, 'Normalized Magnitude (dB)', 'Color', 'k');
title(ax, 'Recommended 10 MHz 3-dB Design: Href/N', 'Color', 'k');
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

function writeSummary(outputPath, params, targetBwHz, recommended)
summaryFile = fopen(outputPath, 'w');
if summaryFile < 0
    error('run_find_10MHz_3db_loop_design:SummaryOpenFailed', ...
        'Could not open loop-design summary file.');
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Find 10 MHz Closed-Loop 3-dB Loop Design\n');
fprintf(summaryFile, '========================================\n\n');
fprintf(summaryFile, 'Scope:\n');
fprintf(summaryFile, '- Total phase noise was not calculated.\n');
fprintf(summaryFile, '- Integrated jitter was not calculated.\n');
fprintf(summaryFile, '- Simulink was not used.\n\n');
fprintf(summaryFile, 'PLL Parameters:\n');
fprintf(summaryFile, 'Kvco_Hz_per_V = %.6g Hz/V\n', params.Kvco_Hz_per_V);
fprintf(summaryFile, 'Kvco_rad_per_s_per_V = %.6g rad/s/V\n', params.Kvco_rad_per_s_per_V);
fprintf(summaryFile, 'fref = %.6g Hz\n', params.fref);
fprintf(summaryFile, 'fout = %.6g Hz\n', params.fout);
fprintf(summaryFile, 'N = %.12g\n', params.N);
fprintf(summaryFile, 'KPD_double = %.6g V/rad\n', params.KPD_double);
fprintf(summaryFile, 'Cmaster = %.6g F\n', params.Cmaster);
fprintf(summaryFile, 'Cslave = %.6g F\n\n', params.Cslave);
fprintf(summaryFile, 'Conventions:\n');
fprintf(summaryFile, 'H_PD_double includes KPD_double.\n');
fprintf(summaryFile, 'Hopen = H_PD_double * Gm * Z_LF * Kvco_rad_per_s_per_V / (s*N).\n');
fprintf(summaryFile, 'Z_LF = (1 + s*R1*C1) / (s*(C1 + C2 + s*R1*C1*C2)).\n');
fprintf(summaryFile, 'Design target is closed-loop reference-path 3-dB BW, not UGBW.\n');
fprintf(summaryFile, 'UGBW is reported only as a diagnostic.\n\n');
fprintf(summaryFile, 'Target closed-loop 3-dB BW = %.6g Hz\n\n', targetBwHz);
fprintf(summaryFile, 'Recommended Design:\n');
fprintf(summaryFile, 'R1 = %.6g ohm\n', recommended.R1_ohm);
fprintf(summaryFile, 'C1 = %.6g F\n', recommended.C1_F);
fprintf(summaryFile, 'C2 = %.6g F\n', recommended.C2_F);
fprintf(summaryFile, 'Gm = %.6g A/V\n', recommended.Gm_A_per_V);
fprintf(summaryFile, 'fz = %.6g Hz\n', recommended.fz_Hz);
fprintf(summaryFile, 'fp = %.6g Hz\n', recommended.fp_Hz);
fprintf(summaryFile, 'actual closed-loop 3-dB BW = %.6g Hz\n', recommended.actual_3dB_BW_Hz);
fprintf(summaryFile, 'UGBW = %.6g Hz\n', recommended.actual_UGBW_Hz);
fprintf(summaryFile, 'phase margin = %.6g deg\n', recommended.phase_margin_deg);
fprintf(summaryFile, 'raw open-loop phase at UGBW = %.6g deg\n', recommended.raw_phase_at_UGBW_deg);
fprintf(summaryFile, 'closed-loop peaking = %.6g dB\n', recommended.closed_loop_peaking_dB);
fprintf(summaryFile, 'unity-gain crossings = %d\n', recommended.unity_crossing_count);
fprintf(summaryFile, 'BW error = %.6g %%\n', recommended.BW3dB_error_pct);
fprintf(summaryFile, 'acceptable PM > 45 deg = %s\n', yesNo(recommended.phase_margin_deg > 45));
fprintf(summaryFile, 'preferred PM > 60 deg = %s\n', yesNo(recommended.phase_margin_deg > 60));
fprintf(summaryFile, 'preferred peaking < 3 dB = %s\n', yesNo(recommended.closed_loop_peaking_dB < 3));
end

function textValue = yesNo(value)
if value
    textValue = 'yes';
else
    textValue = 'no';
end
end
