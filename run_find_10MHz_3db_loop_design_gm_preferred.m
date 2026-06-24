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
gmHardMin = 50e-6;
gmPreferredMax = 500e-6;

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

freqHz = logspace(3, 10, 3001);
R1Candidates = [500 1e3 2e3 3e3 5e3 7.5e3 10e3 15e3 20e3];
fzCandidates = [200e3 300e3 500e3 700e3 1e6 1.5e6 2e6 3e6 5e6];
fpCandidates = [20e6 30e6 50e6 70e6 100e6 150e6 200e6 300e6];

rows = [];
for rIdx = 1:numel(R1Candidates)
    R1 = R1Candidates(rIdx);
    for zIdx = 1:numel(fzCandidates)
        fz = fzCandidates(zIdx);
        C1 = 1 / (2*pi*R1*fz);
        if C1 <= 0 || ~isfinite(C1)
            continue;
        end
        for pIdx = 1:numel(fpCandidates)
            fp = fpCandidates(pIdx);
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
            gmInPreferredRange = GmRequired >= gmHardMin && GmRequired <= gmPreferredMax;
            gmAboveHardMin = GmRequired >= gmHardMin;
            stable = isfinite(actualPM) && actualPM > 45 && peakingDb < 3;
            preferred = stable && actualPM > 60 && gmInPreferredRange && bwErrorPct <= 10;
            practical = C1 >= 1e-14 && C1 <= 10e-9 && C2 >= 1e-15 && C2 <= 1e-9;
            c2NotParasiticDominated = C2 >= 50e-15;

            rows = appendCandidate(rows, targetBwHz, R1, C1, C2, GmRequired, ...
                tf.fz, tf.fp, actual3dB, actualUGBW, actualPM, ...
                metrics.rawPhaseAtUGBW_deg, peakingDb, metrics.unityCrossingCount, ...
                bwErrorPct, stable, preferred, practical, gmAboveHardMin, ...
                gmInPreferredRange, c2NotParasiticDominated);
        end
    end
end

candidatesTable = struct2table(rows);
[recommended, foundHardMinSolution] = selectRecommendedCandidate(candidatesTable, ...
    gmHardMin, gmPreferredMax);
writetable(candidatesTable, fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_gm_preferred_candidates.csv'));

recommendedParams = params;
recommendedParams.loopFilter = struct('R1', recommended.R1_ohm, ...
    'C1', recommended.C1_F, 'C2', recommended.C2_F);
recommendedParams.Gm = recommended.Gm_A_per_V;
recommendedTf = pll_transfer_functions(freqHz, recommendedParams);

plotOpenLoop(freqHz, recommendedTf.openLoopGain, fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_gm_preferred_bode.png'));
plotClosedLoop(freqHz, recommendedTf.openLoopGain, fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_gm_preferred_closed_loop.png'));
writeSummary(fullfile(resultsPath, ...
    'find_10MHz_3db_loop_design_gm_preferred_summary.txt'), params, ...
    targetBwHz, gmHardMin, gmPreferredMax, recommended, foundHardMinSolution, candidatesTable);

fprintf('Recommended 10 MHz closed-loop 3-dB design with Gm preference:\n');
fprintf('R1=%.6g ohm C1=%.6g F C2=%.6g F Gm=%.6g A/V\n', ...
    recommended.R1_ohm, recommended.C1_F, recommended.C2_F, recommended.Gm_A_per_V);
fprintf('BW3dB=%.6g Hz UGBW=%.6g Hz PM=%.3f deg peak=%.3f dB hardMin=%d\n', ...
    recommended.actual_3dB_BW_Hz, recommended.actual_UGBW_Hz, ...
    recommended.phase_margin_deg, recommended.closed_loop_peaking_dB, foundHardMinSolution);

function rows = appendCandidate(rows, targetBwHz, R1, C1, C2, Gm, fz, fp, ...
    actual3dB, actualUGBW, actualPM, rawPhase, peakingDb, unityCount, bwErrorPct, ...
    stable, preferred, practical, gmAboveHardMin, gmInPreferredRange, c2NotParasiticDominated)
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
row.Gm_above_50uS = gmAboveHardMin;
row.Gm_between_50uS_and_500uS = gmInPreferredRange;
row.C2_at_least_50fF = c2NotParasiticDominated;
if isempty(rows)
    rows = row;
else
    rows(end + 1) = row;
end
end

function [recommended, foundHardMinSolution] = selectRecommendedCandidate(candidatesTable, gmHardMin, gmPreferredMax)
inTolerance = candidatesTable.BW3dB_error_pct <= 10;
hardMin = candidatesTable.Gm_A_per_V >= gmHardMin;
preferredGm = hardMin & candidatesTable.Gm_A_per_V <= gmPreferredMax;
preferred = candidatesTable.preferred_candidate & preferredGm & ...
    candidatesTable.practical_values & inTolerance;
stableHardMin = candidatesTable.stable_candidate & hardMin & ...
    candidatesTable.practical_values & inTolerance;

if any(preferred)
    selection = candidatesTable(preferred, :);
    foundHardMinSolution = true;
elseif any(stableHardMin)
    selection = candidatesTable(stableHardMin, :);
    foundHardMinSolution = true;
elseif any(hardMin)
    selection = candidatesTable(hardMin, :);
    foundHardMinSolution = true;
else
    selection = candidatesTable;
    foundHardMinSolution = false;
end

bwPenalty = selection.BW3dB_error_pct;
gmLowPenalty = max(0, log10(gmHardMin ./ selection.Gm_A_per_V)).^2 * 100;
gmHighPenalty = max(0, log10(selection.Gm_A_per_V ./ gmPreferredMax)).^2 * 10;
pmPenalty = max(0, 60 - selection.phase_margin_deg);
peakingPenalty = max(0, selection.closed_loop_peaking_dB);
c2Penalty = max(0, log10(50e-15 ./ selection.C2_F)).^2;
c1Penalty = max(0, log10(selection.C1_F ./ 2e-9)).^2;
score = bwPenalty + gmLowPenalty + gmHighPenalty + 0.2*pmPenalty + ...
    2*peakingPenalty + 0.5*c2Penalty + 0.2*c1Penalty;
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
title(axMag, 'Gm-Preferred 10 MHz 3-dB Design: Open-Loop Response', 'Color', 'k');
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
title(ax, 'Gm-Preferred 10 MHz 3-dB Design: Href/N', 'Color', 'k');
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

function writeSummary(outputPath, params, targetBwHz, gmHardMin, gmPreferredMax, ...
    recommended, foundHardMinSolution, candidatesTable)
summaryFile = fopen(outputPath, 'w');
if summaryFile < 0
    error('run_find_10MHz_3db_loop_design_gm_preferred:SummaryOpenFailed', ...
        'Could not open Gm-preferred loop-design summary file.');
end
cleanup = onCleanup(@() fclose(summaryFile));

validHardMin = candidatesTable.Gm_A_per_V >= gmHardMin & ...
    candidatesTable.BW3dB_error_pct <= 10 & ...
    candidatesTable.phase_margin_deg > 45 & ...
    candidatesTable.closed_loop_peaking_dB < 3;

fprintf(summaryFile, 'Find 10 MHz Closed-Loop 3-dB Loop Design with Gm Preference\n');
fprintf(summaryFile, '==========================================================\n\n');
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
fprintf(summaryFile, 'Target closed-loop 3-dB BW = %.6g Hz\n', targetBwHz);
fprintf(summaryFile, 'Gm hard minimum = %.6g A/V\n', gmHardMin);
fprintf(summaryFile, 'Gm preferred range = %.6g A/V to %.6g A/V\n', gmHardMin, gmPreferredMax);
fprintf(summaryFile, 'Valid candidates meeting hard Gm, BW, PM, and peaking constraints = %d\n', ...
    nnz(validHardMin));
if ~foundHardMinSolution
    fprintf(summaryFile, 'No candidate with Gm >= %.6g A/V was found; closest alternatives are reported.\n', gmHardMin);
end
fprintf(summaryFile, '\nConventions:\n');
fprintf(summaryFile, 'H_PD_double includes KPD_double.\n');
fprintf(summaryFile, 'Hopen = H_PD_double * Gm * Z_LF * Kvco_rad_per_s_per_V / (s*N).\n');
fprintf(summaryFile, 'Z_LF = (1 + s*R1*C1) / (s*(C1 + C2 + s*R1*C1*C2)).\n');
fprintf(summaryFile, 'Design target is closed-loop reference-path 3-dB BW, not UGBW.\n');
fprintf(summaryFile, 'UGBW is reported only as a diagnostic.\n\n');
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
fprintf(summaryFile, 'Gm >= hard minimum = %s\n', yesNo(recommended.Gm_A_per_V >= gmHardMin));
fprintf(summaryFile, 'Gm within preferred range = %s\n', ...
    yesNo(recommended.Gm_A_per_V >= gmHardMin && recommended.Gm_A_per_V <= gmPreferredMax));
fprintf(summaryFile, 'PM > 45 deg = %s\n', yesNo(recommended.phase_margin_deg > 45));
fprintf(summaryFile, 'PM > 60 deg = %s\n', yesNo(recommended.phase_margin_deg > 60));
fprintf(summaryFile, 'peaking < 3 dB = %s\n', yesNo(recommended.closed_loop_peaking_dB < 3));
fprintf(summaryFile, 'C2 >= 50 fF = %s\n', yesNo(recommended.C2_F >= 50e-15));
end

function textValue = yesNo(value)
if value
    textValue = 'yes';
else
    textValue = 'no';
end
end
