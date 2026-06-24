function [Gm_required, actual_UGBW_Hz, actual_PM_deg, actual_3db_BW_Hz, ...
    closed_loop_peaking_dB] = gm_for_target_3db_bw(f, params, R1, C1, C2, target_3db_bw_Hz)
%GM_FOR_TARGET_3DB_BW Solve Gm for a target closed-loop 3 dB bandwidth.
arguments
    f (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    params struct
    R1 (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
    C1 (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
    C2 (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
    target_3db_bw_Hz (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
end

gmCandidates = logspace(-9, -2, 121);
candidateRows = struct([]);

for idx = 1:numel(gmCandidates)
    trialParams = params;
    trialParams.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
    trialParams.Gm = gmCandidates(idx);
    tf = pll_transfer_functions(f, trialParams);
    metrics = calc_loop_metrics(f, tf.openLoopGain);

    row = struct();
    row.Gm = gmCandidates(idx);
    row.UGBW_Hz = metrics.UGBW_Hz;
    row.PM_deg = metrics.phaseMargin_deg;
    row.BW3dB_Hz = metrics.closedLoop3dB_Hz;
    row.peaking_dB = metrics.closedLoopPeakMagnitude_dB;
    row.stable = isfinite(metrics.phaseMargin_deg) && metrics.phaseMargin_deg > 45 && ...
        isfinite(metrics.closedLoopPeakMagnitude_dB) && metrics.closedLoopPeakMagnitude_dB < 3;
    row.bwErrorPct = abs(metrics.closedLoop3dB_Hz - target_3db_bw_Hz) / target_3db_bw_Hz * 100;
    if isempty(candidateRows)
        candidateRows = row;
    else
        candidateRows(end + 1) = row; %#ok<AGROW>
    end
end

stableMask = [candidateRows.stable];
if any(stableMask)
    selectionRows = candidateRows(stableMask);
else
    selectionRows = candidateRows;
end

bwError = [selectionRows.bwErrorPct];
pmPenalty = max(0, 60 - [selectionRows.PM_deg]);
peakingPenalty = max(0, [selectionRows.peaking_dB] - 1);
score = bwError + 0.2*pmPenalty + 2*peakingPenalty;
[~, bestIdx] = min(score);
bestRow = selectionRows(bestIdx);

refinedCandidates = refineGmCandidates(bestRow.Gm);
for idx = 1:numel(refinedCandidates)
    trialParams = params;
    trialParams.loopFilter = struct('R1', R1, 'C1', C1, 'C2', C2);
    trialParams.Gm = refinedCandidates(idx);
    tf = pll_transfer_functions(f, trialParams);
    metrics = calc_loop_metrics(f, tf.openLoopGain);

    row = struct();
    row.Gm = refinedCandidates(idx);
    row.UGBW_Hz = metrics.UGBW_Hz;
    row.PM_deg = metrics.phaseMargin_deg;
    row.BW3dB_Hz = metrics.closedLoop3dB_Hz;
    row.peaking_dB = metrics.closedLoopPeakMagnitude_dB;
    row.stable = isfinite(metrics.phaseMargin_deg) && metrics.phaseMargin_deg > 45 && ...
        isfinite(metrics.closedLoopPeakMagnitude_dB) && metrics.closedLoopPeakMagnitude_dB < 3;
    row.bwErrorPct = abs(metrics.closedLoop3dB_Hz - target_3db_bw_Hz) / target_3db_bw_Hz * 100;
    candidateRows(end + 1) = row; %#ok<AGROW>
end

stableMask = [candidateRows.stable];
if any(stableMask)
    selectionRows = candidateRows(stableMask);
else
    selectionRows = candidateRows;
end

bwError = [selectionRows.bwErrorPct];
pmPenalty = max(0, 60 - [selectionRows.PM_deg]);
peakingPenalty = max(0, [selectionRows.peaking_dB] - 1);
score = bwError + 0.2*pmPenalty + 2*peakingPenalty;
[~, bestIdx] = min(score);
bestRow = selectionRows(bestIdx);

Gm_required = bestRow.Gm;
actual_UGBW_Hz = bestRow.UGBW_Hz;
actual_PM_deg = bestRow.PM_deg;
actual_3db_BW_Hz = bestRow.BW3dB_Hz;
closed_loop_peaking_dB = bestRow.peaking_dB;
end

function refinedCandidates = refineGmCandidates(centerGm)
lowerGm = max(1e-9, centerGm / 10^(0.08));
upperGm = min(1e-2, centerGm * 10^(0.08));
refinedCandidates = logspace(log10(lowerGm), log10(upperGm), 41);
end
