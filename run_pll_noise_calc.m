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
params.fout = 20e9;
params.fref = 250e6;
params.N = params.fout / params.fref;
params.Gm = 100e-6;
params.Kvco_Hz_per_V = 120e6;
params.SR_R = 30e9;
params.KPD_double = params.SR_R / (pi*params.fref);
params.Cmaster = 100e-15;
params.Cslave = 40e-15;
params.loopFilter = struct('R1', 1e3, 'C1', 350e-12, 'C2', 3.77e-12);
params.integrationRangeHz = [10e3 40e6];

freqHz = logspace(4, 8, 1001);

assert(abs(params.N - params.fout / params.fref) < 1e-12, 'N must equal fout/fref.');
assert(params.integrationRangeHz(1) >= freqHz(1) && params.integrationRangeHz(2) <= freqHz(end), ...
    'Integration range must be inside frequency vector.');

tf = pll_transfer_functions(freqHz, params);

% Built-in example input noise models. Phase quantities are rad^2/Hz after conversion.
referenceNoiseDbcHz = -145 - 10*log10(freqHz / 1e3);
pdNoiseDbcHz = -155 * ones(size(freqHz));
dividerNoiseDbcHz = -150 * ones(size(freqHz));
vcoNoiseDbcHz = -85 - 30*log10(freqHz / 1e3);
controlVoltageNoiseV2Hz = (20e-9).^2 .* (1e3 ./ freqHz) + (2e-9).^2;

contributors = struct();
contributors.Reference = abs(tf.Href).^2 .* dbchz_to_sphi(referenceNoiseDbcHz);
contributors.PD = abs(tf.Hpd).^2 .* dbchz_to_sphi(pdNoiseDbcHz);
contributors.Divider = abs(tf.Hdiv).^2 .* dbchz_to_sphi(dividerNoiseDbcHz);
contributors.VCO = abs(tf.Hvco).^2 .* dbchz_to_sphi(vcoNoiseDbcHz);
contributors.ControlVoltage = abs(tf.Hctrl).^2 .* controlVoltageNoiseV2Hz;

contributorNames = fieldnames(contributors);
totalSphi = zeros(size(freqHz));
for idx = 1:numel(contributorNames)
    current = contributors.(contributorNames{idx});
    assert(all(isfinite(current)) && all(current >= 0), ...
        'Contributor PSD %s must be finite and non-negative.', contributorNames{idx});
    totalSphi = totalSphi + current;
end
assert(all(isfinite(totalSphi)) && all(totalSphi >= 0), 'Total PSD must be finite and non-negative.');

contributorNoiseDbcHz = struct();
contributorJitterSeconds = struct();
for idx = 1:numel(contributorNames)
    name = contributorNames{idx};
    contributorNoiseDbcHz.(name) = sphi_to_dbchz(contributors.(name));
    [contributorJitterSeconds.(name), ~] = integrate_jitter( ...
        freqHz, contributors.(name), params.fout, params.integrationRangeHz);
end

totalNoiseDbcHz = sphi_to_dbchz(totalSphi);
[totalJitterSeconds, integratedPhaseVariance] = integrate_jitter( ...
    freqHz, totalSphi, params.fout, params.integrationRangeHz);
totalJitterFs = totalJitterSeconds * 1e15;

minContributorSphi = inf(size(totalSphi));
for idx = 1:numel(contributorNames)
    minContributorSphi = min(minContributorSphi, contributors.(contributorNames{idx}));
end
assert(all(totalSphi >= minContributorSphi), 'Total phase noise is below an individual contributor.');
assert(abs(tf.Href(1)) > abs(tf.Href(end)), 'Reference path should be low-pass shaped.');
assert(abs(tf.Hvco(1)) < abs(tf.Hvco(end)), 'VCO path should be high-pass shaped.');
assert(totalJitterSeconds > 0, 'Jitter must be positive.');

resultTable = table(freqHz(:), referenceNoiseDbcHz(:), pdNoiseDbcHz(:), dividerNoiseDbcHz(:), ...
    vcoNoiseDbcHz(:), contributorNoiseDbcHz.Reference(:), contributorNoiseDbcHz.PD(:), ...
    contributorNoiseDbcHz.Divider(:), contributorNoiseDbcHz.VCO(:), ...
    contributorNoiseDbcHz.ControlVoltage(:), totalNoiseDbcHz(:), totalSphi(:), ...
    'VariableNames', {'offset_Hz', 'input_ref_dBc_per_Hz', 'input_pd_dBc_per_Hz', ...
    'input_divider_dBc_per_Hz', 'input_vco_dBc_per_Hz', 'out_ref_dBc_per_Hz', ...
    'out_pd_dBc_per_Hz', 'out_divider_dBc_per_Hz', 'out_vco_dBc_per_Hz', ...
    'out_control_voltage_dBc_per_Hz', 'out_total_dBc_per_Hz', 'out_total_rad2_per_Hz'});
writetable(resultTable, fullfile(resultsPath, 'pll_noise_result.csv'));

plot_phase_noise(freqHz, contributorNoiseDbcHz, totalNoiseDbcHz, ...
    fullfile(resultsPath, 'pll_output_phase_noise.png'));

summaryPath = fullfile(resultsPath, 'pll_noise_summary.txt');
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_pll_noise_calc:SummaryOpenFailed', 'Could not open summary file for writing.');
end
cleanupSummary = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'PLL Phase Noise and Jitter Summary\n');
fprintf(summaryFile, '==================================\n\n');
fprintf(summaryFile, 'Assumptions:\n');
fprintf(summaryFile, '- Built-in example phase-noise data; no external CSV files loaded.\n');
fprintf(summaryFile, '- Parameter set follows the Zhao-style 20-GHz phase-domain PLL model used in this project.\n');
fprintf(summaryFile, '- Continuous-time linear charge-pump PLL model; Simulink not used.\n');
fprintf(summaryFile, '- Phase noise is single-sideband dBc/Hz; phase PSD is rad^2/Hz.\n\n');
fprintf(summaryFile, 'PLL Parameters:\n');
fprintf(summaryFile, 'fout = %.6g Hz\n', params.fout);
fprintf(summaryFile, 'fref = %.6g Hz\n', params.fref);
fprintf(summaryFile, 'N = %.12g\n', params.N);
fprintf(summaryFile, 'Gm = %.6g A/V\n', params.Gm);
fprintf(summaryFile, 'KPD_double = %.6g V/rad\n', params.KPD_double);
fprintf(summaryFile, 'SR_R = %.6g V/s\n', params.SR_R);
fprintf(summaryFile, 'Kvco = %.6g Hz/V = %.6g rad/s/V\n', ...
    params.Kvco_Hz_per_V, tf.Kvco_rad_per_sec_per_V);
fprintf(summaryFile, 'Loop filter R1 = %.6g ohm, C1 = %.6g F, C2 = %.6g F\n', ...
    params.loopFilter.R1, params.loopFilter.C1, params.loopFilter.C2);
fprintf(summaryFile, 'Integration range = %.6g Hz to %.6g Hz\n\n', ...
    params.integrationRangeHz(1), params.integrationRangeHz(2));
fprintf(summaryFile, 'Integrated phase variance = %.6e rad^2\n', integratedPhaseVariance);
fprintf(summaryFile, 'Total RMS jitter = %.6e s = %.3f fs\n\n', totalJitterSeconds, totalJitterFs);
fprintf(summaryFile, 'Contributor RMS jitter:\n');
for idx = 1:numel(contributorNames)
    name = contributorNames{idx};
    jitterSeconds = contributorJitterSeconds.(name);
    fprintf(summaryFile, '- %s: %.6e s = %.3f fs\n', name, jitterSeconds, jitterSeconds * 1e15);
end

fprintf('Total RMS jitter: %.6e s (%.3f fs)\n', totalJitterSeconds, totalJitterFs);
fprintf('Results written under: %s\n', resultsPath);
