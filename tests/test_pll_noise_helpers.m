function tests = test_pll_noise_helpers
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projectRoot, 'src'));
testCase.TestData.ProjectRoot = projectRoot;
end

function testDbcHzRoundTrip(testCase)
inputNoise = [-140 -120 -100 -80];
sphi = dbchz_to_sphi(inputNoise);
verifyGreaterThanOrEqual(testCase, sphi, zeros(size(sphi)));
verifyEqual(testCase, sphi_to_dbchz(sphi), inputNoise, 'AbsTol', 1e-10);
verifyEqual(testCase, dbchz_to_sphi(-100), 2e-10, 'RelTol', 1e-12);
end

function testIntegrateJitterForFlatPsd(testCase)
freq = [1e3 2e3 3e3 4e3];
sphi = 2e-12 * ones(size(freq));
fout = 2.4e9;
rangeHz = [1e3 4e3];

[jitterSeconds, integratedPhaseVariance] = integrate_jitter(freq, sphi, fout, rangeHz);

expectedVariance = trapz(freq, sphi);
expectedJitter = sqrt(expectedVariance) / (2*pi*fout);
verifyEqual(testCase, integratedPhaseVariance, expectedVariance, 'RelTol', 1e-12);
verifyEqual(testCase, jitterSeconds, expectedJitter, 'RelTol', 1e-12);
end

function testTransferFunctionShapes(testCase)
freq = logspace(3, 8, 200);
params = struct();
params.N = 24;
params.fref = 250e6;
params.Gm = 1e-3;
params.Kvco_Hz_per_V = 80e6;
params.loopFilter.R1 = 10e3;
params.loopFilter.C1 = 1e-9;
params.loopFilter.C2 = 30e-12;
params.KPD_double = 39.5;
params.Cmaster = 100e-15;
params.Cslave = 40e-15;
params.SR_R = params.KPD_double*pi*params.fref;

tf = pll_transfer_functions(freq, params);

verifyGreaterThan(testCase, abs(tf.Href(1)), abs(tf.Href(end)));
verifyLessThan(testCase, abs(tf.Hvco(1)), abs(tf.Hvco(end)));
verifyGreaterThan(testCase, abs(tf.H_PD_double(1)), abs(tf.H_PD_double(end)));
verifyGreaterThan(testCase, abs(tf.Hdiv(1)), abs(tf.Hdiv(end)));
verifyTrue(testCase, all(isfinite(abs(tf.Hctrl))));
end

function testTransferFunctionShapesWithIsolation(testCase)
freq = logspace(4, 8, 200);
params = struct();
params.N = 80;
params.fref = 250e6;
params.Gm = 100e-6;
params.Kvco_Hz_per_V = 120e6;
params.loopFilter.R1 = 1e3;
params.loopFilter.C1 = 350e-12;
params.loopFilter.C2 = 3.77e-12;
params.loopFilter.Riso = 7.5e3;
params.loopFilter.Ciso = 0.5e-12;
params.SR_R = 30e9;
params.KPD_double = params.SR_R/(pi*params.fref);
params.Cmaster = 100e-15;
params.Cslave = 40e-15;

tf = pll_transfer_functions_with_isolation(freq, params);

verifyGreaterThan(testCase, abs(tf.Hrbuf(1)), abs(tf.Hrbuf(end)));
verifyLessThan(testCase, abs(tf.Hvco(1)), abs(tf.Hvco(end)));
verifyTrue(testCase, all(isfinite(abs(tf.ZtoVco))));
verifyEqual(testCase, tf.fiso, 1/(2*pi*params.loopFilter.Riso*params.loopFilter.Ciso), ...
    'RelTol', 1e-12);
end

function testCombinedOutputNoiseDividerRetimerComparison(testCase)
projectRoot = testCase.TestData.ProjectRoot;
dataPath = fullfile(projectRoot, 'data');
freq = logspace(4, 8, 401).';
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

withRetimer = calc_combined_output_phase_noise(params, freq, dataPath, ...
    fullfile(dataPath, 'DIV.csv'));
withoutRetimer = calc_combined_output_phase_noise(params, freq, dataPath, ...
    fullfile(dataPath, 'others', 'DIV_comparison', 'DIV_wo_retimer.csv'));

verifyTrue(testCase, all(isfinite(withRetimer.totalSphi)));
verifyTrue(testCase, all(isfinite(withoutRetimer.totalSphi)));
verifyGreaterThanOrEqual(testCase, withRetimer.totalSphi, zeros(size(withRetimer.totalSphi)));
verifyGreaterThanOrEqual(testCase, withoutRetimer.totalSphi, zeros(size(withoutRetimer.totalSphi)));
verifyLessThan(testCase, withRetimer.totalJitter40MSeconds, ...
    withoutRetimer.totalJitter40MSeconds);
end

function testOutputComparisonPlotStyleUsesReadableFontSizes(testCase)
style = output_comparison_plot_style();

verifyLessThanOrEqual(testCase, style.AxisFontSize, 14);
verifyLessThanOrEqual(testCase, style.LabelFontSize, 16);
verifyLessThanOrEqual(testCase, style.TitleFontSize, 16);
verifyLessThanOrEqual(testCase, style.LegendFontSize, 12);
verifyLessThanOrEqual(testCase, style.PaperLegendFontSize, 12);
end

function testOutputComparisonPlotStyleUsesLargeBuildFigureLegend(testCase)
style = output_comparison_plot_style();

verifyEqual(testCase, style.BoldLegendFontSize, 2.5 * style.LegendFontSize, 'AbsTol', 1e-12);
verifyGreaterThan(testCase, style.BoldAxisFontSize, style.AxisFontSize);
verifyGreaterThan(testCase, style.BoldLabelFontSize, style.LabelFontSize);
end

function testOutputComparisonPlotStyleUsesRequestedLegendAndColors(testCase)
style = output_comparison_plot_style();

verifyEqual(testCase, style.LegendLocation, 'northeast');
verifyEqual(testCase, style.PaperLegendLocation, 'northeast');
verifyEqual(testCase, style.WithRetimerLineStyle, '-');
verifyEqual(testCase, style.WithoutRetimerLineStyle, '-');
verifyEqual(testCase, style.WithRetimerColor, [0.00 0.45 0.74], 'AbsTol', 1e-12);
verifyEqual(testCase, style.WithoutRetimerColor, [1.00 0.00 0.00], 'AbsTol', 1e-12);
verifyEqual(testCase, style.Title, '');
end

function testResolveDividerComparisonCsvsFallsBackWhenRetimerFileIsEmpty(testCase)
projectRoot = testCase.TestData.ProjectRoot;
dataPath = fullfile(projectRoot, 'data');

[withPath, withoutPath, withSource, withoutSource] = resolve_divider_comparison_csvs(dataPath);

verifyEqual(testCase, withPath, fullfile(dataPath, 'others', 'DIV_comparison', 'DIV_wi_retimer.csv'));
verifyEqual(testCase, withoutPath, fullfile(dataPath, 'others', 'DIV_comparison', 'DIV_wo_retimer.csv'));
verifyEqual(testCase, withSource, 'div_comparison_with_retimer');
verifyEqual(testCase, withoutSource, 'div_comparison_without_retimer');
end

function testReadPhaseNoiseCsvLoadsRawDividerComparisonData(testCase)
projectRoot = testCase.TestData.ProjectRoot;
csvPath = fullfile(projectRoot, 'data', 'others', 'DIV_comparison', 'DIV_wo_retimer.csv');

[freqHz, noiseDbcPerHz] = read_phase_noise_csv(csvPath);

verifyEqual(testCase, freqHz(1), 1e4, 'RelTol', 1e-12);
verifyEqual(testCase, noiseDbcPerHz(1), -155.1460192143794, 'AbsTol', 1e-12);
verifyTrue(testCase, issorted(freqHz));
end

function testResolveComparisonOutputDirsCreatesDividerAndRbufFolders(testCase)
projectRoot = testCase.TestData.ProjectRoot;
outputRoot = fullfile(projectRoot, 'results', 'Output');

[dividerDir, rbufDir, vcoDir] = resolve_comparison_output_dirs(outputRoot);

verifyEqual(testCase, dividerDir, fullfile(outputRoot, 'divider'));
verifyEqual(testCase, rbufDir, fullfile(outputRoot, 'rbuf'));
verifyEqual(testCase, vcoDir, fullfile(outputRoot, 'vco'));
end

function testReadRbufFrequencyComparisonCsvParsesAllTraces(testCase)
projectRoot = testCase.TestData.ProjectRoot;
csvPath = fullfile(projectRoot, 'data', 'others', 'RBUF_frequency', 'RBUF_total.csv');

traces = read_rbuf_frequency_comparison_csv(csvPath);

verifyEqual(testCase, numel(traces), 5);
verifyEqual(testCase, traces(1).Label, '250 MHz');
verifyEqual(testCase, traces(end).Label, '40 MHz');
verifyEqual(testCase, traces(1).FreqHz(1), 1e4, 'RelTol', 1e-12);
verifyTrue(testCase, issorted(traces(1).FreqHz));
end

function testComputePlotLimitsCoversRbufTraceRange(testCase)
projectRoot = testCase.TestData.ProjectRoot;
csvPath = fullfile(projectRoot, 'data', 'others', 'RBUF_frequency', 'RBUF_total.csv');
traces = read_rbuf_frequency_comparison_csv(csvPath);

[xLim, yLim] = compute_trace_plot_limits(traces);

allX = vertcat(traces.FreqHz);
allY = vertcat(traces.NoiseDbcPerHz);
verifyEqual(testCase, xLim(1), min(allX), 'RelTol', 1e-12);
verifyEqual(testCase, xLim(2), max(allX), 'RelTol', 1e-12);
verifyLessThanOrEqual(testCase, yLim(1), min(allY));
verifyGreaterThanOrEqual(testCase, yLim(2), max(allY));
end

function testBuildReferencePaperVcoTraceUsesProvidedDigitizedData(testCase)
trace = build_reference_paper_vco_trace();

verifyEqual(testCase, trace.Label, 'Reference paper');
verifyEqual(testCase, numel(trace.FreqHz), 16);
verifyEqual(testCase, trace.FreqHz(1), 1e4, 'RelTol', 1e-12);
verifyEqual(testCase, trace.FreqHz(end), 4e7, 'RelTol', 1e-12);
verifyEqual(testCase, trace.NoiseDbcPerHz(1), -53.8, 'AbsTol', 1e-12);
verifyEqual(testCase, trace.NoiseDbcPerHz(end), -144.1, 'AbsTol', 1e-12);
end

function testResolveVcoNoiseTraceInterpolatesDigitizedMeasuredCurveToGrid(testCase)
projectRoot = testCase.TestData.ProjectRoot;
dataPath = fullfile(projectRoot, 'data');
freqGridHz = logspace(4, 8, 401).';

trace = resolve_vco_noise_trace(dataPath, 'digitized_measured', freqGridHz);

verifyEqual(testCase, trace.Label, 'Reference paper');
verifyEqual(testCase, numel(trace.FreqHz), numel(freqGridHz));
verifyEqual(testCase, trace.FreqHz(1), 1e4, 'RelTol', 1e-12);
verifyEqual(testCase, trace.FreqHz(end), 1e8, 'RelTol', 1e-12);
verifyTrue(testCase, all(isfinite(trace.NoiseDbcPerHz)));
end

function testResolveVcoNoiseTraceSupportsOldAndUpdatedModels(testCase)
projectRoot = testCase.TestData.ProjectRoot;
dataPath = fullfile(projectRoot, 'data');

updatedTrace = resolve_vco_noise_trace(dataPath, 'updated_model');
oldTrace = resolve_vco_noise_trace(dataPath, 'old_simplified');

verifyEqual(testCase, updatedTrace.CsvPath, fullfile(dataPath, 'VCO_new.csv'));
verifyEqual(testCase, oldTrace.CsvPath, fullfile(dataPath, 'VCO.csv'));
verifyEqual(testCase, oldTrace.Label, 'Old simplified model');
end

function testCombinedOutputPlotStyleUsesWideCanvas(testCase)
style = combined_output_plot_style();

verifyEqual(testCase, style.FigureUnits, 'inches');
verifyGreaterThan(testCase, style.FigurePosition(3), 12);
verifyGreaterThan(testCase, style.FigurePosition(4), 8);
end
