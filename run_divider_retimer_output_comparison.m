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
[dividerOutputDir, ~] = resolve_comparison_output_dirs(outputRoot);
if ~exist(dividerOutputDir, 'dir')
    mkdir(dividerOutputDir);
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
[withRetimerCsvPath, withoutRetimerCsvPath, withRetimerSource, withoutRetimerSource] = ...
    resolve_divider_comparison_csvs(dataPath);
[withRetimerFreqHz, withRetimerNoiseDbcPerHz] = read_phase_noise_csv(withRetimerCsvPath);
[withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz] = read_phase_noise_csv(withoutRetimerCsvPath);
withRetimer = calc_combined_output_phase_noise(params, freqHz, dataPath, ...
    withRetimerCsvPath);
withoutRetimer = calc_combined_output_phase_noise(params, freqHz, dataPath, ...
    withoutRetimerCsvPath);

writeComparisonCsv(fullfile(outputRoot, ...
    'divider', 'divider_retimer_output_phase_noise_comparison.csv'), ...
    withRetimerFreqHz, withRetimerNoiseDbcPerHz, withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz);
plotComparison(fullfile(outputRoot, ...
    'divider', 'divider_retimer_output_phase_noise_comparison.png'), ...
    withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
    withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz, false, false);
plotComparison(fullfile(outputRoot, ...
    'divider', 'divider_retimer_output_phase_noise_comparison_bold.png'), ...
    withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
    withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz, false, true);
plotComparison(fullfile(outputRoot, ...
    'divider', 'divider_retimer_output_phase_noise_comparison_zoomed_paper_style.png'), ...
    withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
    withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz, true, true);
writeComparisonSummary(fullfile(outputRoot, ...
    'divider', 'divider_retimer_output_phase_noise_comparison_summary.txt'), ...
    withRetimer, withoutRetimer, withRetimerSource, withoutRetimerSource);

fprintf('Divider retimer output comparison complete.\n');
fprintf('Output folder: %s\n', dividerOutputDir);
fprintf('With retimer total output jitter 10 kHz to 40 MHz: %.6e s (%.3f fs)\n', ...
    withRetimer.totalJitter40MSeconds, withRetimer.totalJitter40MFs);
fprintf('Without retimer total output jitter 10 kHz to 40 MHz: %.6e s (%.3f fs)\n', ...
    withoutRetimer.totalJitter40MSeconds, withoutRetimer.totalJitter40MFs);

function writeComparisonCsv(outputPath, withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
    withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz)
if isequal(withRetimerFreqHz, withoutRetimerFreqHz)
    outputTable = table(withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
        withoutRetimerNoiseDbcPerHz, 'VariableNames', ...
        {'offset_Hz', 'with_retimer_phase_noise_dBc_per_Hz', ...
        'without_retimer_phase_noise_dBc_per_Hz'});
else
    rowCount = max(numel(withRetimerFreqHz), numel(withoutRetimerFreqHz));
    outputTable = table(withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
        'VariableNames', {'with_retimer_offset_Hz', 'with_retimer_phase_noise_dBc_per_Hz'});
    if height(outputTable) < rowCount
        outputTable{rowCount, :} = NaN;
    end
    outputTable.without_retimer_offset_Hz = [withoutRetimerFreqHz; ...
        NaN(rowCount - numel(withoutRetimerFreqHz), 1)];
    outputTable.without_retimer_phase_noise_dBc_per_Hz = [withoutRetimerNoiseDbcPerHz; ...
        NaN(rowCount - numel(withoutRetimerNoiseDbcPerHz), 1)];
end
writetable(outputTable, outputPath);
end

function plotComparison(outputPath, withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
    withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz, paperStyle, boldStyle)
style = output_comparison_plot_style();
fig = figure('Visible', 'off', 'Color', 'white', 'Position', style.FigurePosition);
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
    'Box', 'on');
hold(axesHandle, 'on');
semilogx(axesHandle, withRetimerFreqHz, withRetimerNoiseDbcPerHz, ...
    'LineWidth', ternary(boldStyle, style.BoldLineWidth, ternary(paperStyle, style.PaperLineWidth, style.LineWidth)), ...
    'Color', style.WithRetimerColor, 'LineStyle', style.WithRetimerLineStyle);
semilogx(axesHandle, withoutRetimerFreqHz, withoutRetimerNoiseDbcPerHz, ...
    'LineWidth', ternary(boldStyle, style.BoldLineWidth, ternary(paperStyle, style.PaperLineWidth, style.LineWidth)), ...
    'Color', style.WithoutRetimerColor, 'LineStyle', style.WithoutRetimerLineStyle);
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
axesHandle.FontSize = ternary(boldStyle, style.BoldAxisFontSize, style.AxisFontSize);
if paperStyle
    ylim(axesHandle, style.YLim);
    xlabel(axesHandle, style.XLabel, 'Color', 'k', ...
        'FontSize', ternary(boldStyle, style.BoldLabelFontSize, style.LabelFontSize), 'FontWeight', 'bold');
    ylabel(axesHandle, style.YLabel, 'Color', 'k', ...
        'FontSize', ternary(boldStyle, style.BoldLabelFontSize, style.LabelFontSize), 'FontWeight', 'bold');
    legendHandle = legend(axesHandle, ...
        {style.WithRetimerLabel, style.WithoutRetimerLabel}, ...
        'Location', style.PaperLegendLocation, 'Interpreter', 'none', ...
        'FontSize', ternary(boldStyle, style.BoldLegendFontSize, style.PaperLegendFontSize), 'FontWeight', 'bold');
    axesHandle.FontWeight = 'bold';
else
    xlabel(axesHandle, style.XLabel, 'Color', 'k', ...
        'FontSize', ternary(boldStyle, style.BoldLabelFontSize, style.LabelFontSize), ...
        'FontWeight', ternary(boldStyle, 'bold', 'normal'));
    ylabel(axesHandle, style.YLabel, 'Color', 'k', ...
        'FontSize', ternary(boldStyle, style.BoldLabelFontSize, style.LabelFontSize), ...
        'FontWeight', ternary(boldStyle, 'bold', 'normal'));
    if ~isempty(style.Title)
        title(axesHandle, style.Title, 'Color', 'k', ...
            'FontSize', ternary(boldStyle, style.BoldTitleFontSize, style.TitleFontSize), ...
            'FontWeight', ternary(boldStyle, 'bold', 'normal'));
    end
    legendHandle = legend(axesHandle, ...
        {style.WithRetimerLabel, style.WithoutRetimerLabel}, ...
        'Location', style.LegendLocation, 'Interpreter', 'none', ...
        'FontSize', ternary(boldStyle, style.BoldLegendFontSize, style.LegendFontSize), ...
        'FontWeight', ternary(boldStyle, 'bold', 'normal'));
    if boldStyle
        axesHandle.FontWeight = 'bold';
    end
end
configureLegend(legendHandle);
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function writeComparisonSummary(summaryPath, withRetimer, withoutRetimer, withRetimerSource, withoutRetimerSource)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_divider_retimer_output_comparison:SummaryOpenFailed', ...
        'Could not open summary file: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));

fprintf(summaryFile, 'Divider Retimer Output Phase Noise Comparison Summary\n');
fprintf(summaryFile, '===================================================\n\n');
fprintf(summaryFile, 'fout = %.6g Hz\n', withRetimer.foutHz);
fprintf(summaryFile, 'Integration range: 10 kHz to 40 MHz\n\n');
fprintf(summaryFile, 'With retimer divider CSV: %s\n', withRetimer.dividerCsvPath);
fprintf(summaryFile, 'Without retimer divider CSV: %s\n\n', withoutRetimer.dividerCsvPath);
fprintf(summaryFile, 'With retimer source selection: %s\n', withRetimerSource);
fprintf(summaryFile, 'Without retimer source selection: %s\n\n', withoutRetimerSource);
fprintf(summaryFile, 'Plot uses raw divider phase-noise CSV data without transfer-function shaping.\n');
fprintf(summaryFile, 'Jitter is integrated from total output phase noise after transfer-function shaping.\n\n');
fprintf(summaryFile, 'With retimer total output jitter = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    withRetimer.totalJitter40MSeconds, withRetimer.totalJitter40MFs, ...
    withRetimer.totalPhaseVariance40M);
fprintf(summaryFile, 'Without retimer total output jitter = %.6e s = %.3f fs, variance %.6e rad^2\n', ...
    withoutRetimer.totalJitter40MSeconds, withoutRetimer.totalJitter40MFs, ...
    withoutRetimer.totalPhaseVariance40M);
fprintf(summaryFile, 'Jitter increase without retimer = %.6e s = %.3f fs\n', ...
    withoutRetimer.totalJitter40MSeconds - withRetimer.totalJitter40MSeconds, ...
    withoutRetimer.totalJitter40MFs - withRetimer.totalJitter40MFs);
end

function configureLegend(legendHandle)
legendHandle.Color = 'white';
legendHandle.TextColor = 'black';
legendHandle.EdgeColor = [0.35 0.35 0.35];
legendHandle.LineWidth = 1.00;
end

function value = ternary(condition, trueValue, falseValue)
if condition
    value = trueValue;
else
    value = falseValue;
end
end
