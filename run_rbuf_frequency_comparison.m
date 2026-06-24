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
[~, rbufOutputDir] = resolve_comparison_output_dirs(outputRoot);
if ~exist(rbufOutputDir, 'dir')
    mkdir(rbufOutputDir);
end

csvPath = fullfile(dataPath, 'others', 'RBUF_frequency', 'RBUF_total.csv');
traces = read_rbuf_frequency_comparison_csv(csvPath);

writeRbufComparisonCsv(fullfile(rbufOutputDir, 'rbuf_frequency_comparison.csv'), traces);
plotRbufComparison(fullfile(rbufOutputDir, 'rbuf_frequency_comparison.png'), traces, false);
plotRbufComparison(fullfile(rbufOutputDir, 'rbuf_frequency_comparison_zoomed_paper_style.png'), ...
    traces, true);
writeRbufSummary(fullfile(rbufOutputDir, 'rbuf_frequency_comparison_summary.txt'), csvPath, traces);

fprintf('RBUF frequency comparison complete.\n');
fprintf('Output folder: %s\n', rbufOutputDir);

function writeRbufComparisonCsv(outputPath, traces)
outputTable = table(traces(1).FreqHz, 'VariableNames', {'offset_Hz'});
for idx = 1:numel(traces)
    fieldName = matlab.lang.makeValidName(sprintf('phase_noise_%s_dBc_per_Hz', ...
        strrep(traces(idx).Label, ' ', '_')));
    outputTable.(fieldName) = traces(idx).NoiseDbcPerHz;
end
writetable(outputTable, outputPath);
end

function plotRbufComparison(outputPath, traces, paperStyle)
style = output_comparison_plot_style();
fig = figure('Visible', 'off', 'Color', 'white', 'Position', style.FigurePosition);
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', 'Box', 'on');
hold(axesHandle, 'on');
colors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56; 0.93 0.69 0.13];
[xLim, yLim] = compute_trace_plot_limits(traces);
for idx = 1:numel(traces)
    colorValue = colors(mod(idx - 1, size(colors, 1)) + 1, :);
    semilogx(axesHandle, traces(idx).FreqHz, traces(idx).NoiseDbcPerHz, ...
        'LineWidth', ternary(paperStyle, style.PaperLineWidth, style.LineWidth), ...
        'Color', colorValue, 'LineStyle', '-');
end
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
axesHandle.FontSize = ternary(paperStyle, style.BoldAxisFontSize, style.AxisFontSize);
xlim(axesHandle, xLim);
ylim(axesHandle, yLim);
xlabel(axesHandle, style.XLabel, 'Color', 'k', ...
    'FontSize', ternary(paperStyle, style.BoldLabelFontSize, style.LabelFontSize), ...
    'FontWeight', ternary(paperStyle, 'bold', 'normal'));
ylabel(axesHandle, style.YLabel, 'Color', 'k', ...
    'FontSize', ternary(paperStyle, style.BoldLabelFontSize, style.LabelFontSize), ...
    'FontWeight', ternary(paperStyle, 'bold', 'normal'));
axesHandle.YLabel.String = 'RBUF Phase Noise (dBc/Hz)';
legendHandle = legend(axesHandle, {traces.Label}, 'Location', style.LegendLocation, ...
    'Interpreter', 'none', ...
    'FontSize', ternary(paperStyle, style.BoldLegendFontSize, style.LegendFontSize), ...
    'FontWeight', ternary(paperStyle, 'bold', 'normal'));
configureLegend(legendHandle);
if paperStyle
    axesHandle.FontWeight = 'bold';
end
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function writeRbufSummary(summaryPath, csvPath, traces)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_rbuf_frequency_comparison:SummaryOpenFailed', ...
        'Could not open summary file: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));
fprintf(summaryFile, 'RBUF Frequency Comparison Summary\n');
fprintf(summaryFile, '===============================\n\n');
fprintf(summaryFile, 'Source CSV: %s\n', csvPath);
fprintf(summaryFile, 'Plot uses raw RBUF phase-noise CSV data without transfer-function shaping.\n\n');
fprintf(summaryFile, 'Curves included:\n');
for idx = 1:numel(traces)
    fprintf(summaryFile, '- %s\n', traces(idx).Label);
end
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
