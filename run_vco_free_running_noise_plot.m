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
[~, ~, vcoOutputDir] = resolve_comparison_output_dirs(outputRoot);
if ~exist(vcoOutputDir, 'dir')
    mkdir(vcoOutputDir);
end

trace = resolve_vco_noise_trace(dataPath, 'updated_model');
paperTrace = resolve_vco_noise_trace(dataPath, 'digitized_measured', trace.FreqHz);
csvPath = trace.CsvPath;

writeVcoCsv(fullfile(vcoOutputDir, 'vco_free_running_phase_noise.csv'), trace, paperTrace);
plotVco(fullfile(vcoOutputDir, 'vco_free_running_phase_noise.png'), trace, paperTrace, false);
plotVco(fullfile(vcoOutputDir, 'vco_free_running_phase_noise_bold.png'), trace, paperTrace, true);
writeVcoSummary(fullfile(vcoOutputDir, 'vco_free_running_phase_noise_summary.txt'), csvPath, trace, paperTrace);

fprintf('VCO free-running noise plot complete.\n');
fprintf('Output folder: %s\n', vcoOutputDir);

function writeVcoCsv(outputPath, trace, paperTrace)
rowCount = max(numel(trace.FreqHz), numel(paperTrace.FreqHz));
outputTable = table();
outputTable.vco_free_running_offset_Hz = padColumn(trace.FreqHz, rowCount);
outputTable.vco_free_running_phase_noise_dBc_per_Hz = padColumn(trace.NoiseDbcPerHz, rowCount);
outputTable.reference_paper_offset_Hz = padColumn(paperTrace.FreqHz, rowCount);
outputTable.reference_paper_phase_noise_dBc_per_Hz = padColumn(paperTrace.NoiseDbcPerHz, rowCount);
writetable(outputTable, outputPath);
end

function plotVco(outputPath, trace, paperTrace, boldStyle)
style = output_comparison_plot_style();
fig = figure('Visible', 'off', 'Color', 'white', 'Position', style.FigurePosition);
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black', 'Box', 'on');
hold(axesHandle, 'on');
[xLim, yLim] = compute_trace_plot_limits([trace, paperTrace]);
traceHandle = semilogx(axesHandle, trace.FreqHz, trace.NoiseDbcPerHz, ...
    'LineWidth', ternary(boldStyle, style.BoldLineWidth, style.LineWidth), ...
    'Color', [0.95 0.04 0.04], 'LineStyle', '-');
paperHandle = semilogx(axesHandle, paperTrace.FreqHz, paperTrace.NoiseDbcPerHz, ...
    'LineWidth', ternary(boldStyle, style.BoldLineWidth, style.LineWidth), ...
    'Color', [0.00 0.45 0.74], 'LineStyle', '-');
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
xlim(axesHandle, xLim);
ylim(axesHandle, yLim);
xlabel(axesHandle, style.XLabel, 'Color', 'k', ...
    'FontSize', ternary(boldStyle, style.BoldLabelFontSize, style.LabelFontSize), ...
    'FontWeight', ternary(boldStyle, 'bold', 'normal'));
ylabel(axesHandle, 'VCO Phase Noise (dBc/Hz)', 'Color', 'k', ...
    'FontSize', ternary(boldStyle, style.BoldLabelFontSize, style.LabelFontSize), ...
    'FontWeight', ternary(boldStyle, 'bold', 'normal'));
legendHandle = legend(axesHandle, [traceHandle, paperHandle], {trace.Label, paperTrace.Label}, ...
    'Location', style.LegendLocation, ...
    'Interpreter', 'none', 'FontSize', ternary(boldStyle, style.BoldLegendFontSize, style.LegendFontSize), ...
    'FontWeight', ternary(boldStyle, 'bold', 'normal'));
configureLegend(legendHandle);
if boldStyle
    axesHandle.FontWeight = 'bold';
end
set(axesHandle, 'XScale', 'log', 'Color', 'white');
exportgraphics(fig, outputPath, 'Resolution', 180, 'BackgroundColor', 'white');
end

function writeVcoSummary(summaryPath, csvPath, trace, paperTrace)
summaryFile = fopen(summaryPath, 'w');
if summaryFile < 0
    error('run_vco_free_running_noise_plot:SummaryOpenFailed', ...
        'Could not open summary file: %s', summaryPath);
end
cleanup = onCleanup(@() fclose(summaryFile));
fprintf(summaryFile, 'VCO Free-Running Noise Summary\n');
fprintf(summaryFile, '=============================\n\n');
fprintf(summaryFile, 'Source CSV: %s\n', csvPath);
fprintf(summaryFile, 'Plot uses updated modeled VCO phase noise from VCO_new.csv.\n');
fprintf(summaryFile, 'Offset range: %.6g Hz to %.6g Hz\n', trace.FreqHz(1), trace.FreqHz(end));
fprintf(summaryFile, ['Reference paper trace uses the provided 16 digitized points, ' ...
    'interpolated linearly in dBc/Hz versus log10(offset frequency) onto the existing grid.\n']);
fprintf(summaryFile, 'Reference paper trace: %d grid points from %.6g Hz to %.6g Hz\n', ...
    numel(paperTrace.FreqHz), paperTrace.FreqHz(1), paperTrace.FreqHz(end));
fprintf(summaryFile, 'Old simplified model remains available via mode: old_simplified\n');
end

function values = padColumn(valuesIn, rowCount)
values = [valuesIn(:); NaN(rowCount - numel(valuesIn), 1)];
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
