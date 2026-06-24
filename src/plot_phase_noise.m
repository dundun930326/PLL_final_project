function plot_phase_noise(freqHz, contributorNoiseDbcHz, totalNoiseDbcHz, outputPath)
%PLOT_PHASE_NOISE Save output phase-noise plot to a PNG file.
arguments
    freqHz (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    contributorNoiseDbcHz struct
    totalNoiseDbcHz (1,:) double {mustBeReal, mustBeFinite}
    outputPath (1,:) char
end

fig = figure('Visible', 'off', 'Color', 'w');
cleanup = onCleanup(@() close(fig));
axesHandle = axes(fig);
hold(axesHandle, 'on');
grid(axesHandle, 'on');

names = fieldnames(contributorNoiseDbcHz);
for idx = 1:numel(names)
    semilogx(axesHandle, freqHz, contributorNoiseDbcHz.(names{idx}), 'LineWidth', 1.1);
end
semilogx(axesHandle, freqHz, totalNoiseDbcHz, 'k', 'LineWidth', 2.0);

xlabel(axesHandle, 'Offset frequency (Hz)');
ylabel(axesHandle, 'Output phase noise (dBc/Hz)');
title(axesHandle, 'PLL Output Phase Noise');
legend(axesHandle, [names; {'Total'}], 'Interpreter', 'none', 'Location', 'southwest');
set(axesHandle, 'XScale', 'log');

exportgraphics(fig, outputPath, 'Resolution', 180);
end
