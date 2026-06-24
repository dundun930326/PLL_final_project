function [xLim, yLim] = compute_trace_plot_limits(traces)
%COMPUTE_TRACE_PLOT_LIMITS Compute padded plot limits that cover all traces.
arguments
    traces (1,:) struct
end

allX = vertcat(traces.FreqHz);
allY = vertcat(traces.NoiseDbcPerHz);
xMin = min(allX);
xMax = max(allX);
yMin = min(allY);
yMax = max(allY);

if xMin <= 0 || xMax <= 0
    error('compute_trace_plot_limits:NonPositiveX', ...
        'Log-scale x-axis requires positive frequencies.');
end

xLim = [xMin, xMax];

ySpan = yMax - yMin;
yPad = max(0.05 * ySpan, 1.0);
yLim = [yMin - yPad, yMax + yPad];
end
