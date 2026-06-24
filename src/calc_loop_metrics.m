function metrics = calc_loop_metrics(f, Hopen)
%CALC_LOOP_METRICS Estimate open-loop and closed-loop PLL bandwidth metrics.
arguments
    f (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    Hopen (1,:) double {mustBeFinite}
end

if numel(f) ~= numel(Hopen)
    error('calc_loop_metrics:SizeMismatch', 'f and Hopen must have the same number of elements.');
end

if any(diff(f) <= 0)
    error('calc_loop_metrics:FrequencyOrder', 'f must be strictly increasing.');
end

openLoopMagnitude = abs(Hopen);
openLoopPhaseDeg = unwrap(angle(Hopen)) .* 180 ./ pi;
closedLoopNorm = Hopen ./ (1 + Hopen);
closedLoopMagnitude = abs(closedLoopNorm);

metrics = struct();
metrics.unityCrossingFrequencies_Hz = findAllMagnitudeCrossings(f, openLoopMagnitude, 1);
metrics.unityCrossingCount = numel(metrics.unityCrossingFrequencies_Hz);
metrics.UGBW_Hz = NaN;
if ~isempty(metrics.unityCrossingFrequencies_Hz)
    metrics.UGBW_Hz = metrics.unityCrossingFrequencies_Hz(1);
end
metrics.phaseMargin_deg = NaN;
metrics.rawPhaseAtUGBW_deg = NaN;
if isfinite(metrics.UGBW_Hz)
    metrics.rawPhaseAtUGBW_deg = interp1(log10(f), openLoopPhaseDeg, ...
        log10(metrics.UGBW_Hz), 'linear');
    metrics.phaseMargin_deg = 180 + metrics.rawPhaseAtUGBW_deg;
end
metrics.closedLoop3dB_Hz = findMagnitudeCrossing(f, closedLoopMagnitude, 1/sqrt(2));
metrics.closedLoopPeakMagnitude = max(closedLoopMagnitude);
metrics.closedLoopPeakMagnitude_dB = 20*log10(metrics.closedLoopPeakMagnitude);
end

function crossingsHz = findAllMagnitudeCrossings(f, magnitude, target)
delta = magnitude - target;
crossingIdx = find(delta(1:end-1).*delta(2:end) <= 0 & ...
    delta(1:end-1) ~= delta(2:end));
crossingsHz = zeros(1, numel(crossingIdx));

for idx = 1:numel(crossingIdx)
    f1 = f(crossingIdx(idx));
    f2 = f(crossingIdx(idx) + 1);
    m1 = magnitude(crossingIdx(idx));
    m2 = magnitude(crossingIdx(idx) + 1);
    if m1 == m2
        crossingsHz(idx) = f1;
    else
        crossingsHz(idx) = 10.^interp1([m1 m2], log10([f1 f2]), target, 'linear');
    end
end
end

function crossingHz = findMagnitudeCrossing(f, magnitude, target)
crossingHz = NaN;
delta = magnitude - target;
crossingIdx = find(delta(1:end-1) >= 0 & delta(2:end) <= 0, 1, 'first');

if isempty(crossingIdx)
    return;
end

f1 = f(crossingIdx);
f2 = f(crossingIdx + 1);
m1 = magnitude(crossingIdx);
m2 = magnitude(crossingIdx + 1);

if m1 == m2
    crossingHz = f1;
else
    crossingHz = 10.^interp1([m1 m2], log10([f1 f2]), target, 'linear');
end
end
