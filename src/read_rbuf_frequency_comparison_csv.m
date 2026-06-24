function traces = read_rbuf_frequency_comparison_csv(csvPath)
%READ_RBUF_FREQUENCY_COMPARISON_CSV Parse multi-trace RBUF frequency comparison CSV.
arguments
    csvPath (1,:) char
end

raw = readcell(csvPath);
if isempty(raw) || size(raw, 1) < 2 || size(raw, 2) < 2
    error('read_rbuf_frequency_comparison_csv:CsvHasNoData', ...
        'CSV file has no usable multi-trace data: %s', csvPath);
end

headers = string(raw(1, :));
data = raw(2:end, :);
pairCount = floor(size(data, 2) / 2);
traces = repmat(struct('Label', '', 'FinHz', NaN, 'FreqHz', [], 'NoiseDbcPerHz', []), 1, pairCount);
for idx = 1:pairCount
    xCol = 2*idx - 1;
    yCol = 2*idx;
    numericPair = [cell2mat(data(:, xCol)), cell2mat(data(:, yCol))];
    numericPair = numericPair(all(isfinite(numericPair), 2), :);
    freqHz = numericPair(:, 1);
    noiseDbcPerHz = numericPair(:, 2);
    [freqHz, sortIdx] = sort(freqHz(:));
    noiseDbcPerHz = noiseDbcPerHz(sortIdx);
    [freqHz, uniqueIdx] = unique(freqHz, 'stable');
    noiseDbcPerHz = noiseDbcPerHz(uniqueIdx);
    finHz = parseFinHz(headers(xCol));
    traces(idx).Label = formatFrequencyLabel(finHz);
    traces(idx).FinHz = finHz;
    traces(idx).FreqHz = freqHz;
    traces(idx).NoiseDbcPerHz = noiseDbcPerHz;
end

[~, sortIdx] = sort([traces.FinHz], 'descend');
traces = traces(sortIdx);
end

function finHz = parseFinHz(headerValue)
tokens = regexp(char(headerValue), 'fin=([0-9.eE+-]+)', 'tokens', 'once');
if isempty(tokens)
    error('read_rbuf_frequency_comparison_csv:MissingFinHz', ...
        'Could not parse fin from header %s.', char(headerValue));
end
finHz = str2double(tokens{1});
end

function label = formatFrequencyLabel(finHz)
if finHz >= 1e6
    label = sprintf('%g MHz', finHz/1e6);
elseif finHz >= 1e3
    label = sprintf('%g kHz', finHz/1e3);
else
    label = sprintf('%g Hz', finHz);
end
end
