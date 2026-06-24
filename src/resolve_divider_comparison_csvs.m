function [withRetimerPath, withoutRetimerPath, withRetimerSource, withoutRetimerSource] = ...
    resolve_divider_comparison_csvs(dataPath)
%RESOLVE_DIVIDER_COMPARISON_CSVS Pick divider comparison CSVs with explicit fallback.
arguments
    dataPath (1,:) char
end

comparisonRoot = fullfile(dataPath, 'others', 'DIV_comparison');
withRetimerCandidate = fullfile(comparisonRoot, 'DIV_wi_retimer.csv');
withoutRetimerCandidate = fullfile(comparisonRoot, 'DIV_wo_retimer.csv');
defaultWithRetimer = fullfile(dataPath, 'DIV.csv');

if isUsableCsv(withRetimerCandidate)
    withRetimerPath = withRetimerCandidate;
    withRetimerSource = 'div_comparison_with_retimer';
else
    withRetimerPath = defaultWithRetimer;
    withRetimerSource = 'fallback_default_with_retimer';
end

if isUsableCsv(withoutRetimerCandidate)
    withoutRetimerPath = withoutRetimerCandidate;
    withoutRetimerSource = 'div_comparison_without_retimer';
else
    error('resolve_divider_comparison_csvs:MissingWithoutRetimerCsv', ...
        'Required without-retimer CSV is missing or empty: %s', withoutRetimerCandidate);
end
end

function tf = isUsableCsv(csvPath)
tf = exist(csvPath, 'file') == 2;
if ~tf
    return;
end
fileInfo = dir(csvPath);
tf = ~isempty(fileInfo) && fileInfo.bytes > 0;
end
