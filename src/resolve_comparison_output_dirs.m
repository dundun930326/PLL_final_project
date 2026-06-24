function [dividerOutputDir, rbufOutputDir, vcoOutputDir] = resolve_comparison_output_dirs(outputRoot)
%RESOLVE_COMPARISON_OUTPUT_DIRS Return dedicated output folders for comparison plots.
arguments
    outputRoot (1,:) char
end

dividerOutputDir = fullfile(outputRoot, 'divider');
rbufOutputDir = fullfile(outputRoot, 'rbuf');
vcoOutputDir = fullfile(outputRoot, 'vco');
end
