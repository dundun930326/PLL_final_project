function trace = build_reference_paper_vco_trace()
%BUILD_REFERENCE_PAPER_VCO_TRACE Return approximate digitized measured VCO PN from the paper plot.
trace = struct();
trace.Label = 'Reference paper';
trace.FreqHz = [ ...
    1e4
    2e4
    3e4
    5e4
    1e5
    2e5
    3e5
    5e5
    1e6
    2e6
    3e6
    5e6
    1e7
    2e7
    3e7
    4e7
    ];
trace.NoiseDbcPerHz = [ ...
    -53.8
    -62.4
    -67.6
    -73.8
    -82.3
    -90.5
    -95.4
    -101.2
    -108.8
    -116.6
    -120.9
    -126.0
    -132.8
    -138.9
    -142.3
    -144.1
    ];
end
