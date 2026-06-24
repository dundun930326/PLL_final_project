function tf = pll_transfer_functions(freqHz, params)
%PLL_TRANSFER_FUNCTIONS Continuous-time linear PLL noise transfer functions.
arguments
    freqHz (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    params struct
end

requiredFields = ["N", "fref", "Gm", "Kvco_Hz_per_V", "loopFilter", ...
    "KPD_double", "SR_R", "Cmaster", "Cslave"];
for fieldName = requiredFields
    if ~isfield(params, fieldName)
        error('pll_transfer_functions:MissingField', 'Missing params.%s.', fieldName);
    end
end

loopFilter = params.loopFilter;
for fieldName = ["R1", "C1", "C2"]
    if ~isfield(loopFilter, fieldName)
        error('pll_transfer_functions:MissingLoopFilterField', 'Missing params.loopFilter.%s.', fieldName);
    end
end

N = params.N;
fREF = params.fref;
TREF = 1/fREF;
Gm = params.Gm;
KPD_double = params.KPD_double;
SR_R = params.SR_R;
Cmaster = params.Cmaster;
Cslave = params.Cslave;
R1 = loopFilter.R1;
C1 = loopFilter.C1;
C2 = loopFilter.C2;
KvcoRadPerSecPerV = 2*pi*params.Kvco_Hz_per_V;
w = 2*pi .* freqHz;
s = 1j .* w;
tau_PD = Cslave / (Cmaster*fREF);
f_PD_pole = 1 / (2*pi*tau_PD);
wz = 1 / (R1*C1);
fz = wz / (2*pi);
wp = (C1 + C2) / (R1*C1*C2);
fp = wp / (2*pi);
KPD_double_from_SR_R = SR_R / (pi*fREF);
if abs(KPD_double - KPD_double_from_SR_R) > 1e-9*max(1, abs(KPD_double))
    error('pll_transfer_functions:InconsistentPdGain', ...
        'KPD_double must equal SR_R/(pi*fREF).');
end

% Passive type-II loop-filter transimpedance:
% Z_LF(s) = (R1 + 1/(s*C1)) || (1/(s*C2)).
Zlf = (1 + s.*R1.*C1) ./ (s.*(C1 + C2 + s.*R1.*C1.*C2));

% Convention: H_PD_double includes KPD_double, so openLoopGain must not
% multiply by another PD gain. The loop gain is:
% H_PD_double * Gm * Z_LF * Kvco/s * 1/N.
sincArgument = w .* TREF ./ 2;
sincTerm = sin(sincArgument) ./ sincArgument;
sincTerm(sincArgument == 0) = 1;
H_PD_shape = 1 ./ (1 + s.*tau_PD) .* exp(-s.*TREF./2) .* sincTerm;
H_PD_double = KPD_double .* H_PD_shape;

openLoopGain = H_PD_double .* Gm .* Zlf .* KvcoRadPerSecPerV ./ (s .* N);

tf.freqHz = freqHz;
tf.Kvco_rad_per_sec_per_V = KvcoRadPerSecPerV;
tf.Zlf = Zlf;
tf.loopFilterImpedance = Zlf;
tf.R1 = R1;
tf.C1 = C1;
tf.C2 = C2;
tf.wz = wz;
tf.fz = fz;
tf.wp = wp;
tf.fp = fp;
tf.H_PD_shape = H_PD_shape;
tf.H_PD_double = H_PD_double;
tf.KPD_double = KPD_double;
tf.SR_R = SR_R;
tf.Cmaster = Cmaster;
tf.Cslave = Cslave;
tf.tau_PD = tau_PD;
tf.f_PD_pole = f_PD_pole;
tf.openLoopGain = openLoopGain;
tf.Href = N .* openLoopGain ./ (1 + openLoopGain);
tf.Hrbuf = tf.Href;
tf.Hpd_to_output = tf.Href;
tf.Hpd = H_PD_double;
tf.Hdiv = -N .* openLoopGain ./ (1 + openLoopGain);
tf.Hvco = 1 ./ (1 + openLoopGain);
tf.Hctrl = (KvcoRadPerSecPerV ./ s) ./ (1 + openLoopGain);
end
