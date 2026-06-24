function tf = pll_transfer_functions_with_isolation(freqHz, params)
%PLL_TRANSFER_FUNCTIONS_WITH_ISOLATION PLL transfer functions with tune-node RC isolation.
arguments
    freqHz (1,:) double {mustBeReal, mustBeFinite, mustBePositive}
    params struct
end

requiredFields = ["N", "fref", "Gm", "Kvco_Hz_per_V", "loopFilter", ...
    "KPD_double", "SR_R", "Cmaster", "Cslave"];
for fieldName = requiredFields
    if ~isfield(params, fieldName)
        error('pll_transfer_functions_with_isolation:MissingField', ...
            'Missing params.%s.', fieldName);
    end
end

loopFilter = params.loopFilter;
for fieldName = ["R1", "C1", "C2", "Riso", "Ciso"]
    if ~isfield(loopFilter, fieldName)
        error('pll_transfer_functions_with_isolation:MissingLoopFilterField', ...
            'Missing params.loopFilter.%s.', fieldName);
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
Riso = loopFilter.Riso;
Ciso = loopFilter.Ciso;
KvcoRadPerSecPerV = 2*pi*params.Kvco_Hz_per_V;
w = 2*pi .* freqHz;
s = 1j .* w;
tauPD = Cslave / (Cmaster*fREF);
fPDPole = 1 / (2*pi*tauPD);
KPD_double_from_SR_R = SR_R / (pi*fREF);
if abs(KPD_double - KPD_double_from_SR_R) > 1e-9*max(1, abs(KPD_double))
    error('pll_transfer_functions_with_isolation:InconsistentPdGain', ...
        'KPD_double must equal SR_R/(pi*fREF).');
end

% Node A is the loop-filter current-injection node. C2 and series R1-C1
% shunt node A. Riso connects node A to VCO tune node B, and Ciso shunts
% node B. The VCO is driven by node B, so ZtoVco = V_B / I_Gm.
Yc2 = s .* C2;
Yr1c1 = 1 ./ (R1 + 1./(s.*C1));
Yiso = s .* Ciso;
Y11 = Yc2 + Yr1c1 + 1/Riso;
Y12 = -1/Riso;
Y21 = -1/Riso;
Y22 = Yiso + 1/Riso;
detY = Y11.*Y22 - Y12.*Y21;
ZtoVco = (-Y21) ./ detY;

sincArgument = w .* TREF ./ 2;
sincTerm = sin(sincArgument) ./ sincArgument;
sincTerm(sincArgument == 0) = 1;
H_PD_shape = 1 ./ (1 + s.*tauPD) .* exp(-s.*TREF./2) .* sincTerm;
H_PD_double = KPD_double .* H_PD_shape;

openLoopGain = H_PD_double .* Gm .* ZtoVco .* KvcoRadPerSecPerV ./ (s .* N);

tf.freqHz = freqHz;
tf.Kvco_rad_per_sec_per_V = KvcoRadPerSecPerV;
tf.ZtoVco = ZtoVco;
tf.loopFilterImpedance = ZtoVco;
tf.R1 = R1;
tf.C1 = C1;
tf.C2 = C2;
tf.Riso = Riso;
tf.Ciso = Ciso;
tf.fz = 1 / (2*pi*R1*C1);
tf.fp = (C1 + C2) / (2*pi*R1*C1*C2);
tf.fiso = 1 / (2*pi*Riso*Ciso);
tf.H_PD_shape = H_PD_shape;
tf.H_PD_double = H_PD_double;
tf.KPD_double = KPD_double;
tf.SR_R = SR_R;
tf.Cmaster = Cmaster;
tf.Cslave = Cslave;
tf.tau_PD = tauPD;
tf.f_PD_pole = fPDPole;
tf.openLoopGain = openLoopGain;
tf.Href = N .* openLoopGain ./ (1 + openLoopGain);
tf.Hrbuf = tf.Href;
tf.Hpd_to_output = tf.Href;
tf.Hpd = H_PD_double;
tf.Hdiv = -N .* openLoopGain ./ (1 + openLoopGain);
tf.Hvco = 1 ./ (1 + openLoopGain);
tf.Hctrl = (KvcoRadPerSecPerV ./ s) ./ (1 + openLoopGain);
end
