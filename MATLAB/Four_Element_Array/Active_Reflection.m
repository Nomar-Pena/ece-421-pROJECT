
%% Active Reflection Coefficient Analysis
clear;
clc;
close all;

f0 = 2.62;

%% 1. Import Touchstone File

filename = fullfile('data','Four_Element_Array.s4p');

assert(isfile(filename), 'Touchstone file not found.');

raw = fileread(filename);

% Remove HFSS comments and header
raw = regexprep(raw,'![^\r\n]*','');
raw = regexprep(raw,'#[^\r\n]*','');

values = sscanf(raw,'%f');

% Each frequency contains 33 numbers:
% 1 frequency + 16 magnitude/angle pairs
assert(mod(numel(values),33)==0, ...
    'Unexpected Touchstone data format.');

data = reshape(values,33,[]).';

freq = data(:,1);
N = length(freq);

S = complex(zeros(4,4,N));

%% 2. Construct Complex S-Parameter Matrix

for k = 1:N

    mag = data(k,2:2:32);
    phase = data(k,3:2:33);

    complexS = mag .* exp(1j*deg2rad(phase));

    S(:,:,k) = reshape(complexS,4,4).';

end

assert(all(diff(freq)>0), ...
    'Frequency data must be increasing.');

assert(f0 >= min(freq) && f0 <= max(freq), ...
    'Target frequency is outside the sweep.');

fprintf('Successfully imported %d frequency points.\n',N);

%% 3. Define Excitation Cases

aA = ones(4,1);

aB = exp(1j*deg2rad([0;-90;-180;-270]));

GammaA = complex(zeros(N,4));
GammaB = complex(zeros(N,4));

%% 4. Calculate Active Reflection Coefficients

for k = 1:N

    GammaA(k,:) = ((S(:,:,k)*aA)./aA).';

    GammaB(k,:) = ((S(:,:,k)*aB)./aB).';

end

GammaA_dB = 20*log10(max(abs(GammaA),eps));
GammaB_dB = 20*log10(max(abs(GammaB),eps));

%% 5. Calculate Results at 2.62 GHz

S0 = complex(zeros(4,4));

for n = 1:4
    for m = 1:4

        S0(n,m) = interp1(freq, ...
            squeeze(S(n,m,:)),f0,'linear');

    end
end

GA0 = (S0*aA)./aA;
GB0 = (S0*aB)./aB;

Port = (1:4).';

Passive_dB = 20*log10(abs(diag(S0)));

CaseA_dB = 20*log10(abs(GA0));
CaseB_dB = 20*log10(abs(GB0));

Results = table(Port,Passive_dB,CaseA_dB,CaseB_dB);

disp('Active Reflection Coefficients at 2.62 GHz:');
disp(Results);

%% 6. Plot Case A

figA = figure('Name','Case A Active Reflection');

axA = axes('Parent',figA);

plot(axA,freq,GammaA_dB,'LineWidth',1.5);

hold(axA,'on');
yline(axA,-10,'k--','-10 dB');
xline(axA,f0,'k:','2.62 GHz');

grid(axA,'on');

xlabel(axA,'Frequency (GHz)');
ylabel(axA,'Active Reflection Coefficient (dB)');
title(axA,'Case A - Active Reflection Coefficients');

legend(axA,'Port 1','Port 2','Port 3','Port 4', ...
    'Location','best');

%% 7. Plot Case B

figB = figure('Name','Case B Active Reflection');

axB = axes('Parent',figB);

plot(axB,freq,GammaB_dB,'LineWidth',1.5);

hold(axB,'on');
yline(axB,-10,'k--','-10 dB');
xline(axB,f0,'k:','2.62 GHz');

grid(axB,'on');

xlabel(axB,'Frequency (GHz)');
ylabel(axB,'Active Reflection Coefficient (dB)');
title(axB,'Case B - Active Reflection Coefficients');

legend(axB,'Port 1','Port 2','Port 3','Port 4', ...
    'Location','best');

%% 8. Save Numerical Results

writetable(Results,'Active_Reflection_Results.csv');

save('Active_Reflection_Data.mat', ...
    'freq','S','GammaA','GammaB', ...
    'GammaA_dB','GammaB_dB','Results');

disp('Numerical results saved successfully.');

%% 9. Save Figures Safely

outFolder = fullfile(pwd,'Figures');

if ~isfolder(outFolder)
    mkdir(outFolder);
end

drawnow;

try
    if isgraphics(axA)
        exportgraphics(axA,fullfile(outFolder, ...
            'CaseA_Active_Reflection.png'),'Resolution',300);
    end
catch ME
    warning('%s',ME.message);
end

try
    if isgraphics(axB)
        exportgraphics(axB,fullfile(outFolder, ...
            'CaseB_Active_Reflection.png'),'Resolution',300);
    end
catch ME
    warning('%s',ME.message);
end

disp('Active reflection analysis completed.');
disp(pwd);
%% Full S-Parameter Matrix at 2.62 GHz

S_dB = 20*log10(max(abs(S0),eps));

PortNames = {'Port1','Port2','Port3','Port4'};

S_Matrix = array2table(S_dB, ...
    'VariableNames',PortNames, ...
    'RowNames',PortNames);

disp('Full S-Parameter Matrix at 2.62 GHz (dB):');
disp(S_Matrix);

writetable(S_Matrix,'S_Parameter_Matrix.csv', ...
    'WriteRowNames',true);

disp('S-Parameter Matrix saved successfully.');