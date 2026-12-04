
clc;

baseDir = fileparts(mfilename('fullpath'));
if isempty(baseDir), baseDir = pwd; end

% Load saved theoretical and HFSS data
load(fullfile(baseDir,'Theory_Results.mat'));
load(fullfile(baseDir,'HFSS_Imported_Data.mat'));

cases = {'CaseA','CaseB'};
planes = {'Horizontal','Vertical'};

RMS_Linear = zeros(2,2);

for m = 1:2

    % Obtain HFSS full-sphere maximum
    F = HFSS.(cases{m}).FullSphere;

    names = lower(string(F.Properties.VariableNames));

    id = find(contains(names,'dirtotal'),1);

    U = F{:,id};

    % Convert full-sphere data to linear if in dB
    if contains(names(id),'db')
        U = 10.^(U/10);
    end

    HFSS_Max = max(U(:));

    % Theoretical full-sphere maximum
    Theory_Max = max(Dpattern{m}(:));

    for p = 1:2

        T = HFSS.(cases{m}).(planes{p});

        % Extract actual HFSS angular samples
        th = deg2rad(T.("Theta [deg]"));
        ph = deg2rad(T.("Phi [deg]"));

        % Extract HFSS directivity
        D_HFSS = T{:,4};

        % Convert cut data from dBi to linear
        D_HFSS = 10.^(D_HFSS/10);

        % Evaluate theory at matching HFSS angles
        D_Theory = interp2(phi,theta,Dpattern{m}, ...
            mod(ph,2*pi),th,'linear');

        % Normalize using full-sphere maxima
        P_HFSS = D_HFSS/HFSS_Max;
        P_Theory = D_Theory/Theory_Max;

        % Avoid counting the azimuth seam twice
        if p == 1
            [~,idx] = unique(round(mod(ph,2*pi),10));
            P_HFSS = P_HFSS(idx);
            P_Theory = P_Theory(idx);
        end

        assert(all(isfinite(P_HFSS(:))) && ...
               all(isfinite(P_Theory(:))), ...
               'Invalid pattern samples.');

        % Calculate normalized linear power RMS
        RMS_Linear(m,p) = sqrt(mean( ...
            (P_HFSS(:)-P_Theory(:)).^2));

    end
end

% Create final results table
RMS_Linear_Table = array2table(RMS_Linear, ...
    'VariableNames',{'Horizontal','Vertical'}, ...
    'RowNames',{'CaseA','CaseB'});

format long g

disp('Normalized Linear Power RMS Error:');
disp(RMS_Linear_Table);

% Export results
writetable(RMS_Linear_Table, ...
    fullfile(baseDir,'Normalized_Linear_RMS_Error.csv'), ...
    'WriteRowNames',true);
