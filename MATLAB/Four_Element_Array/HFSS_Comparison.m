
clear;
clc;

% Work relative to this script, not the current MATLAB folder.
baseDir = fileparts(mfilename('fullpath'));
if isempty(baseDir), baseDir = pwd; end
figDir = fullfile(baseDir,'Figures');
figHandles = gobjects(4,1);

%% Load theoretical MATLAB results
load(fullfile(baseDir,'Theory_Results.mat')); 

%% Locate HFSS files automatically
files = dir(fullfile(baseDir,'data','*.csv'));

HFSS = struct();

for i = 1:length(files)

    filename = files(i).name;
    filepath = fullfile(baseDir,'data',filename);

    name = lower(filename);

    if contains(name,'casea')
        caseName = 'CaseA';
    elseif contains(name,'caseb') || contains(name,'case b')
        caseName = 'CaseB';
    else
        continue;
    end

    if contains(name,'full_sphere')
        pattern = 'FullSphere';
    elseif contains(name,'horizontal')
        pattern = 'Horizontal';
    elseif contains(name,'vertical')
        pattern = 'Vertical';
    else
        continue;
    end

    HFSS.(caseName).(pattern) = readtable(filepath, ...
        'VariableNamingRule','preserve');

    fprintf('Imported: %s - %s\n',caseName,pattern);

end

%% Verify imported data
disp(' ');
disp('Case A Horizontal Data:');
disp(head(HFSS.CaseA.Horizontal));

disp('Case B Horizontal Data:');
disp(head(HFSS.CaseB.Horizontal));

disp('Case A Vertical Data:');
disp(head(HFSS.CaseA.Vertical));

disp('Full Sphere Table Dimensions:');
disp(size(HFSS.CaseA.FullSphere));
disp(size(HFSS.CaseB.FullSphere));

%% Save imported data
save(fullfile(baseDir,'HFSS_Imported_Data.mat'),'HFSS');

disp('HFSS data successfully imported.');


%% 4.2.2 HFSS vs MATLAB Pattern Comparison

cases = {'CaseA','CaseB'};
planes = {'Horizontal','Vertical'};

RMS_Error = zeros(2,2);

for m = 1:2

    for p = 1:2

        T = HFSS.(cases{m}).(planes{p});

        % Extract HFSS angles and directivity
        if p == 1
            ang = T.("Phi [deg]");
            fixedAngle = T.("Theta [deg]");
        else
            ang = T.("Theta [deg]");
            fixedAngle = T.("Phi [deg]");
        end

        D_HFSS = T{:,4};

        % Evaluate theory at the actual HFSS angles
        if p == 1
            th = deg2rad(fixedAngle);
            ph = deg2rad(ang);
        else
            th = deg2rad(ang);
            ph = deg2rad(fixedAngle);
        end

        D_theory = interp2(phi,theta,Dpattern{m}, ...
            mod(ph,2*pi),th,'linear');

        % Convert theoretical directivity to dBi
        D_theory = 10*log10(max(D_theory,1e-12));

        % Normalize both patterns
        Hnorm = D_HFSS - max(D_HFSS);
        Tnorm = D_theory - max(D_theory);

        % Apply common -40 dB floor
        Hnorm = max(Hnorm,-40);
        Tnorm = max(Tnorm,-40);

        % Calculate RMS pattern error
        RMS_Error(m,p) = sqrt(mean( ...
            (Hnorm-Tnorm).^2));

        % Sort angles for plotting
        [ang,idx] = sort(ang);

        kFig = 2*(m-1)+p;
        figHandles(kFig) = figure(10+kFig);
        clf(figHandles(kFig));

        plot(ang,Tnorm(idx),'b-', ...
            'LineWidth',2);
        hold on;

        plot(ang,Hnorm(idx),'r--', ...
            'LineWidth',2);

        grid on;
        xlabel('Angle (degrees)');
        ylabel('Normalized Directivity (dB)');

        title([cases{m},' - ',planes{p}, ...
            ' Pattern Comparison']);

        legend('MATLAB Theory','HFSS', ...
            'Location','best');

        ylim([-40 0]);
        xlim([min(ang) max(ang)]);

    end
end

%% Display RMS error results

RMS_Table = array2table(RMS_Error, ...
    'VariableNames',{'Horizontal_dB','Vertical_dB'}, ...
    'RowNames',{'CaseA','CaseB'});

disp('RMS Pattern Error:');
disp(RMS_Table);

writetable(RMS_Table,fullfile(baseDir,'RMS_Pattern_Error.csv'), ...
    'WriteRowNames',true);

%% 4.2.3 Radiation Pattern Characteristics

Metrics = [];

for m = 1:2
    for p = 1:2

        T = HFSS.(cases{m}).(planes{p});

        if p == 1
            ang = T.("Phi [deg]");
        else
            ang = T.("Theta [deg]");
        end

        D = T{:,4};

        [ang,idx] = sort(ang);
        D = D(idx);

        % Maximum directivity in this plane
        Dmax = max(D);

        % Select the intended main beam
        if p == 2
            target = 90;
        elseif m == 1
            target = 90;
        else
            target = 60;
        end

        candidates = find(abs(ang-target)<=30);
        [peak,ii] = max(D(candidates));
        imax = candidates(ii);

        BeamAngle = ang(imax);

        % Half-power level
        level = peak - 10*log10(2);

        % Locate half-power crossings
        left = find(D(1:imax)<=level,1,'last');
        right = imax-1 + ...
            find(D(imax:end)<=level,1,'first');

        HPBW = NaN;

        if ~isempty(left) && ~isempty(right)

            a1 = ang(left) + ...
                (level-D(left))* ...
                (ang(left+1)-ang(left))/ ...
                (D(left+1)-D(left));

            a2 = ang(right-1) + ...
                (level-D(right-1))* ...
                (ang(right)-ang(right-1))/ ...
                (D(right)-D(right-1));

            HPBW = a2-a1;
        end

        Metrics = [Metrics;
            Dmax, BeamAngle, HPBW];

    end
end

%% Display results

Pattern_Metrics = array2table(Metrics, ...
    'VariableNames', ...
    {'PeakDirectivity_dBi','BeamAngle_deg','HPBW_deg'}, ...
    'RowNames', ...
    {'CaseA_Horizontal','CaseA_Vertical', ...
     'CaseB_Horizontal','CaseB_Vertical'});

disp('Radiation Pattern Characteristics:');
disp(Pattern_Metrics);

disp('RMS Pattern Error:');
disp(RMS_Table);

writetable(Pattern_Metrics, ...
    fullfile(baseDir,'Radiation_Pattern_Metrics.csv'), ...
    'WriteRowNames',true);

%% Null Locations and Full-Sphere Directivity

cases = {'CaseA','CaseB'};

Null_Table = table();
Sphere_Metrics = zeros(2,5);

for m = 1:2

    %% Part A: Horizontal Null Locations

    T = HFSS.(cases{m}).Horizontal;

    phiData = T{:,3};
    D = T{:,4};

    [phiData,idx] = sort(phiData);
    D = D(idx);

    % Normalize directivity
    Dnorm = D-max(D);

    % Find local minima without toolboxes
    idxNull = find( ...
        Dnorm(2:end-1)<Dnorm(1:end-2) & ...
        Dnorm(2:end-1)<=Dnorm(3:end))+1;

    % Retain minima below -10 dB
    idxNull = idxNull(Dnorm(idxNull)<-10);

    % Check periodic endpoint
    if Dnorm(1)<=Dnorm(2) && ...
       Dnorm(1)<=Dnorm(end-1) && Dnorm(1)<-10
        idxNull = [1;idxNull(:)];
    end

    N = table( ...
        repmat(string(cases{m}),length(idxNull),1), ...
        phiData(idxNull),Dnorm(idxNull), ...
        'VariableNames', ...
        {'Case','NullAngle_deg','NullDepth_dB'});

    Null_Table = [Null_Table;N];

    %% Part B: Full-Sphere Directivity

    F = HFSS.(cases{m}).FullSphere;

    names = lower(string(F.Properties.VariableNames));

    it = find(contains(names,'theta'),1);
    ip = find(contains(names,'phi'),1);
    id = find(contains(names,'dirtotal'),1);

    thetaData = F{:,it};
    phiData = F{:,ip};
    U = F{:,id};

    % Convert to linear if exported in dB
    if contains(names(id),'db')
        U = 10.^(U/10);
    end

    % Construct angular grid
    [th,~,iTh] = unique(thetaData);
    [ph,~,iPh] = unique(phiData);

    Ugrid = accumarray([iTh,iPh],U, ...
        [length(th),length(ph)],@mean,NaN);

    assert(all(isfinite(Ugrid(:))), 'Full-sphere grid contains missing or invalid samples.');

    % Complete periodic phi endpoint if needed
    if ph(end)-ph(1)<360
        ph = [ph;ph(1)+360];
        Ugrid = [Ugrid,Ugrid(:,1)];
    end

    thRad = deg2rad(th);
    phRad = deg2rad(ph);

    % Integrate over the sphere
    integralPhi = trapz(phRad,Ugrid,2);

    Prad = trapz(thRad, ...
        integralPhi.*sin(thRad));

    % Maximum directivity
    [Umax,imax] = max(U);

    Dmax = 4*pi*Umax/Prad;
    Dmax_dBi = 10*log10(Dmax);

    Sphere_Metrics(m,:) = ...
        [Dmax,Dmax_dBi,thetaData(imax), ...
         phiData(imax),10*log10(Umax)];

end

%% Display Results

FullSphere_Table = array2table(Sphere_Metrics, ...
    'VariableNames', ...
    {'Directivity_Linear','Directivity_dBi', ...
     'Theta_deg','Phi_deg','HFSS_Peak_dBi'}, ...
    'RowNames',cases);

disp('Horizontal Null Locations:');
disp(Null_Table);

disp('Full-Sphere Directivity:');
disp(FullSphere_Table);

%% Export Results

writetable(Null_Table,fullfile(baseDir,'Null_Locations.csv'));

writetable(FullSphere_Table, ...
    fullfile(baseDir,'Full_Sphere_Directivity.csv'), ...
    'WriteRowNames',true);

disp('Both tables saved successfully.');


%% Export figures LAST (optional; numerical results already saved)
figureNames = {'CaseA_Horizontal_Comparison', ...
    'CaseA_Vertical_Comparison', 'CaseB_Horizontal_Comparison', ...
    'CaseB_Vertical_Comparison'};
try
    if ~isfolder(figDir), mkdir(figDir); end
    for kFig = 1:4
        try
            if ~isgraphics(figHandles(kFig),'figure')
                warning('Figure %d was closed; skipping export.',kFig);
                continue;
            end
            drawnow;
            exportgraphics(figHandles(kFig), ...
                fullfile(figDir,[figureNames{kFig},'.png']), ...
                'Resolution',300);
            fprintf('Saved figure: %s\n',figureNames{kFig});
        catch ME
            warning('Figure export skipped: %s',ME.message);
        end
    end
catch ME
    warning('Optional figure export skipped: %s',ME.message);
end
fprintf('Numerical analysis completed. Results folder:\n%s\n',baseDir);
