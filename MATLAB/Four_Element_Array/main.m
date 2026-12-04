
clear;
clc;
close all;

%% 1. Antenna parameters
c = 299792458;
f0 = 2.62e9;
lambda = c/f0;
k = 2*pi/lambda;

N = 4;
L = 0.47*lambda;
d = 0.50*lambda;

alphaA = 0;
alphaB = -k*d*cosd(60);

fprintf('Wavelength = %.4f mm\n',lambda*1000);
fprintf('Dipole length = %.4f mm\n',L*1000);
fprintf('Spacing = %.4f mm\n',d*1000);

fprintf('\nCase A phases (deg):\n');
disp((0:N-1)*rad2deg(alphaA));

fprintf('Case B phases (deg):\n');
disp((0:N-1)*rad2deg(alphaB));

%% 2. Verify isolated half-wave dipole
theta = linspace(0,pi,3601);

Fel = zeros(size(theta));
idx = abs(sin(theta)) > 1e-10;

Fel(idx) = cos((pi/2)*cos(theta(idx))) ...
           ./sin(theta(idx));

Q = abs(Fel).^2;

Ddipole = 4*pi*max(Q)/(2*pi* ...
          trapz(theta,Q.*sin(theta)));

fprintf('\nIdeal half-wave dipole:\n');
fprintf('Directivity = %.4f\n',Ddipole);
fprintf('Directivity = %.4f dBi\n',10*log10(Ddipole));

%% 3. Angular grid convergence
steps = [1, 0.5];
alphas = [alphaA, alphaB];
Dresults = zeros(2,2);

for g = 1:2

    theta = deg2rad(0:steps(g):180);
    phi = deg2rad(0:steps(g):360);

    [PH,TH] = meshgrid(phi,theta);

    Fel = zeros(size(TH));
    idx = abs(sin(TH)) > 1e-10;

    Fel(idx) = ...
        (cos((k*L/2)*cos(TH(idx))) ...
        - cos(k*L/2))./sin(TH(idx));

    for m = 1:2

        AF = zeros(size(TH));

        for n = 0:N-1
            AF = AF + exp(1j*n*(alphas(m) ...
                 + k*d*sin(TH).*cos(PH)));
        end

        Q = abs(Fel.*AF).^2;

        P = trapz(phi, ...
            trapz(theta,Q.*sin(TH),1));

        Dmax = 4*pi*max(Q(:))/P;

        Dresults(g,m) = 10*log10(Dmax);

        if g == 2
            Qnorm{m} = Q/max(Q(:));
            Dpattern{m} = 4*pi*Q/P;
        end
    end
end

%% 4. Display convergence results
fprintf('\nAngular grid convergence:\n');

T = table(steps',Dresults(:,1),Dresults(:,2), ...
    'VariableNames',{'Step_deg','CaseA_dBi','CaseB_dBi'});

disp(T);

fprintf('Case A change = %.6f dB\n', ...
    abs(Dresults(2,1)-Dresults(1,1)));

fprintf('Case B change = %.6f dB\n', ...
    abs(Dresults(2,2)-Dresults(1,2)));

%% 5. Horizontal radiation patterns
[~,i90] = min(abs(theta-pi/2));

figure(1);

polarplot(phi,Qnorm{1}(i90,:), ...
    'b','LineWidth',2);
hold on;

polarplot(phi,Qnorm{2}(i90,:), ...
    'r','LineWidth',2);

title('Theoretical Horizontal Radiation Patterns');
legend('Case A','Case B','Location','best');
rlim([0 1]);

%% 6. Horizontal patterns in dB
figure(2);

plot(rad2deg(phi), ...
    10*log10(max(Qnorm{1}(i90,:),1e-4)), ...
    'b','LineWidth',2);

hold on;

plot(rad2deg(phi), ...
    10*log10(max(Qnorm{2}(i90,:),1e-4)), ...
    'r','LineWidth',2);

grid on;
xlabel('Phi (degrees)');
ylabel('Normalized power (dB)');
title('Horizontal Pattern Comparison');
legend('Case A','Case B');
xlim([0 360]);
ylim([-40 0]);

%% 7. Vertical radiation patterns
[~,iA] = min(abs(phi-deg2rad(90)));
[~,iB] = min(abs(phi-deg2rad(60)));

figure(3);

plot(rad2deg(theta), ...
    10*log10(max(Qnorm{1}(:,iA),1e-4)), ...
    'b','LineWidth',2);

hold on;

plot(rad2deg(theta), ...
    10*log10(max(Qnorm{2}(:,iB),1e-4)), ...
    'r','LineWidth',2);

grid on;
xlabel('Theta (degrees)');
ylabel('Normalized power (dB)');
title('Theoretical Vertical Radiation Patterns');
legend('Case A: Phi = 90 deg', ...
       'Case B: Phi = 60 deg');
xlim([0 180]);
ylim([-40 0]);

%% 8. Three-dimensional radiation patterns
for m = 1:2

    R = Qnorm{m};

    X = R.*sin(TH).*cos(PH);
    Y = R.*sin(TH).*sin(PH);
    Z = R.*cos(TH);

    figure(3+m);

    surf(X,Y,Z,10*log10(max(Dpattern{m},1e-4)), ...
        'EdgeColor','none');

    axis equal;
    xlabel('X');
    ylabel('Y');
    zlabel('Z');

    colorbar;
    colormap jet;
    view(45,30);

    if m == 1
        title('Case A: 3D Radiation Pattern');
    else
        title('Case B: 3D Radiation Pattern');
    end
end

%% 9. Export theoretical results
writetable(T,'Angular_Grid_Convergence.csv');

save('Theory_Results.mat','theta','phi', ...
    'Qnorm','Dpattern','Dresults', ...
    'alphaA','alphaB','lambda','L','d');

fprintf('\nTheoretical analysis completed.\n');

%% Save all theoretical figures

if ~exist('Figures','dir')
    mkdir('Figures');
end

names = {
    'Theory_Horizontal_Polar'
    'Theory_Horizontal_dB'
    'Theory_Vertical_dB'
    'Theory_CaseA_3D'
    'Theory_CaseB_3D'
};

for i = 1:5
    saveas(figure(i),fullfile('Figures', ...
        [names{i},'.png']));
end

disp('All five figures saved successfully.');
