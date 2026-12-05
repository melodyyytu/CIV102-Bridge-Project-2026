clear; close all;
%% 0. Initialize Parameters
L = 1200; % Length of bridge
n = 1200; % Discretize into 1 mm seg.
P = 1208; % Total weight of train [N]
x = linspace(0, L, n+1); % x-axis

%% 1. SFD, BMD under train loading
x_train = [52 228 392 568 732 908]; % Train Load Locations

P_train = [1.1 1.1 1 1 1.39*1.1 1.39*1.1] * P/(7.258); 


% P_train = [1 1 1 1 1 1] * 400/6; 
% P_train = [67.5 67.5 67.5 67.5 91 91];

n_train = 2057; % num of train locations (every mm)
SFDi = zeros(n_train, n+1); % 1 SFD for each train loc.
BMDi = zeros(n_train, n+1); % 1 BMD for each train loc.
% Solve for SFD and BMD with the train at different locations
shifts = -908:1148;
for i = 1:n_train
    % start location of train (A is start B is end)
    x_positions = x_train + shifts(i);
    on_bridge = (x_positions >= 0) & (x_positions <= L);
    x_on_bridge = x_positions(on_bridge);
    P_on_bridge = P_train(on_bridge);

    % sum of moments at A eqn
    R_B = sum(P_on_bridge .* x_on_bridge)/L;
    % sum of Fy eqn
    R_A = sum(P_on_bridge) - R_B;

    % construct applied loads
    loads = zeros(1, n+1);
    loads(x_on_bridge+1) = -P_on_bridge;
    loads(1) = loads(1) + R_A;
    loads(end) = loads(end) + R_B;
    % w(x)

    % SFD = num. integral(w)
    SFDi(i, :) = cumsum(loads);
    % BMD = num. integral(SFD)
    BMDi(i, :) = cumsum(SFDi(i,:));
end
SFD = max(abs(SFDi)); % SFD envelope; max shear force at every bridge position; 1x1201
BMD = max(BMDi); % BMD envelope
%% 2. Define Bridge Parameters
% = xc, bft, tft, H, bw, tab, tbf
% currently constant across the bridge

% 
% % % 
% param = [0, 100, 1.27, 75, 80, 5, 1.27;
%          400, 100, 1.27, 75, 80, 5, 1.27;
%          800, 100, 1.27, 75, 80, 5, 1.27;
%          L, 100, 1.27, 75, 80, 5, 1.27]             %#ok<NOPTS,NASGU>

% param = [xc1, bft, tft, H, bw, gtab, tbf;
%     xc2, bft, tft, H, bw, gtab, tbf;
%     ...
%     L, bft, tft, H, bw, gtab, tbf]                    %#ok<NOPTS,NASGU>
   % 
   % param = [0, 100, 2.54, 120-2.54, 68, 8, 1.27;
   %     400,100, 2.54, 120-2.54, 68, 8, 1.27;
   %      800,100, 2.54, 120-2.54, 68, 8, 1.27;
   %      L, 100, 2.54, 120-2.54, 68, 8, 1.27]


   % % % %  x_c Location, x, of cross-section change
   % % 
   % param = [0, 100, 2.54, 120-2.54, 72, 8, 0;
   %     200,100, 2.54, 120-2.54, 72, 8, 1.27;
   %     1000,100, 2.54, 120-2.54, 72, 8, 0;
   %     L, 100, 2.54, 120-2.54, 72, 8, 0]


   param = [0, 100, 2.54, 120-2.54, 72, 8, 0;
       200,100, 2.54, 120-2.54, 72, 8, 1.27;
       400, 100, 2.54, 120-2.54+1.27, 72, 8, 2.54;
       800, 100, 2.54, 120-2.54, 72, 8, 1.27;
       1000,100, 2.54, 120-2.54, 72, 8, 0;
       L, 100, 2.54, 120-2.54, 72, 8, 0]                             %#ok<NOPTS>
   % 
   % 



    %xc x-coordinate location across the bridge
    %bft Top Flange Width
    %tft Top Flange Thickness
    %H height of U below deck 
    %bw outer width of U
    %gtab glue tab width
    %tbf bottom flange thickness

    t = 1.27 %glue tab thickness, web width
    % Extracting user input assuming linear relationship
    %only needed if we change dimensions
    bft = interp1(param(:,1), param(:,2), x, 'previous');
    tft = interp1(param(:,1), param(:,3), x, 'previous');
    H   = interp1(param(:,1), param(:,4), x, 'previous');
    bw  = interp1(param(:,1), param(:,5), x, 'previous');
    tab = interp1(param(:,1), param(:,6), x, 'previous');
    tbf = interp1(param(:,1), param(:,7), x, 'previous');
    %% 3. Calculate Sectional Properties
    % ybar. location of centroidal axis from the bottom

    %areas
    A_deck = bft .* tft;
    A_bot = bw .* tbf;
    A_webs = 2* t .* (H-tbf);
    A_tabs = 2 * tab .* t;

    %centroid of each piece from bottom 
    y_deck = H + tft/2;
    y_bot = tbf/2;
    y_webs = tbf + (H-tbf)/2;
    y_tabs = H - t/2;


    ybar = (A_deck .* y_deck + A_bot .* y_bot + A_webs .* y_webs + A_tabs .* y_tabs)./(A_deck + A_bot + A_webs + A_tabs)
    ybot = ybar
    ytop = (H+tft)-ybar
    % I = I0 + I1 + .. Ad^2
    I = bft.*tft.^3/12 + A_deck.*(y_deck - ybar).^2 ...
        + bw.*tbf.^3/12 + A_bot.*(y_bot - ybar).^2 ...
        + 2*(t.*(H-tbf).^3/12) + A_webs.*(y_webs - ybar).^2 ...
        + 2*(tab.*t.^3/12) + A_tabs.*(y_tabs - ybar).^2

    % Q at centroidal axes
    Qcent = A_bot .* (ybar - y_bot) + 2*t.*(ybar-tbf).*(ybar-tbf)/2

    % Q at glue location
    Qglue = A_deck .* (y_deck - ybar)
    %% 4. Calculate Applied Stress
    S_top = abs(BMD).*ytop ./I; %1x1201 (one stress per frame)
    S_bot = abs(BMD).*ybot./I;

    b_cent = 2 * t
    b_glue = 2*(tab+t)
    T_cent = SFD.*Qcent./(I.*b_cent) %1x1201
    %VQ/Ib
    T_glue = SFD .* Qglue ./ (I.*b_glue)
    %% 5. Material and Thin Plate Buckling Capacities
    E = 4000;
    mu = 0.2;
    S_tens = 30
    S_comp = 6
    T_max = 4 %shear strength
    T_gmax = 2

    % b1 = bw - 2*t;
    b1 = bw;
    b2 = (bft-bw)/2;
    b3 = H - ybar;
   

    %bottom flange buckling
    %top flange buckling
    S_buck1 = 4*(pi)^2 * E *(tft./b1).^2 / (12*(1-mu^2))

    %top flange sides buckling
    S_buck2 = 0.425 * (pi)^2 * E * (tft./b2).^2 / (12*(1-mu^2))

    %web buckling
    S_buck3 = 6*(pi)^2 * E * (t./b3).^2 / (12*(1-mu^2))
    
    %shear buckling of the webs
    wh = H - tbf %web height

    % diaph = [0 400 800 1200]; %design0
    % diaph = [0 200 1000 1200]
    %diaph = [0 77 200 1000 1123 1200];
    diaph = [0 77  200 217 983 1000  1123  1200];

    % diaph = [0 77  200 217 265 935 983 1000  1123  1200]; 
    a= zeros(1,n+1);
    for k = 1:length(diaph)-1
        in_panel = (x >= diaph(k)) & (x <= diaph(k+1));
        a(in_panel) = diaph(k+1) - diaph(k);
    end

    %a= 400
    T_buck = 5*(pi)^2 * E * ((t./wh).^2 + (t./a).^2) / (12*(1-mu^2))
    %% 6. FOS
    FOS_tens = min(S_tens./(S_bot))
    FOS_comp = min(S_comp./(S_top))
    FOS_shear = min(T_max./(T_cent))
    FOS_glue = min(T_gmax./(T_glue))

    FOS_buck1 = min(S_buck1./(S_top))
    FOS_buck2 = min(S_buck2./(S_top))
    FOS_buck3 = min(S_buck3./(abs(BMD).*(H-ybar)./I))
    FOS_buckV = min(T_buck./(T_cent))
    %% 7. Min FOS and the failure load Pfail
    minFOS = min([FOS_tens, FOS_comp, FOS_shear, FOS_glue, FOS_buck1, FOS_buck2, FOS_buck3, FOS_buckV])
    Pf = minFOS*sum(P_train)
    %% 8. Vfail and Mfail
    Mf_tens = S_tens .* I ./ ybot; %stress * I/y
    Mf_comp = S_comp .* I ./ ytop;
    Vf_shear = T_max .* I .* b_cent ./ Qcent; %tau * I * b/Q
    Vf_glue = T_gmax .* I .* b_glue ./ Qglue
    Mf_buck1 = S_buck1 .* I ./ ytop;
    Mf_buck2 = S_buck2 .* I ./ ytop;
    Mf_buck3 = S_buck3 .* I ./ ytop;
    Vf_buckV = T_buck .* I .* b_cent ./ Qcent 
    %% 9. Output plots of Vfail and Mfail
    subplot(2,3,1)
    hold on; grid on; grid minor;
    plot(x, Vf_shear, 'r')
    plot(x, -Vf_shear, 'r')
    xlim([0 L])

    plot(x, SFD, 'k');
    plot(x, -SFD, 'k');
    plot([0, L], [0, 0], 'k', 'LineWidth', 2)
    legend('Matboard Shear Failure')
    xlabel('Distance along bridge (mm)')
    ylabel('Shear Force (N)')


    subplot(2,3,2)
    hold on; grid on; grid minor; 
    plot(x, -Vf_glue, 'r')
    plot(x, Vf_glue, 'r')
    xlim([0 L])
    plot(x, SFD, 'k'); plot(x, -SFD, 'k'); 
    plot([0, L], [0, 0], 'k', 'LineWidth', 2)
    legend('Glue Shear Failure')
    %title('Shear Force Diagram vs Shear Force Capacities')
    tt1 = title('Shear Force Diagram vs Shear Force Capacities');
    tt1.Units = 'normalized';
    tt1.Position(2) = 1.08;
    xlabel('Distance along bridge (mm)')
    ylabel('Shear Force (N)')

    subplot(2,3,3)
    hold on; grid on; grid minor; 
    plot(x, Vf_buckV, 'r')
    plot(x, -Vf_buckV, 'r')
    plot(x, SFD, 'k'); plot(x, -SFD, 'k'); 
    plot([0, L], [0, 0], 'k', 'LineWidth', 2)
    legend('Matboard Shear Buckling Failure')
    xlabel('Distance along bridge (mm)')
    ylabel('Shear Force (N)')
    xlim([0 L])
    %ylim([-800 800])

    % Moment plots 
    subplot(2,3,4)
    hold on; grid on; grid minor;
    h1 = plot(x, Mf_tens, 'r');
    h2 = plot(x, Mf_comp, 'b');
    plot(x, BMD, 'k')
    plot([0, L], [0, 0], 'k', 'LineWidth', 2)
    legend([h1 h2], 'Matboard Tension Failure', 'Matboard Compression Failure', 'Location', 'southeast')
    xlabel('Distance along bridge (mm)'); ylabel('Bending Moment (Nmm)')
    xlim([0 L]); set(gca, 'YDir', 'reverse')

    subplot(2,3,5)
    hold on; grid on; grid minor;
    h1 = plot(x, Mf_buck1, 'r');
    h2 = plot(x, Mf_buck2, 'b');
    plot(x, BMD, 'k')
    plot([0, L], [0, 0], 'k', 'LineWidth', 2)
    legend([h1 h2], 'Matboard Buckling Failure, Top Flange - Mid', ...
        'Matboard Buckling Failure, Top Flange - Sides')
    % title('Bending Moment Diagram vs Bending Moment Capacities')
    tt2 = title('Bending Moment Diagram vs Bending Moment Capacities');
    tt2.Units = 'normalized';
    tt2.Position(2) = 1.08;
    xlabel('Distance along bridge (mm)'); ylabel('Bending Moment (Nmm)')
    xlim([0 L]); set(gca, 'YDir', 'reverse')

    subplot(2,3,6)
    hold on; grid on; grid minor;
    h1 = plot(x, Mf_buck3, 'r');
    plot(x, BMD, 'k')
    plot([0, L], [0, 0], 'k', 'LineWidth', 2)
    legend(h1, 'Matboard Buckling Failure, Webs')
    xlabel('Distance along bridge (mm)'); ylabel('Bending Moment (Nmm)')
    xlim([0 L]); set(gca, 'YDir', 'reverse')



    %% Envelope illustration
    figure('Position', [100 100 1100 400]);

    subplot(1,2,1); hold on; grid on;
    plot(x(1:end-1),  SFD(1:end-1), 'k', 'LineWidth', 2);     % shear envelope
    plot(x(1:end-1), -SFD(1:end-1), 'k', 'LineWidth', 2);
    plot([0 L], [0 0], 'k');                                    % zero line
    xlabel('Distance along bridge (mm)'); ylabel('Shear Force (N)');
    title('(a) Shear force envelope'); xlim([0 L]);

    subplot(1,2,2); hold on; grid on;
    plot(x, BMD, 'k', 'LineWidth', 2);                          % moment envelope
    xlabel('Distance along bridge (mm)'); ylabel('Bending Moment (N mm)');
    title('(b) Bending moment envelope'); xlim([0 L]);
    set(gca, 'YDir', 'reverse');

    sgtitle('Load Case 2 (W_{train} = 452 N)');


    %%outputs
    fprintf('\n========== CIV102 Bridge Analysis ==========\n');
    fprintf('Total train weight analyzed: %.0f N\n', sum(P_train));
    fprintf('Max shear (envelope):  %8.1f N\n',    max(SFD));
    fprintf('Max moment (envelope): %8.0f N mm\n\n', max(BMD));

    names = {'Matboard tension', 'Matboard compression', 'Matboard shear', ...
        'Glue shear', 'Buckling: top mid', 'Buckling: top sides', ...
        'Buckling: webs', 'Shear buckling: webs'};
    FOS_all = [FOS_tens, FOS_comp, FOS_shear, FOS_glue, ...
        FOS_buck1, FOS_buck2, FOS_buck3, FOS_buckV];

    fprintf('%-24s %8s %10s\n', 'Failure mode', 'Min FOS', 'P_f (N)');
    fprintf('%s\n', repmat('-', 1, 44));
    for j = 1:length(names)
        fprintf('%-24s %8.3f %10.0f\n', names{j}, FOS_all(j), FOS_all(j)*sum(P_train));
    end
    fprintf('%s\n', repmat('-', 1, 44));
    fprintf('Minimum FOS = %.3f   ->   P_fail = %.0f N\n', minFOS, Pf);
    fprintf('============================================\n');