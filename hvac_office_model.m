%% Chicago Office HVAC Load & Transient Thermal Simulation
% Daniel Butler - Mechanical Engineering, University of Illinois Chicago
%
% A 4,800 ft2 single-story office in Chicago (O'Hare climate), analyzed two ways:
%   1. Design-day heating and cooling loads, calculated the way a load-calculation
%      spreadsheet or hand calculation would (steady state, component by component).
%   2. A transient two-node (air + building mass) thermal model, stepped every minute,
%      to see what the steady-state method misses: thermal mass, night setback recovery,
%      and how early the system must start on the coldest morning.
%   3. Cold-climate air-source heat pump sizing: balance point and backup heat.
%
% Run: open in MATLAB (or MATLAB Online) and press Run. Figures and results are
% written to the outputs/ folder. Every input is in the INPUTS section; units are IP.

clear; clc; close all;
outdir = fullfile(fileparts(mfilename('fullpath')), 'outputs');
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% INPUTS ------------------------------------------------------------------------
B.L_EW = 80;  B.L_NS = 60;  B.H = 12;        % building footprint and height, ft
B.WWR  = 0.25;                                % window-to-wall ratio
B.U_wall = 0.064; B.U_roof = 0.032;           % Btu/h-ft2-F (assumed code-level, climate zone 5A)
B.U_win  = 0.38;  B.SHGC = 0.38;
B.ACH_inf = 0.25;                             % infiltration, air changes per hour
B.people_density = 5/1000;                    % people/ft2  (ASHRAE 62.1 office default)
B.Rp = 5;  B.Ra = 0.06;                       % ventilation: cfm/person, cfm/ft2 (ASHRAE 62.1)
B.q_sens_person = 250; B.q_lat_person = 200;  % Btu/h per person, office work
B.LPD = 0.8; B.EPD = 1.0;                     % lighting and plug loads, W/ft2
B.aho_wall = 0.15; B.aho_roof = 0.30;         % solar absorptance / film coeff (light wall, dark roof)
B.C_mass_per_ft2 = 15;                        % building thermal mass, Btu/F per ft2 of floor
B.h_int = 1.5;                                % interior surface coefficient, Btu/h-ft2-F
B.air_mult = 5;                               % air capacitance multiplier for furnishings

W.lat = 41.98; W.P_atm = 14.35;               % O'Hare latitude; station pressure, psia (673 ft)
W.To_cool = 92; W.Twb_cool = 75;              % 0.4% cooling design dry bulb / mean coincident wet bulb, F
W.daily_range = 18;                           % summer daily temperature range, F (assumed)
W.To_heat = -10;                              % winter design dry bulb, F (conservative, below ASHRAE 99.6%)
W.Ti_cool = 75; W.RH_i = 0.50; W.Ti_heat = 70;% indoor design conditions
W.setback_heat = 60; W.setup_cool = 85;       % unoccupied setpoints, F

% Fraction of daily range below the peak, hours 1..24 (ASHRAE design-day profile)
W.dr_frac = [.87 .92 .96 .99 1.0 .98 .91 .74 .55 .38 .23 .13 ...
             .05 0 0 .06 .14 .24 .39 .50 .59 .68 .75 .82];

% Assumed cold-climate air-source heat pump performance vs outdoor temperature
HP.T        = [-10  5   17   47];             % F
HP.cap_frac = [0.58 0.70 0.80 1.00];          % fraction of rated (47 F) heating capacity
HP.COP      = [1.6  2.0  2.5  3.8];

%% DERIVED GEOMETRY --------------------------------------------------------------
G = geometry(B);
fprintf('Building: %.0f ft2, %d people, outdoor air %.0f cfm, infiltration %.0f cfm\n', ...
        G.A_floor, round(G.n_people), G.cfm_oa, G.cfm_inf);
fprintf('UA (Btu/h-F): walls %.1f, roof %.1f, windows %.1f\n\n', G.UA_wall, G.UA_roof, G.UA_win);

%% 1. DESIGN-DAY LOADS (steady state) --------------------------------------------
heat = heating_design(B, G, W);
[cool, cool_hour, cool_profile, Wo_gr, Wi_gr] = cooling_design(B, G, W);
H_total  = sum(heat.values);
C_total  = sum(cool.values);
C_sens   = sum(cool.values(~cool.is_latent));
C_lat    = C_total - C_sens;

fprintf('HEATING design load at %d F: %.0f Btu/h (%.1f Btu/h-ft2)\n', W.To_heat, H_total, H_total/G.A_floor);
for k = 1:numel(heat.names), fprintf('   %-22s %8.0f\n', heat.names{k}, heat.values(k)); end
fprintf('COOLING design load (peak at hour %d): %.0f Btu/h = %.2f tons (%.0f ft2/ton)\n', ...
        cool_hour, C_total, C_total/12000, G.A_floor/(C_total/12000));
fprintf('   sensible %.0f, latent %.0f, sensible heat ratio %.2f\n', C_sens, C_lat, C_sens/C_total);
fprintf('   outdoor humidity %.1f gr/lb, indoor %.1f gr/lb\n', Wo_gr, Wi_gr);
for k = 1:numel(cool.names), fprintf('   %-22s %8.0f\n', cool.names{k}, cool.values(k)); end

%% 2. TRANSIENT SIMULATION --------------------------------------------------------
big = 1e9;
summer = simulate(B, G, W, 'cool', false, C_sens, big, 6);
[sum_peak, i_pk] = max(-summer.Q);
fprintf('\nSUMMER transient: sensible peak %.0f Btu/h at %s vs %.0f steady state (%.1f%% lower)\n', ...
        sum_peak, hhmm(summer.t(i_pk)), C_sens, 100*(1 - sum_peak/C_sens));

winter_const = simulate(B, G, W, 'heat', false, big, H_total, 6);
fprintf('WINTER no setback: peak %.0f Btu/h, %.0f kBtu/day\n', max(winter_const.Q), winter_const.energy/1e3);

cap_factors = [1.00 1.25 1.50];
start_hr = nan(size(cap_factors)); saving = nan(size(cap_factors));
winter_sb = cell(size(cap_factors));
for j = 1:numel(cap_factors)
    for sh = 6.5:-0.25:0                       % latest warm-up start that reaches 69.5 F by 7:00
        r = simulate(B, G, W, 'heat', true, big, H_total*cap_factors(j), sh);
        [~, i7] = min(abs(r.t - 7));
        if r.Ta(i7) >= 69.5
            start_hr(j) = sh; saving(j) = 100*(1 - r.energy/winter_const.energy);
            winter_sb{j} = r; break
        end
    end
    fprintf('   setback, capacity %.2fx design: start warm-up at %s, saves %.1f%% on the design day\n', ...
            cap_factors(j), hhmm(start_hr(j)), saving(j));
end

%% 3. HEAT PUMP SIZING -------------------------------------------------------------
cap_rated = C_total;                           % heat pump sized to the cooling load (common practice)
Tgrid = linspace(W.To_heat, 60, 701);
load_line = H_total * (W.Ti_heat - Tgrid) / (W.Ti_heat - W.To_heat);   % no internal-gain credit
hp_cap = cap_rated * interp1(HP.T, HP.cap_frac, Tgrid, 'linear', 'extrap');
i_bal = find(hp_cap >= load_line, 1, 'first');
T_balance = Tgrid(i_bal);
backup = H_total - cap_rated * interp1(HP.T, HP.cap_frac, W.To_heat);
fprintf('\nHEAT PUMP rated %.0f Btu/h (%.1f tons): balance point %.1f F, backup needed at %d F: %.0f Btu/h = %.1f kW\n', ...
        cap_rated, cap_rated/12000, T_balance, W.To_heat, backup, backup/3412);
q = max(winter_const.Q, 0);
hp_part = min(q, cap_rated * interp1(HP.T, HP.cap_frac, W.To_heat));
kwh_hp  = sum(hp_part) * winter_const.dt / (interp1(HP.T, HP.COP, W.To_heat) * 3412);
kwh_res = sum(q - hp_part) * winter_const.dt / 3412;
fprintf('   design-day electricity: %.0f kWh heat pump + %.0f kWh backup resistance\n', kwh_hp, kwh_res);

%% FIGURES -------------------------------------------------------------------------
c1 = [0.18 0.42 0.71]; c2 = [0.85 0.37 0.01]; c3 = [0.30 0.60 0.30]; c4 = [0.55 0.35 0.65];

f1 = figure('Position', [100 100 1100 420]);
subplot(1,2,1);
barh(heat.values/1000, 'FaceColor', c2); set(gca, 'YTickLabel', heat.names, 'YDir', 'reverse');
xlabel('kBtu/h'); title(sprintf('Heating design load: %.0f kBtu/h at %d ^oF', H_total/1000, W.To_heat)); grid on;
subplot(1,2,2);
cc = repmat(c1, numel(cool.values), 1); cc(cool.is_latent, :) = repmat(c3, sum(cool.is_latent), 1);
b = barh(cool.values/1000, 'FaceColor', 'flat'); b.CData = cc;
set(gca, 'YTickLabel', cool.names, 'YDir', 'reverse');
xlabel('kBtu/h'); title(sprintf('Cooling design load: %.1f tons (blue sensible, green latent)', C_total/12000)); grid on;
save_fig(f1, outdir, 'design_loads.png');

f2 = figure('Position', [100 100 1000 650]);
subplot(2,1,1);
plot(summer.t, summer.To, 'Color', c2, 'LineWidth', 1.5); hold on;
plot(summer.t, summer.Ta, 'Color', c1, 'LineWidth', 1.5);
plot(summer.t, summer.Tm, 'Color', c4, 'LineWidth', 1.5);
xlim([0 24]); xticks(0:3:24); ylabel('^oF'); grid on;
legend('Outdoor', 'Indoor air', 'Building mass', 'Location', 'best');
title('Summer design day (92 ^oF / 75 ^oF wet bulb), occupied 7:00-18:00');
subplot(2,1,2);
plot(summer.t, -summer.Q/1000, 'Color', c1, 'LineWidth', 1.5); hold on;
stairs(0:24, [cool_profile cool_profile(end)]/1000, '--', 'Color', c2, 'LineWidth', 1.2);
xlim([0 24]); xticks(0:3:24); xlabel('Hour of day'); ylabel('Sensible cooling, kBtu/h'); grid on;
legend('Transient model (with thermal mass)', 'Steady-state hourly calculation', 'Location', 'northwest');
save_fig(f2, outdir, 'summer_design_day.png');

f3 = figure('Position', [100 100 1000 650]);
subplot(2,1,1);
plot(winter_const.t, winter_const.Ta, 'k--', 'LineWidth', 1.2); hold on;
cols = {c1, c3, c4}; leg = {'No setback'};
for j = 1:numel(cap_factors)
    if ~isempty(winter_sb{j})
        plot(winter_sb{j}.t, winter_sb{j}.Ta, 'Color', cols{j}, 'LineWidth', 1.5);
        leg{end+1} = sprintf('Setback, %.2fx capacity, start %s', cap_factors(j), hhmm(start_hr(j))); %#ok<AGROW>
    end
end
xline(7, ':'); xlim([0 24]); xticks(0:3:24); ylabel('Indoor air, ^oF'); grid on;
legend(leg, 'Location', 'southeast'); title('Winter design day (-10 ^oF): night setback and optimal start');
subplot(2,1,2);
plot(winter_const.t, winter_const.Q/1000, 'k--', 'LineWidth', 1.2); hold on;
for j = 1:numel(cap_factors)
    if ~isempty(winter_sb{j}), plot(winter_sb{j}.t, winter_sb{j}.Q/1000, 'Color', cols{j}, 'LineWidth', 1.5); end
end
xlim([0 24]); xticks(0:3:24); xlabel('Hour of day'); ylabel('Heating, kBtu/h'); grid on;
save_fig(f3, outdir, 'winter_setback_recovery.png');

f4 = figure('Position', [100 100 800 480]);
plot(Tgrid, load_line/1000, 'Color', c2, 'LineWidth', 2); hold on;
plot(Tgrid, hp_cap/1000, 'Color', c1, 'LineWidth', 2);
plot(T_balance, load_line(i_bal)/1000, 'ko', 'MarkerFaceColor', 'k');
plot([W.To_heat W.To_heat], [hp_cap(1) H_total]/1000, 'Color', c3, 'LineWidth', 4);
text(T_balance + 1.5, load_line(i_bal)/1000 + 6, sprintf('Balance point %.1f ^oF', T_balance));
text(W.To_heat + 1.5, (hp_cap(1) + H_total)/2000, sprintf('Backup %.0f kW', backup/3412));
xlabel('Outdoor temperature, ^oF'); ylabel('kBtu/h'); grid on;
legend('Building heating load', 'Heat pump capacity', 'Location', 'northeast');
title(sprintf('Cold-climate heat pump sized to cooling load (%.1f tons)', cap_rated/12000));
save_fig(f4, outdir, 'heat_pump_balance_point.png');

%% RESULTS FILE --------------------------------------------------------------------
fid = fopen(fullfile(outdir, 'results.txt'), 'w');
fprintf(fid, 'Heating design load: %.0f Btu/h (%.1f Btu/h-ft2)\n', H_total, H_total/G.A_floor);
fprintf(fid, 'Cooling design load: %.0f Btu/h = %.2f tons, SHR %.2f, peak hour %d\n', C_total, C_total/12000, C_sens/C_total, cool_hour);
fprintf(fid, 'Transient sensible cooling peak: %.0f Btu/h (%.1f%% below steady state)\n', sum_peak, 100*(1-sum_peak/C_sens));
for j = 1:numel(cap_factors)
    fprintf(fid, 'Setback at %.2fx capacity: warm-up start %s, design-day saving %.1f%%\n', cap_factors(j), hhmm(start_hr(j)), saving(j));
end
fprintf(fid, 'Heat pump balance point %.1f F; backup %.1f kW at %d F\n', T_balance, backup/3412, W.To_heat);
fclose(fid);
fprintf('\nFigures and results.txt saved to %s\n', outdir);

%% ================================ LOCAL FUNCTIONS =================================
function G = geometry(B)
    G.A_floor = B.L_EW * B.L_NS;
    G.V = G.A_floor * B.H;
    G.faces = {'N', 'E', 'S', 'W'};
    G.az = [0 90 180 270];
    len = [B.L_EW B.L_NS B.L_EW B.L_NS];
    G.A_win  = len * B.H * B.WWR;
    G.A_wall = len * B.H * (1 - B.WWR);
    G.A_roof = G.A_floor;
    G.n_people = B.people_density * G.A_floor;
    G.cfm_inf = B.ACH_inf * G.V / 60;
    G.cfm_oa  = B.Rp * G.n_people + B.Ra * G.A_floor;
    G.UA_wall = B.U_wall * sum(G.A_wall);
    G.UA_roof = B.U_roof * G.A_roof;
    G.UA_win  = B.U_win * sum(G.A_win);
end

function heat = heating_design(B, G, W)
    dT = W.Ti_heat - W.To_heat;
    heat.names  = {'Walls', 'Roof', 'Windows', 'Infiltration', 'Ventilation'};
    heat.values = [G.UA_wall*dT, G.UA_roof*dT, G.UA_win*dT, 1.08*G.cfm_inf*dT, 1.08*G.cfm_oa*dT];
end

function [cool, peak_hr, sens_profile, Wo_gr, Wi_gr] = cooling_design(B, G, W)
    Wo = w_from_wb(W.To_cool, W.Twb_cool, W.P_atm);
    Wi = w_from_rh(W.Ti_cool, W.RH_i, W.P_atm);
    dgr = (Wo - Wi) * 7000;
    Wo_gr = Wo * 7000; Wi_gr = Wi * 7000;
    best = -inf; sens_profile = zeros(1, 24);
    for hr = 1:24
        To = W.To_cool - W.daily_range * W.dr_frac(hr);
        [Ifac, Iroof] = solar(hr - 0.5, W.lat);
        walls = sum(B.U_wall * G.A_wall .* (To + B.aho_wall * Ifac - W.Ti_cool));
        roof  = G.UA_roof * (To + B.aho_roof * Iroof - W.Ti_cool);
        wcond = G.UA_win * (To - W.Ti_cool);
        wsol  = sum(B.SHGC * G.A_win .* Ifac);
        inf_s = 1.08 * G.cfm_inf * (To - W.Ti_cool);
        ven_s = 1.08 * G.cfm_oa * (To - W.Ti_cool);
        int_s = G.n_people * B.q_sens_person + (B.LPD + B.EPD) * G.A_floor * 3.412;
        v = [walls, roof, wcond, wsol, inf_s, ven_s, int_s, ...
             0.68*G.cfm_inf*dgr, 0.68*G.cfm_oa*dgr, G.n_people*B.q_lat_person];
        sens_profile(hr) = sum(v(1:7));
        if sum(v) > best, best = sum(v); peak_hr = hr; vals = v; end
    end
    cool.names = {'Walls', 'Roof', 'Window conduction', 'Window solar', 'Infiltration (sens)', ...
                  'Ventilation (sens)', 'Internal (sens)', 'Infiltration (lat)', 'Ventilation (lat)', 'People (lat)'};
    cool.values = vals;
    cool.is_latent = [false(1, 7) true(1, 3)];
end

function r = simulate(B, G, W, season, setback, cap_cool, cap_heat, start_hr)
    days = 4; dt = 1/60; n = round(days*24/dt);
    C_air = B.air_mult * 0.075 * 0.24 * G.V;
    C_m   = B.C_mass_per_ft2 * G.A_floor;
    UA_int = B.h_int * (sum(G.A_wall) + G.A_roof + G.A_floor);
    UA_opq = G.UA_wall + G.UA_roof;
    if strcmp(season, 'cool'), Ta = W.Ti_cool; else, Ta = W.Ti_heat; end
    Tm = Ta;
    T = zeros(n, 5);                         % t, Ta, Tm, Q, To
    for i = 1:n
        t = (i - 1) * dt; hod = mod(t, 24);
        occ = hod >= 7 && hod < 18;
        on  = hod >= start_hr && hod < 18;
        if strcmp(season, 'cool')
            h0 = floor(hod) + 1; h1 = mod(h0, 24) + 1;
            frac = W.dr_frac(h0) + (W.dr_frac(h1) - W.dr_frac(h0)) * (hod - floor(hod));
            To = W.To_cool - W.daily_range * frac;
            [Ifac, Iroof] = solar(hod, W.lat);
        else
            To = W.To_heat; Ifac = zeros(1, 4); Iroof = 0;
        end
        sol_win = sum(B.SHGC * G.A_win .* Ifac);
        Tsa_UA  = sum(B.U_wall * G.A_wall .* (To + B.aho_wall * Ifac)) + G.UA_roof * (To + B.aho_roof * Iroof);
        if occ, f_le = 1.0; q_ppl = G.n_people * B.q_sens_person; oa = G.cfm_oa;
        else,   f_le = 0.2; q_ppl = 0; oa = 0; end
        q_int  = q_ppl + (B.LPD + B.EPD) * G.A_floor * 3.412 * f_le;
        UA_air = G.UA_win + 1.08 * (G.cfm_inf + oa);
        if setback && ~on, sp_h = W.setback_heat; sp_c = W.setup_cool;
        else,              sp_h = W.Ti_heat;      sp_c = W.Ti_cool; end
        q_air  = UA_air*(To - Ta) + UA_int*(Tm - Ta) + 0.3*sol_win + 0.5*q_int;
        q_mass = (Tsa_UA - UA_opq*Tm) + UA_int*(Ta - Tm) + 0.7*sol_win + 0.5*q_int;
        Ta_free = Ta + dt * q_air / C_air;
        if Ta_free > sp_c
            q_h = -min(C_air * (Ta_free - sp_c) / dt, cap_cool);
        elseif Ta_free < sp_h
            q_h = min(C_air * (sp_h - Ta_free) / dt, cap_heat);
        else
            q_h = 0;
        end
        Ta = Ta_free + dt * q_h / C_air;
        Tm = Tm + dt * q_mass / C_m;
        T(i, :) = [t, Ta, Tm, q_h, To];
    end
    last = T(:, 1) >= (days - 1) * 24;      % report the last (periodic) day
    r.t = T(last, 1)' - (days - 1) * 24; r.Ta = T(last, 2)'; r.Tm = T(last, 3)';
    r.Q = T(last, 4)'; r.To = T(last, 5)'; r.dt = dt;
    r.energy = sum(abs(r.Q)) * dt;
end

function [Ifac, Iroof] = solar(hour_solar, lat)
    % Simplified clear-sky irradiance (Meinel model), July 21, Btu/h-ft2. Faces: N E S W.
    doy = 202;
    decl = 23.45 * sind(360 * (284 + doy) / 365);
    ha = 15 * (hour_solar - 12);
    sin_alt = sind(lat)*sind(decl) + cosd(lat)*cosd(decl)*cosd(ha);
    Ifac = zeros(1, 4); Iroof = 0;
    if sin_alt <= 0.01, return; end
    alt = asind(sin_alt);
    cos_az = (sind(decl) - sin_alt*sind(lat)) / (cosd(alt)*cosd(lat));
    az = acosd(max(-1, min(1, cos_az)));
    if ha > 0, az = 360 - az; end
    dni = 1367 * 0.7^((1/sin_alt)^0.678) * 0.317;
    dhi = 0.1 * dni;
    ghi = dni * sin_alt + dhi;
    Iroof = ghi;
    faz = [0 90 180 270];
    cos_i = cosd(alt) * cosd(az - faz);
    Ifac = dni * max(cos_i, 0) + dhi*0.5 + 0.2*ghi*0.5;
end

function p = psat_psia(T_F)
    Tc = (T_F - 32) / 1.8;
    p = 0.61094 * exp(17.625*Tc / (Tc + 243.04)) * 0.145038;
end

function w = w_from_wb(Tdb, Twb, P)
    ps = psat_psia(Twb); ws = 0.621945 * ps / (P - ps);
    w = ((1093 - 0.556*Twb)*ws - 0.240*(Tdb - Twb)) / (1093 + 0.444*Tdb - Twb);
end

function w = w_from_rh(Tdb, rh, P)
    pw = rh * psat_psia(Tdb);
    w = 0.621945 * pw / (P - pw);
end

function s = hhmm(h)
    if isnan(h), s = 'n/a'; return; end
    s = sprintf('%d:%02d', floor(h), round(60*(h - floor(h))));
end

function save_fig(f, outdir, name)
    try, theme(f, 'light'); catch, set(f, 'Color', 'w'); end   % light figures even in dark-mode MATLAB
    print(f, fullfile(outdir, name), '-dpng', '-r150');
end
