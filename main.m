% TVP-BVAR WITH SIGN AND ZERO RESTRICTIONS FOR THE EURO AREA (monthly data)
% Everything is controlled from this file. The identification is in restrictions.m
clear;  close all
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root,'helpfunctions'), fullfile(root,'checks'), fullfile(root,'plots'));
results = fullfile(root,'results');  figures = fullfile(root,'figures');

%% 1. WHAT TO RUN
estimate         = true;      % run the chains (false: use those already in results/)
check_converged  = true;      % convergence checks of the online appendix, section II
check_simulation = false;     % recovery of a known structural break, appendix section V
check_sampler    = false;     % does the code sample the right distribution? (Geweke, 2004)
make_figures     = true;

%% 2. DATA: READING AND TRANSFORMATIONS
% Variables that do not react on impact go first. persistence: prior mean of the own first lag
variables = cell2table({
%    name       column in the Excel   transform   persistence
    "IP"        "IP"                  "dlog"      0
    "Core"      "HICP_core"           "dlog"      0              % "HICP" for the headline index
    "Brent"     "Brent"               "dlog"      0
    "Y1"        "Y1_AAA"              "level"     1
    "Lending"   "Lending_rate_NFC"    "level"     1
    "CISS"      "CISS"                "level"     0.8
    }, 'VariableNames', {'name','column','transform','persistence'});
first_month = datetime(2004,9,1);  last_month = datetime(2026,9,1);

raw  = readtable(fullfile(root,'data','data_ea.xlsx'), 'Sheet','Mensual');
data = zeros(height(raw), height(variables));
for i = 1:height(variables)
    x = raw.(variables.column(i));
    if variables.transform(i) == "dlog", x = [NaN; 100*diff(log(x))]; end    % monthly growth, %
    data(:,i) = x;                                                           % levels: as published
end
keep = raw.date >= first_month & raw.date <= last_month;
data = data(keep,:);  dates = raw.date(keep);
assert(~any(isnan(data),'all'), 'Missing data: change the sample or the variables');

%% 3. MODEL
model.lags             = 2;
model.covid.on         = true;                    % Lenza and Primiceri (2022) correction: true / false
model.covid.start      = datetime(2020,3,1);
model.prior.tightness  = 0.2;                     % Minnesota prior of B_1
model.prior.cross      = 0.5;                     % lags of other variables, relative to own lags
model.prior.constant   = 1;
model.prior.T0         = 40;                      % months of information in the prior of Sigma_1
model.prior.k_B        = 0.015;                   % size of the time variation of B
model.prior.k_z        = 0.1;
M = build_model(data, dates, variables, restrictions(), model);

%% 4. SAMPLER
sampler.chains    = 6;                            % from different starting points, in parallel
sampler.draws     = 450000;                       % per chain, burn-in included (2.7 million in all)
sampler.burn      = 90000;
sampler.thin      = 150;                          % keep one of every thin draws
sampler.block     = 1;                           % months of B moved together (1: month by month, single_move_B)
sampler.rotations = 2;                            % steps for Q per iteration
sampler.checkpoint = 15000;                       % save the progress every so many draws
files = arrayfun(@(c) fullfile(results,sprintf('chain_%d.mat',c)), 1:sampler.chains, 'UniformOutput',false);

if estimate
    estimate_chains(M, sampler, files);
    save(fullfile(results,'model.mat'), 'M','sampler','variables','model');
end

%% 5. CHECKS
if check_sampler,    sampler_test(); end
if check_converged
    convergence_report(M, files, "Monetary", figures);
    volatility_check(M, files, figures);
end
if check_simulation, simulation_check(data, dates, variables, restrictions(), model, sampler, results, figures); end

%% 6. FIGURES
if make_figures
    plot_irf(M, files, datetime([2006 2014 2023],6,1), 36, figures);     % dates to compare, months ahead
    plot_irf_over_time(M, files, 12, figures);                           % months after the shock
    plot_historical_decomposition(M, files, figures);
    plot_volatilities(M, files, figures);
    plot_sigma_diag(M, files, figures);
    plot_A1(M, files, 1, figures);                                       % lag shown
    plot_prior_posterior(M, files, figures);
    plot_taylor_rule(M, files, "Monetary", "Y1", ["IP" "Core"], figures);
end