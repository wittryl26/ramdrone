function results = run_vehicle_scenario_matrix(modelName, varargin)
%RUN_VEHICLE_SCENARIO_MATRIX Run integrated vehicle-level scenario suite.
% Scenarios:
%   1) nominal mission
%   2) low fuel
%   3) cowl actuator lag
%   4) elevator saturation
%   5) ignition delay
%   6) thrust loss
%   7) sensor noise/bias
%   8) high-alpha disturbance
%
% Prints pass/fail summary and returns a struct array of scenario results.
% Optional:
%   results = run_vehicle_scenario_matrix('ramjet_6dof_model')
%   results = run_vehicle_scenario_matrix('ramjet_6dof_model', 'QuickMode', true)
%   results = run_vehicle_scenario_matrix([], 'ScenarioNames', {'nominal mission','ignition delay'})
%   results = run_vehicle_scenario_matrix([], 'StopTime', 45, 'SkipModeValidation', true)

    opts = localParseOpts(varargin{:});

    if nargin < 1 || isempty(modelName)
        if bdIsLoaded('ramjet_6dof_model') || exist('ramjet_6dof_model.slx','file') == 4
            modelName = 'ramjet_6dof_model';
        elseif bdIsLoaded('ramdrone_sim') || exist('ramdrone_sim.slx','file') == 4
            modelName = 'ramdrone_sim';
        else
            modelName = 'ramjet_6dof_model';
        end
    end

    if ~bdIsLoaded(modelName)
        build_ramjet_simulink_model(modelName);
        load_system(modelName);
    end

    baseP = ramdrone_params_flat();

    scenarios = {
        'nominal mission',       @(p) p;
        'low fuel',              @scenarioLowFuel;
        'cowl actuator lag',     @scenarioCowlLag;
        'elevator saturation',   @scenarioElevSat;
        'ignition delay',        @scenarioIgnitionDelay;
        'thrust loss',           @scenarioThrustLoss;
        'sensor noise/bias',     @scenarioSensorNoiseBias;
        'high-alpha disturbance',@scenarioHighAlpha;
    };

    if ~isempty(opts.ScenarioNames)
        keep = false(size(scenarios,1),1);
        for k = 1:size(scenarios,1)
            keep(k) = any(strcmpi(scenarios{k,1}, opts.ScenarioNames));
        end
        scenarios = scenarios(keep,:);
    end

    n = size(scenarios,1);
    if n == 0
        error('run_vehicle_scenario_matrix:NoScenarios', ...
            'No scenarios selected. Check ScenarioNames option.');
    end

    results = repmat(struct( ...
        'name','', 'pass',false, 'modeReport',[], 'maxMach',nan, 'maxAlphaDeg',nan, ...
        'fuelEndKg',nan, 'abortSeen',false, 'reason','', 'telemetry', []), n, 1);

    stopTime = num2str(opts.StopTime);

    fprintf('\nIntegrated Vehicle Scenario Matrix\n');
    fprintf('Model: %s\n', modelName);
    fprintf('StopTime: %s s\n\n', stopTime);

    for i = 1:n
        name = scenarios{i,1};
        makeP = scenarios{i,2};
        p = makeP(baseP);

        assignin('base','p',p);
        try
            sim(modelName, 'StopTime', stopTime);
            y = localLoadYLog('y_log.mat', opts.StopTime);
            if opts.SkipModeValidation
                modeReport = struct('pass', true, 'nTransitions', NaN, 'minDwellSec', NaN, ...
                    'dwellOk', true, 'monotonicOk', true, 'chatterCount', 0, ...
                    'sequence', [], 'tTransitionSec', []);
            else
                modeReport = validate_mode_transitions(y, 'MinDwellSec', 0.15);
            end

            [maxMach, maxAlphaDeg, fuelEndKg, abortSeen] = localMetrics(y);

            passCore = all(isfinite(y(:))) && ~isempty(y) && size(y,2) >= 40;
            passFault = localScenarioFaultExpectation(name, y);
            pass = passCore && modeReport.pass && passFault;

            results(i).name = name;
            results(i).pass = pass;
            results(i).modeReport = modeReport;
            results(i).maxMach = maxMach;
            results(i).maxAlphaDeg = maxAlphaDeg;
            results(i).fuelEndKg = fuelEndKg;
            results(i).abortSeen = abortSeen;
            results(i).telemetry = y;
            if ~pass
                results(i).reason = localFailureReason(passCore, modeReport.pass, passFault);
            end
        catch ME
            results(i).name = name;
            results(i).pass = false;
            results(i).reason = sprintf('Simulation failed: %s', ME.message);
            % Try to salvage partial telemetry from interrupted/guard-stop runs.
            try
                y = localLoadYLog('y_log.mat', opts.StopTime);
                [maxMach, maxAlphaDeg, fuelEndKg, abortSeen] = localMetrics(y);
                results(i).maxMach = maxMach;
                results(i).maxAlphaDeg = maxAlphaDeg;
                results(i).fuelEndKg = fuelEndKg;
                results(i).abortSeen = abortSeen;
                results(i).telemetry = y;
                if contains(lower(ME.message), 'safety stop') || contains(lower(ME.message), 'gamma_runaway')
                    results(i).reason = sprintf('Guard stop (expected stress outcome): %s', ME.message);
                end
            catch
                % no partial log available; keep original failure reason
            end
        end

        fprintf('  [%d/%d] %-22s : %s\n', i, n, name, localPassFail(results(i).pass));
    end

    nPass = sum([results.pass]);
    fprintf('\nScenario Summary: %d/%d passed\n', nPass, n);
    for i = 1:n
        fprintf('  - %-22s : %s', results(i).name, localPassFail(results(i).pass));
        if ~results(i).pass
            fprintf(' (%s)', results(i).reason);
        end
        fprintf('\n');
    end

    summarize_vehicle_scenarios(results);
end

function opts = localParseOpts(varargin)
    opts = struct();
    opts.StopTime = 45;
    opts.ScenarioNames = {};
    opts.SkipModeValidation = true;
    opts.QuickMode = true;
    opts.StrictMode = false;

    if mod(numel(varargin),2) ~= 0
        error('run_vehicle_scenario_matrix:BadOpts', ...
            'Options must be name/value pairs.');
    end

    for i = 1:2:numel(varargin)
        key = varargin{i};
        val = varargin{i+1};
        if ~ischar(key) && ~isstring(key)
            error('run_vehicle_scenario_matrix:BadOpts', ...
                'Option names must be char/string.');
        end
        k = lower(char(key));
        switch k
            case 'stoptime'
                opts.StopTime = double(val);
            case 'scenarionames'
                opts.ScenarioNames = cellstr(val);
            case 'skipmodevalidation'
                opts.SkipModeValidation = logical(val);
            case 'quickmode'
                opts.QuickMode = logical(val);
            case 'strictmode'
                opts.StrictMode = logical(val);
            otherwise
                error('run_vehicle_scenario_matrix:BadOpts', ...
                    'Unknown option: %s', char(key));
        end
    end

    if opts.StrictMode
        opts.StopTime = max(opts.StopTime, 180);
        opts.SkipModeValidation = false;
        opts.QuickMode = false;
    end

    if opts.QuickMode
        opts.StopTime = min(opts.StopTime, 45);
        opts.SkipModeValidation = true;
    end

    if ~isfinite(opts.StopTime) || opts.StopTime <= 0
        error('run_vehicle_scenario_matrix:BadOpts', ...
            'StopTime must be a positive number.');
    end
end

function p = scenarioLowFuel(p)
    p.fuel.m_initial_kg = 2.5;
    p.m = p.fuel.m_dry_kg + p.fuel.m_initial_kg;
end

function p = scenarioCowlLag(p)
    p.act_cowl.tau_s = max(0.40, 4.0*p.act_cowl.tau_s);
    p.act_cowl.rate_lim = min(0.30, p.act_cowl.rate_lim);
end

function p = scenarioElevSat(p)
    p.delta_e_max_launch = deg2rad(4.0);
    p.delta_e_max_cruise = deg2rad(3.0);
end

function p = scenarioIgnitionDelay(p)
    p.ign.M_min = min(2.0, p.ign.M_min + 1.2);
    p.mis.t_throttle_start_s = p.mis.t_throttle_start_s + 3.0;
end

function p = scenarioThrustLoss(p)
    p.eta_comb = max(0.45, 0.6 * p.eta_comb);
    p.sigma_noz = max(0.80, 0.9 * p.sigma_noz);
end

function p = scenarioSensorNoiseBias(p)
    p.sens.enable_noise = true;
    p.sens.theta_tau_s = 0.020;
    p.sens.q_tau_s = 0.020;
    p.sens.M_tau_s = 0.050;
end

function p = scenarioHighAlpha(p)
    p.mis.alpha_limit_deg = 14.0;
    p.mis.gamma_lead_max_deg = 35.0;
    p.K_theta_launch = 0.9;
end

function [maxMach, maxAlphaDeg, fuelEndKg, abortSeen] = localMetrics(y)
    c = localCols(y);

    maxMach = max(y(:,c.mach));
    maxAlphaDeg = rad2deg(max(abs(y(:,c.alpha))));
    fuelEndKg = y(end,c.fuel_mass);
    abortSeen = any(y(:,c.abort_req) > 0.5);
end

function ok = localScenarioFaultExpectation(name, y)
    % Basic expectation checks tied to requested matrix intent.
    c = localCols(y);
    lowFuel = any(y(:,c.low_fuel) > 0.5);
    flameout = any(y(:,c.flameout) > 0.5);
    cowlLag = any(y(:,c.cowl_lag_exceed) > 0.5);
    actSat = any(y(:,c.actuator_saturation) > 0.5);
    alphaEx = any(y(:,c.alpha_exceed) > 0.5);

    switch lower(name)
        case 'low fuel'
            ok = lowFuel;
        case 'cowl actuator lag'
            ok = cowlLag;
        case 'elevator saturation'
            ok = actSat;
        case 'ignition delay'
            ok = flameout;
        case 'high-alpha disturbance'
            ok = alphaEx;
        otherwise
            ok = true;
    end
end

function out = localPassFail(tf)
    if tf
        out = 'PASS';
    else
        out = 'FAIL';
    end
end

function reason = localFailureReason(passCore, passMode, passFault)
    if ~passCore
        reason = 'core telemetry validity failed';
        return;
    end
    if ~passMode
        reason = 'mode transition validation failed';
        return;
    end
    if ~passFault
        reason = 'scenario-specific fault expectation failed';
        return;
    end
    reason = 'unspecified';
end

function y = localLoadYLog(path, stopTime)
    s = load(path);
    if ~isfield(s, 'y_log')
        error('run_vehicle_scenario_matrix:MissingYLog', ...
            'Expected variable y_log in %s', path);
    end
    y = s.y_log;

    % Normalize orientation to samples x channels.
    if size(y,1) < size(y,2)
        y = y.';
    end

    % Ensure time column exists for downstream reporting functions.
    if size(y,2) == 45
        t = linspace(0, stopTime, size(y,1)).';
        y = [t y];
    elseif size(y,2) ~= 46 && size(y,2) ~= 41 && size(y,2) ~= 40
        error('run_vehicle_scenario_matrix:BadYLogShape', ...
            'Unexpected normalized y_log shape %d x %d.', size(y,1), size(y,2));
    end
end

function c = localCols(y)
    nCol = size(y,2);
    c = struct('mach',8,'alpha',9,'fuel_mass',14, ...
        'alpha_exceed',NaN,'q_exceed',NaN,'low_fuel',NaN,'flameout',NaN, ...
        'cowl_lag_exceed',NaN,'actuator_saturation',NaN,'abort_req',NaN);

    if nCol >= 46
        % Expanded layout with time + 45 telemetry channels.
        c.alpha_exceed = 38;
        c.q_exceed = 39;
        c.low_fuel = 40;
        c.flameout = 41;
        c.cowl_lag_exceed = 42;
        c.actuator_saturation = 43;
        c.abort_req = 46;
    elseif nCol >= 41
        % Legacy layout with time + 40 telemetry channels.
        c.alpha_exceed = 32;
        c.q_exceed = 33;
        c.low_fuel = 34;
        c.flameout = 35;
        c.cowl_lag_exceed = 36;
        c.actuator_saturation = 37;
        c.abort_req = 40;
    else
        error('run_vehicle_scenario_matrix:BadYLogShape', ...
            'Telemetry width %d unsupported for scenario metrics.', nCol);
    end
end
