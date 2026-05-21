function T = summarize_vehicle_scenarios(results)
%SUMMARIZE_VEHICLE_SCENARIOS Compact post-run table for scenario matrix.
% Columns include:
%   - mode dwell statistics (n transitions, min dwell)
%   - earliest fault onset time [s]
%   - FC response latency [s] after first fault
%
% Usage:
%   T = summarize_vehicle_scenarios(results)

    if nargin < 1 || isempty(results)
        error('summarize_vehicle_scenarios:BadInput', ...
            'Pass the struct array returned by run_vehicle_scenario_matrix().');
    end

    n = numel(results);
    names = strings(n,1);
    passv = false(n,1);
    nTransitions = nan(n,1);
    minDwellSec = nan(n,1);
    firstFaultSec = nan(n,1);
    fcResponseLatencySec = nan(n,1);
    abortSeen = false(n,1);
    reason = strings(n,1);

    for i = 1:n
        names(i) = string(results(i).name);
        passv(i) = logical(results(i).pass);
        abortSeen(i) = logical(results(i).abortSeen);
        reason(i) = string(results(i).reason);

        if isfield(results(i), 'modeReport') && ~isempty(results(i).modeReport)
            nTransitions(i) = results(i).modeReport.nTransitions;
            minDwellSec(i) = results(i).modeReport.minDwellSec;
        end

        if isfield(results(i), 'telemetry') && ~isempty(results(i).telemetry)
            y = results(i).telemetry;
            % In QuickMode, mode validation is skipped and these may be NaN.
            % Recover transition stats directly from telemetry for reporting.
            if ~isfinite(nTransitions(i)) || ~isfinite(minDwellSec(i))
                [nTransitions(i), minDwellSec(i)] = localModeStats(y);
            end
            [firstFaultSec(i), fcResponseLatencySec(i)] = localFaultResponseLatency(y);
        end
    end

    T = table(names, passv, nTransitions, minDwellSec, firstFaultSec, ...
              fcResponseLatencySec, abortSeen, reason, ...
              'VariableNames', {'scenario','pass','nTransitions','minDwellSec', ...
              'firstFaultSec','fcResponseLatencySec','abortSeen','reason'});

    fprintf('\nCompact Vehicle-Level Report\n');
    disp(T);

    fprintf('Fault columns tracked: alpha_exceed, q_exceed, low_fuel, flameout, cowl_lag_exceed, actuator_saturation, thermal_exceed, bus_power_low\n');
    fprintf('FC response latency metric: min time from first fault to either mode change or abort_req assertion.\n');
end

function [tFault, latency] = localFaultResponseLatency(y)
    t = y(:,1);
    mode = round(y(:,25));
    if size(y,2) >= 46
        % Expanded layout (time + 45 channels)
        faultCols = 38:45;
        abortCol = 46;
    elseif size(y,2) >= 41
        % Legacy layout (time + 40 channels)
        faultCols = 32:39;
        abortCol = 40;
    else
        tFault = nan;
        latency = nan;
        return;
    end

    % Arm fault timing only after startup transient and first ignition command.
    % This suppresses expected startup flameout semantics from dominating stats.
    tArm = 3.5;
    if size(y,2) >= 26
        idxIgnCmd = find(y(:,26) > 0.5, 1, 'first');
        if ~isempty(idxIgnCmd)
            tArm = max(tArm, t(idxIgnCmd));
        end
    end

    onset = nan(1, numel(faultCols));
    for k = 1:numel(faultCols)
        m = (t >= tArm);
        v = y(:,faultCols(k));

        % Flameout flag can be true by construction before ignition sequence.
        % For latency reporting, only count flameout after ignition was commanded.
        isFlameoutCol = (size(y,2) >= 46 && faultCols(k) == 41) || ...
                       (size(y,2) >= 41 && faultCols(k) == 35);
        if isFlameoutCol && size(y,2) >= 26
            m = m & (y(:,26) > 0.5);
        end

        idx = find(m & (v > 0.5), 1, 'first');
        if ~isempty(idx)
            onset(k) = t(idx);
        end
    end

    if all(~isfinite(onset))
        tFault = nan;
        latency = nan;
        return;
    end

    tFault = min(onset(isfinite(onset)));
    idxFault = find(t >= tFault, 1, 'first');
    modeAtFault = mode(idxFault);

    idxModeResp = find(t >= tFault & mode ~= modeAtFault, 1, 'first');
    idxAbortResp = find(t >= tFault & y(:,abortCol) > 0.5, 1, 'first');

    tCandidates = [];
    if ~isempty(idxModeResp)
        tCandidates(end+1) = t(idxModeResp); %#ok<AGROW>
    end
    if ~isempty(idxAbortResp)
        tCandidates(end+1) = t(idxAbortResp); %#ok<AGROW>
    end

    if isempty(tCandidates)
        latency = nan;
    else
        latency = min(tCandidates) - tFault;
    end
end

function [nTransitions, minDwellSec] = localModeStats(y)
    nTransitions = NaN;
    minDwellSec = NaN;
    if isempty(y) || size(y,2) < 25
        return;
    end

    t = y(:,1);
    mode = round(y(:,25));
    idx = find(diff(mode(:)) ~= 0) + 1;
    nTransitions = numel(idx);

    if nTransitions < 2
        minDwellSec = NaN;
        return;
    end

    dt = diff(t(idx));
    dt = dt(dt > 0);
    if ~isempty(dt)
        minDwellSec = min(dt);
    end
end
