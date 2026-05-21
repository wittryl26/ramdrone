function report = validate_mode_transitions(y_log, varargin)
%VALIDATE_MODE_TRANSITIONS Validate FC mode progression and chatter behavior.
% Usage:
%   report = validate_mode_transitions(y_log)
%   report = validate_mode_transitions(y_log, 'MinDwellSec', 0.2)
%
% y_log can be:
%   - numeric telemetry matrix from y_log.mat
%   - path to MAT file containing variable y_log
%
% Telemetry layout expectation:
%   col 1  : time [s]
%   col 25 : flight computer mode

    p = inputParser;
    addParameter(p, 'MinDwellSec', 0.2, @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(p, 'AllowedForwardSteps', [0 1], @(x) isnumeric(x));
    parse(p, varargin{:});

    y = localLoadYLog(y_log);
    if size(y,2) < 25
        error('validate_mode_transitions:BadTelemetry', ...
            'Expected at least 25 columns in y_log, got %d.', size(y,2));
    end

    t = y(:,1);
    mode_raw = y(:,25);
    mode = round(mode_raw);

    [change_idx, from_mode, to_mode] = localTransitions(mode);
    t_change = t(change_idx);

    dwell_ok = true;
    min_dwell = NaN;
    if numel(t_change) >= 2
        dt_all = diff(t_change);
        % Ignore non-positive gaps due to repeated/non-monotonic timestamps
        % in partially-written logs from interrupted simulations.
        dt = dt_all(dt_all > 0);
        if ~isempty(dt)
            min_dwell = min(dt);
            dwell_ok = all(dt >= p.Results.MinDwellSec);
        else
            dwell_ok = true;
        end
    end

    monotonic_ok = true;
    forward_steps = p.Results.AllowedForwardSteps;
    reverse_ok = @(a,b) (b == 5 || b == 6) && (b >= a);
    for k = 1:numel(from_mode)
        step = to_mode(k) - from_mode(k);
        if ~ismember(step, forward_steps) && ~reverse_ok(from_mode(k), to_mode(k))
            monotonic_ok = false;
            break;
        end
    end

    chatter_count = 0;
    for k = 2:numel(to_mode)
        if to_mode(k) == from_mode(k-1) && (t_change(k) - t_change(k-1)) < 1.0
            chatter_count = chatter_count + 1;
        end
    end

    report = struct();
    report.pass = dwell_ok && monotonic_ok && (chatter_count == 0);
    report.nTransitions = numel(change_idx);
    report.sequence = [mode(1); to_mode(:)];
    report.tTransitionSec = t_change(:);
    report.minDwellSec = min_dwell;
    report.dwellOk = dwell_ok;
    report.monotonicOk = monotonic_ok;
    report.chatterCount = chatter_count;

    fprintf('\nMode Transition Validation\n');
    fprintf('  pass           : %d\n', report.pass);
    fprintf('  nTransitions   : %d\n', report.nTransitions);
    if isnan(report.minDwellSec)
        fprintf('  minDwellSec    : n/a\n');
    else
        fprintf('  minDwellSec    : %.3f\n', report.minDwellSec);
    end
    fprintf('  dwellOk        : %d\n', report.dwellOk);
    fprintf('  monotonicOk    : %d\n', report.monotonicOk);
    fprintf('  chatterCount   : %d\n', report.chatterCount);
    fprintf('  sequence       : [%s]\n', num2str(report.sequence.'));
end

function y = localLoadYLog(in)
    if isnumeric(in)
        y = in;
        return;
    end
    if isstring(in) || ischar(in)
        s = load(char(in));
        if ~isfield(s, 'y_log')
            error('validate_mode_transitions:MissingVar', ...
                'MAT file does not contain variable y_log.');
        end
        y = s.y_log;
        return;
    end
    error('validate_mode_transitions:BadInput', ...
        'Input must be numeric y_log or path to MAT file.');
end

function [idx, from_mode, to_mode] = localTransitions(mode)
    d = diff(mode(:));
    idx = find(d ~= 0) + 1;
    if isempty(idx)
        from_mode = [];
        to_mode = [];
        return;
    end
    from_mode = mode(idx - 1);
    to_mode = mode(idx);
end
