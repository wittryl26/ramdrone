function report = extract_control_doc_metrics(ylogPath, stopTimeSec)
%EXTRACT_CONTROL_DOC_METRICS Build documentation metrics from y_log output.
% Usage:
%   report = extract_control_doc_metrics();
%   report = extract_control_doc_metrics('y_log.mat');
%   report = extract_control_doc_metrics('y_log.mat', 30);
%
% Expects y_log array with current telemetry mapping from
% build_ramjet_simulink_model.m.

    if nargin < 1 || isempty(ylogPath)
        ylogPath = 'y_log.mat';
    end
    if nargin < 2 || isempty(stopTimeSec)
        stopTimeSec = 30;
    end

    s = load(ylogPath);
    if ~isfield(s, 'y_log')
        error('extract_control_doc_metrics:MissingYLog', ...
            'Expected variable y_log in %s', ylogPath);
    end
    yraw = s.y_log;
    [ySig, t, info] = localNormalizeYLog(yraw, stopTimeSec);
    c = localCols(size(ySig,2));

    if size(ySig,2) < c.abort_req
        error('extract_control_doc_metrics:BadShape', ...
            'Expected >= %d signal columns after normalization, got %d.', c.abort_req, size(ySig,2));
    end

    q = ySig(:,c.q);
    delta_e = ySig(:,c.delta_e);

    report = struct();
    report.global.max_abs_delta_e_deg = rad2deg(max(abs(delta_e)));
    report.global.max_abs_q_degps = rad2deg(max(abs(q)));
    report.global.max_mach = max(ySig(:,c.M));
    report.global.max_abs_alpha_deg = rad2deg(max(abs(ySig(:,c.alpha))));

    report.windows.transition = localWindowStats(t, delta_e, q, 3.5, 8.0);
    report.windows.disturbance = localWindowStats(t, delta_e, q, 8.0, 20.0);
    report.windows.near_instability = localWindowStats(t, delta_e, q, 20.0, max(t));

    report.onsets.alpha_exceed_s = localFirstOnset(t, ySig(:,c.alpha_exceed) > 0.5);
    report.onsets.q_exceed_s = localFirstOnset(t, ySig(:,c.q_exceed) > 0.5);
    report.onsets.abort_req_s = localFirstOnset(t, ySig(:,c.abort_req) > 0.5);

    mode = round(ySig(:,c.mode));
    report.mode.sequence = localModeSequence(mode);
    report.mode.n_transitions = max(numel(report.mode.sequence)-1, 0);
    report.mode.n_transitions_3_4 = localCountTransitions34(report.mode.sequence);
    report.mode.n_transitions_3_to_4 = localCountDirectedTransitions(report.mode.sequence, 3, 4);
    report.mode.n_transitions_4_to_3 = localCountDirectedTransitions(report.mode.sequence, 4, 3);
    report.mode.transitions_3_4_per_s = report.mode.n_transitions_3_4 / max(t(end) - t(1), eps);
    report.mode.events = localModeEvents(t, mode, ySig, c);
    report.debug = info;

    % Steady-state control proxy near end of run
    t_end = max(t);
    m = (t >= max(t_end - 5.0, min(t))) & (t <= t_end);
    if any(m)
        report.steady.mean_delta_e_deg_last5s = rad2deg(mean(delta_e(m)));
        report.steady.mean_q_degps_last5s = rad2deg(mean(q(m)));
    else
        report.steady.mean_delta_e_deg_last5s = NaN;
        report.steady.mean_q_degps_last5s = NaN;
    end

    fprintf('\nControl Documentation Metrics\n');
    fprintf('  y_log shape (raw)      : %d x %d\n', info.rawRows, info.rawCols);
    fprintf('  y_log shape (signals)  : %d x %d\n', size(ySig,1), size(ySig,2));
    fprintf('  time source            : %s\n', info.timeSource);
    fprintf('  max |delta_e| [deg]   : %.3f\n', report.global.max_abs_delta_e_deg);
    fprintf('  max |q| [deg/s]       : %.3f\n', report.global.max_abs_q_degps);
    fprintf('  max Mach              : %.3f\n', report.global.max_mach);
    fprintf('  max |alpha| [deg]     : %.3f\n', report.global.max_abs_alpha_deg);
    fprintf('  first alpha_exceed [s]: %s\n', localFmt(report.onsets.alpha_exceed_s));
    fprintf('  first q_exceed [s]    : %s\n', localFmt(report.onsets.q_exceed_s));
    fprintf('  first abort_req [s]   : %s\n', localFmt(report.onsets.abort_req_s));

    fprintf('\nWindowed Effort\n');
    localPrintWindow('transition', report.windows.transition);
    localPrintWindow('disturbance', report.windows.disturbance);
    localPrintWindow('near-instability', report.windows.near_instability);

    fprintf('\nMode Sequence (preview): [%s]\n', localSeqPreview(report.mode.sequence, 80));
    fprintf('  transitions total     : %d\n', report.mode.n_transitions);
    fprintf('  transitions 3<->4     : %d (%.3f /s)\n', ...
        report.mode.n_transitions_3_4, report.mode.transitions_3_4_per_s);
    fprintf('  transitions 3->4      : %d\n', report.mode.n_transitions_3_to_4);
    fprintf('  transitions 4->3      : %d\n', report.mode.n_transitions_4_to_3);
    localPrintModeEvents(report.mode.events, 12);

    assignin('base','control_doc_report',report);
    save('control_doc_report.mat','report');
    fprintf('Saved: control_doc_report.mat and workspace var control_doc_report\n');

    localSanityCheck(report);
end

function c = localCols(nSig)
    % Signal-only mapping (without optional time column).
    % Supports two known layouts:
    %   - 39/40-ish legacy compact telemetry
    %   - 45-signal expanded telemetry (state[6] + 39 scalar channels)
    c = struct();
    c.u = 1;
    c.w = 2;
    c.q = 3;          % state(3)
    c.theta = 4;

    if nSig >= 45
        % Expanded layout from current TelMux wiring.
        c.M = 7;
        c.alpha = 8;
        c.delta_e = 10;
        c.mode = 24;
        c.flame_on = 26;
        c.combustion_valid = 27;
        c.alpha_exceed = 37;
        c.q_exceed = 38;
        c.flameout = 40;
        c.abort_req = 45;
    elseif nSig >= 39
        % Legacy compact layout.
        c.M = 7;
        c.alpha = 8;
        c.delta_e = 10;
        c.mode = 24;
        c.flame_on = NaN;
        c.combustion_valid = NaN;
        c.alpha_exceed = 31;
        c.q_exceed = 32;
        c.flameout = 35;
        c.abort_req = 39;
    else
        error('extract_control_doc_metrics:BadShape', ...
            'Unsupported signal width %d for known mappings.', nSig);
    end
end

function [ySig, t, info] = localNormalizeYLog(yraw, stopTimeSec)
    info = struct();
    info.rawRows = size(yraw,1);
    info.rawCols = size(yraw,2);

    y = yraw;
    if size(y,1) < size(y,2)
        % Common case: data saved transposed (channels x samples)
        y = y.';
    end

    n = size(y,1);
    m = size(y,2);
    info.transposed = (size(yraw,1) < size(yraw,2));

    if m == 46
        % Expanded format with time + 45 signals.
        tCand = y(:,1);
        if localLooksLikeTime(tCand)
            t = tCand;
            info.timeSource = 'y_log col 1';
        else
            t = linspace(0, stopTimeSec, n).';
            info.timeSource = 'synthetic (fallback from bad time col)';
        end
        ySig = y(:,2:end);
    elseif m == 45
        % Expanded signal-only format.
        t = linspace(0, stopTimeSec, n).';
        info.timeSource = 'synthetic (no time column in y_log)';
        ySig = y;
    elseif m == 41
        % First column is time, remaining 40 are signals.
        tCand = y(:,1);
        if localLooksLikeTime(tCand)
            t = tCand;
            info.timeSource = 'y_log col 1';
        else
            t = linspace(0, stopTimeSec, n).';
            info.timeSource = 'synthetic (fallback from bad time col)';
        end
        ySig = y(:,2:end);
    elseif m == 40
        % Signal-only output; synthesize time from stop time.
        t = linspace(0, stopTimeSec, n).';
        info.timeSource = 'synthetic (no time column in y_log)';
        ySig = y;
    else
        error('extract_control_doc_metrics:BadShape', ...
            'Unexpected y_log shape after normalization: %d x %d (need 40/41 or 45/46 columns).', n, m);
    end
end

function tf = localLooksLikeTime(v)
    v = v(:);
    if ~isnumeric(v) || numel(v) < 5 || any(~isfinite(v))
        tf = false;
        return;
    end
    dv = diff(v);
    tf = all(dv >= -1e-12) && (max(v) - min(v) > 1.0);
end

function localSanityCheck(report)
    suspicious = false;
    if report.global.max_mach > 20
        suspicious = true;
    end
    if report.global.max_abs_delta_e_deg > 200
        suspicious = true;
    end
    if report.global.max_abs_q_degps > 2000
        suspicious = true;
    end
    if suspicious
        warning('extract_control_doc_metrics:SuspiciousValues', ...
            ['Extracted values look extreme. Verify y_log source and mapping. ' ...
             'If using a different telemetry layout, update extractor indices.']);
    end
end

function w = localWindowStats(t, delta_e, q, t0, t1)
    m = (t >= t0) & (t <= t1);
    if ~any(m)
        w = struct('t0',t0,'t1',t1,'max_abs_delta_e_deg',NaN,'max_abs_q_degps',NaN);
        return;
    end
    w = struct();
    w.t0 = t0;
    w.t1 = t1;
    w.max_abs_delta_e_deg = rad2deg(max(abs(delta_e(m))));
    w.max_abs_q_degps = rad2deg(max(abs(q(m))));
end

function t0 = localFirstOnset(t, flag)
    idx = find(flag, 1, 'first');
    if isempty(idx)
        t0 = NaN;
    else
        t0 = t(idx);
    end
end

function seq = localModeSequence(mode)
    if isempty(mode)
        seq = [];
        return;
    end
    d = [true; diff(mode(:)) ~= 0];
    seq = mode(d).';
end

function n = localCountTransitions34(seq)
    if numel(seq) < 2
        n = 0;
        return;
    end
    a = seq(1:end-1);
    b = seq(2:end);
    n = sum((a == 3 & b == 4) | (a == 4 & b == 3));
end

function n = localCountDirectedTransitions(seq, fromMode, toMode)
    if numel(seq) < 2
        n = 0;
        return;
    end
    a = seq(1:end-1);
    b = seq(2:end);
    n = sum((a == fromMode) & (b == toMode));
end

function s = localSeqPreview(seq, maxElems)
    if isempty(seq)
        s = '';
        return;
    end
    n = numel(seq);
    if n <= maxElems
        s = num2str(seq);
    else
        head = seq(1:maxElems);
        s = sprintf('%s ... (%d more)', num2str(head), n - maxElems);
    end
end

function ev = localModeEvents(t, mode, ySig, c)
    idx = find(diff(mode(:)) ~= 0) + 1;
    ev = struct();
    ev.idx = idx(:);
    ev.time_s = t(idx);
    ev.from = mode(idx - 1);
    ev.to = mode(idx);
    ev.is34 = ((ev.from == 3 & ev.to == 4) | (ev.from == 4 & ev.to == 3));
    if isfield(c, 'flameout') && ~isnan(c.flameout)
        ev.flameout = ySig(idx, c.flameout);
    else
        ev.flameout = NaN(size(idx));
    end
    if isfield(c, 'flame_on') && ~isnan(c.flame_on)
        ev.flame_on = ySig(idx, c.flame_on);
    else
        ev.flame_on = NaN(size(idx));
    end
    if isfield(c, 'combustion_valid') && ~isnan(c.combustion_valid)
        ev.combustion_valid = ySig(idx, c.combustion_valid);
    else
        ev.combustion_valid = NaN(size(idx));
    end
end

function localPrintModeEvents(ev, maxPrint)
    n = numel(ev.idx);
    fprintf('  transition events     : %d\n', n);
    if n == 0
        return;
    end
    n34 = sum(ev.is34);
    if n34 > 0
        flameout34 = ev.flameout(ev.is34);
        flameon34 = ev.flame_on(ev.is34);
        comb34 = ev.combustion_valid(ev.is34);
        fprintf('  3<->4 with flameout>0.5: %d/%d\n', sum(flameout34 > 0.5), n34);
        if ~all(isnan(flameon34))
            fprintf('  3<->4 with flame_on<0.5: %d/%d\n', sum(flameon34 < 0.5), n34);
        end
        if ~all(isnan(comb34))
            fprintf('  3<->4 with comb_valid<0.5: %d/%d\n', sum(comb34 < 0.5), n34);
        end
    end

    k = min(n, maxPrint);
    fprintf('  first transitions (t, from->to, flameout, flame_on, comb_valid):\n');
    for i = 1:k
        fprintf('    %.3f s, %d->%d, %.2f, %.2f, %.2f\n', ...
            ev.time_s(i), ev.from(i), ev.to(i), ev.flameout(i), ev.flame_on(i), ev.combustion_valid(i));
    end
end

function s = localFmt(v)
    if isnan(v)
        s = 'none';
    else
        s = sprintf('%.3f', v);
    end
end

function localPrintWindow(name, w)
    fprintf('  %-16s [%.1f, %.1f] s : max|delta_e|=%.3f deg, max|q|=%.3f deg/s\n', ...
        name, w.t0, w.t1, w.max_abs_delta_e_deg, w.max_abs_q_degps);
end
