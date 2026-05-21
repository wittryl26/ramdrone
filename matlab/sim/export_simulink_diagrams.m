function files = export_simulink_diagrams(modelName, varargin)
%EXPORT_SIMULINK_DIAGRAMS Export model and subsystem diagrams to files.
% Usage:
%   files = export_simulink_diagrams();
%   files = export_simulink_diagrams('ramjet_6dof_model');
%   files = export_simulink_diagrams('ramjet_6dof_model', ...
%       'OutputDir', 'diagrams', 'Formats', {'svg','png'});
%
% Name/value options:
%   'OutputDir'      : destination folder (default: ./diagrams in current folder)
%   'Formats'        : cellstr of {'svg','png','pdf'} (default: {'svg'})
%   'ExportMode'     : 'standard', 'presentation', or 'poster' (default: 'standard')
%   'IncludeTop'     : include top-level model export (default: true)
%   'IncludeFirstLevelSubsystems' : export first-level subsystems (default: true)
%   'RebuildIfNeeded': call build_ramjet_simulink_model if model not loaded (default: true)
%   'AutoArrange'    : auto-layout blocks before export (default: true)
%   'OverlayEquations': overlay equation legend on SVG outputs (default: false)

    if nargin < 1 || isempty(modelName)
        modelName = 'ramjet_6dof_model';
    end

    opts = localParseOpts(varargin{:});
    outDir = localEnsureWritableOutputDir(char(opts.OutputDir));

    if ~bdIsLoaded(modelName)
        if opts.RebuildIfNeeded
            build_ramjet_simulink_model(modelName);
        else
            load_system(modelName);
        end
    end

    load_system(modelName);
    open_system(modelName);
    set_param(modelName, 'SimulationCommand', 'update');

    if opts.AutoArrange
        localTryArrange(modelName);
    end
    localApplyPrintSettings(modelName, opts);

    files = strings(0,1);

    if opts.IncludeTop
        topName = sprintf('%s_top', modelName);
        files = [files; localExportOne(modelName, topName, outDir, opts.Formats, opts)]; %#ok<AGROW>
    end

    if opts.IncludeFirstLevelSubsystems
        subs = find_system(modelName, 'SearchDepth', 1, 'BlockType', 'SubSystem');
        for i = 1:numel(subs)
            blk = subs{i};
            if strcmp(blk, modelName)
                continue;
            end
            blkName = get_param(blk, 'Name');
            safe = regexprep(blkName, '[^a-zA-Z0-9_-]', '_');
            prefix = sprintf('%s__%s', modelName, safe);
            if opts.AutoArrange
                localTryArrange(blk);
            end
            localApplyPrintSettings(blk, opts);
            files = [files; localExportOne(blk, prefix, outDir, opts.Formats, opts)]; %#ok<AGROW>
        end
    end

    fprintf('\nExported %d diagram file(s) to %s\n', numel(files), outDir);
    for i = 1:numel(files)
        fprintf('  %s\n', files(i));
    end
end

function opts = localParseOpts(varargin)
    p = inputParser;
    addParameter(p, 'OutputDir', fullfile(pwd, 'diagrams'), ...
        @(x) ischar(x) || isstring(x));
    addParameter(p, 'Formats', {'svg'}, @(x) iscellstr(x) || isstring(x));
    addParameter(p, 'ExportMode', 'standard', @(x) ischar(x) || isstring(x));
    addParameter(p, 'IncludeTop', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'IncludeFirstLevelSubsystems', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'RebuildIfNeeded', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'AutoArrange', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'OverlayEquations', false, @(x) islogical(x) && isscalar(x));
    parse(p, varargin{:});

    opts = p.Results;
    opts.ExportMode = lower(strtrim(char(opts.ExportMode)));
    if ~ismember(opts.ExportMode, {'standard','presentation','poster'})
        error('export_simulink_diagrams:BadExportMode', ...
            'ExportMode must be ''standard'', ''presentation'', or ''poster'' (got "%s").', opts.ExportMode);
    end

    opts.Formats = cellstr(opts.Formats);
    for k = 1:numel(opts.Formats)
        opts.Formats{k} = lower(strtrim(opts.Formats{k}));
        if ~ismember(opts.Formats{k}, {'svg','png','pdf'})
            error('export_simulink_diagrams:BadFormat', ...
                'Unsupported format "%s". Use svg, png, or pdf.', opts.Formats{k});
        end
    end
end

function outDir = localEnsureWritableOutputDir(outDir)
    % Attempt requested output directory first.
    if localCanUseDir(outDir)
        return;
    end

    % Fall back to working directory diagrams folder.
    fallback1 = fullfile(pwd, 'diagrams');
    if localCanUseDir(fallback1)
        warning('export_simulink_diagrams:OutputDirFallback', ...
            'Requested OutputDir is not writable. Using %s instead.', fallback1);
        outDir = fallback1;
        return;
    end

    % Final fallback to temp directory.
    fallback2 = fullfile(tempdir, 'ramjet_diagrams');
    if localCanUseDir(fallback2)
        warning('export_simulink_diagrams:OutputDirFallback', ...
            'Requested OutputDir is not writable. Using %s instead.', fallback2);
        outDir = fallback2;
        return;
    end

    error('export_simulink_diagrams:NoWritableOutputDir', ...
        'Could not create a writable output directory. Set OutputDir to a writable path.');
end

function tf = localCanUseDir(d)
    tf = false;
    try
        if ~exist(d, 'dir')
            mkdir(d);
        end
        probe = fullfile(d, '.write_test');
        fid = fopen(probe, 'w');
        if fid < 0
            return;
        end
        fclose(fid);
        delete(probe);
        tf = true;
    catch
        tf = false;
    end
end

function out = localExportOne(systemPath, baseName, outDir, formats, opts)
    out = strings(0,1);
    for k = 1:numel(formats)
        fmt = formats{k};
        ext = fmt;
        if strcmp(fmt, 'png')
            dev = '-dpng';
        elseif strcmp(fmt, 'svg')
            dev = '-dsvg';
        else
            dev = '-dpdf';
        end

        outFile = fullfile(outDir, sprintf('%s.%s', baseName, ext));
        print(['-s' systemPath], dev, outFile);
        if opts.OverlayEquations
            if strcmp(fmt, 'svg')
                localOverlayEquationsOnSvg(outFile, systemPath, opts);
            else
                warning('export_simulink_diagrams:EquationOverlayFormat', ...
                    'Equation overlay currently supports SVG only. Skipping overlay for %s.', outFile);
            end
        end
        out(end+1,1) = string(outFile); %#ok<AGROW>
    end
end

function localTryArrange(systemPath)
    try
        Simulink.BlockDiagram.arrangeSystem(systemPath);
        set_param(bdroot(systemPath), 'SimulationCommand', 'update');
    catch ME
        warning('export_simulink_diagrams:ArrangeFailed', ...
            'AutoArrange failed for %s: %s', systemPath, ME.message);
    end
end

function localApplyPrintSettings(systemPath, opts)
    % Improve readability and reduce clipping in exported artifacts.
    if strcmp(opts.ExportMode, 'poster')
        % Poster mode: largest practical page profile for review boards.
        set_param(systemPath, ...
            'ShowPageBoundaries', 'off', ...
            'PaperPositionMode', 'auto', ...
            'PaperOrientation', 'landscape', ...
            'PaperType', 'A2', ...
            'ZoomFactor', 'FitSystem');
    elseif strcmp(opts.ExportMode, 'presentation')
        % Larger paper and looser scaling for slide/doc readability.
        set_param(systemPath, ...
            'ShowPageBoundaries', 'off', ...
            'PaperPositionMode', 'auto', ...
            'PaperOrientation', 'landscape', ...
            'PaperType', 'A3', ...
            'ZoomFactor', 'FitSystem');
    else
        set_param(systemPath, ...
            'ShowPageBoundaries', 'off', ...
            'PaperPositionMode', 'auto', ...
            'PaperOrientation', 'landscape', ...
            'PaperType', 'A4', ...
            'ZoomFactor', 'FitSystem');
    end
end

function localOverlayEquationsOnSvg(svgPath, systemPath, opts)
    lines = localEquationLines(systemPath);
    if isempty(lines)
        return;
    end

    txt = fileread(svgPath);
    [canvasW, canvasH] = localSvgCanvasSize(txt);
    panel = localBuildSvgEquationPanel(lines, opts, canvasW, canvasH);

    idx = strfind(txt, '</svg>');
    if isempty(idx)
        warning('export_simulink_diagrams:EquationOverlay', ...
            'Could not find </svg> in %s; skipping equation overlay.', svgPath);
        return;
    end

    i = idx(end);
    txt = [txt(1:i-1) panel txt(i:end)];

    fid = fopen(svgPath, 'w');
    if fid < 0
        warning('export_simulink_diagrams:EquationOverlay', ...
            'Could not write SVG overlay to %s.', svgPath);
        return;
    end
    fwrite(fid, txt, 'char');
    fclose(fid);
end

function lines = localEquationLines(systemPath)
    name = lower(get_param(systemPath, 'Name'));

    if contains(name, 'autopilot')
        lines = {
            'delta_e_cmd = delta_e_max * tanh((K_theta*(theta_cmd-theta) + K_q*(q_cmd-q))/delta_e_max)'
            'delta_e = sat(delta_e_cmd, +/-delta_e_max),  |d(delta_e)/dt| <= delta_e_rate_max'
        };
        return;
    end

    if contains(name, 'flight computer')
        lines = {
            'gamma = theta - alpha'
            'mode = f(phase, faults, fuel, ignition_status)'
            'q_cmd, theta_cmd, throttle_cmd, xi_cmd from mission/fault policy'
        };
        return;
    end

    if contains(name, 'actuator') || contains(name, 'cowl') || contains(name, 'throttle') || contains(name, 'elevator')
        lines = {
            'tau * x_dot + x = x_cmd'
            '|x_dot| <= rate_limit,   x in [x_min, x_max]'
        };
        return;
    end

    if contains(name, 'vehicle plant')
        lines = {
            'x_dot = f(x, u, p)'
            'M = V / a,   alpha = atan2(w, u),   q_bar = 0.5*rho*V^2'
        };
        return;
    end

    if contains(name, 'failure monitor')
        lines = {
            's(x;x0,w) = 0.5*(1 + tanh((x-x0)/w))'
            'abort_req = max(alpha_exceed, q_exceed, thermal_exceed, bus_power_low, fuel_depleted)'
        };
        return;
    end

    if contains(name, 'ignition')
        lines = {
            'flame_on = f(M, mdot_fuel, igniter_cmd, validity gates)'
            'combustion_valid in [0,1] tracks sustained ignition state'
        };
        return;
    end

    if contains(name, 'fuel')
        lines = {
            'm_fuel_dot = -mdot_fuel_actual'
            'x_cg = f(m_fuel),   m_total = m_dry + m_fuel'
        };
        return;
    end

    if contains(name, 'power bus')
        lines = {
            'e_batt_dot = -P_load / eta_elec'
            'brownout = 1 if V_bus < V_min'
        };
        return;
    end

    % Top-level/default legend
    lines = {
        'Top-level coupling: FC -> Autopilot -> Actuators -> Vehicle Plant -> Sensors -> FC'
        'Key states: [u w q theta x z], with M, alpha, q_bar for guidance/fault logic'
    };
end

function panel = localBuildSvgEquationPanel(lines, opts, canvasW, canvasH)
    title = 'Key Equations';
    if strcmp(opts.ExportMode, 'poster')
        fsTitle = 28;
        fsBody = 23;
        lineStep = 34;
        panelW = 2400;
        panelOpacity = 0.90;
    elseif strcmp(opts.ExportMode, 'presentation')
        fsTitle = 22;
        fsBody = 18;
        lineStep = 28;
        panelW = 2000;
        panelOpacity = 0.88;
    else
        % Compact standard mode so overlays do not hide small subsystems.
        fsTitle = 14;
        fsBody = 11;
        lineStep = 16;
        panelW = 900;
        panelOpacity = 0.82;
    end

    xPad = 14;
    yTop = 24;
    n = numel(lines);
    panelH = 16 + lineStep * (n + 1);

    % Keep panel inside canvas and tuck it in lower-right corner when possible.
    panelW = min(panelW, max(280, canvasW - 20));
    panelH = min(panelH, max(90, canvasH - 20));
    panelX = 10;
    panelY = 10;
    if isfinite(canvasW) && canvasW > 0 && isfinite(canvasH) && canvasH > 0
        panelX = max(10, canvasW - panelW - 10);
        panelY = max(10, canvasH - panelH - 10);
    end

    x = panelX + xPad;
    y = panelY + yTop;

    body = '';
    for i = 1:n
        yi = y + lineStep * i;
        li = localXmlEscape(lines{i});
        body = [body sprintf('<text x="%d" y="%d" font-family="Times New Roman" font-size="%d" fill="#111">%s</text>\n', x, yi, fsBody, li)]; %#ok<AGROW>
    end

    panel = sprintf(['\n<g id="equation-overlay">\n' ...
        '<rect x="10" y="10" width="%d" height="%d" rx="8" ry="8" fill="#ffffff" fill-opacity="0.92" stroke="#333" stroke-width="1.2"/>\n' ...
        '<text x="%d" y="%d" font-family="Times New Roman" font-size="%d" font-weight="bold" fill="#000">%s</text>\n' ...
        '%s' ...
        '</g>\n'], panelW, panelH, x, y, fsTitle, localXmlEscape(title), body);

    panel = strrep(panel, 'x="10" y="10"', sprintf('x="%.2f" y="%.2f"', panelX, panelY));
    panel = strrep(panel, 'fill-opacity="0.92"', sprintf('fill-opacity="%.2f"', panelOpacity));
end

function [w, h] = localSvgCanvasSize(txt)
    % Try viewBox first: viewBox="minX minY width height"
    w = NaN;
    h = NaN;

    tok = regexp(txt, 'viewBox\s*=\s*"([^"]+)"', 'tokens', 'once');
    if ~isempty(tok)
        vals = sscanf(tok{1}, '%f');
        if numel(vals) >= 4
            w = vals(3);
            h = vals(4);
            return;
        end
    end

    % Fallback to width/height attributes (strip units if present).
    tw = regexp(txt, 'width\s*=\s*"([0-9\.]+)', 'tokens', 'once');
    th = regexp(txt, 'height\s*=\s*"([0-9\.]+)', 'tokens', 'once');
    if ~isempty(tw), w = str2double(tw{1}); end
    if ~isempty(th), h = str2double(th{1}); end
end

function s = localXmlEscape(s)
    s = strrep(s, '&', '&amp;');
    s = strrep(s, '<', '&lt;');
    s = strrep(s, '>', '&gt;');
    s = strrep(s, '"', '&quot;');
end
