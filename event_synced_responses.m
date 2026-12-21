function [resp_out, events_out, cfg_out] = event_synced_responses(resp_in, D, events_in, cfg)
% EVENT_SYNCED_RESPONSES Outputs electrode ephys responses time-locked to events,
% supporting single-run (backwards-compatible) and multi-run BIDS concatenation,
% with trial-based or external run-window baselining and ephys_shared_* routing.
%
% Syntax:
%   [resp_out, events_out, cfg_out] = event_synced_responses(resp_in, D, events_in, cfg)

%% 1. Configuration & Defaults
if nargin < 4 || isempty(cfg)
    cfg = struct();
end

cfg = apply_cfg_defaults(cfg);

if isfield(cfg, 'baseline_runwise_window')
    cfg = rmfield(cfg, 'baseline_runwise_window');
end

concat_multi = logical(cfg.concat_multi_runs);
baseline_src = lower(strtrim(char(cfg.baseline_source)));

validate_mode_flags(cfg, D, events_in, concat_multi, baseline_src);

%% 2. Load Shared Tables (runs, sync) When Needed
runs_tbl = table();
if ~isempty(cfg.runs)
    runs_tbl = load_table_or_file(cfg.runs, 'cfg.runs');
    runs_tbl = normalize_runs_table(runs_tbl);
end

sync_tbl = table();
if strcmp(baseline_src, 'run_window')
    if isempty(cfg.sync)
        error('event_synced_responses:MissingSync', ...
            'cfg.sync must be provided (table or .tsv/.xlsx path) when cfg.baseline_source is ''run_window''.');
    end
    sync_tbl = load_table_or_file(cfg.sync, 'cfg.sync');
    validate_sync_table(sync_tbl);
    if isempty(runs_tbl)
        error('event_synced_responses:MissingRunsForRunWindow', ...
            'cfg.runs must be provided when cfg.baseline_source is ''run_window''.');
    end
    validate_run_window_columns(runs_tbl);
end

%% 3. Branch A: Single-Run Mode (Backwards Compatible)
if ~concat_multi
    if isempty(resp_in)
        resp_in = table('Size', [0, 1], 'VariableTypes', {'cell'}, 'VariableNames', {'chan'});
    elseif ~istable(resp_in)
        error('event_synced_responses:InvalidRespIn', 'resp_in must be a table.');
    end

    events_tbl = load_events_input(events_in);
    fs = extract_fsample(D);
    n_pre  = round(cfg.sync_window_sec(1) * fs);
    n_post = round(cfg.sync_window_sec(2) * fs);
    ntimepoints = n_pre + n_post + 1;

    if isempty(events_tbl) || height(events_tbl) == 0
        resp_out = ensure_resp_rows(resp_in, string(D.label), ntimepoints);
        resp_out.(cfg.resptab_out_varname) = repmat({nan(0, ntimepoints)}, height(resp_out), 1);
        events_out = events_tbl;
        cfg_out = cfg;
        return;
    end

    events_out = filter_events_by_type(events_tbl, cfg.event_types);
    event_time_col = resolve_event_time_col(events_out, cfg);
    event_times = double(events_out.(event_time_col));

    [data_mat, time_vec, d_labels] = unbox_fieldtrip(D);
    check_event_times_in_range(event_times, time_vec, 'single-run D');

    baseline_ctx = prepare_single_run_baseline_ctx( ...
        cfg, baseline_src, resp_in, events_out, event_times);

    resp_out = extract_and_merge_responses( ...
        resp_in, data_mat, time_vec, d_labels, fs, n_pre, n_post, ...
        event_times, cfg.resptab_out_varname, cfg, baseline_src, baseline_ctx, false);

    cfg_out = cfg;
    return;
end

%% 4. Branch B: Multi-Run Concatenation Mode
validate_concat_cfg(cfg, runs_tbl);

sub_str = normalize_bids_token(cfg.sub, 'sub-');
ses_vec = resolve_session_per_run(cfg, runs_tbl);
nruns   = height(runs_tbl);

ephys_suffix  = normalize_ephys_suffix(cfg.ephys_suffix);
events_suffix = normalize_suffix(cfg.events_files_suffix);

if isempty(resp_in)
    resp_accum = table('Size', [0, 1], 'VariableTypes', {'cell'}, 'VariableNames', {'chan'});
elseif istable(resp_in)
    resp_accum = resp_in;
else
    error('event_synced_responses:InvalidRespIn', 'resp_in must be a table or empty.');
end

events_accum = table();
per_run_events = cell(nruns, 1);
expected_ntimepoints = [];

for irun = 1:nruns
    run_row    = runs_tbl(irun, :);
    task_str   = normalize_bids_token(run_row.task(1), 'task-');
    run_str    = normalize_bids_token(run_row.run(1),  'run-');
    ses_str    = normalize_bids_token(ses_vec(irun),   'ses-');
    dbs_on_val = extract_dbs_on_logical(run_row);

    % 1. Check/load behavioral annotation file FIRST; skip run if missing
    events_file = build_bids_filepath( ...
        cfg.events_files_dir, sub_str, ses_str, task_str, run_str, events_suffix);
    if exist(events_file, 'file') ~= 2
        warning('event_synced_responses:MissingEventsFile', ...
            'Events file not found for (%s, %s, %s): "%s". Skipping run.', ...
            ses_str, task_str, run_str, events_file);
        per_run_events{irun} = table();
        continue;
    end

    events_raw = load_table_or_file(events_file, 'events annotation file');
    events_run = filter_events_by_type(events_raw, cfg.event_types);

    % Add run-level metadata columns to events_out
    nev_run = height(events_run);
    events_run.ses    = repmat(string(ses_str), nev_run, 1);
    events_run.run    = repmat(string(run_str), nev_run, 1);
    events_run.task   = repmat(string(task_str), nev_run, 1);
    events_run.dbs_on = repmat(logical(dbs_on_val), nev_run, 1);
    per_run_events{irun} = events_run;

    % 2. Resolve ephys file (routing to shared task/run if specified in runs_tbl)
    [ephys_task_str, ephys_run_str] = resolve_ephys_task_run(run_row, task_str, run_str);
    ephys_file = build_bids_filepath( ...
        cfg.ephys_dir, sub_str, ses_str, ephys_task_str, ephys_run_str, ephys_suffix);
    D_run = load_fieldtrip_var(ephys_file, cfg.ephys_varname);

    fs = extract_fsample(D_run);
    n_pre  = round(cfg.sync_window_sec(1) * fs);
    n_post = round(cfg.sync_window_sec(2) * fs);
    ntimepoints = n_pre + n_post + 1;

    if isempty(expected_ntimepoints)
        expected_ntimepoints = ntimepoints;
    elseif ntimepoints ~= expected_ntimepoints
        error('event_synced_responses:WindowMismatch', ...
            'Run %d (%s, %s) has %d timepoints, expected %d.', ...
            irun, task_str, run_str, ntimepoints, expected_ntimepoints);
    end

    [data_mat, time_vec, d_labels] = unbox_fieldtrip(D_run);

    if nev_run > 0
        event_time_col = resolve_event_time_col(events_run, cfg);
        event_times = double(events_run.(event_time_col));
        check_event_times_in_range(event_times, time_vec, ephys_file);
    else
        event_times = zeros(0, 1);
    end

    baseline_ctx = prepare_run_baseline_ctx( ...
        cfg, baseline_src, resp_accum, runs_tbl, irun, task_str, run_str, ...
        ses_vec, sync_tbl, ephys_suffix, d_labels);

    resp_accum = extract_and_merge_responses( ...
        resp_accum, data_mat, time_vec, d_labels, fs, n_pre, n_post, ...
        event_times, cfg.resptab_out_varname, cfg, baseline_src, baseline_ctx, true);

    if nev_run > 0
        events_accum = vertcat_tables_flexible(events_accum, events_run);
    end
end

resp_out = resp_accum;
events_out = events_accum;

runs_out = runs_tbl;
runs_out.events = per_run_events;
cfg_out = cfg;
cfg_out.runs = runs_out;

end

%% ========================================================================
%% Configuration & Validation Helpers
%% ========================================================================

function cfg = apply_cfg_defaults(cfg)
    if ~isfield(cfg, 'concat_multi_runs') || isempty(cfg.concat_multi_runs)
        cfg.concat_multi_runs = false;
    end
    if ~isfield(cfg, 'baseline_source') || isempty(cfg.baseline_source)
        cfg.baseline_source = 'none';
    end
    if ~isfield(cfg, 'sync_window_sec') || isempty(cfg.sync_window_sec)
        cfg.sync_window_sec = [1 1];
    end
    if ~isfield(cfg, 'resptab_out_varname') || isempty(cfg.resptab_out_varname)
        cfg.resptab_out_varname = 'events';
    end
    if ~isfield(cfg, 'event_types')
        cfg.event_types = {};
    end
    if ~isfield(cfg, 'baseline_method') || isempty(cfg.baseline_method)
        cfg.baseline_method = 'subtract_then_divide';
    end
    if ~isfield(cfg, 'max_timecourse_base_ratio') || isempty(cfg.max_timecourse_base_ratio)
        cfg.max_timecourse_base_ratio = 50;
    end
    if ~isfield(cfg, 'runs')
        cfg.runs = [];
    end
    if ~isfield(cfg, 'sync')
        cfg.sync = [];
    end
end

function validate_mode_flags(cfg, D, events_in, concat_multi, baseline_src)
    valid_sources = {'', 'none', 'trials', 'run_window'};
    if ~ismember(baseline_src, valid_sources)
        error('event_synced_responses:InvalidBaselineSource', ...
            'Invalid cfg.baseline_source "%s". Expected ''none'', ''trials'', or ''run_window''.', baseline_src);
    end

    if concat_multi
        if ~isempty(D)
            error('event_synced_responses:NonEmptyDInConcat', ...
                'D must be empty when cfg.concat_multi_runs is true.');
        end
        if ~isempty(events_in)
            error('event_synced_responses:NonEmptyEventsInConcat', ...
                'events_in must be empty when cfg.concat_multi_runs is true.');
        end
    else
        for f = {'ephys_dir', 'ephys_varname', 'events_files_dir', 'events_files_suffix'}
            if isfield(cfg, f{1}) && ~isempty(cfg.(f{1}))
                error('event_synced_responses:UnexpectedConcatField', ...
                    'cfg.%s should not be provided when cfg.concat_multi_runs is false.', f{1});
            end
        end
    end
end

function validate_concat_cfg(cfg, runs_tbl)
    if isempty(runs_tbl) || height(runs_tbl) == 0
        error('event_synced_responses:MissingRunsTable', ...
            'cfg.runs must be provided and non-empty when cfg.concat_multi_runs is true.');
    end
    for req = {'task', 'run'}
        if ~ismember(req{1}, runs_tbl.Properties.VariableNames)
            error('event_synced_responses:MissingRunsCol', ...
                'cfg.runs table must contain column ''%s''.', req{1});
        end
    end
    if ~isfield(cfg, 'sub') || isempty(cfg.sub)
        error('event_synced_responses:MissingSub', 'cfg.sub is required when concat_multi_runs is true.');
    end
    for req = {'ephys_dir', 'ephys_suffix', 'ephys_varname', 'events_files_dir', 'events_files_suffix'}
        if ~isfield(cfg, req{1}) || isempty(cfg.(req{1}))
            error('event_synced_responses:MissingConcatField', ...
                'cfg.%s is required when concat_multi_runs is true.', req{1});
        end
    end

    if isfield(cfg, 'task') && ~isempty(cfg.task)
        if any(~ismember(string(runs_tbl.task), string(cfg.task)))
            error('event_synced_responses:TaskMismatch', ...
                'cfg.task contradicts entries in cfg.runs.task.');
        end
    end
    if isfield(cfg, 'run') && ~isempty(cfg.run)
        if any(~ismember(string(runs_tbl.run), string(cfg.run)))
            error('event_synced_responses:RunMismatch', ...
                'cfg.run contradicts entries in cfg.runs.run.');
        end
    end
end

function ses_vec = resolve_session_per_run(cfg, runs_tbl)
    has_cfg_ses = isfield(cfg, 'ses') && ~isempty(cfg.ses);
    has_tbl_ses = ismember('ses', runs_tbl.Properties.VariableNames);

    if ~has_cfg_ses && ~has_tbl_ses
        error('event_synced_responses:MissingSes', ...
            'Session must be provided via cfg.ses or cfg.runs.ses.');
    end

    nruns = height(runs_tbl);
    if has_cfg_ses && has_tbl_ses
        cfg_ses = string(cfg.ses);
        tbl_ses = string(runs_tbl.ses);
        if any(tbl_ses ~= cfg_ses)
            error('event_synced_responses:SesConflict', ...
                'cfg.ses ("%s") conflicts with cfg.runs.ses entries.', cfg_ses);
        end
        ses_vec = repmat(cfg_ses, nruns, 1);
    elseif has_cfg_ses
        ses_vec = repmat(string(cfg.ses), nruns, 1);
    else
        ses_vec = string(runs_tbl.ses);
    end
end

function runs_tbl = normalize_runs_table(runs_tbl)
    if ismember('run', runs_tbl.Properties.VariableNames)
        runs_tbl.run = string(runs_tbl.run);
    end
    if ismember('task', runs_tbl.Properties.VariableNames)
        runs_tbl.task = string(runs_tbl.task);
    end
    if ismember('ephys_shared_run', runs_tbl.Properties.VariableNames) && ...
            isnumeric(runs_tbl.ephys_shared_run)
        % Preserve NaN as missing string for numeric columns
        s = repmat("", height(runs_tbl), 1);
        ok = ~isnan(runs_tbl.ephys_shared_run);
        s(ok) = string(runs_tbl.ephys_shared_run(ok));
        runs_tbl.ephys_shared_run = s;
    elseif ismember('ephys_shared_run', runs_tbl.Properties.VariableNames)
        runs_tbl.ephys_shared_run = string(runs_tbl.ephys_shared_run);
    end
    if ismember('ephys_shared_task', runs_tbl.Properties.VariableNames)
        runs_tbl.ephys_shared_task = string(runs_tbl.ephys_shared_task);
    end
end

function [ephys_task_str, ephys_run_str] = resolve_ephys_task_run(run_row, default_task_str, default_run_str)
    ephys_task_str = default_task_str;
    ephys_run_str  = default_run_str;

    has_shared_task = ismember('ephys_shared_task', run_row.Properties.VariableNames) && ...
        ~is_missing_token(run_row.ephys_shared_task(1));
    has_shared_run  = ismember('ephys_shared_run', run_row.Properties.VariableNames) && ...
        ~is_missing_token(run_row.ephys_shared_run(1));

    if has_shared_task && has_shared_run
        ephys_task_str = normalize_bids_token(run_row.ephys_shared_task(1), 'task-');
        ephys_run_str  = normalize_bids_token(run_row.ephys_shared_run(1),  'run-');
    elseif has_shared_task || has_shared_run
        error('event_synced_responses:IncompleteSharedEphys', ...
            'Both ephys_shared_task and ephys_shared_run must be provided together for (%s, %s).', ...
            default_task_str, default_run_str);
    end
end

function tf = is_missing_token(val)
    if ismissing(val)
        tf = true;
        return;
    end
    s = strtrim(lower(string(val)));
    tf = (s == "" || s == "nan" || s == "<missing>");
end

function validate_sync_table(sync_tbl)
    req_cols = {'starts', 'ends', 'task', 'run'};
    missing = req_cols(~ismember(req_cols, sync_tbl.Properties.VariableNames));
    if ~isempty(missing)
        error('event_synced_responses:InvalidSyncTable', ...
            'cfg.sync is missing required columns: %s', strjoin(missing, ', '));
    end
end

function validate_run_window_columns(runs_tbl)
    req_cols = {'task', 'run', 'base_task', 'base_run', ...
        'base_starts_master_relative', 'base_ends_master_relative'};
    missing = req_cols(~ismember(req_cols, runs_tbl.Properties.VariableNames));
    if ~isempty(missing)
        error('event_synced_responses:InvalidRunWindowTable', ...
            'cfg.runs is missing required run_window columns: %s', strjoin(missing, ', '));
    end
end

function dbs_on = extract_dbs_on_logical(run_row)
    if ismember('dbs_on', run_row.Properties.VariableNames)
        val = run_row.dbs_on(1);
        if islogical(val)
            dbs_on = val;
        elseif isnumeric(val)
            dbs_on = logical(val);
        else
            s = lower(strtrim(string(val)));
            dbs_on = ismember(s, ["true", "1", "yes", "on"]);
        end
    elseif ismember('dbs_state', run_row.Properties.VariableNames)
        s = lower(strtrim(string(run_row.dbs_state(1))));
        if s == "on"
            dbs_on = true;
        elseif s == "off"
            dbs_on = false;
        else
            error('event_synced_responses:InvalidDbsState', ...
                'Unexpected dbs_state value: "%s".', s);
        end
    else
        dbs_on = false;
    end
end

%% ========================================================================
%% File & Data Loading Helpers
%% ========================================================================

function tbl = load_table_or_file(src, label)
    if istable(src)
        tbl = src;
        return;
    end
    if ~(ischar(src) || isstring(src))
        error('event_synced_responses:InvalidTableInput', '%s must be a table or file path.', label);
    end
    filepath = char(src);
    if exist(filepath, 'file') ~= 2
        error('event_synced_responses:FileNotFound', '%s not found: "%s".', label, filepath);
    end
    [~, ~, ext] = fileparts(filepath);
    switch lower(ext)
        case '.tsv'
            opts = detectImportOptions(filepath, 'FileType', 'text', 'Delimiter', '\t');
            tbl = readtable(filepath, opts);
        case {'.xlsx', '.xls'}
            tbl = readtable(filepath);
        otherwise
            error('event_synced_responses:UnsupportedTableExt', ...
                'Unsupported extension "%s" for %s.', ext, label);
    end
end

function events_tbl = load_events_input(events_in)
    if isempty(events_in)
        events_tbl = table();
    elseif istable(events_in) || ischar(events_in) || isstring(events_in)
        events_tbl = load_table_or_file(events_in, 'events_in');
    else
        error('event_synced_responses:InvalidEventsInput', ...
            'events_in must be a table, file path, or empty.');
    end
end

function sfx = normalize_ephys_suffix(sfx)
    sfx = strtrim(char(sfx));
    if startsWith(sfx, '_')
        sfx = sfx(2:end);
    end
    [~, ~, ext] = fileparts(sfx);
    if isempty(ext)
        sfx = [sfx, '.mat'];
    end
end

function sfx = normalize_suffix(sfx)
    sfx = strtrim(char(sfx));
    if startsWith(sfx, '_')
        sfx = sfx(2:end);
    end
end

function tok = normalize_bids_token(val, prefix)
    s = strtrim(char(string(val)));
    if startsWith(s, prefix)
        tok = s;
    else
        tok = [prefix, s];
    end
end

function filepath = build_bids_filepath(dir_path, sub_str, ses_str, task_str, run_str, suffix)
    fname = sprintf('%s_%s_%s_%s_%s', sub_str, ses_str, task_str, run_str, suffix);
    filepath = fullfile(char(dir_path), fname);
end

function D_var = load_fieldtrip_var(filepath, varname)
    if exist(filepath, 'file') ~= 2
        error('event_synced_responses:EphysFileNotFound', ...
            'FieldTrip file not found: "%s".', filepath);
    end
    S = load(filepath, char(varname));
    if ~isfield(S, char(varname))
        error('event_synced_responses:MissingEphysVar', ...
            'Variable "%s" not found in "%s".', char(varname), filepath);
    end
    D_var = S.(char(varname));
end

function fs = extract_fsample(D)
    if isfield(D, 'fsample') && ~isempty(D.fsample)
        fs = D.fsample;
    elseif isfield(D, 'time')
        if iscell(D.time), t = D.time{1}; else, t = D.time; end
        fs = 1 / mean(diff(t));
    else
        error('event_synced_responses:MissingFsample', 'Could not determine sampling rate from D.');
    end
end

function [data_mat, time_vec, d_labels] = unbox_fieldtrip(D)
    if iscell(D.trial), data_mat = D.trial{1}; else, data_mat = D.trial; end
    if iscell(D.time),  time_vec = D.time{1};  else, time_vec = D.time;  end
    d_labels = string(D.label(:));
end

%% ========================================================================
%% Event Filtering & Range Validation
%% ========================================================================

function events_out = filter_events_by_type(events_tbl, event_types)
    if isempty(events_tbl) || height(events_tbl) == 0
        events_out = events_tbl;
        return;
    end
    if ~ismember('type', events_tbl.Properties.VariableNames)
        error('event_synced_responses:MissingTypeColumn', 'Events table must contain a ''type'' column.');
    end
    if isempty(event_types)
        events_out = events_tbl;
    else
        mask = ismember(string(events_tbl.type), string(event_types));
        events_out = events_tbl(mask, :);
    end
end

function col_name = resolve_event_time_col(events_tbl, cfg)
    if isfield(cfg, 'event_time_col') && ~isempty(cfg.event_time_col) && ...
            ismember(cfg.event_time_col, events_tbl.Properties.VariableNames)
        col_name = cfg.event_time_col;
        return;
    end
    candidates = {'starts', 'onset', 'time', 't_onset', 't_start', 'start'};
    idx = find(ismember(candidates, events_tbl.Properties.VariableNames), 1);
    if isempty(idx)
        error('event_synced_responses:MissingTimestampColumn', ...
            'Could not find event timestamp column in events table.');
    end
    col_name = candidates{idx};
end

function check_event_times_in_range(event_times, time_vec, label)
    valid_t = event_times(~isnan(event_times));
    if isempty(valid_t)
        return;
    end
    t_min = min(time_vec);
    t_max = max(time_vec);
    if any(valid_t < t_min) || any(valid_t > t_max)
        error('event_synced_responses:EventsOutOfRange', ...
            'Events in %s fall outside neural data time range [%.3f, %.3f].', ...
            label, t_min, t_max);
    end
end

%% ========================================================================
%% Baselining Helpers ('none', 'trials', 'run_window')
%% ========================================================================

function ctx = prepare_single_run_baseline_ctx(cfg, baseline_src, resp_in, events_out, event_times)
    ctx = struct('mode', baseline_src);
    switch baseline_src
        case {'', 'none'}
            return;
        case 'trials'
            validate_trial_baseline_inputs(cfg, resp_in);
            base_spec_offset = get_base_epoch_offset(cfg.epochs);
            ntrials = height(cfg.trials);
            trial_offsets = nan(ntrials, 1);
            for itr = 1:ntrials
                trial_offsets(itr) = parse_epoch_time(base_spec_offset, cfg.trials, itr);
            end
            matched = nan(height(events_out), 1);
            for ievt = 1:height(events_out)
                t_evt = event_times(ievt);
                if isnan(t_evt), continue; end
                valid = find(trial_offsets < t_evt);
                if ~isempty(valid)
                    [~, k] = max(trial_offsets(valid));
                    matched(ievt) = valid(k);
                end
            end
            ctx.matched_trial = matched;
            ctx.base_cell = resp_in.base;
        case 'run_window'
            error('event_synced_responses:RunWindowRequiresConcat', ...
                'baseline_source ''run_window'' requires cfg.concat_multi_runs = true (for runs/sync lookup).');
    end
end

function ctx = prepare_run_baseline_ctx(cfg, baseline_src, resp_accum, runs_tbl, irun, task_str, run_str, ses_vec, sync_tbl, ephys_suffix, d_labels)
    ctx = struct('mode', baseline_src);
    switch baseline_src
        case {'', 'none'}
            return;
        case 'trials'
            validate_trial_baseline_inputs(cfg, resp_accum);
            ctx.base_cell = resp_accum.base;
            ctx.epochs = cfg.epochs;
            ctx.trials = cfg.trials;
        case 'run_window'
            task_plain = erase(task_str, 'task-');
            run_plain  = erase(run_str,  'run-');
            match_mask = (string(runs_tbl.task) == task_plain | string(runs_tbl.task) == task_str) & ...
                         (string(runs_tbl.run)  == run_plain  | string(runs_tbl.run)  == run_str);
            if nnz(match_mask) ~= 1
                error('event_synced_responses:NonUniqueRunMatch', ...
                    'Expected exactly 1 row in cfg.runs matching (%s, %s), found %d.', ...
                    task_str, run_str, nnz(match_mask));
            end
            row = runs_tbl(match_mask, :);
            base_task_str = normalize_bids_token(row.base_task(1), 'task-');
            base_run_str  = normalize_bids_token(row.base_run(1),  'run-');

            sync_row = find_sync_row_for_run(sync_tbl, base_task_str, base_run_str);
            master_start = double(sync_row.starts(1));

            base_t_start = master_start + double(row.base_starts_master_relative(1));
            base_t_end   = master_start + double(row.base_ends_master_relative(1));
            if isnan(base_t_start) || isnan(base_t_end) || base_t_end <= base_t_start
                error('event_synced_responses:InvalidBaselineWindow', ...
                    'Invalid baseline GTC window [%.3f, %.3f] for run (%s, %s).', ...
                    base_t_start, base_t_end, task_str, run_str);
            end

            ses_str = normalize_bids_token(ses_vec(irun), 'ses-');
            base_file = build_bids_filepath( ...
                cfg.ephys_dir, normalize_bids_token(cfg.sub, 'sub-'), ...
                ses_str, base_task_str, base_run_str, ephys_suffix);

            D_base = load_fieldtrip_var(base_file, cfg.ephys_varname);
            [base_data, base_time, base_labels] = unbox_fieldtrip(D_base);

            if base_t_start < min(base_time) || base_t_end > max(base_time)
                error('event_synced_responses:BaselineOutOfRange', ...
                    'Baseline window [%.3f, %.3f] outside baseline file "%s" range [%.3f, %.3f].', ...
                    base_t_start, base_t_end, base_file, min(base_time), max(base_time));
            end

            win_mask = (base_time >= base_t_start) & (base_time <= base_t_end);
            if ~any(win_mask)
                error('event_synced_responses:EmptyBaselineSamples', ...
                    'No samples in baseline file "%s" within [%.3f, %.3f].', ...
                    base_file, base_t_start, base_t_end);
            end

            base_vals = containers.Map('KeyType', 'char', 'ValueType', 'double');
            for ich = 1:numel(base_labels)
                ch_name = char(base_labels(ich));
                base_vals(ch_name) = mean(base_data(ich, win_mask), 'omitnan');
            end
            ctx.base_vals_map = base_vals;
            ctx.d_labels = d_labels;
    end
end

function sync_row = find_sync_row_for_run(sync_tbl, task_str, run_str)
    task_plain = erase(task_str, 'task-');
    run_plain  = erase(run_str,  'run-');
    mask = (string(sync_tbl.task) == task_plain | string(sync_tbl.task) == task_str) & ...
           (string(sync_tbl.run)  == run_plain  | string(sync_tbl.run)  == run_str);
    rows = sync_tbl(mask, :);
    if isempty(rows)
        error('event_synced_responses:SyncRowNotFound', ...
            'No row in cfg.sync matching (%s, %s).', task_str, run_str);
    end
    if ismember('sync_status', rows.Properties.VariableNames)
        master_rows = rows(string(rows.sync_status) == "master", :);
        if ~isempty(master_rows)
            rows = master_rows;
        end
    end
    sync_row = rows(1, :);
end

function validate_trial_baseline_inputs(cfg, resp_tbl)
    if ~isfield(cfg, 'trials') || ~istable(cfg.trials) || isempty(cfg.trials)
        error('event_synced_responses:InvalidTrialsTable', 'cfg.trials required for trials baselining.');
    end
    if ~isfield(cfg, 'epochs') || ~istable(cfg.epochs) || isempty(cfg.epochs)
        error('event_synced_responses:InvalidEpochsTable', 'cfg.epochs required for trials baselining.');
    end
    if ~ismember('base', resp_tbl.Properties.VariableNames)
        error('event_synced_responses:MissingRespBaseColumn', 'resp table must contain ''base'' column.');
    end
end

function base_spec_offset = get_base_epoch_offset(epochs)
    if ismember('base', epochs.Properties.RowNames)
        base_spec_offset = epochs.offset{'base'};
    elseif ismember('epoch', epochs.Properties.VariableNames) && ismember('base', epochs.epoch)
        idx = find(strcmp(epochs.epoch, 'base'), 1);
        base_spec_offset = epochs.offset{idx};
    else
        error('event_synced_responses:MissingBaseEpoch', 'cfg.epochs must contain ''base''.');
    end
end

%% ========================================================================
%% Extraction, Normalization & Merging
%% ========================================================================

function resp_out = ensure_resp_rows(resp_tbl, chan_labels, ntimepoints)
    if isempty(resp_tbl) || height(resp_tbl) == 0
        nch = numel(chan_labels);
        resp_out = table(cellstr(chan_labels(:)), 'VariableNames', {'chan'});
        resp_out.events = repmat({nan(0, ntimepoints)}, nch, 1);
    else
        resp_out = resp_tbl;
    end
end

function resp_out = extract_and_merge_responses( ...
        resp_in, data_mat, time_vec, d_labels, fs, n_pre, n_post, ...
        event_times, out_varname, cfg, baseline_src, baseline_ctx, allow_new_chans)

    ntimepoints = n_pre + n_post + 1;
    nevents = numel(event_times);
    t_start_global = time_vec(1);
    total_samples = numel(time_vec);

    resp_out = resp_in;
    if ~ismember(out_varname, resp_out.Properties.VariableNames)
        resp_out.(out_varname) = repmat({nan(0, ntimepoints)}, height(resp_out), 1);
    end

    if allow_new_chans
        existing_chans = string(resp_out.chan);
        for ich = 1:numel(d_labels)
            ch_str = d_labels(ich);
            if ~ismember(ch_str, existing_chans)
                new_row = new_empty_row_like(resp_out, ntimepoints);
                new_row.chan = {char(ch_str)};
                new_row.(out_varname) = {nan(0, ntimepoints)};
                resp_out = [resp_out; new_row]; %#ok<AGROW>
                existing_chans = string(resp_out.chan);
            end
        end
    end

    nelcs = height(resp_out);
    for ielc = 1:nelcs
        chan_name = string(resp_out.chan{ielc});
        d_idx = find(d_labels == chan_name, 1);

        run_mat = nan(nevents, ntimepoints);
        if ~isempty(d_idx) && nevents > 0
            raw_sig = data_mat(d_idx, :);
            for ievt = 1:nevents
                t0 = event_times(ievt);
                if isnan(t0), continue; end

                idx_center = round((t0 - t_start_global) * fs) + 1;
                idx_start  = idx_center - n_pre;
                idx_end    = idx_start + ntimepoints - 1;

                v_start = max(1, idx_start);
                v_end   = min(total_samples, idx_end);

                raw_win = nan(1, ntimepoints);
                if v_start <= v_end
                    out_s = (v_start - idx_start) + 1;
                    out_e = out_s + (v_end - v_start);
                    raw_win(out_s:out_e) = raw_sig(v_start:v_end);
                end

                run_mat(ievt, :) = apply_baseline_to_window( ...
                    raw_win, ielc, ievt, chan_name, cfg, baseline_src, baseline_ctx);
            end
        end

        prev_mat = resp_out.(out_varname){ielc};
        if isempty(prev_mat)
            resp_out.(out_varname){ielc} = run_mat;
        else
            resp_out.(out_varname){ielc} = [prev_mat; run_mat];
        end
    end
end

function win_out = apply_baseline_to_window(raw_win, ielc, ievt, chan_name, cfg, baseline_src, ctx)
    switch baseline_src
        case {'', 'none'}
            win_out = raw_win;
        case 'trials'
            matched_idx = ctx.matched_trial(ievt);
            if isnan(matched_idx)
                win_out = nan(size(raw_win));
                return;
            end
            base_val = ctx.base_cell{ielc}(matched_idx);
            win_out = normalize_and_threshold(raw_win, base_val, cfg);
        case 'run_window'
            key = char(chan_name);
            if ~isKey(ctx.base_vals_map, key)
                win_out = nan(size(raw_win));
                return;
            end
            base_val = ctx.base_vals_map(key);
            win_out = normalize_and_threshold(raw_win, base_val, cfg);
    end
end

function win_out = normalize_and_threshold(raw_win, base_val, cfg)
    if isnan(base_val) || base_val == 0
        win_out = nan(size(raw_win));
        return;
    end
    normed = do_baselining_calc(raw_win, base_val, cfg.baseline_method);
    if ~isempty(cfg.max_timecourse_base_ratio) && isfinite(cfg.max_timecourse_base_ratio) && ...
            max(normed) > cfg.max_timecourse_base_ratio
        win_out = nan(size(raw_win));
    else
        win_out = normed;
    end
end

function new_row = new_empty_row_like(tbl, ntimepoints)
    vars = tbl.Properties.VariableNames;
    new_row = table();
    for i = 1:numel(vars)
        name = vars{i};
        col = tbl.(name);
        if iscell(col)
            new_row.(name) = {nan(0, ntimepoints)};
        elseif isstring(col)
            new_row.(name) = "";
        elseif islogical(col)
            new_row.(name) = false;
        elseif isnumeric(col)
            new_row.(name) = nan;
        else
            new_row.(name) = {[]};
        end
    end
end

function out = vertcat_tables_flexible(t1, t2)
    if isempty(t1), out = t2; return; end
    if isempty(t2), out = t1; return; end
    all_cols = union(t1.Properties.VariableNames, t2.Properties.VariableNames, 'stable');
    for c = setdiff(all_cols, t1.Properties.VariableNames)
        t1.(c{1}) = repmat(missing_like(t2.(c{1})), height(t1), 1);
    end
    for c = setdiff(all_cols, t2.Properties.VariableNames)
        t2.(c{1}) = repmat(missing_like(t1.(c{1})), height(t2), 1);
    end
    out = [t1(:, all_cols); t2(:, all_cols)];
end

function m = missing_like(col)
    if iscell(col), m = {[]};
    elseif isstring(col), m = "";
    elseif islogical(col), m = false;
    else, m = NaN;
    end
end

function t = parse_epoch_time(spec, trial_table, itrial)
    if iscell(spec)
        if numel(spec) == 1 && iscell(spec{1}), spec = spec{1}; end
        evt_name = spec{1};
        if numel(spec) >= 2, shift = spec{2}; else, shift = 0; end
    else
        evt_name = spec;
        shift = 0;
    end
    t = trial_table{itrial, evt_name} + shift;
end

function normed_response = do_baselining_calc(response, baseval, method)
    switch method
        case 'subtract'
            normed_response = response - baseval;
        case 'subtract_then_divide'
            normed_response = (response - baseval) / baseval;
        case 'divide_then_subtract'
            normed_response = (response / baseval) - 1;
        case 'divide'
            normed_response = response / baseval;
        otherwise
            error('event_synced_responses:UnknownBaselineMethod', ...
                'Unrecognized baseline method: %s', method);
    end
end