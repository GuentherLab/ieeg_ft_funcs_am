function [resp_out, events_out, cfg_out] = event_synced_responses(resp_in, D, events_in, cfg)
% EVENT_SYNCED_RESPONSES Outputs electrode ephys responses time-locked to events
% across multiple BIDS runs, with trial-based or external run-window baselining
% and ephys_shared_* routing. (No single-run or legacy-flag backwards compatibility.)
%
% Syntax:
%   [resp_out, events_out, cfg_out] = event_synced_responses(resp_in, D, events_in, cfg)

%% 1. Validate Inputs & Config
if nargin < 4 || isempty(cfg) || ~isstruct(cfg)
    error('event_synced_responses:MissingCfg', 'cfg struct is required.');
end
if ~isempty(D)
    error('event_synced_responses:NonEmptyD', 'D must be empty; ephys files are loaded from cfg.runs.');
end
if ~isempty(events_in)
    error('event_synced_responses:NonEmptyEventsIn', 'events_in must be empty; event files are loaded from cfg.runs.');
end

cfg = apply_cfg_defaults(cfg);
baseline_src = lower(strtrim(char(cfg.baseline_source)));
valid_sources = {'none', 'trials', 'run_window'};
if ~ismember(baseline_src, valid_sources)
    error('event_synced_responses:InvalidBaselineSource', ...
        'cfg.baseline_source must be ''none'', ''trials'', or ''run_window''.');
end

runs_tbl = load_table_or_file(cfg.runs, 'cfg.runs');
runs_tbl = normalize_runs_table(runs_tbl);
validate_concat_cfg(cfg, runs_tbl);

sync_tbl = table();
if strcmp(baseline_src, 'run_window')
    if isempty(cfg.sync)
        error('event_synced_responses:MissingSync', 'cfg.sync is required for ''run_window'' baselining.');
    end
    sync_tbl = load_table_or_file(cfg.sync, 'cfg.sync');
    validate_sync_table(sync_tbl);
    validate_run_window_columns(runs_tbl);
end

%% 2. Initialize Accumulators
sub_str = normalize_bids_token(cfg.sub, 'sub-');
ses_vec = resolve_session_per_run(cfg, runs_tbl);
nruns   = height(runs_tbl);

ephys_suffix  = normalize_ephys_suffix(cfg.ephys_suffix);
events_suffix = normalize_suffix(cfg.events_files_suffix);

if isempty(resp_in)
    resp_accum = table('Size', [0, 1], 'VariableTypes', {'cell'}, 'VariableNames', {'chan'});
elseif istable(resp_in)
    resp_accum = resp_in;
    if ~ismember('chan', resp_accum.Properties.VariableNames)
        resp_accum.chan = cell(height(resp_accum), 1);
    end
else
    error('event_synced_responses:InvalidRespIn', 'resp_in must be a table or empty.');
end

events_accum = table();
per_run_events = cell(nruns, 1);
expected_ntimepoints = [];

%% 3. Process Each Run
for irun = 1:nruns
    run_row    = runs_tbl(irun, :);
    task_str   = normalize_bids_token(run_row.task(1), 'task-');
    run_str    = normalize_bids_token(run_row.run(1),  'run-');
    ses_str    = normalize_bids_token(ses_vec(irun),   'ses-');
    dbs_on_val = extract_dbs_on_logical(run_row);

    % Check/load behavioral annotation file FIRST; skip run if missing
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

    nev_run = height(events_run);
    events_run.ses    = repmat(string(ses_str), nev_run, 1);
    events_run.run    = repmat(string(run_str), nev_run, 1);
    events_run.task   = repmat(string(task_str), nev_run, 1);
    events_run.dbs_on = repmat(logical(dbs_on_val), nev_run, 1);
    per_run_events{irun} = events_run;

    % Resolve FieldTrip ephys file (using ephys_shared_task / ephys_shared_run if present)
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
        ses_vec, sync_tbl, ephys_suffix);

    resp_accum = extract_and_merge_responses( ...
        resp_accum, data_mat, time_vec, d_labels, fs, n_pre, n_post, ...
        event_times, cfg.resptab_out_varname, cfg, baseline_src, baseline_ctx);

    if nev_run > 0
        events_accum = vertcat_tables_flexible(events_accum, events_run);
    end
end

%% 4. Outputs
resp_out = resp_accum;
events_out = events_accum;

runs_out = runs_tbl;
runs_out.events = per_run_events;
cfg_out = cfg;
cfg_out.runs = runs_out;

end

%% ========================================================================
%% Config & Validation
%% ========================================================================

function cfg = apply_cfg_defaults(cfg)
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
    if ~isfield(cfg, 'sync')
        cfg.sync = [];
    end
end

function validate_concat_cfg(cfg, runs_tbl)
    if ~isfield(cfg, 'runs') || isempty(runs_tbl) || height(runs_tbl) == 0
        error('event_synced_responses:MissingRunsTable', 'cfg.runs must be provided and non-empty.');
    end
    for req = {'task', 'run'}
        if ~ismember(req{1}, runs_tbl.Properties.VariableNames)
            error('event_synced_responses:MissingRunsCol', 'cfg.runs must contain column ''%s''.', req{1});
        end
    end
    if ~isfield(cfg, 'sub') || isempty(cfg.sub)
        error('event_synced_responses:MissingSub', 'cfg.sub is required.');
    end
    for req = {'ephys_dir', 'ephys_suffix', 'ephys_varname', 'events_files_dir', 'events_files_suffix'}
        if ~isfield(cfg, req{1}) || isempty(cfg.(req{1}))
            error('event_synced_responses:MissingCfgField', 'cfg.%s is required.', req{1});
        end
    end
    if isfield(cfg, 'task') && ~isempty(cfg.task) && any(~ismember(string(runs_tbl.task), string(cfg.task)))
        error('event_synced_responses:TaskMismatch', 'cfg.task contradicts cfg.runs.task.');
    end
    if isfield(cfg, 'run') && ~isempty(cfg.run) && any(~ismember(string(runs_tbl.run), string(cfg.run)))
        error('event_synced_responses:RunMismatch', 'cfg.run contradicts cfg.runs.run.');
    end
end

function ses_vec = resolve_session_per_run(cfg, runs_tbl)
    has_cfg_ses = isfield(cfg, 'ses') && ~isempty(cfg.ses);
    has_tbl_ses = ismember('ses', runs_tbl.Properties.VariableNames);
    if ~has_cfg_ses && ~has_tbl_ses
        error('event_synced_responses:MissingSes', 'Provide session via cfg.ses or cfg.runs.ses.');
    end
    nruns = height(runs_tbl);
    if has_cfg_ses && has_tbl_ses
        if any(string(runs_tbl.ses) ~= string(cfg.ses))
            error('event_synced_responses:SesConflict', 'cfg.ses conflicts with cfg.runs.ses.');
        end
        ses_vec = repmat(string(cfg.ses), nruns, 1);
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
    if ismember('ephys_shared_run', runs_tbl.Properties.VariableNames)
        if isnumeric(runs_tbl.ephys_shared_run)
            s = repmat("", height(runs_tbl), 1);
            ok = ~isnan(runs_tbl.ephys_shared_run);
            s(ok) = string(runs_tbl.ephys_shared_run(ok));
            runs_tbl.ephys_shared_run = s;
        else
            runs_tbl.ephys_shared_run = string(runs_tbl.ephys_shared_run);
        end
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
            'Both ephys_shared_task and ephys_shared_run must be set together for (%s, %s).', ...
            default_task_str, default_run_str);
    end
end

function tf = is_missing_token(val)
    if ismissing(val), tf = true; return; end
    s = strtrim(lower(string(val)));
    tf = (s == "" || s == "nan" || s == "<missing>");
end

function validate_sync_table(sync_tbl)
    req = {'starts', 'ends', 'task', 'run'};
    missing = req(~ismember(req, sync_tbl.Properties.VariableNames));
    if ~isempty(missing)
        error('event_synced_responses:InvalidSyncTable', 'cfg.sync missing: %s', strjoin(missing, ', '));
    end
end

function validate_run_window_columns(runs_tbl)
    req = {'task', 'run', 'base_task', 'base_run', 'base_starts_master_relative', 'base_ends_master_relative'};
    missing = req(~ismember(req, runs_tbl.Properties.VariableNames));
    if ~isempty(missing)
        error('event_synced_responses:InvalidRunWindowTable', 'cfg.runs missing: %s', strjoin(missing, ', '));
    end
end

function dbs_on = extract_dbs_on_logical(run_row)
    if ismember('dbs_on', run_row.Properties.VariableNames)
        val = run_row.dbs_on(1);
        if islogical(val), dbs_on = val;
        elseif isnumeric(val), dbs_on = logical(val);
        else, dbs_on = ismember(lower(strtrim(string(val))), ["true", "1", "yes", "on"]);
        end
    elseif ismember('dbs_state', run_row.Properties.VariableNames)
        s = lower(strtrim(string(run_row.dbs_state(1))));
        if s == "on", dbs_on = true;
        elseif s == "off", dbs_on = false;
        else, error('event_synced_responses:InvalidDbsState', 'Unexpected dbs_state: "%s".', s);
        end
    else
        dbs_on = false;
    end
end

%% ========================================================================
%% Loading, Ranges & Baselining
%% ========================================================================

function tbl = load_table_or_file(src, label)
    if istable(src), tbl = src; return; end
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
            error('event_synced_responses:UnsupportedTableExt', 'Unsupported extension "%s" for %s.', ext, label);
    end
end

function sfx = normalize_ephys_suffix(sfx)
    sfx = strtrim(char(sfx));
    if startsWith(sfx, '_'), sfx = sfx(2:end); end
    [~, ~, ext] = fileparts(sfx);
    if isempty(ext), sfx = [sfx, '.mat']; end
end

function sfx = normalize_suffix(sfx)
    sfx = strtrim(char(sfx));
    if startsWith(sfx, '_'), sfx = sfx(2:end); end
end

function tok = normalize_bids_token(val, prefix)
    s = strtrim(char(string(val)));
    if startsWith(s, prefix), tok = s; else, tok = [prefix, s]; end
end

function filepath = build_bids_filepath(dir_path, sub_str, ses_str, task_str, run_str, suffix)
    filepath = fullfile(char(dir_path), sprintf('%s_%s_%s_%s_%s', sub_str, ses_str, task_str, run_str, suffix));
end

function D_var = load_fieldtrip_var(filepath, varname)
    if exist(filepath, 'file') ~= 2
        error('event_synced_responses:EphysFileNotFound', 'FieldTrip file not found: "%s".', filepath);
    end
    S = load(filepath, char(varname));
    if ~isfield(S, char(varname))
        error('event_synced_responses:MissingEphysVar', 'Variable "%s" not in "%s".', char(varname), filepath);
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
        error('event_synced_responses:MissingFsample', 'Could not determine sampling rate.');
    end
end

function [data_mat, time_vec, d_labels] = unbox_fieldtrip(D)
    if iscell(D.trial), data_mat = D.trial{1}; else, data_mat = D.trial; end
    if iscell(D.time),  time_vec = D.time{1};  else, time_vec = D.time;  end
    d_labels = string(D.label(:));
end

function events_out = filter_events_by_type(events_tbl, event_types)
    if isempty(events_tbl) || height(events_tbl) == 0
        events_out = events_tbl;
        return;
    end
    if ~ismember('type', events_tbl.Properties.VariableNames)
        error('event_synced_responses:MissingTypeColumn', 'Events table missing ''type'' column.');
    end
    if isempty(event_types)
        events_out = events_tbl;
    else
        events_out = events_tbl(ismember(string(events_tbl.type), string(event_types)), :);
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
        error('event_synced_responses:MissingTimestampColumn', 'Missing event timestamp column.');
    end
    col_name = candidates{idx};
end

function check_event_times_in_range(event_times, time_vec, label)
    valid_t = event_times(~isnan(event_times));
    if isempty(valid_t), return; end
    if any(valid_t < min(time_vec)) || any(valid_t > max(time_vec))
        error('event_synced_responses:EventsOutOfRange', ...
            'Events in %s outside [%.3f, %.3f].', label, min(time_vec), max(time_vec));
    end
end

function ctx = prepare_run_baseline_ctx(cfg, baseline_src, resp_accum, runs_tbl, irun, task_str, run_str, ses_vec, sync_tbl, ephys_suffix)
    ctx = struct('mode', baseline_src);
    switch baseline_src
        case 'none'
            return;
        case 'trials'
            assert(isfield(cfg, 'trials') && istable(cfg.trials) && ~isempty(cfg.trials), 'cfg.trials required.');
            assert(isfield(cfg, 'epochs') && istable(cfg.epochs) && ~isempty(cfg.epochs), 'cfg.epochs required.');
            assert(ismember('base', resp_accum.Properties.VariableNames), 'resp missing ''base'' column.');
            ctx.base_cell = resp_accum.base;
        case 'run_window'
            task_plain = erase(task_str, 'task-');
            run_plain  = erase(run_str,  'run-');
            match_mask = (string(runs_tbl.task) == task_plain | string(runs_tbl.task) == task_str) & ...
                         (string(runs_tbl.run)  == run_plain  | string(runs_tbl.run)  == run_str);
            if nnz(match_mask) ~= 1
                error('event_synced_responses:NonUniqueRunMatch', ...
                    'Expected 1 row in cfg.runs for (%s, %s), found %d.', task_str, run_str, nnz(match_mask));
            end
            row = runs_tbl(match_mask, :);
            base_task_str = normalize_bids_token(row.base_task(1), 'task-');
            base_run_str  = normalize_bids_token(row.base_run(1),  'run-');

            sync_row = find_sync_row_for_run(sync_tbl, base_task_str, base_run_str);
            base_t_start = double(sync_row.starts(1)) + double(row.base_starts_master_relative(1));
            base_t_end   = double(sync_row.starts(1)) + double(row.base_ends_master_relative(1));
            if isnan(base_t_start) || isnan(base_t_end) || base_t_end <= base_t_start
                error('event_synced_responses:InvalidBaselineWindow', ...
                    'Invalid baseline GTC window [%.3f, %.3f].', base_t_start, base_t_end);
            end

            ses_str = normalize_bids_token(ses_vec(irun), 'ses-');
            base_file = build_bids_filepath( ...
                cfg.ephys_dir, normalize_bids_token(cfg.sub, 'sub-'), ...
                ses_str, base_task_str, base_run_str, ephys_suffix);
            D_base = load_fieldtrip_var(base_file, cfg.ephys_varname);
            [base_data, base_time, base_labels] = unbox_fieldtrip(D_base);

            if base_t_start < min(base_time) || base_t_end > max(base_time)
                error('event_synced_responses:BaselineOutOfRange', ...
                    'Baseline window [%.3f, %.3f] outside "%s" [%.3f, %.3f].', ...
                    base_t_start, base_t_end, base_file, min(base_time), max(base_time));
            end

            win_mask = (base_time >= base_t_start) & (base_time <= base_t_end);
            if ~any(win_mask)
                error('event_synced_responses:EmptyBaselineSamples', 'No samples in baseline window.');
            end

            base_vals = containers.Map('KeyType', 'char', 'ValueType', 'double');
            for ich = 1:numel(base_labels)
                base_vals(char(base_labels(ich))) = mean(base_data(ich, win_mask), 'omitnan');
            end
            ctx.base_vals_map = base_vals;
    end
end

function sync_row = find_sync_row_for_run(sync_tbl, task_str, run_str)
    task_plain = erase(task_str, 'task-');
    run_plain  = erase(run_str,  'run-');
    mask = (string(sync_tbl.task) == task_plain | string(sync_tbl.task) == task_str) & ...
           (string(sync_tbl.run)  == run_plain  | string(sync_tbl.run)  == run_str);
    rows = sync_tbl(mask, :);
    if isempty(rows)
        error('event_synced_responses:SyncRowNotFound', 'No sync row for (%s, %s).', task_str, run_str);
    end
    if ismember('sync_status', rows.Properties.VariableNames)
        master_rows = rows(string(rows.sync_status) == "master", :);
        if ~isempty(master_rows), rows = master_rows; end
    end
    sync_row = rows(1, :);
end

function resp_out = extract_and_merge_responses( ...
        resp_in, data_mat, time_vec, d_labels, fs, n_pre, n_post, ...
        event_times, out_varname, cfg, baseline_src, baseline_ctx)

    ntimepoints = n_pre + n_post + 1;
    nevents = numel(event_times);
    t_start_global = time_vec(1);
    total_samples = numel(time_vec);

    resp_out = resp_in;
    if ~ismember(out_varname, resp_out.Properties.VariableNames)
        resp_out.(out_varname) = repmat({nan(0, ntimepoints)}, height(resp_out), 1);
    end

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

    for ielc = 1:height(resp_out)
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
                v_start = max(1, idx_start);
                v_end   = min(total_samples, idx_start + ntimepoints - 1);

                raw_win = nan(1, ntimepoints);
                if v_start <= v_end
                    out_s = (v_start - idx_start) + 1;
                    raw_win(out_s:(out_s + v_end - v_start)) = raw_sig(v_start:v_end);
                end

                run_mat(ievt, :) = apply_baseline_to_window(raw_win, ielc, ievt, chan_name, cfg, baseline_src, baseline_ctx);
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
        case 'none'
            win_out = raw_win;
        case 'trials'
            matched_idx = ctx.matched_trial(ievt);
            if isnan(matched_idx), win_out = nan(size(raw_win)); return; end
            win_out = normalize_and_threshold(raw_win, ctx.base_cell{ielc}(matched_idx), cfg);
        case 'run_window'
            key = char(chan_name);
            if ~isKey(ctx.base_vals_map, key), win_out = nan(size(raw_win)); return; end
            win_out = normalize_and_threshold(raw_win, ctx.base_vals_map(key), cfg);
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
        if iscell(col), new_row.(name) = {nan(0, ntimepoints)};
        elseif isstring(col), new_row.(name) = "";
        elseif islogical(col), new_row.(name) = false;
        elseif isnumeric(col), new_row.(name) = nan;
        else, new_row.(name) = {[]};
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

function normed_response = do_baselining_calc(response, baseval, method)
    switch method
        case 'subtract',             normed_response = response - baseval;
        case 'subtract_then_divide', normed_response = (response - baseval) / baseval;
        case 'divide_then_subtract', normed_response = (response / baseval) - 1;
        case 'divide',               normed_response = response / baseval;
        otherwise, error('event_synced_responses:UnknownBaselineMethod', 'Unknown method: %s', method);
    end
end