% function [resp, trials] = get_epoched_responses(D_in, trials, op)
%
% Process electrodes:
%   - get mean response within specified time windows per trial
%   - get warped timecourses based on epochs table
%   - add anatomical info from electrodes table to resp table (if op.electrodes_file is provided)
%
% Baseline options (op.baseline_source):
%   - 'none' or ''   : no baseline normalization (raw responses)
%   - 'trials'       : trial-relative baseline from 'base' row in op.epochs (requires trials & epochs)
%   - 'run_window'   : single run-level baseline per channel computed from a GTC window in a
%                      (possibly external) FieldTrip file specified via op.runs + op.sync

function [resp, trials] = get_epoched_responses(D_in, trials, op)
    if nargin < 3 || isempty(op)
        op = struct();
    end

    field_default('op', 'baseline_source', 'none');
    field_default('op', 'baseline_method', 'subtract_then_divide');
    field_default('op', 'max_timecourse_base_ratio', 50);
    field_default('op', 'keep_unwarped_timecourse', false);
    field_default('op', 'electrodes_file', '');

    baseline_src = lower(strtrim(char(op.baseline_source)));
    valid_sources = {'', 'none', 'trials', 'run_window'};
    assert(ismember(baseline_src, valid_sources), ...
        'Invalid op.baseline_source "%s". Expected ''none'', ''trials'', or ''run_window''.', baseline_src);

    ntrials = height(trials);
    field_default('op', 'trials_to_analyze', true(ntrials, 1));

    % Validate op.trials_to_analyze
    assert(length(op.trials_to_analyze) == ntrials, ...
        'op.trials_to_analyze must be a logical array with the same height as trials.');
    op.trials_to_analyze = logical(op.trials_to_analyze(:));

    nchans = length(D_in.label);
    nans_tr = nan(ntrials, 1);
    false_tr = false(ntrials, 1);
    cel_trials = cell(ntrials, 1);
    cel_chans_trials_nan = repmat({nans_tr}, nchans, 1);
    cel_chans_trials_false = repmat({false_tr}, nchans, 1);

    resp = table(D_in.label, cel_chans_trials_nan, repmat({cel_trials}, nchans, 1), repmat({cel_trials}, nchans, 1), cel_chans_trials_false, ...
        'VariableNames', {'chan', 'base', 'timecourse_unwarped', 'timecourse', 'good_trial'});

    %% Add anatomical info from electrodes table to resp table (if op.electrodes_file is provided)
    if ~isempty(op.electrodes_file)
        electrode_vars_to_copy = {'chan','type','native_x','native_y','native_z',...
            'mni_x','mni_y','mni_z',...
            'DISTAL_label_1','DISTAL_weight_1','DISTAL_label_2','DISTAL_weight_2','DISTAL_label_3','DISTAL_weight_3',...
            'HCPMMP1_label_1','HCPMMP1_weight_1','HCPMMP1_label_2','HCPMMP1_weight_2','connector'};

        resp = reref_chan_to_electrode_label(resp); % add 'electrode_label' field so we can match to pre-reref elc table
        electrodes = readtable(op.electrodes_file, 'FileType','text', 'Delimiter','tab');
        electrode_vars_to_copy = cellstr(electrode_vars_to_copy);

        missingVars = setdiff(electrode_vars_to_copy, electrodes.Properties.VariableNames);
        if ~isempty(missingVars)
            warning('electrodes:missingVarToCopy', ...
                'Variables not found in electrodes table and will be skipped: %s', ...
                strjoin(missingVars, ', '));
        end
        validVarsToCopy = setdiff(electrode_vars_to_copy, missingVars, 'stable');

        % normalize to string for matching
        elcNames = string(electrodes.name);
        respLabels = string(resp.electrode_label);

        % fail fast if any electrode name is duplicated AND used in resp
        [G, uNames] = findgroups(elcNames);
        cnt = splitapply(@numel, elcNames, G);
        dupNames = uNames(cnt > 1);
        if ~isempty(dupNames) && any(ismember(respLabels, dupNames))
            bad = intersect(respLabels, dupNames);
            error('Multiple electrodes rows match label "%s".', bad(1));
        end

        % ensure target columns exist in resp
        for j = 1:numel(validVarsToCopy)
            vn = validVarsToCopy{j};
            if ~ismember(vn, resp.Properties.VariableNames)
                template = electrodes.(vn);
                if isnumeric(template) || islogical(template)
                    resp.(vn) = NaN(height(resp), 1);
                elseif isstring(template)
                    resp.(vn) = strings(height(resp), 1);
                    resp.(vn)(:) = missing;
                elseif iscell(template)
                    resp.(vn) = repmat({missing}, height(resp), 1);
                else
                    resp.(vn) = repmat(missing, height(resp), 1);
                end
            end
        end

        % copy
        for i = 1:height(resp)
            idx = find(elcNames == respLabels(i));
            if numel(idx) > 1
                error('Multiple electrodes rows match label "%s" (resp row %d).', respLabels(i), i);
            elseif numel(idx) == 1
                for j = 1:numel(validVarsToCopy)
                    vn = validVarsToCopy{j};
                    resp.(vn)(i) = electrodes.(vn)(idx);
                end
            end
        end
    end

    %% Validate epochs & prepare baseline context
    assert(isfield(op, 'epochs') && istable(op.epochs) && ~isempty(op.epochs), ...
        'op.epochs must be a non-empty table.');
    epochs = op.epochs;
    nepochs = height(epochs);
    if strcmp(baseline_src, 'trials')
        assert(ismember('base', epochs.Properties.RowNames), ...
            '''base'' must be a row in op.epochs when op.baseline_source is ''trials''.');
    end

    % Compute run-level external baseline values if baseline_source == 'run_window'
    if strcmp(baseline_src, 'run_window')
        run_base_vals = compute_run_window_baselines(op, D_in.label);
        for ichan = 1:nchans
            resp.base{ichan} = repmat(run_base_vals(ichan), ntrials, 1);
        end
    end

    %% Initialize response computation
    trials.times_unwarped = cell(ntrials, 1);
    trials.times = cell(ntrials, 1);

    % Initialize columns for named epochs in response table (excluding 'base' since it populates resp.base)
    epochvars = epochs.Properties.RowNames(~ismember(epochs.Properties.RowNames, {'base'}));
    for iepoch = 1:length(epochvars)
        thisepoch = epochvars{iepoch};
        resp{:, thisepoch} = cel_chans_trials_nan;
    end

    % Ensure 'early_overlap_allowed' column exists (default to false if not provided)
    if ~ismember('early_overlap_allowed', epochs.Properties.VariableNames)
        epochs.early_overlap_allowed = false(nepochs, 1);
    end

    % Initialize X_epoch_early tracking columns in trials table ONLY where early overlap is allowed
    for iep = 1:nepochs
        ep_name = epochs.epoch{iep};
        if ~strcmp(ep_name, 'base') && epochs.early_overlap_allowed(iep)
            trials.([ep_name '_epoch_early']) = zeros(ntrials, 1);
        end
    end

    %% Pre-calculate unusable trials mask & combine with trials_to_analyze
    if ismember('unusable_trial', trials.Properties.VariableNames)
        if iscell(trials.unusable_trial)
            is_unusable_trial = cellfun(@(x) ~isempty(x) && logical(x), trials.unusable_trial);
        else
            unuse = trials.unusable_trial;
            unuse(isnan(unuse)) = 0; % assume nan indicates trial is not unusable
            is_unusable_trial = logical(unuse);
        end
    else
        is_unusable_trial = false(ntrials, 1);
    end

    skip_trial = is_unusable_trial | ~op.trials_to_analyze;

    %% 1. Pre-calculate all actual onset and offset times for each trial and check sequence order
    onset_times = zeros(ntrials, nepochs);
    offset_times = zeros(ntrials, nepochs);

    for itrial = 1:ntrials
        if skip_trial(itrial)
            continue;
        end
        for iepoch = 1:nepochs
            onset_times(itrial, iepoch) = parse_epoch_time(epochs.onset{iepoch}, trials, itrial);
            offset_times(itrial, iepoch) = parse_epoch_time(epochs.offset{iepoch}, trials, itrial);
        end

        if any(isnan(onset_times(itrial, :))) || any(isnan(offset_times(itrial, :)))
            skip_trial(itrial) = true;
            continue;
        end

        for iepoch = 1:(nepochs - 1)
            if onset_times(itrial, iepoch) > onset_times(itrial, iepoch + 1)
                if ~epochs.early_overlap_allowed(iepoch + 1)
                    error('Epoch order violation on trial %d: "%s" (onset %.4f) occurs after "%s" (onset %.4f), violating the specified epochs table order.', ...
                        itrial, epochs.epoch{iepoch}, onset_times(itrial, iepoch), ...
                        epochs.epoch{iepoch+1}, onset_times(itrial, iepoch+1));
                end
            end
        end
    end

    %% 2. Resolve Overlaps, Gaps, and Early Responses using Canonical Order
    mean_onsets_all = mean(onset_times(~skip_trial, :), 1, 'omitnan');
    [~, chrono_order] = sort(mean_onsets_all);

    if iscell(D_in.time), time_vec = D_in.time{1}; else, time_vec = D_in.time; end
    if iscell(D_in.trial), data_mat = D_in.trial{1}; else, data_mat = D_in.trial; end
    dt = mean(diff(time_vec));

    for itrial = 1:ntrials
        if skip_trial(itrial)
            continue;
        end
        res_onsets = onset_times(itrial, chrono_order);
        res_offsets = offset_times(itrial, chrono_order);
        allowed = epochs.early_overlap_allowed(chrono_order);
        names = epochs.epoch(chrono_order);

        for k = 1:nepochs
            if res_offsets(k) < res_onsets(k)
                res_offsets(k) = res_onsets(k);
            end

            for j = (k + 1):nepochs
                if res_onsets(j) < res_offsets(k) - 1e-5
                    if allowed(j)
                        overlap_dur = res_offsets(k) - res_onsets(j);
                        trials{itrial, [names{j} '_epoch_early']} = ...
                            trials{itrial, [names{j} '_epoch_early']} + overlap_dur;
                        res_offsets(k) = res_onsets(j);
                        if res_onsets(j) < res_onsets(k)
                            res_onsets(k) = res_onsets(j);
                        end
                        warning('Overlap Allowed: Trial %d epoch "%s" started %.4fs early. Truncating preceding "%s" epoch.', ...
                            itrial, names{j}, overlap_dur, names{k});
                    else
                        error('Overlap detected on trial %d between epoch "%s" (ends at %.4f) and epoch "%s" (starts at %.4f).', ...
                            itrial, names{k}, res_offsets(k), names{j}, res_onsets(j));
                    end
                end
            end
        end

        for k = 1:(nepochs - 1)
            gap = res_onsets(k+1) - res_offsets(k);
            if gap > dt
                error('Gap detected on trial %d between epoch "%s" (ends at %.4f) and epoch "%s" (starts at %.4f), exceeding timestep duration (%.4fs).', ...
                    itrial, names{k}, res_offsets(k), names{k+1}, res_onsets(k+1), dt);
            end
        end

        onset_times(itrial, chrono_order) = res_onsets;
        offset_times(itrial, chrono_order) = res_offsets;
    end

    %% 3. Extract unwarped epoch-related responses and trial timecourses
    chrono_epochs = epochs(chrono_order, :);

    % For 'trials' baseline_source, compute trialwise 'base' from the 'base' epoch
    if strcmp(baseline_src, 'trials')
        for itrial = 1:ntrials
            if skip_trial(itrial)
                continue;
            end
            for iepoch = 1:nepochs
                if strcmp(epochs.epoch{iepoch}, 'base')
                    t_on = onset_times(itrial, iepoch);
                    t_off = offset_times(itrial, iepoch);
                    match_time_inds = time_vec > t_on & time_vec < t_off;
                    for ichan = 1:nchans
                        resp.base{ichan}(itrial) = mean(data_mat(ichan, match_time_inds), 'includenan');
                    end
                end
            end
        end
    end

    for itrial = 1:ntrials
        if skip_trial(itrial)
            continue;
        end
        t_first = onset_times(itrial, chrono_order(1));
        t_last = offset_times(itrial, chrono_order(end));
        match_tr_inds = time_vec >= t_first & time_vec <= t_last;
        trials.times_unwarped{itrial} = time_vec(match_tr_inds);

        for iepoch = 1:nepochs
            thisep = epochs.epoch{iepoch};
            if strcmp(thisep, 'base')
                continue;
            end
            t_on = onset_times(itrial, iepoch);
            t_off = offset_times(itrial, iepoch);
            match_time_inds = time_vec > t_on & time_vec < t_off;

            for ichan = 1:nchans
                raw_tr = data_mat(ichan, match_tr_inds);
                raw_ep = data_mat(ichan, match_time_inds);

                switch baseline_src
                    case {'', 'none'}
                        tc_full = raw_tr;
                        ep_val  = mean(raw_ep, 'omitnan');
                        resp.good_trial{ichan}(itrial) = ~isempty(tc_full) && ~all(isnan(tc_full));
                    case {'trials', 'run_window'}
                        base_val = resp.base{ichan}(itrial);
                        if iepoch == chrono_order(1)
                            if isnan(base_val) || base_val == 0
                                tc_full = nan(size(raw_tr));
                                resp.good_trial{ichan}(itrial) = false;
                            else
                                tc_full = do_baselining_calc(raw_tr, base_val, op.baseline_method);
                                if isempty(tc_full) || max(tc_full) > op.max_timecourse_base_ratio
                                    tc_full = nan(size(raw_tr));
                                    resp.good_trial{ichan}(itrial) = false;
                                else
                                    resp.good_trial{ichan}(itrial) = true;
                                end
                            end
                        end
                        if resp.good_trial{ichan}(itrial)
                            ep_val = mean(do_baselining_calc(raw_ep, base_val, op.baseline_method), 'omitnan');
                        else
                            ep_val = nan;
                        end
                end

                if iepoch == chrono_order(1)
                    resp.timecourse_unwarped{ichan}{itrial} = tc_full;
                end
                resp{ichan, thisep}{1}(itrial) = ep_val;
            end
        end
    end

    %% 4. Calculate fixed segment sample counts for all epochs
    if isfield(D_in, 'fsample') && ~isempty(D_in.fsample)
        fs = D_in.fsample;
    else
        fs = 1 / mean(diff(time_vec));
    end
    segment_dur_fix = chrono_epochs.dur_fix;
    segment_N = round(segment_dur_fix * fs);

    target_N_total = round(sum(segment_dur_fix) * fs);
    diff_N = target_N_total - sum(segment_N);
    if diff_N ~= 0
        [~, max_fill_idx] = max(segment_dur_fix);
        segment_N(max_fill_idx) = segment_N(max_fill_idx) + diff_N;
    end

    %% 5. Linearly timewarp timecourses back-to-back and build warped times vector
    for itrial = 1:ntrials
        if skip_trial(itrial)
            for ichan = 1:nchans
                resp.timecourse{ichan}{itrial} = nan(1, target_N_total);
            end
            continue;
        end
        t_first = onset_times(itrial, chrono_order(1));

        warped_time_chunks = cell(1, nepochs);
        running_t = t_first;

        for k = 1:nepochs
            nPts = segment_N(k);
            if nPts <= 0
                warped_time_chunks{k} = [];
                continue;
            end
            dur = segment_dur_fix(k);
            t_end_w = running_t + dur;

            warped_time_chunks{k} = linspace(running_t, t_end_w, nPts);
            running_t = t_end_w;
        end
        trials.times{itrial} = [warped_time_chunks{:}];

        for ichan = 1:nchans
            tc_unwarped = resp.timecourse_unwarped{ichan}{itrial};
            t_unwarped = trials.times_unwarped{itrial};

            if isempty(tc_unwarped) || all(isnan(tc_unwarped))
                resp.timecourse{ichan}{itrial} = nan(1, target_N_total);
                continue;
            end

            warped_chunks = cell(1, nepochs);
            for k = 1:nepochs
                nPts = segment_N(k);
                if nPts <= 0
                    warped_chunks{k} = [];
                    continue;
                end

                t_start = onset_times(itrial, chrono_order(k));
                t_end = offset_times(itrial, chrono_order(k));

                seg_mask = t_unwarped >= t_start & t_unwarped <= t_end;
                t_seg_actual = t_unwarped(seg_mask);
                tc_seg_actual = tc_unwarped(seg_mask);

                if length(t_seg_actual) < 2 || all(isnan(tc_seg_actual))
                    warped_chunks{k} = nan(1, nPts);
                else
                    t_target = linspace(t_seg_actual(1), t_seg_actual(end), nPts);
                    warped_chunks{k} = interp1(t_seg_actual, tc_seg_actual, t_target, 'linear', 'extrap');
                end
            end

            resp.timecourse{ichan}{itrial} = [warped_chunks{:}];
        end
    end

    resp.bad_elc = cellfun(@(x) all(isnan(x)), resp.base);
    resp.n_good_trials = cellfun(@(x) nnz(cellfun(@(y) ~all(isnan(y)), x)), resp.timecourse);
    if ~op.keep_unwarped_timecourse
        resp.timecourse_unwarped = [];
    end
end

%% ========================================================================
%% Helper Functions
%% ========================================================================

function run_base_vals = compute_run_window_baselines(op, chan_labels)
    assert(isfield(op, 'runs') && ~isempty(op.runs), ...
        'op.runs must be provided when op.baseline_source is ''run_window''.');
    assert(isfield(op, 'sync') && ~isempty(op.sync), ...
        'op.sync must be provided when op.baseline_source is ''run_window''.');
    assert(isfield(op, 'sub') && ~isempty(op.sub), ...
        'op.sub must be provided when op.baseline_source is ''run_window''.');
    assert(isfield(op, 'ephys_dir') && ~isempty(op.ephys_dir), ...
        'op.ephys_dir must be provided when op.baseline_source is ''run_window''.');
    assert(isfield(op, 'ephys_varname') && ~isempty(op.ephys_varname), ...
        'op.ephys_varname must be provided when op.baseline_source is ''run_window''.');
    assert(isfield(op, 'ephys_suffix') && ~isempty(op.ephys_suffix), ...
        'op.ephys_suffix must be provided when op.baseline_source is ''run_window''.');

    runs_tbl = load_table_or_file(op.runs, 'op.runs');
    sync_tbl = load_table_or_file(op.sync, 'op.sync');

    req_runs_cols = {'task', 'run', 'base_task', 'base_run', ...
        'base_starts_master_relative', 'base_ends_master_relative'};
    missing_r = req_runs_cols(~ismember(req_runs_cols, runs_tbl.Properties.VariableNames));
    assert(isempty(missing_r), 'op.runs missing required columns: %s', strjoin(missing_r, ', '));

    req_sync_cols = {'starts', 'ends', 'task', 'run'};
    missing_s = req_sync_cols(~ismember(req_sync_cols, sync_tbl.Properties.VariableNames));
    assert(isempty(missing_s), 'op.sync missing required columns: %s', strjoin(missing_s, ', '));

    assert(isfield(op, 'task') && ~isempty(op.task) && isfield(op, 'run') && ~isempty(op.run), ...
        'op.task and op.run must be provided to match the current run in op.runs.');

    has_op_ses = isfield(op, 'ses') && ~isempty(op.ses);
    has_tbl_ses = ismember('ses', runs_tbl.Properties.VariableNames);
    assert(has_op_ses || has_tbl_ses, 'Session must be provided via op.ses or op.runs.ses.');

    task_str = normalize_bids_token(op.task, 'task-');
    run_str  = normalize_bids_token(op.run,  'run-');
    task_plain = erase(task_str, 'task-');
    run_plain  = erase(run_str,  'run-');

    match_mask = (string(runs_tbl.task) == task_plain | string(runs_tbl.task) == task_str) & ...
                 (string(runs_tbl.run)  == run_plain  | string(runs_tbl.run)  == run_str);
    assert(nnz(match_mask) == 1, ...
        'Expected exactly 1 row in op.runs matching (%s, %s), found %d.', task_str, run_str, nnz(match_mask));

    row = runs_tbl(match_mask, :);
    if has_op_ses && has_tbl_ses
        assert(string(op.ses) == string(row.ses(1)), ...
            'op.ses ("%s") conflicts with op.runs.ses ("%s").', string(op.ses), string(row.ses(1)));
        ses_str = normalize_bids_token(op.ses, 'ses-');
    elseif has_op_ses
        ses_str = normalize_bids_token(op.ses, 'ses-');
    else
        ses_str = normalize_bids_token(row.ses(1), 'ses-');
    end

    base_task_str = normalize_bids_token(row.base_task(1), 'task-');
    base_run_str  = normalize_bids_token(row.base_run(1),  'run-');

    sync_row = find_sync_row_for_run(sync_tbl, base_task_str, base_run_str);
    master_start = double(sync_row.starts(1));

    base_t_start = master_start + double(row.base_starts_master_relative(1));
    base_t_end   = master_start + double(row.base_ends_master_relative(1));
    assert(~isnan(base_t_start) && ~isnan(base_t_end) && base_t_end > base_t_start, ...
        'Invalid baseline GTC window [%.3f, %.3f] for run (%s, %s).', base_t_start, base_t_end, task_str, run_str);

    ephys_suffix = normalize_ephys_suffix(op.ephys_suffix);
    sub_str = normalize_bids_token(op.sub, 'sub-');
    base_file = build_bids_filepath(op.ephys_dir, sub_str, ses_str, base_task_str, base_run_str, ephys_suffix);

    assert(exist(base_file, 'file') == 2, 'Baseline FieldTrip file not found: "%s".', base_file);
    S = load(base_file, char(op.ephys_varname));
    assert(isfield(S, char(op.ephys_varname)), ...
        'Variable "%s" not found in baseline file "%s".', op.ephys_varname, base_file);
    D_base = S.(char(op.ephys_varname));

    if iscell(D_base.trial), base_data = D_base.trial{1}; else, base_data = D_base.trial; end
    if iscell(D_base.time),  base_time = D_base.time{1};  else, base_time = D_base.time;  end
    base_labels = string(D_base.label(:));

    if base_t_start < min(base_time) || base_t_end > max(base_time)
        error('get_epoched_responses:BaselineOutOfRange', ...
            'Baseline window [%.3f, %.3f] outside baseline file "%s" range [%.3f, %.3f].', ...
            base_t_start, base_t_end, base_file, min(base_time), max(base_time));
    end

    win_mask = (base_time >= base_t_start) & (base_time <= base_t_end);
    assert(any(win_mask), 'No samples in baseline file "%s" within [%.3f, %.3f].', ...
        base_file, base_t_start, base_t_end);

    nchans = numel(chan_labels);
    run_base_vals = nan(nchans, 1);
    for ichan = 1:nchans
        ch_name = string(chan_labels{ichan});
        idx = find(base_labels == ch_name, 1);
        if ~isempty(idx)
            run_base_vals(ichan) = mean(base_data(idx, win_mask), 'omitnan');
        end
    end
end

function sync_row = find_sync_row_for_run(sync_tbl, task_str, run_str)
    task_plain = erase(task_str, 'task-');
    run_plain  = erase(run_str,  'run-');
    mask = (string(sync_tbl.task) == task_plain | string(sync_tbl.task) == task_str) & ...
           (string(sync_tbl.run)  == run_plain  | string(sync_tbl.run)  == run_str);
    rows = sync_tbl(mask, :);
    assert(~isempty(rows), 'No row in op.sync matching (%s, %s).', task_str, run_str);
    if ismember('sync_status', rows.Properties.VariableNames)
        master_rows = rows(string(rows.sync_status) == "master", :);
        if ~isempty(master_rows)
            rows = master_rows;
        end
    end
    sync_row = rows(1, :);
end

function tbl = load_table_or_file(src, label)
    if istable(src), tbl = src; return; end
    filepath = char(src);
    assert(exist(filepath, 'file') == 2, '%s not found: "%s".', label, filepath);
    [~, ~, ext] = fileparts(filepath);
    switch lower(ext)
        case '.tsv'
            opts = detectImportOptions(filepath, 'FileType', 'text', 'Delimiter', '\t');
            tbl = readtable(filepath, opts);
        case {'.xlsx', '.xls'}
            tbl = readtable(filepath);
        otherwise
            error('Unsupported extension "%s" for %s.', ext, label);
    end
end

function sfx = normalize_ephys_suffix(sfx)
    sfx = strtrim(char(sfx));
    if startsWith(sfx, '_'), sfx = sfx(2:end); end
    [~, ~, ext] = fileparts(sfx);
    if isempty(ext), sfx = [sfx, '.mat']; end
end

function tok = normalize_bids_token(val, prefix)
    s = strtrim(char(string(val)));
    if startsWith(s, prefix), tok = s; else, tok = [prefix, s]; end
end

function filepath = build_bids_filepath(dir_path, sub_str, ses_str, task_str, run_str, suffix)
    fname = sprintf('%s_%s_%s_%s_%s', sub_str, ses_str, task_str, run_str, suffix);
    filepath = fullfile(char(dir_path), fname);
end

function t = parse_epoch_time(spec, trial_table, itrial)
    if iscell(spec)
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
            error('get_epoched_responses:UnknownBaselineMethod', ...
                'Unrecognized baseline method: %s', method);
    end
end

% % % % 2026/12/19 update prompt
% % % % apply the baseline-related updates to get_epoched_responses the same way that you did to event_synced_responses
% % % % -do not apply the multi-run capabilities to get_epoched_resposnes - only the baselining changes
% % % % -so this means that op.do_baselining is removed and replaced with op.baseline_source, which takes none, trials, or run_window
% % % % -it should function the way it previously did if this option is none or trials [depending on what do_baselining was set to]
