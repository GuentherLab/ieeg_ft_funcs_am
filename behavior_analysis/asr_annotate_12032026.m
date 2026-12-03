%%%% asr_append_fluent_events_video
% Run WhisperX ASR on a VIDEO's audio and append the automatically detected
% fluent words to a manual disfluency annotation table (output of the
% Disfluency Annotator GUI, e.g. LP's annotations).
%
% Adapted from sub_DM1057_ses_intraop_task_daf_A18_compile_speech_events.m:
%   - NOT trialwise: no trials table / sync table, runs straight on the video
%   - annotation table is optional; any ASR word that overlaps an event that
%     already exists in the table is NOT added
%   - NO acoustic refinement: times are WhisperX's alignment output
%     (syllable times = WhisperX character times mapped onto CMUdict phonemes)
%
% Outputs (overwriting is always confirmed first):
%   <annot table>_ASR_appended.xlsx/.csv  same format as the GUI -> loads back into it
%                                         ASR rows: type 'fluent', notes 'ASR whisperx /ipa/'
%   <video>.wav                           audio track of the video (if input is a video)
%   <annot table>_ASR_appended.TextGrid   manual tiers + ASR tiers; opened in Praat with the .wav
%
% Keep in ieeg_funcs. Needs: Python with whisperx (+ nltk cmudict / g2p_en for
% IPA), ffmpeg, and Praat (set op.*_exe below if they are not on the PATH).

clear; clc;

%% ==================== KEY PARAMETERS & USER CONFIG ====================
op.sub = 'SAP022';

% ASR speech unit level(s): {'word'}, {'syl'} or {'word', 'syl'}
%   'word' -> appended to the table as 'fluent' rows (these show in the GUI)
%   'syl'  -> 'asr_syl' TextGrid tier for QC. Set op.syl_in_table = 1 to also add
%             them to the table (type 'asr_syl'; the GUI flags & skips that type).
op.asr_speech_units = {'word', 'syl'};
op.syl_in_table = 0;

% WhisperX model size ('tiny', 'base', 'small', 'medium', 'large-v2')
op.asr_model    = 'base';
op.asr_language = 'en';

% Existing event types that do NOT block ASR words. Whole-utterance 'transcript'
% rows would otherwise block every word inside them.
op.overlap_ignore_types = {'transcript'};

% If the input table already contains rows from an earlier ASR run (notes start
% with 'ASR whisperx'), drop them and regenerate.
op.drop_previous_asr_rows = 1;

% Open the audio + TextGrid in Praat at the end for quality checks
op.open_praat = 1;

op.python_exe = '/Users/kiendang/whisperx_env/bin/python';
op.ffmpeg_exe = '/opt/homebrew/bin/ffmpeg';
op.praat_exe  = '/Applications/Praat.app/Contents/MacOS/Praat';
setenv('PATH', ['/opt/homebrew/bin:' getenv('PATH')]);

        %%%%%%%%%%%%%%% PATHS %%%%%%%%%%%%%%%

% Video to analyze (audio files .wav/.flac/.mp3/.m4a also work)
paths.video = '/Users/kiendang/Downloads/sub-SAP022_step-C003_task-Passage_DAM-ON_DBS-OFF_gopro-0059.mp4';

% LP's annotation table from the Disfluency Annotator GUI (.xlsx or .csv).
% Leave empty ('') to run on the video alone.
paths.annot_table = '/Users/kiendang/Downloads/sub-sap022_20261102_annot-disfluencies (updated formatting).xlsx'

% Output folder. '' = folder of the annotation table (or of the video if none)
paths.out_dir = '/Users/kiendang/Downloads/sap022_out';


%% ==================== SETUP: INPUTS, OUTPUT NAMES, OVERWRITE CHECK ====================

ASR_TAG      = 'ASR whisperx';                         % start of notes on every ASR row
FLUENT_TYPES = {'fluent', 'disfluency_resolution'};
GUI_COLS     = {'starts_file_relative', 'ends_file_relative', 'duration', 'fluent_event_id', ...
                'transcript', 'type', 'error_type', 'preceding_disfluency', 'notes'};
OUT_COLS     = [GUI_COLS, {'source', 'ipa'}];          % extra columns are ignored by the GUI

if ischar(op.asr_speech_units) || isstring(op.asr_speech_units)
    op.asr_speech_units = cellstr(op.asr_speech_units);
end
do_word = ismember('word', op.asr_speech_units);
do_syl  = ismember('syl',  op.asr_speech_units);
if ~do_word && ~do_syl
    error('op.asr_speech_units must contain ''word'' and/or ''syl''.');
end

if ~exist(paths.video, 'file')
    error('Video file not found: %s', paths.video);
end
has_annot = ~isempty(paths.annot_table);
if has_annot && ~exist(paths.annot_table, 'file')
    error('Annotation table not found: %s', paths.annot_table);
end

[vid_dir, vid_name, vid_ext] = fileparts(paths.video);
is_audio_input = ismember(lower(vid_ext), {'.wav', '.flac', '.mp3', '.m4a', '.aac', '.ogg'});

if has_annot
    [ann_dir, ann_name, ann_ext] = fileparts(paths.annot_table);
    base_name = regexprep(ann_name, '_ASR_appended$', '');   % no double suffix on re-runs
    out_ext   = lower(ann_ext);
    if ~ismember(out_ext, {'.xlsx', '.csv'}), out_ext = '.xlsx'; end
else
    ann_dir   = vid_dir;
    base_name = [vid_name, '_annot-disfluencies'];           % GUI's default annotation name
    out_ext   = '.xlsx';
end
if isempty(paths.out_dir), paths.out_dir = ann_dir; end

paths.out_table    = fullfile(paths.out_dir, [base_name, '_ASR_appended', out_ext]);
paths.out_codes    = fullfile(paths.out_dir, [base_name, '_ASR_appended_codes.csv']);  % CSV mode only
paths.out_textgrid = fullfile(paths.out_dir, [base_name, '_ASR_appended.TextGrid']);
if is_audio_input
    paths.audio = paths.video;
else
    paths.audio = fullfile(paths.out_dir, [vid_name, '.wav']);
end
paths.work_dir = fullfile(paths.out_dir, 'whisperx_work');

check_write_dir(paths.out_dir);

out_files = {paths.out_table, paths.out_textgrid};
if strcmp(out_ext, '.csv'), out_files{end+1} = paths.out_codes; end
if ~is_audio_input,         out_files{end+1} = paths.audio;     end
confirm_overwrite(out_files);


%% ==================== LOAD MANUAL ANNOTATION TABLE (optional) ====================

if has_annot
    man_tbl = read_annotation_table(paths.annot_table);
    fprintf('Loaded %d manual event(s) from %s\n', height(man_tbl), paths.annot_table);
else
    man_tbl = empty_events_table();
    fprintf('No annotation table given: running ASR on the video only.\n');
end

if op.drop_previous_asr_rows && height(man_tbl) > 0
    prev_asr = startsWith(man_tbl.notes, ASR_TAG) | man_tbl.source == "asr";
    if any(prev_asr)
        fprintf('Dropping %d row(s) from a previous ASR run (they will be regenerated).\n', nnz(prev_asr));
        man_tbl = man_tbl(~prev_asr, :);
    end
end
man_tbl.source = repmat("manual", height(man_tbl), 1);


%% ==================== EXTRACT AUDIO FROM VIDEO ====================

if ~is_audio_input
    fprintf('\nExtracting audio track -> %s\n', paths.audio);
    extract_audio(op.ffmpeg_exe, paths.video, paths.audio);
end
audio_info = audioinfo(paths.audio);
audio_dur  = audio_info.Duration;
fprintf('Audio: %.2f s, %d Hz\n', audio_dur, audio_info.SampleRate);

if height(man_tbl) > 0 && max(man_tbl.ends_file_relative) > audio_dur + 0.05
    warning(['Annotation events end at %.2f s but the audio is only %.2f s long. ', ...
             'Check the annotation table belongs to this video.'], max(man_tbl.ends_file_relative), audio_dur);
end


%% ==================== ASR ANALYSIS (WhisperX, whole file) ====================

if ~exist(paths.work_dir, 'dir'), mkdir(paths.work_dir); end
py_script_path = fullfile(paths.work_dir, 'run_whisperx_video.py');
out_json_path  = fullfile(paths.work_dir, [vid_name, '_whisperx.json']);
dict_path      = fullfile(paths.work_dir, [vid_name, '_pronunciation.dict']);
if exist(out_json_path, 'file'), delete(out_json_path); end   % never read a stale result

write_whisperx_runner(py_script_path);

cmd_str = sprintf('"%s" "%s" "%s" "%s" "%s" "%s" "%s"', ...
    op.python_exe, py_script_path, paths.audio, op.asr_model, op.asr_language, dict_path, out_json_path);
fprintf('\nExecuting WhisperX via external Python process (%s model)...\n', op.asr_model);
[status, cmdout] = system(cmd_str, '-echo');
if status ~= 0 || ~exist(out_json_path, 'file')
    error('WhisperX ASR external Python process failed:\n%s', cmdout);
end

asr_res  = jsondecode(fileread(out_json_path));
words    = to_cell(asr_res.words);
pron_map = read_pron_dict(dict_path);
fprintf('WhisperX returned %d timed word(s) (%d untimed word(s) skipped).\n', numel(words), asr_res.n_untimed);
if ~isempty(asr_res.oov_words)
    fprintf('Words not in CMUdict (IPA from g2p_en): %s\n', strjoin(cellstr(asr_res.oov_words), ', '));
end


%% ==================== WORDS, SYLLABLES & IPA ====================
% Syllables: CMUdict phonemes aligned to WhisperX character times, grouped by
% sonority (same method as the 1057 script, refinement step removed).

n_w   = numel(words);
w_lab = strings(n_w, 1);  w_ipa = strings(n_w, 1);
w_on  = zeros(n_w, 1);    w_off = zeros(n_w, 1);
s_lab = strings(0, 1);    s_on  = zeros(0, 1);  s_off = zeros(0, 1);  s_word = zeros(0, 1);
prev_syl_off = 0;

for iw = 1:n_w
    wd = words{iw};
    w_lab(iw) = string(lower(strtrim(wd.word)));
    w_on(iw)  = wd.onset;
    w_off(iw) = wd.offset;

    if isKey(pron_map, char(w_lab(iw)))
        dict_ph = pron_map(char(w_lab(iw)));
    else
        dict_ph = {};
    end

    if isempty(dict_ph)
        % No pronunciation: one syllable spanning the word, orthographic label
        syl_ipa = {char(w_lab(iw))};  syl_on = w_on(iw);  syl_off = w_off(iw);
    else
        chars = to_cell(wd.chars);
        [ph_on, ph_off] = align_phonemes_to_chars(dict_ph, chars, w_on(iw), w_off(iw));
        bounds = syllabify_phoneme_sequence(dict_ph);
        n_syl  = numel(bounds);
        syl_ipa = cell(n_syl, 1);  syl_on = zeros(n_syl, 1);  syl_off = zeros(n_syl, 1);
        for s = 1:n_syl
            i0 = bounds(s);
            if s < n_syl, i1 = bounds(s+1) - 1; else, i1 = numel(dict_ph); end
            syl_ipa{s} = arpabet_to_ipa(dict_ph(i0:i1));
            syl_on(s)  = max(prev_syl_off, ph_on(i0));
            syl_off(s) = max(syl_on(s) + 0.020, ph_off(i1));
            prev_syl_off = syl_off(s);
        end
        w_ipa(iw) = string(strjoin(syl_ipa, '.'));
    end

    s_lab  = [s_lab;  string(syl_ipa(:))];          %#ok<AGROW>
    s_on   = [s_on;   syl_on(:)];                    %#ok<AGROW>
    s_off  = [s_off;  syl_off(:)];                   %#ok<AGROW>
    s_word = [s_word; repmat(iw, numel(syl_on), 1)]; %#ok<AGROW>
end


%% ==================== DROP ASR EVENTS THAT OVERLAP EXISTING EVENTS ====================

blocking = ~ismember(man_tbl.type, op.overlap_ignore_types);
b_on  = man_tbl.starts_file_relative(blocking);
b_off = man_tbl.ends_file_relative(blocking);

keep_w = true(n_w, 1);
for m = 1:numel(b_on)
    keep_w = keep_w & ~(w_on < b_off(m) & w_off > b_on(m));
end
% Syllables: dropped if their word was dropped or they overlap an event themselves
keep_s = keep_w(s_word);
for m = 1:numel(b_on)
    keep_s = keep_s & ~(s_on < b_off(m) & s_off > b_on(m));
end

fprintf('\nASR words: %d kept, %d dropped (overlap with %d existing event(s)).\n', ...
    nnz(keep_w), nnz(~keep_w), numel(b_on));


%% ==================== BUILD COMBINED TABLE ====================

r3 = @(x) round(x * 1000) / 1000;   % ms precision, as the GUI saves
asr_tbl = empty_events_table();

if do_word
    k   = find(keep_w);
    on  = r3(w_on(k));
    off = max(r3(w_off(k)), on + 0.001);
    notes = repmat(string(ASR_TAG), numel(k), 1);
    has_ipa = w_ipa(k) ~= "";
    notes(has_ipa) = notes(has_ipa) + " /" + w_ipa(k(has_ipa)) + "/";
    asr_tbl = [asr_tbl; make_rows(on, off, w_lab(k), "fluent", notes, "asr", w_ipa(k))];
end
if do_syl && op.syl_in_table
    k   = find(keep_s);
    on  = r3(s_on(k));
    off = max(r3(s_off(k)), on + 0.001);
    asr_tbl = [asr_tbl; make_rows(on, off, s_lab(k), "asr_syl", ...
        repmat(string(ASR_TAG), numel(k), 1), "asr", s_lab(k))];
end

events_table = [man_tbl; asr_tbl];
[~, sort_idx] = sort(events_table.starts_file_relative);   % stable: ties keep manual rows first
events_table  = events_table(sort_idx, :);

% Renumber fluent_event_id chronologically (as the GUI does on save), keeping each
% manual disfluency / error linked to its fluent (resolution) word.
old_id = events_table.fluent_event_id;
new_id = nan(size(old_id));
id_map = containers.Map('KeyType', 'double', 'ValueType', 'double');
is_fl  = ismember(events_table.type, FLUENT_TYPES);
fl_rows = find(is_fl);
for n = 1:numel(fl_rows)
    r = fl_rows(n);
    new_id(r) = n;
    if ~isnan(old_id(r)) && ~isKey(id_map, old_id(r)), id_map(old_id(r)) = n; end
end
for r = find(~is_fl & ~isnan(old_id))'
    if isKey(id_map, old_id(r))
        new_id(r) = id_map(old_id(r));
    else
        warning('Row at %.3f s (%s) links to missing fluent_event_id %g; left unresolved.', ...
            events_table.starts_file_relative(r), events_table.type(r), old_id(r));
    end
end
events_table.fluent_event_id = new_id;
events_table = events_table(:, OUT_COLS);


%% ==================== SAVE TABLE ====================

delete_if_exists(paths.out_table);
if strcmp(out_ext, '.csv')
    writetable(events_table, paths.out_table, 'FileType', 'text', 'Delimiter', ',', 'Encoding', 'UTF-8');
    delete_if_exists(paths.out_codes);
    writecell(gui_code_table(), paths.out_codes);
else
    writetable(events_table, paths.out_table, 'Sheet', 'events');
    writecell(gui_code_table(), paths.out_table, 'Sheet', 'codes');
end
fprintf('\nSaved %d events (%d manual + %d ASR) to:\n%s\n', height(events_table), ...
    height(man_tbl), height(asr_tbl), paths.out_table);


%% ==================== EXPORT TEXTGRID & OPEN IN PRAAT ====================

tiers = struct('name', {}, 'on', {}, 'off', {}, 'lab', {});

man_order = {'transcript', 'fluent', 'disfluency_resolution', 'sld_repetition', 'prolongation', ...
             'block', 'typical_disfluency', 'error'};
man_types = unique(man_tbl.type, 'stable');
man_types = [intersect(man_order, cellstr(man_types), 'stable'), ...
             setdiff(cellstr(man_types), man_order, 'stable')'];
for t = 1:numel(man_types)
    sub = man_tbl(man_tbl.type == man_types{t}, :);
    lab = sub.transcript;
    if strcmp(man_types{t}, 'error'), lab = sub.error_type; end
    tiers(end+1) = struct('name', man_types{t}, 'on', sub.starts_file_relative, ...
                          'off', sub.ends_file_relative, 'lab', lab); %#ok<SAGROW>
end
if do_word
    tiers(end+1) = struct('name', 'asr_word', 'on', w_on(keep_w), 'off', w_off(keep_w), 'lab', w_lab(keep_w));
    tiers(end+1) = struct('name', 'asr_ipa',  'on', w_on(keep_w), 'off', w_off(keep_w), 'lab', w_ipa(keep_w));
end
if do_syl
    tiers(end+1) = struct('name', 'asr_syl', 'on', s_on(keep_s), 'off', s_off(keep_s), 'lab', s_lab(keep_s));
end
% ASR words that were NOT added because they overlap existing events (QC only)
tiers(end+1) = struct('name', 'asr_dropped_overlap', 'on', w_on(~keep_w), 'off', w_off(~keep_w), 'lab', w_lab(~keep_w));

write_textgrid(paths.out_textgrid, tiers, audio_dur);
fprintf('Saved TextGrid:\n%s\n', paths.out_textgrid);

if op.open_praat
    system(sprintf('"%s" --open "%s" "%s" &', op.praat_exe, paths.audio, paths.out_textgrid));
    fprintf('Opened audio and TextGrid in Praat (select both > View & Edit).\n');
end


%% ==================== HELPER FUNCTIONS ====================

function T = empty_events_table()
    T = table('Size', [0 11], ...
        'VariableTypes', {'double', 'double', 'double', 'double', 'string', 'string', 'string', ...
                          'string', 'string', 'string', 'string'}, ...
        'VariableNames', {'starts_file_relative', 'ends_file_relative', 'duration', 'fluent_event_id', ...
                          'transcript', 'type', 'error_type', 'preceding_disfluency', 'notes', ...
                          'source', 'ipa'});
end

function T = make_rows(on, off, transcript, type_str, notes, source, ipa)
    n = numel(on);
    T = table(on(:), off(:), round((off(:) - on(:)) * 1000) / 1000, nan(n, 1), ...
        string(transcript(:)), repmat(string(type_str), n, 1), strings(n, 1), strings(n, 1), ...
        string(notes(:)), repmat(string(source), n, 1), string(ipa(:)), ...
        'VariableNames', {'starts_file_relative', 'ends_file_relative', 'duration', 'fluent_event_id', ...
                          'transcript', 'type', 'error_type', 'preceding_disfluency', 'notes', ...
                          'source', 'ipa'});
end

function T = read_annotation_table(f)
    [~, ~, ext] = fileparts(f);
    switch lower(ext)
        case {'.xlsx', '.xlsm', '.xls'}
            sh = sheetnames(f);
            if any(sh == "events"), sheet = 'events'; else, sheet = char(sh(1)); end
            R = readtable(f, 'Sheet', sheet, 'VariableNamingRule', 'preserve', 'TextType', 'string');
        case '.csv'
            R = readtable(f, 'FileType', 'text', 'Delimiter', ',', 'Encoding', 'UTF-8', ...
                'VariableNamingRule', 'preserve', 'TextType', 'string');
        otherwise
            error('Annotation table must be .xlsx or .csv (got %s).', ext);
    end

    key = lower(regexprep(R.Properties.VariableNames, '[^a-zA-Z0-9]', ''));
    T   = empty_events_table();
    n   = height(R);
    T   = [T; make_rows(nan(n, 1), nan(n, 1), strings(n, 1), "", strings(n, 1), "", strings(n, 1))];

    req = {'starts_file_relative', 'ends_file_relative', 'type'};
    for c = T.Properties.VariableNames
        idx = find(strcmp(key, lower(regexprep(c{1}, '[^a-zA-Z0-9]', ''))), 1);
        if isempty(idx)
            if ismember(c{1}, req)
                error(['"%s" does not look like a Disfluency Annotator table (missing column %s). ', ...
                       'Expected: starts_file_relative, ends_file_relative, duration, fluent_event_id, ', ...
                       'transcript, type, error_type, preceding_disfluency, notes.'], f, c{1});
            end
            continue
        end
        v = R.(R.Properties.VariableNames{idx});
        if isnumeric(T.(c{1}))
            T.(c{1}) = to_num(v);
        else
            T.(c{1}) = to_str(v);
        end
    end
    T.type = lower(T.type);

    bad = isnan(T.starts_file_relative) | isnan(T.ends_file_relative) | ...
          T.ends_file_relative <= T.starts_file_relative;
    if any(bad)
        warning('%d row(s) with missing or invalid times were skipped (as in the GUI).', nnz(bad));
        T = T(~bad, :);
    end
    T.duration = round((T.ends_file_relative - T.starts_file_relative) * 1000) / 1000;
end

function v = to_num(v)
    if isnumeric(v) || islogical(v)
        v = double(v);
    else
        v = str2double(string(v));
    end
    v = v(:);
end

function s = to_str(v)
    if isnumeric(v) || islogical(v)
        s = string(v);
        s(isnan(double(v))) = "";
    else
        s = string(v);
    end
    s(ismissing(s)) = "";
    s = strtrim(s(:));
    s(lower(s) == "nan") = "";
end

function c = to_cell(x)
    if isempty(x)
        c = {};
    elseif iscell(x)
        c = x(:);
    else
        c = num2cell(x(:));
    end
end

function check_write_dir(d)
    if ~exist(d, 'dir'), mkdir(d); end
    tf  = [tempname(d), '.tmp'];
    fid = fopen(tf, 'w');
    if fid == -1
        error('Cannot write to folder: %s. Check write permissions.', d);
    end
    fclose(fid);
    delete(tf);
end

function confirm_overwrite(files)
    ex = files(cellfun(@(f) exist(f, 'file') == 2, files));
    if isempty(ex), return; end
    fprintf('\n*** THESE OUTPUT FILES ALREADY EXIST ***\n');
    fprintf('  %s\n', ex{:});
    user_choice = input('Enter "y" to overwrite them or "n" to cancel script: ', 's');
    if ~strcmpi(strtrim(user_choice), 'y')
        error('Script cancelled by user: output files already exist.');
    end
end

function delete_if_exists(f)
    if exist(f, 'file')
        delete(f);
        if exist(f, 'file')
            error('Could not overwrite %s - close it (e.g. in Excel or Praat) and run again.', f);
        end
    end
end

function extract_audio(ffmpeg_exe, src, dst)
    % First audio stream, mono, original sample rate: same sample clock the GUI uses,
    % so ASR times line up with the annotation times.
    delete_if_exists(dst);
    cmd = sprintf('"%s" -y -v error -i "%s" -map 0:a:0 -vn -ac 1 -c:a pcm_s16le "%s"', ffmpeg_exe, src, dst);
    [st, out] = system(cmd);
    if st ~= 0 || ~exist(dst, 'file')
        warning('ffmpeg failed (%s). Falling back to audioread.', strtrim(out));
        [y, fs] = audioread(src);
        audiowrite(dst, mean(y, 2), fs);
    end
end

function write_whisperx_runner(py_script_path)
    py_code = join(string([ ...
        "import sys, json, re, os, math, logging, warnings", ...
        "warnings.filterwarnings('ignore')", ...
        "logging.getLogger('whisperx').setLevel(logging.ERROR)", ...
        "logging.getLogger('lightning.pytorch').setLevel(logging.ERROR)", ...
        "import torch, whisperx", ...
        "def char_groups(chars):", ...
        "    groups, cur = [], []", ...
        "    for ch in chars:", ...
        "        if ch.get('char', ' ').isspace():", ...
        "            if cur: groups.append(cur)", ...
        "            cur = []", ...
        "        else:", ...
        "            cur.append(ch)", ...
        "    if cur: groups.append(cur)", ...
        "    return groups", ...
        "def main():", ...
        "    audio_path, model_name, lang, dict_file_path, output_json_path = sys.argv[1:6]", ...
        "    device       = 'cuda' if torch.cuda.is_available() else 'cpu'", ...
        "    compute_type = 'float16' if device == 'cuda' else 'int8'", ...
        "    print(f'[WhisperX] Running on {device.upper()} ({compute_type}) using Silero VAD...', flush=True)", ...
        "    wh_model = whisperx.load_model(model_name, device, compute_type=compute_type, language=lang, vad_method='silero')", ...
        "    model_a, metadata = whisperx.load_align_model(language_code=lang, device=device)", ...
        "    audio = whisperx.load_audio(audio_path)", ...
        "    print(f'[WhisperX] Transcribing {len(audio) / 16000:.1f} s of audio...', flush=True)", ...
        "    result = wh_model.transcribe(audio, batch_size=4, language=lang)", ...
        "    print('[WhisperX] Aligning...', flush=True)", ...
        "    aligned = whisperx.align(result['segments'], model_a, metadata, audio, device, return_char_alignments=True)", ...
        "    keep = re.compile('[^a-z' + chr(39) + ']')", ...
        "    words, n_untimed = [], 0", ...
        "    for seg in aligned.get('segments', []):", ...
        "        seg_chars = seg.get('chars', [])", ...
        "        seg_words = seg.get('words', [])", ...
        "        groups = char_groups(seg_chars)", ...
        "        if len(groups) != len(seg_words): groups = None", ...
        "        for k, w in enumerate(seg_words):", ...
        "            if 'start' not in w or 'end' not in w:", ...
        "                n_untimed += 1", ...
        "                continue", ...
        "            wstr = keep.sub('', w.get('word', '').lower())", ...
        "            if not wstr: continue", ...
        "            w_st, w_en = float(w['start']), float(w['end'])", ...
        "            if groups is not None:", ...
        "                cand = groups[k]", ...
        "            else:", ...
        "                cand = [c for c in seg_chars if 'start' in c and 'end' in c and c['start'] >= w_st - 1e-3 and c['end'] <= w_en + 1e-3]", ...
        "            chars = [{'c': c['char'].lower(), 'on': round(float(c['start']), 3), 'off': round(float(c['end']), 3)}", ...
        "                     for c in cand if 'start' in c and 'end' in c and c.get('char', '').isalpha()]", ...
        "            sc = w.get('score', -1)", ...
        "            sc = round(float(sc), 3) if sc is not None and math.isfinite(float(sc)) else -1", ...
        "            words.append({'word': wstr, 'onset': round(w_st, 3), 'offset': round(w_en, 3), 'score': sc, 'chars': chars})", ...
        "    print(f'[WhisperX] {len(words)} timed words, {n_untimed} untimed', flush=True)", ...
        "    u_words   = sorted(set(w['word'] for w in words))", ...
        "    pron_dict = {}; oov_set = set()", ...
        "    try:", ...
        "        import nltk", ...
        "        try:", ...
        "            from nltk.corpus import cmudict; cmu = cmudict.dict()", ...
        "        except LookupError:", ...
        "            nltk.download('cmudict', quiet=True)", ...
        "            from nltk.corpus import cmudict; cmu = cmudict.dict()", ...
        "        for word in u_words:", ...
        "            if word in cmu: pron_dict[word] = cmu[word][0]", ...
        "            else: oov_set.add(word)", ...
        "    except Exception: oov_set = set(u_words)", ...
        "    if oov_set:", ...
        "        try:", ...
        "            from g2p_en import G2p; g2p = G2p()", ...
        "            for word in list(oov_set):", ...
        "                ph = g2p(word); pron_dict[word] = [p for p in ph if p.strip() and p != ' ']", ...
        "        except ImportError: pass", ...
        "    ddir = os.path.dirname(dict_file_path)", ...
        "    if ddir: os.makedirs(ddir, exist_ok=True)", ...
        "    with open(dict_file_path, 'w', encoding='utf-8') as fh:", ...
        "        for wd, ph in pron_dict.items(): fh.write('{}\t{}\n'.format(wd, ' '.join(ph)))", ...
        "    with open(output_json_path, 'w', encoding='utf-8') as fh:", ...
        "        json.dump({'words': words, 'oov_words': sorted(oov_set), 'n_untimed': n_untimed}, fh)", ...
        "    print('[WhisperX] ASR processing completed successfully!', flush=True)", ...
        "if __name__ == '__main__': main()" ...
    ]), newline);

    fid = fopen(py_script_path, 'w', 'native', 'UTF-8');
    fwrite(fid, py_code, 'char');
    fclose(fid);
end

function pron_map = read_pron_dict(dict_path)
    pron_map = containers.Map('KeyType', 'char', 'ValueType', 'any');
    if ~exist(dict_path, 'file'), return; end
    fid = fopen(dict_path, 'r', 'native', 'UTF-8');
    if fid == -1, return; end
    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line), break; end
        line = strtrim(line);
        if isempty(line), continue; end
        parts = strsplit(line, '\t');
        if numel(parts) < 2, continue; end
        word   = strtrim(parts{1});
        phones = strsplit(strtrim(parts{2}), ' ');
        phones = phones(~cellfun(@isempty, phones));
        if ~isempty(word) && ~isempty(phones)
            pron_map(word) = phones;
        end
    end
    fclose(fid);
end

function [u_onsets, u_offsets] = align_phonemes_to_chars(dict_ph, chars, w_on, w_off)
    % DP alignment of dictionary phonemes to WhisperX character times (from the
    % 1057 script). chars: cell of structs with fields c, on, off.
    n_dict  = numel(dict_ph);
    n_chars = numel(chars);

    if n_chars == 0
        u_onsets  = w_on + (0:n_dict-1)' * (w_off - w_on) / n_dict;
        u_offsets = w_on + (1:n_dict)'   * (w_off - w_on) / n_dict;
        return;
    end

    c_on  = cellfun(@(x) x.on,  chars);
    c_off = cellfun(@(x) x.off, chars);
    c_str = cellfun(@(x) x.c,   chars, 'UniformOutput', false);

    D = -inf(n_dict, n_chars);
    P = zeros(n_dict, n_chars);
    for c = 1:n_chars
        D(1, c) = char_phone_score(c_str{c}, dict_ph{1});
    end
    for p = 2:n_dict
        for c = 1:n_chars
            s = char_phone_score(c_str{c}, dict_ph{p});
            [max_prev, best_c_prev] = max(D(p-1, 1:c));
            if ~isinf(max_prev)
                D(p, c) = s + max_prev;
                P(p, c) = best_c_prev;
            end
        end
    end

    [~, curr_c] = max(D(n_dict, :));
    c_map = zeros(n_dict, 1);
    for p = n_dict:-1:1
        c_map(p) = curr_c;
        if p > 1
            curr_c = P(p, curr_c);
            if curr_c == 0, curr_c = max(1, p - 1); end
        end
    end

    u_onsets  = zeros(n_dict, 1);
    u_offsets = zeros(n_dict, 1);
    for p = 1:n_dict
        c_start = c_map(p);
        if p < n_dict && c_map(p+1) > c_map(p)
            c_end = c_map(p+1) - 1;
        elseif p == n_dict
            c_end = n_chars;
        else
            c_end = c_start;
        end
        if p == 1
            u_onsets(p) = w_on;            % first phoneme starts with the word
        else
            u_onsets(p) = u_offsets(p-1);
        end
        if p == n_dict
            u_offsets(p) = max(c_off(c_end), w_off);
        else
            u_offsets(p) = max(u_onsets(p) + 0.020, c_off(c_end));
        end
    end
end

function score = char_phone_score(ch, ph)
    ch = lower(ch);
    ph = upper(regexprep(ph, '\d', ''));
    is_vowel_ph = ismember(ph, {'AA','AE','AH','AO','AW','AY','EH','ER','EY','IH','IY','OW','OY','UH','UW'});
    is_vowel_ch = ismember(ch, {'a','e','i','o','u','y','w'});
    if is_vowel_ph && is_vowel_ch
        score = 2.0;
    elseif ~is_vowel_ph && ~is_vowel_ch
        score = 1.0;
    else
        score = -1.0;
    end
end

function syl_bounds = syllabify_phoneme_sequence(phoneme_seq)
    syl_bounds = 1;
    if isempty(phoneme_seq) || numel(phoneme_seq) == 1, return; end

    n = numel(phoneme_seq);
    clean = cell(n, 1);
    for i = 1:n
        clean{i} = upper(regexprep(phoneme_seq{i}, '\d', ''));
    end

    son_map   = get_arpabet_sonority();
    onset_set = get_legal_english_onsets();

    son = zeros(n, 1);
    for i = 1:n
        if son_map.isKey(clean{i})
            son(i) = son_map(clean{i});
        end
    end

    v_idx = find(son >= 8);
    if isempty(v_idx), return; end

    for vi = 1:(numel(v_idx) - 1)
        v1 = v_idx(vi);
        v2 = v_idx(vi + 1);
        if v2 - v1 == 1
            syl_bounds(end+1) = v2; %#ok<AGROW>
            continue;
        end
        placed = false;
        for ons = (v1 + 1):(v2 - 1)
            onset_key = strjoin(clean(ons:(v2 - 1)), '-');
            if onset_set.isKey(onset_key)
                syl_bounds(end+1) = ons; %#ok<AGROW>
                placed = true;
                break;
            end
        end
        if ~placed
            syl_bounds(end+1) = v2; %#ok<AGROW>
        end
    end
    syl_bounds = unique(sort(syl_bounds));
end

function m = get_arpabet_sonority()
    m = containers.Map('KeyType', 'char', 'ValueType', 'double');
    for c = {'AA','AE','AH','AO','AW','AY','EH','ER','EY','IH','IY','OW','OY','UH','UW'}
        m(c{1}) = 8;
    end
    for c = {'W','Y'},                                   m(c{1}) = 6; end
    for c = {'L','R'},                                   m(c{1}) = 5; end
    for c = {'M','N','NG'},                              m(c{1}) = 4; end
    for c = {'F','V','TH','DH','S','Z','SH','ZH','HH'},  m(c{1}) = 3; end
    for c = {'CH','JH'},                                 m(c{1}) = 2; end
    for c = {'P','B','T','D','K','G'},                   m(c{1}) = 1; end
end

function s = get_legal_english_onsets()
    s = containers.Map('KeyType', 'char', 'ValueType', 'logical');
    legal = [ ...
        {'P','B','T','D','K','G'}, ...
        {'F','V','TH','DH','S','Z','SH','ZH','HH'}, ...
        {'CH','JH','M','N','L','R','W','Y'}, ...
        {'P-L','P-R','B-L','B-R','T-R','D-R'}, ...
        {'K-L','K-R','G-L','G-R'}, ...
        {'T-W','D-W','K-W','G-W'}, ...
        {'P-Y','B-Y','T-Y','D-Y','K-Y','G-Y','M-Y','N-Y'}, ...
        {'F-Y','V-Y','TH-Y','S-Y','Z-Y','L-Y'}, ...
        {'F-L','F-R','TH-R','SH-R'}, ...
        {'S-P','S-T','S-K','S-M','S-N','S-L','S-F','S-TH','S-W'}, ...
        {'S-P-L','S-P-R','S-T-R','S-K-L','S-K-R','S-K-W'} ...
    ];
    for i = 1:numel(legal)
        s(legal{i}) = true;
    end
end

function s = arpabet_to_ipa(phones)
    % Broad IPA with the GUI's symbol set (ɹ, ɚ/ɝ, ʌ/ə ...), no stress marks.
    persistent M
    if isempty(M)
        M = containers.Map('KeyType', 'char', 'ValueType', 'char');
        M('AA') = char(593);         M('AE') = char(230);         M('AO') = char(596);
        M('AW') = ['a', char(650)];  M('AY') = ['a', char(618)];  M('EH') = char(603);
        M('EY') = ['e', char(618)];  M('IH') = char(618);         M('IY') = 'i';
        M('OW') = ['o', char(650)];  M('OY') = [char(596), char(618)];
        M('UH') = char(650);         M('UW') = 'u';
        M('B') = 'b';   M('CH') = ['t', char(643)];  M('D') = 'd';   M('DH') = char(240);
        M('F') = 'f';   M('G') = 'g';   M('HH') = 'h';  M('JH') = ['d', char(658)];
        M('K') = 'k';   M('L') = 'l';   M('M') = 'm';   M('N') = 'n';   M('NG') = char(331);
        M('P') = 'p';   M('R') = char(633);  M('S') = 's';  M('SH') = char(643);  M('T') = 't';
        M('TH') = char(952);  M('V') = 'v';  M('W') = 'w';  M('Y') = 'j';  M('Z') = 'z';
        M('ZH') = char(658);
    end
    s = '';
    for p = 1:numel(phones)
        ph     = upper(phones{p});
        base   = regexprep(ph, '\d', '');
        stress = regexp(ph, '\d', 'match', 'once');
        if strcmp(base, 'AH')
            if strcmp(stress, '0'), s = [s, char(601)]; else, s = [s, char(652)]; end %#ok<AGROW>
        elseif strcmp(base, 'ER')
            if strcmp(stress, '0'), s = [s, char(602)]; else, s = [s, char(605)]; end %#ok<AGROW>
        elseif isKey(M, base)
            s = [s, M(base)]; %#ok<AGROW>
        else
            s = [s, lower(base)]; %#ok<AGROW>
        end
    end
end

function C = gui_code_table()
    % Same 'codes' sheet the GUI writes, plus a row describing ASR-added words
    C = {'code', 'label', 'meaning', 'group';
         'F', 'fluent', 'fluent-accurate word', 'fluent';
         'F', 'disfluency_resolution', 'fluent-accurate word (resolution)', 'fluent';
         'R', 'sld_repetition', 'repetition (SLD)', 'stuttering-like disfluency (SLD)';
         'P', 'prolongation', 'prolongation (SLD)', 'stuttering-like disfluency (SLD)';
         'B', 'block', 'block (SLD)', 'stuttering-like disfluency (SLD)';
         'T', 'typical_disfluency', 'typical disfluency', 'typical disfluency (TD)';
         'E-OS', 'er-os', 'omitted sound', 'error';
         'E-OW', 'er-ow', 'omitted word', 'error';
         'E-IS', 'er-is', 'inserted sound', 'error';
         'E-IW', 'er-iw', 'word insertion', 'error';
         'E-T', 'er-t', 'transposition', 'error';
         'E-S', 'er-s', 'substitution', 'error';
         'F', 'fluent', 'fluent word added by WhisperX ASR (notes start with "ASR whisperx")', 'fluent (ASR)'};
end

function write_textgrid(filepath, tiers, total_dur)
    % Interval tiers; a tier whose events overlap is split into extra lanes
    % (name_2, name_3, ...) so the TextGrid stays valid.
    MINW = 0.001;
    out = struct('name', {}, 'xmin', {}, 'xmax', {}, 'text', {});
    for t = 1:numel(tiers)
        on  = tiers(t).on(:);  off = max(tiers(t).off(:), on + MINW);  lab = string(tiers(t).lab(:));
        if ~isempty(off), total_dur = max(total_dur, max(off)); end
        lane = assign_lanes(on, off);
        for L = 1:max([lane; 1])
            nm = tiers(t).name;
            if L > 1, nm = sprintf('%s_%d', nm, L); end
            k = find(lane == L);
            [~, o] = sort(on(k));  k = k(o);
            out(end+1) = struct('name', nm, 'xmin', on(k), 'xmax', off(k), 'text', lab(k)); %#ok<AGROW>
        end
    end

    fid = fopen(filepath, 'w', 'native', 'UTF-8');
    if fid == -1, error('Cannot open file for writing TextGrid: %s', filepath); end
    clean_file = onCleanup(@() fclose(fid));

    fprintf(fid, 'File type = "ooTextFile"\nObject class = "TextGrid"\n\n');
    fprintf(fid, 'xmin = 0\nxmax = %.6f\ntiers? <exists>\nsize = %d\nitem []:\n', total_dur, numel(out));
    for ti = 1:numel(out)
        [xs, xe, tx] = fill_gaps(out(ti).xmin, out(ti).xmax, out(ti).text, total_dur);
        fprintf(fid, '    item [%d]:\n', ti);
        fprintf(fid, '        class = "IntervalTier"\n');
        fprintf(fid, '        name = "%s"\n', out(ti).name);
        fprintf(fid, '        xmin = 0\n        xmax = %.6f\n', total_dur);
        fprintf(fid, '        intervals: size = %d\n', numel(xs));
        for ii = 1:numel(xs)
            fprintf(fid, '        intervals [%d]:\n', ii);
            fprintf(fid, '            xmin = %.6f\n            xmax = %.6f\n', xs(ii), xe(ii));
            fprintf(fid, '            text = "%s"\n', strrep(char(tx(ii)), '"', '""'));
        end
    end
end

function lane = assign_lanes(on, off)
    lane = zeros(size(on));
    lane_end = [];
    [~, ord] = sort(on);
    for k = ord(:)'
        L = find(lane_end <= on(k) + 1e-9, 1);
        if isempty(L)
            lane_end(end+1) = off(k); %#ok<AGROW>
            L = numel(lane_end);
        else
            lane_end(L) = off(k);
        end
        lane(k) = L;
    end
end

function [xs, xe, tx] = fill_gaps(on, off, lab, total_dur)
    xs = []; xe = []; tx = strings(0, 1);
    t = 0;
    for i = 1:numel(on)
        a = max(on(i), t);
        b = min(off(i), total_dur);
        if b <= a + 1e-9, continue; end
        if a > t + 1e-6
            xs(end+1) = t; xe(end+1) = a; tx(end+1) = ""; %#ok<AGROW>
        else
            a = t;                          % snap sub-microsecond gaps
        end
        xs(end+1) = a; xe(end+1) = b; tx(end+1) = lab(i); %#ok<AGROW>
        t = b;
    end
    if t < total_dur - 1e-6 || isempty(xs)
        xs(end+1) = t; xe(end+1) = total_dur; tx(end+1) = "";
    end
end