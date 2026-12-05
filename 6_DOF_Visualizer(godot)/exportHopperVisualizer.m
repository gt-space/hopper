function report = exportHopperVisualizer(destination, outputs, logSources, options)
%EXPORTHOPPERVISUALIZER Export completed hopper_6dof runs for the visualizer.
% EXP-01: "The exporter takes a completed run and, when enabled, the corresponding named bus log."
% EXP-02: Align each channel using its own clock and preserve coverage and signs.
% EXP-03: Write named or exact 18-column compatibility CSVs, not a mixed profile.
%
%   V = variantConfig('LOG', string(tempname) + ".mat");
%   out = sim(buildSimInput('hopper_6dof', [], [], V));
%   exportHopperVisualizer("flight_v1.csv", out, V.LOG_FILE);
%   exportHopperVisualizer("flight_compat.csv", out, V.LOG_FILE, Profile="compatibility");
%
% Pass a cell array of outputs and one matching log source per run for a
% named Monte Carlo CSV. An empty output records a failed/skipped run in
% <destination>_runs.csv. Inputs and MATLAB workspace logs are not modified.
arguments
    destination (1,1) string
    outputs
    logSources = []
    options.Profile (1,1) string {mustBeMember(options.Profile, ["named", "compatibility"])} = "named"
end

if ~endsWith(destination, ".csv", IgnoreCase=true)
    error("hopper:visualizer:Destination", "The destination must end in .csv.");
end
if ~iscell(outputs)
    outputs = num2cell(outputs);
end
if isempty(outputs) || (options.Profile == "compatibility" && numel(outputs) ~= 1)
    error("hopper:visualizer:RunCount", "Supply at least one run. The compatibility profile accepts one run per file.");
end
if isempty(logSources)
    logSources = cell(size(outputs));
elseif ~iscell(logSources) && numel(outputs) == 1
    logSources = {logSources};
end
if ~iscell(logSources) || numel(logSources) ~= numel(outputs)
    error("hopper:visualizer:LogCount", "Supply one log source per run (an empty cell uses that run's logsout).");
end

names = fieldNames();
count = numel(outputs);
exported = NaN(count, 1);
status = strings(count, 1);
numberOfSamples = zeros(count, 1);
runs = cell(count, 1);
next = 1;
for run = 1:count
    try
        samples = collectRun(outputs{run}, loadLog(outputs{run}, logSources{run}));
        if options.Profile == "compatibility"
            % Legacy import cannot represent an unavailable field.
            missing = find(any(~isfinite(samples(:, 1:18)), 1), 1);
            if ~isempty(missing)
                error("hopper:visualizer:Compatibility", ...
                    "Compatibility export is missing valid '%s' data. Enable LOG for the quaternion bus.", names(missing));
            end
        else
            % A row needs at least one measure or complete group, not only time.
            usable = any(isfinite(samples(:, 2:end)), 2);
            samples = samples(usable, :);
            if isempty(samples)
                error("hopper:visualizer:NoSamples", "No usable flight samples.");
            end
            if count > 1
                samples(:, 1) = samples(:, 1) - samples(1, 1);
                if samples(end, 1) <= 0
                    error("hopper:visualizer:RunDuration", "A reset-only campaign run must reach positive elapsed time.");
                end
            end
        end
    catch exception
        if count == 1
            rethrow(exception);
        end
        status(run) = "Not exported: " + string(exception.message);
        continue
    end
    runs{next} = samples;
    exported(run) = next;
    numberOfSamples(run) = size(samples, 1);
    status(run) = "Exported (landing unconfirmed)";
    next = next + 1;
end

summary = table((1:count)', exported, numberOfSamples, status, ...
    VariableNames=["campaign_run", "exported_run", "samples", "status"]);
summaryFile = "";
if count > 1
    summaryFile = extractBefore(destination, strlength(destination) - 3) + "_runs.csv";
end
assertNewDestination(destination);
if strlength(summaryFile) > 0
    assertNewDestination(summaryFile);
end
if next > 1
    combined = vertcat(runs{1:next - 1});
    if options.Profile == "compatibility"
        fields = 1:18;
    else
        fields = find(any(isfinite(combined), 1) & names ~= "control");
    end
    writeNewTable(array2table(combined(:, fields), VariableNames=names(fields)), destination);
else
    % All failed: keep the diagnosis without creating a misleading flight CSV.
    destination = "";
end
if strlength(summaryFile) > 0
    writeNewTable(summary, summaryFile);
end
report = struct("FlightFile", destination, "SummaryFile", summaryFile, "Runs", summary);
end

function names = fieldNames()
names = ["time", "north", "east", "up", "thrust", "q0", "q1", "q2", "q3", ...
    "fuel_mass", "ox_mass", "control", "cg_x", "cg_y", "cg_z", "vn", "ve", "vd", ...
    "total_mass", "omega_x", "omega_y", "omega_z", "tvc_pitch", "tvc_yaw", ...
    "thrust_cmd", "thrust_req", "act_force_x", "act_force_y", "act_force_z", ...
    "act_moment_x", "act_moment_y", "act_moment_z", "wind_force_x", "wind_force_y", "wind_force_z", ...
    "wind_moment_x", "wind_moment_y", "wind_moment_z"];
end

function rows = collectRun(out, logs)
if isempty(out)
    error("hopper:visualizer:FailedRun", "No completed SimulationOutput was supplied.");
end
reportedError = member(out, "ErrorMessage");
if strlength(string(reportedError)) > 0
    error("hopper:visualizer:FailedRun", "%s", reportedError);
end
[clock, north] = unpack(member(out, "x"), 1);
if isempty(clock) || any(clock < 0)
    error("hopper:visualizer:Clock", "Missing or invalid position clock out.x.Time.");
end
dyn = member(logs, "dyn_bus");
prop = member(logs, "prop_bus");
act = member(logs, "act_bus");
env = member(logs, "env_bus");

% The active harness taps local position in NED at the base reference. Leave
% N/E alone and negate its z once. Velocity remains NED, including down.
east = align(member(out, "y"), clock, 1);
up = -align(member(out, "z"), clock, 1);
position = completeGroup([north, east, up]);
quat = align(member(dyn, "quat"), clock, 4, "quaternion");
thrust = align(prefer(member(out, "thrust"), member(prop, "thrust")), clock, 1);
fuel = align(prefer(member(out, "fuel_mass"), member(prop, "fu_mass")), clock, 1);
ox = align(prefer(member(out, "ox_mass"), member(prop, "ox_mass")), clock, 1);
legacy = align(member(out, "u"), clock, 1);
cg = align(prefer(member(out, "cg"), member(prop, "cg")), clock, 3);
velocity = align(prefer(member(out, "velocity"), member(dyn, "vel_ned")), clock, 3);

mass = align(member(prop, "mass"), clock, 1);
omega = align(member(dyn, "w_body"), clock, 3);
tvc = completeGroup([align(member(act, "tvc_pitch"), clock, 1), align(member(act, "tvc_yaw"), clock, 1)]);
command = align(member(act, "thrust_cmd"), clock, 1, "previous");
request = align(member(act, "thrust_req"), clock, 1, "previous");
actForce = align(member(act, "force"), clock, 3);
actMoment = align(member(act, "moment"), clock, 3);
windForce = align(member(env, "wind_force"), clock, 3);
windMoment = align(member(env, "wind_moment"), clock, 3);
rows = [clock, position, thrust, quat, fuel, ox, legacy, cg, velocity, ...
    mass, omega, tvc, command, request, actForce, actMoment, windForce, windMoment];
end

function log = loadLog(out, source)
if isempty(source)
    log = member(out, "logsout");
elseif isstring(source) || ischar(source)
    saved = load(source, "logsout");
    if ~isfield(saved, "logsout")
        error("hopper:visualizer:LogContents", "The log does not contain logsout: %s", source);
    end
    log = saved.logsout;
else
    log = source;
end
end

function value = member(object, name)
value = [];
if isa(object, "Simulink.SimulationOutput")
    if name == "ErrorMessage"
        value = object.ErrorMessage;
    elseif any(strcmp(object.who(), name))
        value = object.get(char(name));
    end
elseif isa(object, "Simulink.SimulationData.Dataset") || isa(object, "Simulink.SimulationData.DatasetRef")
    if any(strcmp(object.getElementNames(), name))
        signal = object.get(char(name));
        value = signal.Values;
    end
elseif isstruct(object) && isscalar(object) && isfield(object, name)
    value = object.(name);
end
end

function value = prefer(primary, fallback)
value = primary;
if isempty(value)
    value = fallback;
end
end

function [time, values] = unpack(signal, width)
time = zeros(0, 1);
values = zeros(0, width);
if isempty(signal) || (~isa(signal, "timeseries") && ~(isstruct(signal) && isfield(signal, "Time") && isfield(signal, "Data")))
    return
end
t = double(signal.Time(:));
data = double(signal.Data);
n = numel(t);
if n == 0 || ~isreal(data) || any(~isfinite(t)) || any(diff(t) < 0) || numel(data) ~= n * width
    return
end
if width == 1
    values = data(:);
elseif isa(signal, "timeseries") && ~signal.IsTimeFirst && size(data, ndims(data)) == n
    values = reshape(data, width, n).';
elseif size(data, 1) == n
    values = reshape(data, n, width);
elseif size(data, ndims(data)) == n
    values = reshape(data, width, n).';
elseif n == 1
    values = reshape(data, 1, width);
else
    return
end
time = t;
values(~isfinite(values)) = NaN;
end

function result = align(signal, clock, width, policy)
if nargin < 4
    policy = "linear";
end
result = NaN(numel(clock), width);
[time, source] = unpack(signal, width);
if isempty(time)
    return
end
source = completeGroup(source);
if policy == "quaternion"
    source(max(abs(source), [], 2) == 0, :) = NaN;
end
if isequal(clock, time)
    result = source;
    return
end
[time, last] = unique(time, "last");
source = source(last, :);
[exact, index] = ismember(clock, time);
if numel(time) > 1
    if policy == "quaternion"
        result = alignRotation(time, source, clock);
    else
        result = interp1(time, source, clock, char(policy), NaN);
    end
end
result(exact, :) = source(index(exact), :);
end

function aligned = alignRotation(time, source, clock)
aligned = NaN(numel(clock), 4);
left = interp1(time, (1:numel(time))', clock, 'previous', NaN);
for k = find(isfinite(left) & left < numel(time))'
    a = source(left(k), :);
    b = source(left(k) + 1, :);
    if any(~isfinite([a, b]))
        continue
    end
    % First scale in double precision so rare nonunit logs cannot overflow.
    a = a / max(abs(a)); a = a / norm(a);
    b = b / max(abs(b)); b = b / norm(b);
    cosine = dot(a, b);
    if cosine < 0
        b = -b;
        cosine = -cosine;
    end
    weight = (clock(k) - time(left(k))) / (time(left(k) + 1) - time(left(k)));
    if cosine > 0.9995
        q = (1 - weight) * a + weight * b;
    else
        angle = acos(max(-1, min(1, cosine)));
        q = (sin((1 - weight) * angle) * a + sin(weight * angle) * b) / sin(angle);
    end
    aligned(k, :) = q / norm(q);
end
end

function values = completeGroup(values)
values(any(~isfinite(values), 2), :) = NaN;
end

function assertNewDestination(path)
if isfile(path) || isfolder(path)
    error("hopper:visualizer:FileExists", "Choose a new export path: %s", path);
end
end

function writeNewTable(data, path)
directory = fileparts(path);
if isempty(directory) || strlength(directory) == 0
    directory = pwd;
end
assertNewDestination(path);
temporary = string(tempname(directory)) + ".csv";
cleanup = onCleanup(@() discardTemp(temporary)); %#ok<NASGU>
writetable(data, temporary);
[ok, message] = movefile(temporary, path);
if ~ok
    error("hopper:visualizer:Write", "Could not publish %s: %s", path, message);
end
end

function discardTemp(path)
if isfile(path)
    delete(path);
end
end
