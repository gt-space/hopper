function test_exportHopperVisualizer(folder)
% TRACE-03 / EXP-01–03: Verify the exporter independently of external model dependencies.
clock = [2; 2.25; 2.75; 3];
q = [sqrt(0.5), 0, sqrt(0.5), 0];
signal = @(t, y) struct("Time", t, "Data", y);
out = struct( ...
    "x", signal(clock, zeros(4, 1)), "y", signal(clock, ones(4, 1)), ...
    "z", signal(clock, [0.1; 0; -15; -50]), "thrust", signal(clock, [5; -5; 20; 10]), ...
    "u", signal(clock, [1; 2; 3; 4]), "cg", signal(clock, zeros(4, 3)), ...
    "fuel_mass", signal(clock, [7; 6; 5; 4]), "ox_mass", signal(clock, [9; 8; 7; 6]), ...
    "velocity", signal(clock, [1, 0, 0; 2, 0, 0; 3, 0, -4; 4, 0, 0]));
logs = struct( ...
    "dyn_bus", struct("quat", signal([2; 3], [q; -q]), "w_body", signal(clock, ones(4, 3))), ...
    "prop_bus", struct("mass", signal(clock(1:3), [28; 26; 24])), ...
    "act_bus", struct("thrust_cmd", signal([2; 2.75; 3], [10; 20; 10]), ...
    "tvc_pitch", signal(clock, [0; 0.03; 0.02; 0]), "tvc_yaw", signal(clock, zeros(4, 1))));

compatible = exportHopperVisualizer(fullfile(folder, "compat.csv"), out, logs, Profile="compatibility");
T = readtable(compatible.FlightFile);
assert(isequal(string(T.Properties.VariableNames), ["time", "north", "east", "up", "thrust", "q0", "q1", "q2", "q3", ...
    "fuel_mass", "ox_mass", "control", "cg_x", "cg_y", "cg_z", "vn", "ve", "vd"]));
assert(isequal(T.up, -out.z.Data) && isequal(T.vd, out.velocity.Data(:, 3)));
assert(max(abs(vecnorm(T{:, ["q0", "q1", "q2", "q3"]}, 2, 2) - 1)) < 1e-12 && T.q0(2) > 0);
assert(T.control(2) == out.u.Data(2) && T.time(end) == clock(end));

second = out;
second.x = signal(clock(1:3), zeros(3, 1));
result = exportHopperVisualizer(fullfile(folder, "named.csv"), {out, [], second}, {logs, [], logs});
T = readtable(result.FlightFile);
assert(isequal(T.time, [0; .25; .75; 1; 0; .25; .75]));
assert(~ismember("control", string(T.Properties.VariableNames)) && all(ismember(["omega_x", "total_mass", "tvc_pitch"], string(T.Properties.VariableNames))));
assert(T.thrust_cmd(2) == 10 && T.thrust_cmd(3) == 20 && isnan(T.total_mass(4)));
S = readtable(result.SummaryFile);
assert(S.exported_run(1) == 1 && isnan(S.exported_run(2)) && S.exported_run(3) == 2);
assert(S.samples(3) == 3 && T.thrust(2) < 0);

try
    exportHopperVisualizer(fullfile(folder, "invalid_compat.csv"), out, [], Profile="compatibility");
    error("hopper:test:UnexpectedSuccess", "Expected a missing quaternion error");
catch exception
    assert(strcmp(exception.identifier, "hopper:visualizer:Compatibility") && contains(exception.message, "q0"));
end
disp("Hopper MATLAB exporter tests passed");
end
