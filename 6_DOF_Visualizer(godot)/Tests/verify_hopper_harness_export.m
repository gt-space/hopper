function verify_hopper_harness_export(sizer, folder)
% TRACE-03 / EXP-01–03: Run an active-harness check in caller-supplied scratch storage.
% Do not save or edit the checked-out Simulink model or its configuration.
project = openProject(fullfile(sizer, "HopperSim.prj")); %#ok<NASGU>
cd(folder);
Simulink.fileGenControl('set', 'CacheFolder', fullfile(folder, "cache"), ...
    'CodeGenFolder', fullfile(folder, "codegen"), 'createDir', true);
logFile = fullfile(folder, "harness_log.mat");
V = variantConfig('LOG', logFile);
out = sim(buildSimInput('hopper_6dof', [], [], V));
compatibility = exportHopperVisualizer(fullfile(folder, "harness_compat.csv"), out, logFile, Profile="compatibility");
named = exportHopperVisualizer(fullfile(folder, "harness_v1.csv"), out, logFile);
T = readtable(compatibility.FlightFile);
R = readtable(named.FlightFile);
assert(max(abs(T.up + out.z.Data(:))) < 1e-8);
assert(abs(T.time(end) - out.x.Time(end)) < 1e-9);
% Active rotation: body +X dotted with world Up in NED is -R(3,1).
noseUp = 2 * (T.q0(1) * T.q2(1) - T.q1(1) * T.q3(1));
assert(noseUp > 0.99 && max(T.up) > 0);
assert(all(ismember(["total_mass", "omega_z", "tvc_pitch", "tvc_yaw"], string(R.Properties.VariableNames))));
fprintf('Active harness: %d samples, duration %.3f s, peak %.3f m, launch nose/up %.5f\n', ...
    height(T), T.time(end) - T.time(1), max(T.up), noseUp);
end
