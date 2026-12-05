# Hopper Visualizer Implementation Directives

Draft 1.1 for review · December 4, 2026

The Hopper Visualizer lets mission control see a recording or a live vehicle state alongside its telemetry. The first release provides a spatial view, a playback and inspection workspace, and graph exports. MATLAB and avionics produce the telemetry. The visualizer receives and displays it.

The requirement IDs below identify behaviors that should survive refactors. The [implementation review](visualizer-implementation-review.md) records which behaviors already exist, which are prototypes, and which need implementation. The Main Menu, Visualizer, and Vehicle Selector concept art in the master page can stay with their corresponding sections.

## Data formats and coordinate frames

**DATA-01 — Shared field names.** MATLAB exports and UDP JSON samples use the same field names, units, and signs. The export adapter maps Simulink signal names to this public contract. Position uses meters relative to the declared launch datum. Time is elapsed seconds within one flight. Include a named header as the first row of every new CSV.

### Primary sample fields

| CSV header or JSON key | Units and frame | Meaning |
| --- | --- | --- |
| `time` | s | Finite, nonnegative elapsed source time within the flight. |
| `north`, `east`, `up` | m, local launch frame | Vehicle position at the declared reference point. Positive `up` is above the launch datum. |
| `q0`, `q1`, `q2`, `q3` | Unit quaternion, scalar first | Hamilton quaternion. Its active rotation maps body vectors to NED. |
| `vn`, `ve`, `vd` | m/s, NED | Velocity components. Positive `vd` is downward. |
| `thrust` | N | Reported engine thrust. Keep the signed numeric value for diagnostics. |
| `fuel_mass`, `ox_mass` | kg | Remaining propellant masses. |
| `cg_x`, `cg_y`, `cg_z` | m, body | CG relative to the vehicle's declared body datum. |
| `control` | Legacy scalar | Retain for compatibility with existing recordings. Its physical meaning depends on the producer. |

### Additional sample fields

Use the following names when the producer supplies the corresponding quantity. A vector, quaternion, or covariance group is usable only when all its components are valid. The exporter may omit unavailable groups from the named CSV.

| Fields | Units and frame | Feature |
| --- | --- | --- |
| `total_mass` | kg | Vehicle mass and thrust-to-weight ratio. Use modeled or reported total mass. |
| `omega_x`, `omega_y`, `omega_z` | rad/s, body | Body rate graphs. |
| `cp_x`, `cp_y`, `cp_z` | m, body | Center-of-pressure marker. The same fields may be set as surveyed or modeled constants in a vehicle profile. |
| `tvc_pitch`, `tvc_yaw` | rad, actuator axes | Achieved gimbal angles relative to neutral. Record axis directions in the vehicle profile. Label requested angles as commands if supplied separately. |
| `thrust_cmd`, `thrust_req` | N | Applied command and requested thrust as separate channels. |
| `throttle_pct` | % | Reported throttle setting, nominally 0 to 100. Preserve out-of-range readings for diagnostics. |
| `act_force_x/y/z`, `act_moment_x/y/z` | N and N·m, body | Aggregate actuator force and moment. The suffix shorthand denotes individual columns. |
| `wind_force_x/y/z`, `wind_moment_x/y/z` | N and N·m, body | Wind contribution where the model logs it. |
| `estimated_north`, `estimated_east`, `estimated_up` | m, local launch frame | Estimated vehicle position at the same reference point as the displayed truth. |
| `position_cov_nn`, `position_cov_ne`, `position_cov_nd`, `position_cov_ee`, `position_cov_ed`, `position_cov_dd` | m², NED | Six unique entries of the symmetric position covariance. Pair it with an estimate for the same point, origin, and time. |
| `fuel_fill_pct`, `ox_fill_pct` | % | Volume fill percentage when measured or derived from documented tank volume and density. |
| `battery_voltage`, `battery_pct` | V and % | Reported CTV battery state when available. |

Define per-fan fields with the avionics and simulation owners before adding them to the registry. Each requires a stable fan ID, an actual thrust value in N, and a vehicle-profile location and thrust direction in body axes. Use the same process for any additional force, moment, saturation, slosh, or actuation channel.

**DATA-02 — Frame conversion.** Keep source values in the flight store. Godot world axes are east, up, and south. Map recorded position to `(east, up, -north)` and NED velocity to `(ve, -vd, -vn)`. Model local +Y is the nose and body +X is forward. Apply the fixed model-to-body basis, the quaternion's active body-to-NED basis, and then the NED-to-Godot basis. Apply the vehicle's authored mesh correction within the model node so it has no effect on telemetry, the body frame, or overlay scale. An upright example maps the body nose to world +Y, and `q` and `-q` give the same attitude.

**DATA-03 — Availability and validity.** Require a usable time and at least one valid measurement or complete measurement group for each accepted sample. A usable 3D pose requires all three position components and a finite, nonzero quaternion. A dataset with time and other useful channels can still support graphs when pose is unavailable. Preserve finite unusual readings, including negative altitude and thrust, so an operator can see them. Normalize usable quaternions for rendering and hold the latest valid pose only when explicitly marked stale. Report a missing or invalid group and disable dependent visuals. For an absent channel, display Unavailable. Preserve the distinction between missing and a reported zero. Validate row shape, types and finite values for both file and live input.

**DATA-04 — Compatibility import.** Support the existing positional 18-field format, including the blank header in the bundled fixture. Retain 17-field Euler import for known recordings with confirmed order and units. New exports use the quaternion format. The compatibility header has this exact order.

```text
time,north,east,up,thrust,q0,q1,q2,q3,fuel_mass,ox_mass,control,cg_x,cg_y,cg_z,vn,ve,vd
```

The named v1 reader resolves fields by header name regardless of column order. Report a duplicate known header as an import error. Summarize unrecognized headers, rejected rows, and missing groups in the import result. If the file contains no usable samples, retain the current flight. Validate a replacement before publishing it to the display.

**DATA-05 — Flight boundaries.** In a CSV, a time of exactly zero after a positive timestamp starts the next flight. Preserve run order as it appears in the file. Within a run, accept nondecreasing time. A decrease to a nonzero value is an invalid sequence and should produce an import error that identifies the row. An initial zero or a repeated zero at the start stays in the current run. When several samples share a time, use the last one at that instant in continuous playback. The importer derives an internal run number from these boundaries. A file with one run uses ordinary replay. A file with multiple runs enables Monte Carlo controls.

**Acceptance.** Use `[0, 0.5, 1.0, 0, 0.2, 0.8]` to verify two runs. Use `[0, 0.5, 0.2]` to verify the error path. An input containing a missing fuel column still shows valid position and speed, with fuel unavailable.

## Flight store playback and live input

```text
CSV reader ────────┐
                   ├─→ Field validation ─→ Flight store ─→ Playback clock ─→ Cameras and HUD
UDP JSON receiver ─┘                            ├─→ Graphs and PDF
                                                └─→ Session archive

Reference path, terrain, profile and appearance ─→ Flight presentation
```

**STORE-01 — Data ownership.** A scene-owned flight store owns the ordered samples and run boundaries. Each run can have its own length and time range. Use a collection of runs with a sample series for each run. Readers use named queries for samples, series and limits. The store exposes replace, append, select-run, and export operations. Page controllers present dialogs and status messages. Parsing, playback, and rendering use the store's interface.

**STORE-02 — Replace and archive.** When replacing user-loaded or live data, offer Export CSV, Replace, and Cancel. Export and confirm before replacing if the operator chooses to keep a copy. On an invalid import, failed export, failed bind, or cancellation, retain the previous flight. Save archives with their header and source order, using a unique file for each capture. Use a user-configurable archive directory when that setting is implemented. Give the operator a readable error for storage failures. Retain unarchived samples in memory when a write fails.

**PLAY-01 — Playback clock.** Start replay at the first timestamp. At 1× a flight lasts its elapsed recording time, including irregular sample intervals. Provide pause, single-sample forward and back steps, scrubbing, and speed choices of 0.25×, 0.5×, 1×, 1.5×, 2×, 4×, and 8×. At higher speeds, choose the samples around the current playhead directly. Interpolate continuous display position and values and use shortest-path quaternion interpolation for attitude. Never interpolate across a run boundary or across an unavailable pose. Discrete state and command changes hold their last valid value until the next sample.

**PLAY-02 — Loop and page transitions.** Hold the last frame for five seconds of elapsed wall time when Loop is enabled, then restart the current run. Opening Main Menu parks and rewinds replay and stops the live receiver. Opening the export workspace pauses replay. When returning, restore the preceding play or pause state.

**LIVE-01 — V1 UDP JSON.** Receive one UTF-8 JSON object per UDP datagram on the configured local interface and port. A datagram carries one sample. Use the field names in DATA-01. Use JSON numbers for values. Omit an optional unavailable value or send JSON `null`. Treat an empty, malformed, oversized, or nonmatching datagram as a rejected sample and count it. A proposed version marker is the numeric field `schema_version: 1`. Confirm the exact envelope and size budget with avionics.

```json
{
  "schema_version": 1,
  "time": 1.25,
  "north": 0.02,
  "east": -0.03,
  "up": 1.40,
  "q0": 0.7071067812,
  "q1": 0.0,
  "q2": 0.7071067812,
  "q3": 0.0,
  "thrust": 1300.0
}
```

**LIVE-02 — Start and stop.** Configure the listener in Settings → Live Connection. Live Session binds using the saved settings and opens a status page showing the listening interface and port. Do not show editable connection settings or a pop-up during startup. Start a session when the first valid expected datagram arrives and the operator has approved replacing any loaded flight. A malformed datagram leaves the app waiting. Cancel or a bind failure closes the listener and preserves the loaded flight. Treat the source clock as session-relative. A sender restart requires a new live session. Reject and count packets whose timestamps are at or before the newest accepted sample in the session. Scrubbing does not affect which packets are accepted. The avionics contract will determine any sequence number or source identifier.

**LIVE-03 — Follow and inspect.** Follow the newest accepted sample by default. Pausing or scrubbing leaves the receiver and archive active while holding the playhead for review. **To Live** seeks to the newest sample, resumes following, and restores 1×. Display source and freshness so operators can tell when samples stop arriving. The negotiated send cadence determines the stale threshold. The existing TCP CSV listener is the comparison baseline for migration.

**LIVE-04 — History.** Keep a bounded recent history, with the current 1,000-sample limit as the initial default. Append older samples to the capture archive in order. Indicate when a requested point has aged out of the displayed history. Keep archived data review available through CSV import.

**Acceptance.** Cancel waiting with a replay loaded, then reopen and send invalid and valid datagrams. Verify the replay is retained until an authorized switch. Pause receiving display, let a new sample arrive, then press To Live. Confirm one archive includes every trimmed sample in order. Verify an empty or pending receiver has a useful visible state.

## Operator pages and controls

**UI-01 — Main Menu.** Open here at startup. Present Quit and Settings above paired Load Mission and Live Session buttons. Use the navy and light-blue palette and a slowly moving space backdrop. Show the selected vehicle on a rotating preview in the lower-right card with Choose Vehicle. On a fresh start, Load Mission opens the bundled demo. Later entries restart the active recording at its first timestamp. Keep preview rendering isolated from the flight world.

**UI-02 — Flight workspace.** Put Menu, Forces, Reference, Animations, and Export in a fixed top band. Put playback and data controls, view selectors, and Monte Carlo controls in a compact, centered bottom band. Fit the camera panes between the bands. Keep the flight status HUD compact and translucent within the workspace. A right-edge pull-out Graphs tab reserves width when open and resizes the views. Control bands and graph panels have fixed locations and fit 1280×720 and 1920×1080. Unavailable features have clear disabled states.

**UI-03 — Camera selection.** Start with Fly-by, Mouse Camera, and Engine Landing selected. One view fills the workspace. Two views split it side by side. With three views, the most recently enabled view occupies the large left pane and the others stack at right. Preserve one visible view when toggling. Hold the right mouse button over Mouse Camera to adjust azimuth and elevation. Smooth Fly-by and Mouse Camera motion. Mount Engine Landing to the flight pose so it follows its translation and rotation immediately. Exclude the vehicle from that camera's render mask to keep the view below the engine clear. Detached camera windows remain a separate feature.

**UI-04 — Graphs and HUD.** Use the same playhead for all visible graphs and views. Show the recorded time and units on graph axes and the nearest observed time and value on hover. Preserve measurements at extrema when reducing the number of plotted points. Move contracted cards to Collapsed and restore their original order when expanded. A graph opens in a resizable native window with its collapse control hidden. The HUD shows time and sample position, altitude, speed, thrust, and available fuel and oxidizer mass. Add optional measurements only when their data is available.

**UI-05 — Exports.** Export the loaded data as CSV and graphs as PDF. The PDF contains graph pages with the graph name, units, denser axis ticks, and extrema printed in each plot. Encode the values against elapsed time. The visualizer's navigation and administration pages are outside the report. Animation and standalone graphics exports are a later feature.

## Flight presentation

**VIS-01 — Pose and paths.** Display the vehicle at its recorded location and attitude and show the trajectory of the active flight. Give the ground projection a thin red default trace and a glowing marker beneath the current position. Use terrain height for the projection and landing markers. Render the selected terrain at meter scale. Draw the model at its corrected profile scale and retain its body-pivot alignment as profiles change.

**VIS-02 — Negative altitude.** When a valid sample reports `up < 0`, alert the operator and show the signed altitude in the HUD. Place the model and path at their reported heights relative to the launch datum. Make the ground surface translucent while the condition is active so the vehicle can be seen clipping through it. Keep the grid and instrument overlays legible. Restore normal ground opacity when the displayed altitude is zero or positive. Show a persistent negative-altitude indicator and issue one alert per transition into the condition, including on the first displayed sample if it is negative. Drive the alert from the active vehicle's displayed pose. Reference paths and terrain changes by themselves do not trigger it. Raw samples and exported plots keep their values throughout.

**Acceptance.** A replay through `0.2, 0, -0.1, -0.2, 0` m produces one entry alert, visibly shows the rocket beneath the launch plane through translucent ground, and restores the ground at the final zero. Scrubbing directly to either side of the boundary updates the presentation. The CSV and graph still show both negative readings.

**VIS-03 — Vehicle overlays.** Show CG and CP in the same declared body frame, using profile CP only when its modeled source is known. Show the velocity vector in world coordinates and thrust with available direction and magnitude. Mark the nominal engine-axis arrow as such when it uses scalar thrust alone. Show fuel and oxidizer values, and label a mass fraction relative to a reference load as such. Use volume fill only when supported by recorded data or a documented conversion. Compute TWR as `thrust / (total_mass × 9.80665 m/s²)` when total mass is positive and available. Keep requested, achieved, and profile limits distinct in displays of TVC, throttle, RCS, and other force and moment components. A demonstrative effect is labeled as a demo and excluded from the live operator view.

**VIS-04 — Uncertainty and limits.** Draw truth and estimated position only when each is available in a shared frame and reference point. Center a position covariance ellipsoid on its associated estimate. Transform the NED covariance into Godot coordinates and use its principal axes. Label the confidence level. Hide the ellipsoid and show Unavailable when the estimate, covariance, frame, or confidence is undefined. Show graph tolerance bands from a matching vehicle profile and notify the operator of a crossing even when the graph drawer is closed. Keep these advisory limits separate from measurement validity and from simulator pass/fail limits.

**VIS-05 — Reference and terrain.** Load reference trajectories from separate, ordered `north,east,up` waypoints in meters relative to launch. Preserve support for extracting reference positions from a legacy telemetry CSV. Reference files leave the selected flight and playback state in place. Define landing target and ellipse as mission setup geometry with an explicit location, positive semi-axes, and bearing. Use the launch point when labeled as the default target. Clearly label any example ellipse. Provide a flat 300 m offline range with a 25 m grid, stylized lighting, peripheral props, and clouds near 100 m. Optional GPS terrain uses a session-key OpenTopography request for a 1, 2, or 5 km square area. Sample the elevation relative to launch, drape the 50 m grid and markers on the mesh, and provide Restore Test Range. Request failure leaves a usable offline range and a status message. Treat terrain as visual context and keep credentials out of storage and reports.

**VIS-06 — Monte Carlo presentation.** For a multi-run file, display the available trajectory cloud, the selected flight, and landing points supported by the data. Distinguish a run endpoint from a confirmed landing. Without Focus, orbit the launch site and show the aggregate cloud. With Focus, orbit the selected vehicle and enable Fly-by and Engine Landing. Previous and Next select runs in file order and restart the selected playback. Use separate tabs or labels for run status and requirements. Simulation crashes with no usable samples can appear in a campaign summary. A raw endpoint alone supplies no landing status.

## Settings and vehicle profiles

**CFG-01 — Appearance and application settings.** Keep application settings scene-owned and store them in `user://settings.cfg`. Appearance changes apply immediately to the UI and supported overlay colors and are restored on startup. Preserve layout and legibility as colors change. Keep Appearance, Live Connection, Display Defaults, Default Location, and Constants in a category rail with a scrollable content pane. Live Connection holds the bind address, UDP port, stale threshold, and archive directory for the next session. Display Defaults supplies the initial layers for a fresh session. Default Location supplies starting coordinates and terrain size for the optional terrain form. Constants holds general numeric defaults declared by the specification. Mark those categories as placeholders until their settings are wired. Session credentials are temporary.

**CFG-02 — Vehicle selector.** Place a large rotating center model above the profile form, with smaller adjacent models and previous and next arrows. Match the Main Menu space theme and clip the background to the preview. Put Create, Select or Selected, and Save immediately above the form. Include Exit to Main Menu. Edit the name in the form. Give a selected model a brief spin response and distinct button state.

**CFG-03 — Vehicle profiles and model import.** Create imports a self-contained GLB, gives the new profile a unique ID, derives its name from the file and, where available, its dimensions from transformed mesh bounds. Select it after the import succeeds. Keep one `model.glb` and `profile.json` per profile in `user://vehicles/<profile-id>/`. Persist name, creation order, dimensions, model scale and rotation, and RCS and TVC offsets. Saving an inactive profile leaves the existing selection in place. Keep dimensions and offsets as metadata until a corresponding visualization uses them. Validate before publishing an import, change, or selection. On a failed import or write, retain the previous selected profile. If the saved profile cannot load at startup, select the built-in Hopper. Center a preview around the corrected mesh. Use a stable flight pivot and ground datum for the selected vehicle in the visualizer. Vehicle selection changes display geometry. Simulator variant selection stays in MATLAB.

**CFG-04 — Vehicle-specific inputs.** Keep optional display limits, body datums, surveyed CP, nominal fills, and actuator mounts with the vehicle profile when those features are implemented. Give CTV profiles the channels and overlays applicable to their data, including battery state when available. Keep cosmetic defaults, archive location, and live listener preferences in application settings.

## MATLAB export

**EXP-01 — One exporter for the active harness.** Add a separate MATLAB post-processor for the output of `sim(buildSimInput(...))` from `models/hopper_6dof.slx`. The exporter takes a completed run and, when enabled, the corresponding named bus log. Keep the existing sizer workspace outputs available to its analysis tools. Resolve public field names with the [verified signal map](visualizer-implementation-review.md#matlab-signal-map). Use current model wiring and an upright pose check to determine coordinate conventions.

**EXP-02 — Select a clock and align data.** Base each recording on the position or pose log's own time axis. Join all channels by their individual times. Convert dimensions and frame signs at export. Directly copy samples when their times align. Use continuous interpolation for quantities with continuous meaning, shortest-path interpolation for attitude, and previous-value holds for discrete state and commands. Limit resampling to each signal's coverage. Preserve unavailable values, endpoints, and important discontinuities. Avoid assuming that channels and `tout` have the same sample counts.

**EXP-03 — Output profiles.** Provide a compatibility CSV with the exact DATA-04 header for the current importer. Produce a named-field CSV for the v1 backend with required time, usable pose if available, and supported optional channels. Use a separate output file for each profile so a richer file is never mistaken for a positional legacy recording. For a v1 Monte Carlo file, append completed usable histories in campaign order and rebase each run's first time to zero. Keep one header. A run must reach a positive time to serve as a distinct run in a reset-only file. A separate summary maps campaign numbers to exported run order and lists failed or non-replayable runs. Use separate compatibility files per replayable run when testing with the current Godot importer.

**Acceptance.** Export an upright and then airborne example from the active harness. Confirm `up = -out.z.Data` at matching times and an upright nose at launch. On a run with body rates, mass, and TVC telemetry, validate their names, units, and sample times before testing the graphs. Verify two variable-length runs round-trip through the reset-only parser after it is implemented.

## Verification and version history

**TRACE-01 — Link directives to code and tests.** Use a stable requirement ID in the directive, the corresponding code entry point, and the acceptance test name or assertion. Record the handling module and symbol in the implementation review. Add a local line anchor for review at the audited revision. Keep the ID stable when sections or functions move. A generated file or new public entry point names the directive IDs it implements in its header or adjacent documentation. Helpers inherit the requirement ID from their owning entry point unless they implement another requirement.

**TRACE-02 — Review behavior changes.** When code differs from these directives, first decide whether the directive or implementation should change. Record the decision and update the requirement and verification case together. Treat an unclear payload, signal meaning, reference point, or release requirement as a decision to resolve. Keep the approved directives and their code and test crosswalk in version control.

**TRACE-03 — Release verification.** Use a known upright flight and its existing CSV to check sign, pose, graph values, and elapsed time. Exercise truncated input, missing fields, invalid pose, negative altitude, and transport loss separately. Check replay and pop-outs at both target desktop sizes. Test a real avionics UDP sample before calling the live session complete. Verify MATLAB's compatibility export in the existing viewer before expanding the named schema.

Slosh visualization, fluid-system diagrams, animation export, and detachable camera panels are later work. Terrain, CP, fan, covariance, and advisory displays are meaningful only when their respective source and calibration are defined.
