# Hopper 6-DOF Telemetry Visualizer

A Godot 4 visualizer for MATLAB/Simulink flight data and UDP JSON telemetry. Open `project.godot` in Godot and run the project to start at the Main Menu. The [implementation notes](docs/visualizer-live-implementation.md) cross-reference the directives and include a loopback sender, MATLAB export instructions, and verification results.

## Project layout

The [main scene](Scenes/main.tscn) owns page navigation and connects the modules. Telemetry rows flow from the database through the playback clock to the flight world and the dashboard. Graphs and PDF exports read the same data and use the same time and value mapping.

| Script | Responsibility |
| --- | --- |
| `main.gd` | Creates modules, routes pages, and forwards load and export commands. |
| `telemetry_database.gd`, `telemetry_archive.gd` | Own run selection, the recent live window, and ordered CSV capture and exports. |
| `telemetry_schema.gd`, `telemetry_csv.gd` | Shared field names, units, validity rules, and legacy and named CSV import. |
| `live_session.gd`, `live_packet.gd`, `live_waiting_page.gd` | UDP listener lifecycle, JSON validation, and in-page connection status and approval. |
| `settings_page.gd`, `live_connection_settings.gd` | Appearance and saved live connection settings. |
| `playback_controller.gd`, `telemetry_interpolator.gd` | Timestamp-based playback and interpolation between samples. |
| `attitude_transform.gd`, `flight_world.gd`, `rocket_visual.gd` | Coordinate conversion, vehicle pose, traces, cameras, and telemetry overlays. |
| `environment_terrain.gd`, `terrain_grid.gd` | Test range, elevation-grid decoding, metric terrain mesh, and range markers. |
| `visualizer_dashboard.gd`, `telemetry_graph.gd`, `telemetry_plot.gd` | Fixed camera layout, graph drawer, pop-outs, and time-based plotting. |
| `presentation_settings.gd`, `vehicle_profile_store.gd` | Main-scene-owned settings and vehicle profiles. |
| `vehicle_geometry.gd`, `starfield.gd` | Shared model framing and menu backdrops. |
| `pdf_report_exporter.gd` | Graph-only PDF with printed extrema, time ticks, and units. |

No active script uses `class_name`; every dependency is explicitly preloaded by its consumer. Modules therefore stay private to this visualizer instead of becoming project-wide globals.

## MATLAB / Simulink telemetry contract

`exportHopperVisualizer.m` turns a completed `hopper_6dof.slx` run into a named v1 CSV or a compatibility CSV. `simToCSV.m` is the historical exporter for a different harness. The compatibility order is:

| Index | Field | Meaning |
| ---: | --- | --- |
| 0 | `time` | Simulation time, seconds |
| 1–3 | `north`, `east`, `up` | Model position, m; the active sizer's down-positive `z` is negated for `up` |
| 4 | `thrust` | Reported thrust, N; signed diagnostic values are retained |
| 5–8 | `q0`, `q1`, `q2`, `q3` | MATLAB quaternion, scalar first |
| 9–10 | `fuel_mass`, `ox_mass` | Propellant mass, kg |
| 11 | `control` | Legacy scalar only; it is not treated as TVC or RCS telemetry |
| 12–14 | `cg_x`, `cg_y`, `cg_z` | Body-frame CG, m |
| 15–17 | `vn`, `ve`, `vd` | NED velocity, m/s |

Named CSV columns and UDP JSON keys use the [shared field names](docs/visualizer-directives.md#data-formats-and-coordinate-frames), regardless of column or key order. Named inputs can omit optional fields. The reader still accepts headerless 18-column files and the legacy 17-column Euler layout. In a Monte Carlo CSV, a timestamp of exactly zero after a positive timestamp starts the next flight. Reference trajectories use `north,east,up` in meters or a telemetry CSV.

### Quaternion and coordinate conversion

`attitude_transform.gd` assumes the common MATLAB/Aerospace convention:

- `[A, B, C, D]` means scalar-first `[q0, q1, q2, q3]`.
- The quaternion rotates body coordinates into NED coordinates.
- MATLAB body axes are forward/right/down (`+X/+Y/+Z`), while the supplied mesh has its nose along local `+Y`.
- The visualizer uses native Godot axes: +X east/right, +Y up, and +Z south/back. Exported position maps as `(north, east, up) → (east, up, -north)`. NED velocity maps as `(vn, ve, vd) → (ve, -vd, -vn)`.

Godot receives `NED_TO_GODOT × quaternion_basis × BODY_FROM_MODEL`. The flight world keeps the telemetry pivot, camera mount, and overlays together. An imported model's saved rotation and scale are applied before measuring its lateral center. Its mesh base meets the launch datum at zero altitude. Negative altitude is not clamped: the dashboard alerts and fades the ground to show the vehicle at its reported height. Plots and exports keep the recorded values.

If the source block instead outputs NED-to-body quaternions, invert the quaternion basis in `attitude_transform.gd`. Confirm the source convention with a known horizontal/north-facing attitude and a vertical launch state before interpreting flight data.

## Using the visualizer

- **Load Mission** starts playback at the first recorded timestamp. **Load CSV** validates a replacement before offering to export, replace, or cancel. At 1× playback follows elapsed time in the CSV. Loop holds the last frame for five seconds before restarting.
- **Settings → Live Connection** stores the local interface, UDP port, stale threshold, and archive directory. **Live Session** starts listening with the saved settings (default `127.0.0.1:8080`) and shows a status page. Use this computer's LAN address only when receiving from another device on a trusted network. Approve replacement to enter the visualizer after a valid packet arrives. **To Live** follows the latest received sample at 1× after pausing or scrubbing. **Stop Live** finalizes the archive, which defaults to `user://Archives/`.
- Toggle any combination of Fly-by, Mouse Camera, and Engine Landing. In Mouse Camera, hold the right mouse button and drag to orbit. The landing view moves with the vehicle.
- Open **Graphs** from the right edge. Hover for a timestamp and measurement, collapse cards into the Collapsed tab, or open a resizable graph window. **Export** saves a graph-only PDF.
- **Reference** includes **Landing setup** for a mission target and ellipse, plus optional OpenTopography terrain. Choose 1, 2, or 5 km, enter coordinates and a session-only API key, and load terrain. The scale and grid are in meters. The flat 300 m test range works offline.
- **Settings → Appearance** saves the UI and overlay colors in `user://settings.cfg`. **Choose Vehicle** imports self-contained GLB files to `user://vehicles/<profile-id>/model.glb` alongside `profile.json`. A missing or invalid saved vehicle falls back to Hopper.

The bundled demo alone shows illustrative RCS plumes. Monte Carlo markers indicate recorded run endpoints, not confirmed landings. Real per-fan RCS, covariance and advisory limits depend on confirmed input data. Detached cameras and the remaining Settings categories are still placeholders.

## Test Live Session with a CSV

Open **Live Session** in the visualizer and select **Replace when data arrives**. From the project directory, run the sender in a second terminal:

```sh
godot --headless --path . --script res://Tools/csv_udp_sender.gd -- "Test_Data/godotData.csv" --max-hz 60
```

Replace the sample path with your own CSV. If Godot isn't on your `PATH` in PowerShell, replace `godot` with `& "C:\path\to\Godot_console.exe"` using your installed executable's path. The sender defaults to `127.0.0.1:8080` and 1× recorded time. Use `--host <IP>` and `--port <port>` to match **Settings → Live Connection**. `--speed 2` plays twice as fast without changing the timestamps in the packets. Omit `--max-hz 60` to send every distinct timestamp instead of thinning the dense recording.

The sender accepts the same CSV formats as **Load CSV**. It keeps the last sample at a duplicate timestamp and leaves missing fields out. Use `--run 2` to select the second flight in a multi-run CSV. Start a new Live Session for each replay, because the current listener is tied to one sender and rejects time resets. When the sender finishes, click **Stop Live** to save the capture. Press `Ctrl+C` in the sender's terminal to stop it earlier.

## Regression check

After opening or importing the project in the editor, run the smoke check from the project directory:

```sh
godot --headless --path . --script res://Tests/smoke.gd
godot --headless --path . --script res://Tests/live_directives.gd
godot --headless --path . --script res://Tests/csv_udp_sender_test.gd -- --bundled
```

The smoke check covers layout, camera behavior, graph controls, PDF export, profiles, terrain, and the bundled MATLAB flight. The live suite exercises UDP loopback, approval and cancellation, named CSV validation, replay, archive recovery, and stale and negative-altitude behavior. The sender test runs the CLI against the actual live receiver and checks pacing and field values. `--bundled` also sends the supplied MATLAB CSV. Pass `-- --keep-output` to the smoke check to retain the test PDF. Running it without `--headless` also captures the rendered layouts.
