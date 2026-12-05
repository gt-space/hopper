# Visualizer directive implementation

December 4, 2026 · UDP JSON, flight storage and replay, and MATLAB export

This update turns **Live Session** into a working UDP JSON receiver. It also adds the backend that live and file replay share: named fields with explicit missing values, a flight store, guarded replacement, capture archives, and timestamp-based review. The [directives](visualizer-directives.md) place connection configuration in Settings and keep the session start on a normal page. The [earlier implementation review](visualizer-implementation-review.md) describes the starting point, when the app still accepted newline-delimited TCP CSV.

## Try a live session

1. On the Main Menu, open **Settings → Live Connection** to change the local interface, UDP port, stale threshold, or archive directory. The defaults are `127.0.0.1:8080`, a 2-second stale threshold, and `user://Archives/`. Use an absolute path for a custom archive directory. **Save live settings** saves them in `user://settings.cfg` without starting a listener.
2. Choose **Live Session** to bind using the saved settings. The status page shows the bound interface and port and waits for data. **Export CSV** saves a copy of the currently loaded mission without approving its replacement. Press **Replace when data arrives** to approve the switch. You can approve either before or after the first valid packet. Until both things happen, the loaded flight stays in place. **Cancel** closes the listener and returns to the page you came from. **Connection Settings** closes the listener and takes you to Settings if you need to change a value.
3. Once the dashboard opens, **LIVE · FOLLOWING** means the display is using the latest accepted sample. Pause, step, or drag the timeline to enter **REVIEW** while the receiver and archive keep running. **To Live** shows the newest sample and resets the speed to 1×. **STALE** means the latest accepted input is older than the selected threshold, even if the source is still sending invalid packets.
4. **Stop Live** finalizes the CSV and leaves the recent window open in replay. **Menu** finalizes the capture, closes the socket, and parks playback. Open the capture CSV to review the entire flight, including samples no longer in the live window. **Export CSV** during a capture also includes the entire accepted flight so far. The PDF uses the graphs for the run or live window currently shown, not the full live archive.

For a local test, start listening and approve replacement, then use the [CSV replay sender](../README.md#test-live-session-with-a-csv) from a second terminal. It replays the bundled flight or your own recording as v1 UDP JSON without requiring avionics or MATLAB. The sender reuses the same CSV reader and preserves the source timestamps. Its rate limit is optional and keeps the first and last samples of the chosen flight.

For a sender on another machine, configure the computer's LAN address as the listener interface and send the packets to that address. `*` listens on every interface and should only be used deliberately on a trusted network. The receiver is display-only. It does not authenticate senders, send vehicle commands, retransmit missing packets, or configure the firewall. A legacy TCP CSV sender needs to switch to this wire format or use a separate adapter.

## What changed and why

### Live ingress and approval · LIVE-01, LIVE-02

[LiveSession](../Scripts/live_session.gd) uses Godot's [PacketPeerUDP](https://docs.godotengine.org/en/stable/classes/class_packetpeerudp.html) to poll datagrams without blocking the frame loop. [LivePacket](../Scripts/live_packet.gd) handles validation separately. It checks the v1 flat numeric object before calling [Godot's permissive JSON parser](https://docs.godotengine.org/en/stable/classes/class_json.html), so framing errors and trailing commas do not slip through. The store never sees a partial or concatenated packet.

Each packet is one UTF-8 JSON object, at most 4,096 bytes, with the same case-sensitive ASCII field names as the CSV registry. Measurements are finite JSON numbers. An optional channel can be omitted or `null`. Unknown flat numeric fields do not create measurements. The packet needs a nonnegative `time` and at least one usable scalar or complete measurement group. An optional numeric `schema_version` must be `1` when present. Arrays, nested objects, string values, duplicate keys, invalid numbers, unsupported versions, and objects with just a timestamp are rejected. The 4 KiB limit and version envelope are local integration defaults. They are not an avionics agreement or a guarantee against IP fragmentation.

The first valid reading pins the sender IP and UDP source port for that capture. The app rejects packets from another endpoint and readings at or before the latest accepted timestamp. A restarted source needs a new session. The preview before approval keeps up to 128 recent valid packets, counts preview overflow separately, and does not record or replace anything until approved. The receiver decodes at most 128 packets per frame. The rejected count includes malformed packets, out-of-order readings, packets from the wrong endpoint, and packets declined during a storage stall. It does **not** count packets that never reached the receiver. There is no agreed sequence number yet.

### Flight data, review, and capture · DATA-01–05, STORE-01/02, LIVE-03/04

[TelemetrySchema](../Scripts/telemetry_schema.gd) defines the common names, units, and field groups. The first 18 slots keep their former order. Missing values remain unavailable rather than becoming zero. A usable pose needs all three position values and a finite nonzero quaternion. The renderer normalizes usable quaternions without altering the recorded values. A graph-only packet can update its measurements without rendering a false pose. Interpolation uses the shortest quaternion path, does not cross pose gaps, and holds the discrete command fields between samples.

[TelemetryCsv](../Scripts/telemetry_csv.gd) maps named columns by header, reports duplicates and unrecognized fields, and still accepts headerless 18-field telemetry and the historical positional 17-field Euler layout. Import uses accepted sample timestamps to find flights: **exactly zero after a positive time** starts the next run. Duplicate starting zeros stay in one run; a nonzero reversal rejects the import and identifies the row. It parses and validates the candidate before [the page controller](../Scripts/main.gd) presents **Export CSV**, **Replace**, and **Cancel**. Reference CSVs are separate and do not replace the recording.

[TelemetryDatabase](../Scripts/telemetry_database.gd) owns runs and publishes read-only sample arrays to playback, plots, and presentation. [PlaybackController](../Scripts/playback_controller.gd) tracks reviewing versus following independently of receipt. It preserves the reviewed source time when packets arrive. If that time ages out of the 1,000-sample window, the playhead moves to the oldest still available reading and the HUD explains why. Plot and trace rebuilds are throttled in live mode; playhead and HUD updates do not wait for those rebuilds.

[TelemetryArchive](../Scripts/telemetry_archive.gd) writes a header once and appends evicted readings in order. It uses a confirmed byte offset so a failed write can be retried without repeating already written records. No sample is evicted on a failed write. The store retains the old window plus the failing batch, then declines more incoming samples until it can resume writing. Finalization flushes the remaining window. A failed finalization keeps the session open and reports the problem rather than silently throwing away the tail. Abrupt process termination can still lose recent samples that had not yet been written.

### What the views show · UI-02–05, VIS-01–06

- Normal replay, the camera mosaic, graph drawer, graph windows, profiles, and metric terrain still use their existing layouts. Graphs and PDF plots break lines at missing measurements. PDF omits unavailable graph pages instead of drawing zero-valued data.
- **Negative altitude** is measured against the launch datum, not the height of changing terrain. The model and trace keep their signed heights. The first displayed negative pose, including the first one in a new session, triggers an entry alert. The terrain and launch pad fade while the condition holds. The grid and markers remain visible. A missing pose or a displayed altitude at or above zero clears the indication.
- The overlays use reported CG and CP, velocity, a labeled nominal-axis thrust arrow, and any complete actuator or wind force/moment groups. The tank visuals prefer reported volume fill and otherwise show mass relative to the first available reading. The HUD computes TWR only when reported total mass and thrust support it. `control` is a legacy scalar, not an actuator measurement. Illustrative RCS is confined to the bundled demo.
- **Reference → Landing setup** gives the target North/East offsets, positive ellipse semi-axes, and clockwise bearing from North. The default launch target and example ellipse are labeled. The configured geometry follows terrain but is not a prediction or a confirmation of a landing.
- Multi-run files show the trajectory cloud and end-of-run markers. **Focus** offers the normal camera selection for the chosen vehicle. Without it, Mouse Camera orbits the launch location. The endpoints are deliberately labeled as **unconfirmed**, since a recording can end before landing. In live mode, Monte Carlo controls and campaign visuals are absent.

### Active MATLAB exporter · EXP-01–03

[exportHopperVisualizer.m](../exportHopperVisualizer.m) is a post-processor for completed runs of `models/hopper_6dof.slx`, so the model and its logging setup were not edited. It accepts a [SimulationOutput](https://www.mathworks.com/help/simulink/slref/simulink.simulationoutput.html) and the named bus log for the same run. From the active `HopperSim` MATLAB project, put this visualizer directory on the path, then run:

```matlab
V = variantConfig('LOG', string(tempname) + ".mat");
out = sim(buildSimInput('hopper_6dof', [], [], V));
exportHopperVisualizer("flight_v1.csv", out, V.LOG_FILE);
exportHopperVisualizer("flight_compat.csv", out, V.LOG_FILE, Profile="compatibility");
```

- The base clock is `out.x.Time`. `north` comes from `out.x`, `east` from `out.y`, and `up` is `-out.z` at matching times. `vn,ve,vd` keep their original NED signs. `dyn_bus.quat` supplies the scalar-first quaternion. The verified basis in Godot is +X east, +Y up, and +Z south.
- Channels are joined using each signal's own timestamps. Matching samples are copied, continuous values interpolate within coverage, quaternions slerp by the shorter arc, and commanded/requested thrust uses a previous-value hold. There is no extrapolation outside coverage. Time-varying total mass comes from `prop_bus.mass`, body rates from `dyn_bus.w_body`, and achieved TVC and thrust demand from `act_bus`. Aggregate actuator and wind terms are mapped only from their named buses.
- The named profile leaves unsupported fields blank or omits their columns. It does not reinterpret `out.u` as an actuator measurement. The compatibility profile is exactly 18 columns, keeps `out.u` as legacy `control`, and requires complete values for those 18 columns. The legacy `simToCSV.m` script is retained for historical recordings.
- For a named campaign, pass the outputs and corresponding logs as cell arrays in campaign order. Each replayable run starts at exact zero and must reach positive time. A separate `_runs.csv` maps campaign indices to CSV runs and explains skipped runs. A failed run is not made to look like a zero-length flight or a landing. The exporter refuses to overwrite an existing output.

## Directive crosswalk

| Directives | What is implemented in this pass | What remains or was intentionally retained |
| --- | --- | --- |
| DATA-01–04 | [Field registry](../Scripts/telemetry_schema.gd), [named and legacy CSV import](../Scripts/telemetry_csv.gd), [UDP decode](../Scripts/live_packet.gd), and [interpolation](../Scripts/telemetry_interpolator.gd). | The legacy Euler conversion was retained, not used for new exports. Per-fan measurements still need agreed field names. |
| DATA-05, STORE-01/02 | [CSV run boundaries](../Scripts/telemetry_csv.gd#L8), [run store and export](../Scripts/telemetry_database.gd), and staged CSV/live replacement in [Main](../Scripts/main.gd). | Scope of an ordinary CSV export is all loaded runs or the full live capture. PDF and graph drawer use the active run. |
| PLAY-01/02 | [Playback clock](../Scripts/playback_controller.gd) retains replay speed, steps, interpolation and five-second loop, with separate review state in live. | Opening Main Menu parks replay and stops capture. The export page pauses the display rather than the receiver. |
| LIVE-01/02 | [Session lifecycle](../Scripts/live_session.gd), [in-page status and consent](../Scripts/live_waiting_page.gd), and [strict wire validation](../Scripts/live_packet.gd). | Confirm packet sample, transport size, port, and source identification with avionics. No TCP fallback is exposed. |
| LIVE-03/04 | [To Live](../Scripts/playback_controller.gd), [status and freshness](../Scripts/visualizer_dashboard.gd), and [ordered archive](../Scripts/telemetry_archive.gd). | Default cadence assumptions are for integration. Rejection counters are not network loss counters. |
| UI-01–05 | Live entry and controls, gated Monte Carlo panel, honest missing-data display, graph pop-outs, and CSV/PDF flows. | Detached camera windows and animation/standalone graphics export remain outside this pass. |
| VIS-01–03 | [Signed pose and ground alert](../Scripts/flight_world.gd), [terrain fade](../Scripts/environment_terrain.gd), and [measured overlays](../Scripts/rocket_visual.gd). | Profile CP lookup, calibrated actuator limits, an independent body-frame graphic, slosh, and real per-fan RCS have no confirmed inputs here. |
| VIS-04 | Reported estimated-position marker and availability of the six covariance fields for graphs/export. | The ellipsoid is unavailable until confidence and datum are confirmed. Vehicle-specific tolerance bands and alerts await defined profile limits. |
| VIS-05/06 | [Landing setup](../Scripts/landing_setup_dialog.gd), terrain-aware guides, run cloud, endpoint markers, and Focus. | Confirmed touchdown and campaign pass/fail display still need a defined outcome signal and summary wiring. |
| CFG-01–04 | [Live Connection settings](../Scripts/live_connection_settings.gd) save the listener and archive defaults. Existing Appearance and GLB profiles are retained. | Display Defaults, Default Location, and Constants remain placeholders. Profiles still do not change vehicle physics. |
| EXP-01–03 | [Active-harness export](../exportHopperVisualizer.m) for verified channels, named and compatibility profiles, and campaign outcomes summary. | Navigation/covariance and per-fan signals are not inferred from unrelated buses. Add them only after confirming source, reference point, and units. |
| TRACE-01–03 | Directive IDs at the implementations and [Godot](../Tests/live_directives.gd) and [MATLAB](../Tests/test_exportHopperVisualizer.m) checks. | A live trial with the actual avionics sender and a physical second-monitor check are still needed for release sign-off. |

## Verification

- **Godot 4.7.2:** [live directives suite](../Tests/live_directives.gd) passed with real localhost UDP sockets. It covers loading saved connection settings, bind errors and cancellation on the status page, malformed, duplicate, out-of-order and wrong-sender packets, approval, stale status, To Live, missing fields, signed altitude, expired review, and archive write failure/retry without duplicated rows. It also opens the outputs of the current MATLAB harness.
- **CSV replay sender:** [loopback test](../Tests/csv_udp_sender_test.gd) verifies the CLI against the same live receiver, including real-time and 2× pacing, multi-run selection, duplicate timestamps, missing values, and the bundled legacy CSV.
- **Replay regression:** [smoke suite](../Tests/smoke.gd) passed headlessly and with rendering at 1280×720 and 1920×1080. Checked the fixed workspace and camera layout, graph collapse and native pop-out creation, PDF, profiles, synthetic elevation terrain, and landing setup. The bundled 27,462-row recording still reaches 52.43 m.
- **MATLAB R2026b Update 1:** [exporter unit check](../Tests/test_exportHopperVisualizer.m) and [active-harness check](../Tests/verify_hopper_harness_export.m) passed. The fresh simulation produced 28,370 readings over 28.369 s, a 52.026 m peak, and an upright launch (nose/up dot product 1.00000). Both CSV profiles were re-imported in Godot. The named file contained total mass, body rates, and achieved TVC in addition to the position and quaternion channels.

```sh
godot --headless --path . --script res://Tests/live_directives.gd
godot --headless --path . --script res://Tests/smoke.gd
godot --headless --path . --script res://Tests/live_directives.gd -- --harness-dir <folder-containing-harness-exports>
```

The most useful next test is one representative UDP capture produced by the actual avionics code, including a pause or sender restart. That will confirm field conventions and allow the stale threshold and packet size to be set from observed traffic.
