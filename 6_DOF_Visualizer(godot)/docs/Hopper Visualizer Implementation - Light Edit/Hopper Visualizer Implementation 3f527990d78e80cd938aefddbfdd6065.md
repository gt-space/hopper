# Hopper Visualizer Implementation

Draft 1.2 · December 4, 2026

## Guiding Goals

The main goals of the project are as follows:

- Allow mission control to *see* the vehicle during flight and testing.
- Create a realistic 3D rendered environment for the viewing of CSV files during testing.

## Program Requirements

These are functions that the program must be able to complete to successfully accomplish our goals. A checked item is working in the current visualizer. Some unchecked items have a partial implementation or demonstration. The status is listed in the [Implementation Crosswalk](#implementation-crosswalk).

- [x] Visualizer must animate the rocket's position & orientation as it goes through the 3D trajectory.
- [x] Visualizer must animate a trace of the 3D trajectory.
- [ ] Visualizer must show the CG & CP location & a vertical line with thrust. CG and an engine-axis thrust indicator are already shown. The current CP is a demonstration.
- [ ] Visualizer must show the oxidizer and fuel fill levels. The current visuals show mass relative to the first recorded sample, not measured volume fill.
- [ ] Visualizer should show an approximation of slosh (fill levels changing). This is later work.
- [ ] Visualizer must show the magnitude and direction of the forces and moments on the rocket with the option of breaking them down into thrust, drag, slosh, etc.
- [x] Visualizer must show the magnitude and direction of the velocity when the velocity vector is available.
- [ ] Visualizer should show the TVC, throttle, and RCS saturating.
- [ ] Visualizer must show the direction and magnitude of RCS. The current effect is a demonstration, not a per-fan measurement.
- [x] Visualizer must support a fly-by view, a mouse view with adjustable azimuth & elevation, and a bottom landing view, along with appropriate camera smoothing. The landing view is fixed to the vehicle.
- [x] Visualizer must show the ground and sky.
- [ ] Visualizer should show a pre-set safe landing ellipse. The current ellipse is a demonstration, not a configured safety boundary.
- [x] Visualizer must show the target landing position. The demo uses the launch site as the default target.
- [x] Visualizer should have "realistic" lighting in the stylized environment.
- [x] Visualizer should show the projection of the rocket.
- [x] Visualizer must support pausing, stepping, and changing the animation speed from 0.25× to 2×, with faster options also available. At 1×, the animation follows the recording's elapsed time.
- [x] Visualizer should use an approximate CAD model of the vehicle that is appropriately scaled. Custom GLB profiles can adjust scale and rotation.
- [ ] Visualizer must show animated graphs and values of overall mass, ox mass, fuel mass, thrust, TWR, positions, velocities, attitude, body rates, TVC angles, and RCS torques. Graphs already work for the channels the current reader supports.
- [ ] Visualizer must be able to show a covariance ellipsoid. The current ellipsoid is a demonstration.
- [ ] Visualizer must show a body-frame graphic of the CG location and ox & fuel fill levels.
- [ ] ~~Visualizer must show an animation of the fluid system showcasing valve states, pressures, mass flow rates, and temperatures.~~ (Descoped in favor of the main Hopper GUI.)
- [ ] Visualizer must support exporting all animations, plots, and graphics. Graph-only PDF and data CSV exports already work. Animations and standalone graphics export are later work.
- [x] Visualizer must support showing a reference trajectory.
- [ ] Visualizer should have a HUD showing the vehicle's state and control inputs at a given time. The compact HUD already shows basic flight measurements.
- [ ] Visualizer must be able to show a trajectory cloud and landing points from Monte Carlo results. Use timestamp resets to split the flights. A landing point still needs an agreed touchdown or outcome signal.
- [ ] Visualizer should support Hopper and CTV profiles with the controls and data available to each vehicle. A separate mode switch is deferred.
- [ ] Visualizer must be able to input real-time data from the vehicle avionics. The first release requires UDP JSON. The current development receiver uses TCP CSV.
- [ ] Visualizer must show estimated position versus actual position when both are available in the same frame.
- [ ] Visualizer must alert the operator when the vehicle is reporting negative altitude and make the ground translucent so the vehicle can be seen clipping into it at the recorded position.
- [ ] The 6 DOF sizer must export the named CSV fields that the visualizer expects. Missing optional fields should turn off only the features that depend on them.

#### Would be nice

- [ ] GPS selector to import real terrain and street data into the visualizer for scale and surrounding context. GPS elevation terrain is already available. Street data is not.

## Implementation Overview

This is the method by which each of the requirements will be satisfied. The exact steps and architecture are documented below.

### Dev Requirements

This is what you need to get up and running and continue development of this project.

- Godot. The project declares the Godot 4.7 feature set. The current smoke suite was verified with Godot 4.6.2.
- GitHub command line or [Desktop](https://desktop.github.com/download/) (we prefer Desktop).
- Another monitor to test multi-window functionality.
- An AI coding tool, unless you really enjoy typing. We have used ChatGPT Sol for implementation while designing the high-level architecture here and in chats. This Notion page serves as the project home for designing the architecture and keeping AI tools consistent.
- The [Hopper directory of the GT Space repo](https://github.com/gt-space/hopper).
- For export development, open `sims/hopper_6dof_sizer/HopperSim.prj` in the MATLAB release listed in `TEAM_RELEASE`, currently R2026b.

### How to Use

To use the tool normally, it should be bundled as an executable. To open it in Godot, first clone the Hopper repo via GitHub Desktop or the command line.

Next open the Godot executable and select **Import**.

![Godot Project Manager import control](a28a6992-d461-47dd-a008-1d1131ab899a.png)

Then navigate to `6_DOF_Visualizer(godot)`, open the `project.godot` file, and press **Import** when the dialog opens.

![Selecting the Hopper project file](image.png)

This should open up the project and you should be set. Press the Play button in the top right to run the project. Choose **Load Mission** from the Main Menu, then use **Load CSV** in the bottom bar if you want to open another flight.

![Godot editor Play button](image%201.png)

### Overall Architecture

In order to design the final system, we need to first define the expected inputs and outputs of the system and the high-level conversion between the two.

#### Inputs

- Manual control inputs to interact with the GUI using mouse controls and keyboard shortcuts.
- A CSV file with a labeled column for each type of data and a row for each time step.
- An uploaded target trajectory, expected as a CSV containing a list of 3D points with respect to the starting point of the rocket in meters.
- An uploaded Monte Carlo CSV that contains multiple flights in flight data format. The timestamp returning to zero after a positive timestamp indicates a new flight.
- Manual completion of a vehicle profile to give the parameters for different vehicles.
- UDP datagrams that provide real-time telemetry data. Each packet contains one JSON sample with the same field names as the uploaded CSV file.

#### Outputs

- A rendered 3D environment that visualizes the incoming data and declared parameters, such as the covariance ellipsoid when the required data is available.
- An updated GUI containing important information, with the cameras and HUD following the same playhead.
- 2D graphs displaying the input data, with a graph-only PDF export.

#### System

- A table to store current flight data and Monte Carlo results. The file reader and live receiver validate data before adding it. Playback, graphs, and exports read from the same store.
- A 3D rendered environment and controls for manipulation.
- An archive for storage of data from longer tests.
- Settings for input parameters and a vehicle profile for vehicle-specific parameters.

#### Flowchart

```mermaid
graph TD
  A[Manual Control]
  B[Uploaded CSV]
  F[UDP JSON]
  C[Uploaded Trajectory]
  D[Monte Carlo Results]
  E[Vehicle Profile]
  G[Rendered 3D Environment]
  H[Graphs]
  J[Flight Table]
  L[Archive]
  M[Settings Menu]

  A --> G
  B --> J
  C --> G
  D --> J
  E --> G
  F --> J
  J --> G
  J --> L
  L -. CSV import .-> B
  J --> H
  M --> G
```

## Page Design

### UI Design

This section shows the design of each page of the UI, with the main elements receiving additional detail.

### Main Menu

#### Design

**UI-01 — Main Menu.** The Main Menu will allow you to start a Live Session or visualize a provided CSV. This menu will also allow you to access the Settings page and Vehicle Selector, as well as quit the program. This page is the one that loads when the program starts. Live Session is planned for the UDP JSON release.

The background is a slowly moving panorama of space. The screen contains five buttons that correspond to the actions above. The buttons use the same default color scheme as the rest of the program, starting light blue and changing to navy blue on hover. Four of the buttons are lined up in the middle of the screen in an inverse T. Quit is the top button, Settings is next, and below Settings the Live Session and Load Mission buttons are side by side.

In the bottom right, the currently selected craft's 3D model rotates above a button that says **Choose Vehicle**. Each vehicle profile is stored between sessions in its own folder, which contains a 3D model and the parameters associated with that craft. There must always be a vehicle selected. If one has not been chosen or cannot be loaded, **Hopper — Default Vehicle** is loaded on startup. The preview is separate from the flight world so the simulation does not run behind the menu.

#### Concept Art

![Main Menu concept art](1000023766.jpg)

### Visualization Page

The visualization page will be the most complicated page, as it will fulfill the purpose of the program. It can be reached by clicking the **Load Mission** or, once integrated, **Live Session** buttons on the Main Menu. Load Mission opens this page right away with a default flight on a fresh start. If a flight is already loaded, it restarts from its first timestamp. The user can choose to load their own data via **Load CSV** in the bottom bar.

If the Live Session button is pressed, a dialog will appear with the port and local listening address. It will wait for valid data to be received, then load the Visualization page. If the dialog is closed, it will close the listener and stay on the Main Menu without replacing loaded data. Once the Visualization page is reached, it changes based on whether it is in Load or Live mode. The default color scheme is the same light blue and navy as before.

In Load mode, the plan is to import a CSV file that contains one or more flights. If more than one flight is imported, the Monte Carlo controls are shown. These allow you to toggle between the different flights that are loaded. If **Focus** is unpressed, it sets the origin to the launch site for Mouse Camera and disables Fly-by and Engine Landing. If it is pressed, those views are available and Mouse Camera follows the position of the currently selected flight. In Live mode, Monte Carlo controls will be hidden and playback gains a **To Live** button, which resets the playhead to the most recent data, starts the visualization playing if paused, and sets the speed back to 1×.

**UI-02 — Flight workspace.** There is one navigation bar along the top of the screen with **Menu**, **Forces**, **Reference**, **Animations**, and **Export**. Menu leads to the Main Menu, and the drop-downs control what visual elements are displayed. Forces controls whether the force, thrust, drag, and other arrows are displayed as their data becomes available. Reference controls reference geometry like trajectories, the projection on the ground plane, and the landing ellipse. Animations will control animated elements like TVC and RCS once those are integrated. Unfinished controls are shown as disabled.

The playback section on the left of the bottom bar includes step, play/pause, a scrubbing slider, playback speed, and Loop. It also has the data controls and a disabled **To Live** control for CSV replay. In the center are the viewport controls, and on the right are the Monte Carlo controls. The camera workspace fits between the two bars. Neither bar overlaps the camera views, and the panels are not draggable. Keep the layout legible at 1280×720 and 1920×1080.

**UI-03 — Camera selection.** The viewport controls allow the user to enable the various camera views, which include Mouse Camera, Fly-by, and Engine Landing. All three start selected and turn dark when enabled. With one view, it fills the workspace. Two views appear side by side. With three, the most recently enabled view is large on the left and the other two stack on the right. At least one view must remain visible. Hold the right mouse button over Mouse Camera to adjust azimuth and elevation. Fly-by and Mouse Camera are smoothed. Engine Landing follows the vehicle's full movement and rotation immediately. Hide the vehicle from that camera so it can see below the engine. Opening cameras in another window remains a separate feature.

**UI-04 — Graphs and HUD.** The Graphs tab pulls out the graphs menu from the right edge and resizes the camera workspace without covering it. This allows the user to view the available data in graph form at the same playhead as the cameras. Show recorded time and units on the axes, and show the nearest recorded time and value on hover. Keep the extrema when reducing the number of plotted points. Move a contracted graph under **Collapsed** and return it to its original position when expanded. A graph can be opened in its own resizable window with the collapse control hidden.

The graphs should also have bounds that allow the user to see when a value has exceeded a preset tolerance as set by the vehicle specifications. If a value crosses that tolerance, a notification should alert the user, even if the Graphs tab is hidden. The small, translucent HUD inside the top left of the camera workspace shows the time, position, altitude, speed, thrust, and available fuel and ox mass. Add other measurements when their data is available.

**UI-05 — Exports.** The **Export** button opens the graph PDF export flow. Export all the graphs as a PDF, with the graph name, units, more increments along the axes, and the minimum and maximum inside each plot. Plot the values against elapsed time. The PDF contains only the graphs, not the Menu or Export page. **Export CSV** saves the loaded data separately. Animation and standalone graphics exports are later work.

#### Concept Art

![Visualization page concept art](1000023767.jpg)

### Settings Page

**CFG-01 — Appearance and application settings.** The Settings page should allow for changing settings that are not vehicle-specific. Vehicle-specific settings are loaded with the data from the currently selected vehicle. The Settings page includes colors for supported visualizer overlays, as well as a base color and a highlight color applied to the whole UI. The base color is navy and the highlight is light blue. They should remain the defaults. Changes apply immediately without changing the layout and are restored on startup from `user://settings.cfg`. The main scene owns these settings.

There should be tabs to change the default location and what is rendered by default. There should also be a tab for any other numerical constants that are not given by the rocket's parameters. Keep **Display Defaults**, **Default Location**, and **Constants** as placeholders until their settings are wired. Default Location will hold starting coordinates and terrain size, not the temporary terrain key. There should be room to add more settings to each tab and add new tabs. Base the design on Minecraft Java Edition's Settings menu, but continue the space theme. If this design document specifies a general value as a setting, it should appear here once implemented.

### Vehicle Selector Page

**CFG-02 — Vehicle selector.** The Vehicle Selector page allows the 3D representation of the rocket and rocket-based parameters to be changed. The UI looks like a carousel where you can choose the rocket you want. The top half of the screen is the carousel. The rocket currently being viewed is larger and rotates in the middle, with the other rockets to the left and right. The rockets are sorted by creation time and can be moved between by pressing the left and right buttons. Show the name of the rocket being viewed and let the user edit it in the form. Give the carousel the same space theme as the Main Menu and keep the background inside the preview.

Below the carousel is a form centered on the screen where parameters can be entered. At the top of this form are three buttons: **Create**, **Select**, and **Save**. The center button reads **Select** when the current rocket is not selected and **Selected** when it is. Pressing Select changes the currently selected rocket. The button changes from light to dark upon selection, and the rocket model spins faster for a moment. The **Exit** button in the top left returns to the Main Menu.

**CFG-03 — Vehicle profiles and model import.** Upon pressing Create, it immediately asks for a 3D file. We use SolidWorks for our CAD, so the selector accepts a self-contained `.glb` file. Importing creates a new folder for the rocket with a unique ID and fills in default parameters. Take the initial name from the file and the dimensions from the corrected mesh bounds where possible. After the import succeeds, the new rocket is selected. The rocket can then be edited and saved. Save updates the profile file with the parameters in the form without changing which vehicle is selected.

Save `model.glb` and `profile.json` in `user://vehicles/<profile-id>/`. Save the name, creation time, height, width, and length, the offsets for RCS and TVC from the center of the rocket, and model scale and rotation. The dimensions and offsets are stored now for future use by the corresponding visuals. If a file is invalid or a write fails, keep the previous selection and show a status message. If the selected profile cannot be loaded at startup, use the built-in Hopper. Center the preview around the corrected mesh and keep a stable pivot and ground datum in the visualizer. Selecting another vehicle changes what we see, not which vehicle MATLAB simulates.

**CFG-04 — Vehicle-specific inputs.** The parameters for each rocket are a work in progress. Keep vehicle-specific items like display limits, body datums, CP, nominal fills, and actuator mounts with the vehicle profile when those features are implemented. Give CTV the channels and overlays that apply to it, including battery state when available. Keep general appearance, archive location, and live listener preferences in application settings.

#### Concept Art

![Vehicle Selector concept art](1000023770.jpg)

## Technical Description

### Overview

This section focuses on the technical implementation of each block in the overview flowchart. All ways of loading flight data should go through the same table. The GUI reads that data to update the graphs and the 3D view.

```mermaid
graph TD
  A[Manual Control]
  B[Uploaded CSV]
  F[UDP JSON]
  C[Uploaded Trajectory]
  D[Monte Carlo Results]
  E[Vehicle Profile]
  G[Rendered 3D Environment]
  H[Graphs]
  J[Flight Table]
  L[Archive]
  M[Settings Menu]
  N[GUI]

  A --> G
  B --> J
  C --> G
  D --> J
  E --> G
  F --> J
  J --> G
  J --> L
  L -. CSV import .-> B
  J --> H
  M --> G
  H --> N
  G --> N
```

### Table Input

All of the inputs below can update the table, which is how flight data is made available to the user. The sections below list what the visualizer needs from each input.

#### What Each Visualizer Requirement Needs

- Position & orientation need a position vector from the launch pad and an attitude quaternion with a defined body-to-world convention.
- The CG & CP locations need XYZ positions in a shared body frame. The thrust indicator needs thrust magnitude and a direction, or an explicitly labeled nominal engine axis.
- Oxidizer and fuel fill levels need volume fill or a documented conversion from measured mass. CTV needs battery percentage and voltage when available.
- To show an approximation of slosh (fill levels changing), first agree on what data an operator would want. This is later work.
- To show the magnitude and direction of velocity, use the velocity vector.
- To show TVC, throttle, and RCS saturating, use the applicable minimum and maximum angle, throttle percentages, and RCS thrust limits with the reported values.
- To show the direction and magnitude of RCS, use the reported thrust from each fan and its configured body direction.
- The pre-set safe landing ellipse, target landing position, and reference trajectory are set before flight.
- Animated graphs of mass, thrust, TWR, position, velocity, attitude, body rates, TVC angles, and RCS torques need the corresponding reported or modeled channels. Use total vehicle mass for TWR, not the sum of fuel and ox mass.
- The covariance ellipsoid needs a position estimate and its position covariance. Estimated position versus actual position also needs the actual position in the same frame and at the same reference point.
- The body-frame graphic needs CG position and fuel and ox fill levels.
- The HUD should show the vehicle's state and the control inputs that are important at a given time without creating visual clutter.
- The trajectory cloud and landing points come from Monte Carlo simulation results. A run ending is not by itself a confirmed landing.
- Hopper and CTV use their respective vehicle parameters and whatever data is available to each.
- Real-time avionics data should arrive over UDP JSON with the same field names as the CSV.

**DATA-01 — Shared field names.** MATLAB exports and UDP JSON samples use the same field names, units, and signs. The export adapter maps Simulink signal names to the names below. Position uses meters relative to the declared launch datum. Time is elapsed seconds within one flight. The first row of every new CSV labels what data each column is carrying.

#### Primary sample fields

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

#### Additional sample fields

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

**DATA-03 — Availability and validity.** The reader should perform enough basic validation to make sure the program does not crash when attempting to use the incoming data. Check row shape, types, and finite values for both file and live input. Each accepted sample needs a usable time and at least one valid measurement or complete group of measurements. If the data results in strange behavior such as thrust being negative or the rocket going under the ground plane, this should be allowed so that users can see the issues in full. See VIS-02 for the negative-altitude display.

A usable 3D pose needs all three position components and a finite, nonzero quaternion. Normalize usable quaternions for rendering. If table columns are missing, the program should **not** throw an error. Disable the visualization tools that require that data and show which measurements are **Unavailable**. A dataset with time and other useful channels can still show graphs when pose is unavailable. Do not turn a missing position, attitude, or other channel into a reported zero. Hold the latest valid pose only when it is clearly labeled stale.

**DATA-04 — Compatibility import.** Support the existing positional 18-field format, including the blank header in the bundled fixture. Retain 17-field Euler import for known recordings with confirmed order and units. New exports use the quaternion format. The compatibility header has this exact order.

```text
time,north,east,up,thrust,q0,q1,q2,q3,fuel_mass,ox_mass,control,cg_x,cg_y,cg_z,vn,ve,vd
```

The named v1 reader resolves fields by header name regardless of column order. Report a duplicate known header as an import error. Summarize unrecognized headers, rejected rows, and missing groups in the import result. If the file contains no usable samples, retain the current flight. Validate a replacement before publishing it to the display.

### CSV File and Monte Carlo

All data needed for a simulation replay should come in a CSV file output from the 6 DOF sim, with the first row labeling what data each column is carrying. The labels should be descriptive and **match the labels created by the 6 DOF sizer program in MATLAB**. Use the shared names in DATA-01. The old export script targets a different harness. Use a separate MATLAB script for the active model, as described in [MATLAB Export](#matlab-export).

**DATA-05 — Flight boundaries.** Since we only run Monte Carlo in the 6 DOF sizer, Monte Carlo results will only be input via CSV. To tell the difference between a single run and a Monte Carlo run, look for whether the time column ever goes back to exactly zero after a positive timestamp. That is the only separator. It indicates that the previous run is over and a new run has started. The importer assigns run numbers in file order. It hides the Monte Carlo controls for one run and shows them for multiple runs.

Within a run, time must not go backward. An initial zero or repeated zero at the start stays in the same run. A decrease to a value other than zero is an import error that identifies the row. If several samples share a timestamp, use the last one at that instant in continuous playback.

**Acceptance.** Use `[0, 0.5, 1.0, 0, 0.2, 0.8]` to verify two runs. Use `[0, 0.5, 0.2]` to verify the error path. An input containing a missing fuel column still shows valid position and speed, with fuel unavailable.

**VIS-06 — Monte Carlo presentation.** Show a trajectory cloud and landing points from the Monte Carlo results when the data supports them. Distinguish a run endpoint from a confirmed landing. If Focus is unpressed, set the Mouse Camera origin to the launch site, show the cloud, and disable Fly-by and Engine Landing. If Focus is pressed, enable those views and set the Mouse Camera origin to the currently selected flight. Use the arrows to toggle between the different flights in file order and restart playback for the newly selected flight. Label run status separately from requirements. Runs with no usable samples can appear in the campaign summary.

### Telemetry Input

**LIVE-01 — V1 UDP JSON.** Telemetry will send data as a JSON message that uses the same labeling convention as the CSV files. Each UDP packet will contain the equivalent of one row of the CSV file as one UTF-8 JSON object. Parse it and pass it to the table's read/write interface. Use JSON numbers for measurements. An optional value that is not available can be left out or sent as `null`. Count and reject empty, malformed, oversized, or nonmatching packets. The example below uses `schema_version: 1` as a proposed version marker. Confirm the envelope and size limit with avionics.

A typical telemetry packet should look something like this:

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

**LIVE-02 — Start and stop.** When Live Session is selected, it should stand by for UDP data on the port specified in Settings or on the default port. Show the listening interface and port in the waiting dialog. Start a session once the first valid expected packet arrives and the operator has approved replacing any loaded flight. A malformed packet leaves the app waiting. If the operator cancels or the port cannot be opened, close the listener and keep the loaded flight. Treat the source clock as session-relative. Start a new session if the sender restarts. Reject and count packets at or before the newest accepted timestamp, even if the operator is scrubbing back through the data. Confirm any sequence number or source identifier with avionics.

**LIVE-03 — Follow and inspect.** The scrubber should update to the latest received data by default. You should be able to pause or move backward in the timeline without stopping the receiver or archive, then press **To Live** to return to the latest frame that has been received. To Live also resumes playback and sets the speed back to 1×. Show the data source and how recently a sample arrived so the operator can tell when data has stopped arriving. Set the stale threshold from the agreed send rate. The existing TCP CSV listener is a development baseline, not the v1 protocol.

**Acceptance.** Cancel waiting with a replay loaded, then reopen and send invalid and valid datagrams. Verify the replay is retained until an authorized switch. Pause receiving display, let a new sample arrive, then press To Live. Confirm one archive includes every trimmed sample in order. Verify an empty or pending receiver has a useful visible state.

### Table RW Function

**STORE-01 — Data ownership.** The table's read/write interface makes sure that access to the database is controlled to keep the code cleaner. Any process that needs to access the central database should go through this interface. It should be able to replace the table from a validated CSV, append individual rows from live data, select a run, and export the data. Readers use named queries for samples, series, and limits. The flight store is owned by the scene. Page controllers present dialogs and status messages.

**STORE-02 — Replace and archive.** When data in the table is going to be overwritten, show a prompt that lets the user **Export CSV**, **Replace**, or **Cancel**. If they choose to keep a copy, finish the export before confirming the replacement. If the new data is invalid, the export fails, the port cannot be opened, or the user cancels, keep the previous flight. Save archives with their header and source order in a unique file for each capture. Show an error if storage fails and retain unarchived samples in memory if they cannot be written.

### The Table

The table should be a relatively simple structure that stores the value of each parameter at each timestamp for each run. One axis is time, one is the type of data, and one is the run number to allow for Monte Carlo functionality. Store a separate series for each run so runs can have different lengths and time ranges.

### Archive

If the user presses the archive button on the GUI, or saves via the prompt in the Table RW flow, save a CSV of the data in the table. The path to the Archives folder should be a setting. Until that setting is wired, use the app's local user data directory.

**LIVE-04 — History.** Keep a bounded recent history for longer tests, with the current 1,000-sample limit as the initial default. Append older samples to the capture archive in order. Let the user know when a point is no longer in the displayed history. The archived data should still be available for review through CSV import.

### GUI

#### Graphs

Graphs should query their respective table column using the read/write interface and display it on the GUI as specified in the [Visualization Page](#visualization-page) design. The CSV and PDF should keep the recorded values, including unusual ones. Report missing measurements, and disable the graphs and overlays that depend on them.

#### Live Visualization

When Live data is received and accepted, open the visualization GUI as normal, but with the scrubber updating to the latest received data. The receiver continues to update the table and archive while the operator reviews an earlier point. The **To Live** button returns playback to the newest sample as described in LIVE-03.

### Playback and Flight Presentation

**PLAY-01 — Playback clock.** Start replay at the first timestamp. At 1× a flight lasts its elapsed recording time, including irregular sample intervals. Provide pause, single-sample forward and back steps, scrubbing, and speed choices of 0.25×, 0.5×, 1×, 1.5×, 2×, 4×, and 8×. At higher speeds, choose the samples around the current playhead directly. Interpolate continuous display position and values and use shortest-path quaternion interpolation for attitude. Never interpolate across a run boundary or across an unavailable pose. Discrete state and command changes hold their last valid value until the next sample.

**PLAY-02 — Loop and page transitions.** Hold the last frame for five seconds of elapsed wall time when Loop is enabled, then restart the current run. Opening Main Menu parks and rewinds replay and stops the live receiver. Opening the export workspace pauses replay. When returning, restore the preceding play or pause state.

**VIS-01 — Pose and paths.** Display the vehicle at its recorded location and attitude and show the trajectory of the active flight. Give the ground projection a thin red default trace and a glowing marker beneath the current position. Use terrain height for the projection and landing markers. Render the selected terrain at meter scale. Draw the model at its corrected profile scale and retain its body-pivot alignment as profiles change.

**VIS-02 — Negative altitude.** When the vehicle is reporting negative altitude (`up < 0` relative to launch), display an alert and show the signed altitude in the HUD. Display the vehicle clipping into the ground and make the ground translucent so the vehicle remains visible. Render the vehicle and its path at their reported heights. Keep the grid and overlays legible, and restore the ground to its normal opacity when the displayed altitude is zero or positive. Show the alert once when the displayed vehicle enters the condition, including when the first displayed sample is negative. Keep an indicator visible for as long as the condition holds. A reference path or terrain change alone does not trigger the alert. Raw samples and exported plots keep the recorded values.

**Acceptance.** A replay through `0.2, 0, -0.1, -0.2, 0` m produces one entry alert, visibly shows the rocket beneath the launch plane through translucent ground, and restores the ground at the final zero. Scrubbing directly to either side of the boundary updates the presentation. The CSV and graph still show both negative readings.

**VIS-03 — Vehicle overlays.** Show CG and CP in the same declared body frame, using profile CP only when its modeled source is known. Show the velocity vector in world coordinates and thrust with available direction and magnitude. Mark the nominal engine-axis arrow as such when it uses scalar thrust alone. Show fuel and oxidizer values, and label a mass fraction relative to a reference load as such. Use volume fill only when supported by recorded data or a documented conversion. Compute TWR as `thrust / (total_mass × 9.80665 m/s²)` when total mass is positive and available. Keep requested, achieved, and profile limits distinct in displays of TVC, throttle, RCS, and other force and moment components. A demonstrative effect is labeled as a demo and excluded from the live operator view.

**VIS-04 — Uncertainty and limits.** Draw truth and estimated position only when each is available in a shared frame and reference point. Center a position covariance ellipsoid on its associated estimate. Transform the NED covariance into Godot coordinates and use its principal axes. Label the confidence level. Hide the ellipsoid and show Unavailable when the estimate, covariance, frame, or confidence is undefined. Show graph tolerance bands from a matching vehicle profile and notify the operator of a crossing even when the graph drawer is closed. Keep these advisory limits separate from measurement validity and from simulator pass/fail limits.

**VIS-05 — Reference and terrain.** Load reference trajectories from separate, ordered `north,east,up` waypoints in meters relative to launch. Preserve support for extracting reference positions from a legacy telemetry CSV. Reference files leave the selected flight and playback state in place. Define landing target and ellipse as mission setup geometry with an explicit location, positive semi-axes, and bearing. Use the launch point when labeled as the default target. Clearly label any example ellipse. Provide a flat 300 m offline range with a 25 m grid, stylized lighting, peripheral props, and clouds near 100 m. Optional GPS terrain uses a session-key OpenTopography request for a 1, 2, or 5 km square area. Sample the elevation relative to launch, drape the 50 m grid and markers on the mesh, and provide Restore Test Range. Request failure leaves a usable offline range and a status message. Treat terrain as visual context and keep credentials out of storage and reports.

### MATLAB Export

**EXP-01 — One exporter for the active harness.** Add a separate MATLAB post-processor for the output of `sim(buildSimInput(...))` from `models/hopper_6dof.slx`. The exporter takes a completed run and, when enabled, the corresponding named bus log. Keep the existing sizer workspace outputs available to its analysis tools. Resolve public field names with the [MATLAB signal map](#matlab-signal-map). Use current model wiring and an upright pose check to determine coordinate conventions.

**EXP-02 — Select a clock and align data.** Base each recording on the position or pose log's own time axis. Join all channels by their individual times. Convert dimensions and frame signs at export. Directly copy samples when their times align. Use continuous interpolation for quantities with continuous meaning, shortest-path interpolation for attitude, and previous-value holds for discrete state and commands. Limit resampling to each signal's coverage. Preserve unavailable values, endpoints, and important discontinuities. Avoid assuming that channels and `tout` have the same sample counts.

**EXP-03 — Output profiles.** Provide a compatibility CSV with the exact DATA-04 header for the current importer. Produce a named-field CSV for the v1 backend with required time, usable pose if available, and supported optional channels. Use a separate output file for each profile so a richer file is never mistaken for a positional legacy recording. For a v1 Monte Carlo file, append completed usable histories in campaign order and rebase each run's first time to zero. Keep one header. A run must reach a positive time to serve as a distinct run in a reset-only file. A separate summary maps campaign numbers to exported run order and lists failed or non-replayable runs. Use separate compatibility files per replayable run when testing with the current Godot importer.

**Acceptance.** Export an upright and then airborne example from the active harness. Confirm `up = -out.z.Data` at matching times and an upright nose at launch. On a run with body rates, mass, and TVC telemetry, validate their names, units, and sample times before testing the graphs. Verify two variable-length runs round-trip through the reset-only parser after it is implemented.

#### MATLAB Signal Map

Use the active top-level model at `sims/hopper_6dof_sizer/models/hopper_6dof.slx`. Its `Logging` subsystem keeps simple `SimulationOutput` workspace timeseries and can save six named buses to `logsout`. The workspace properties and the signal-dump property are distinct sources. The local `docs/USER_GUIDE.md:73` and `:179` describe them. [MathWorks SimulationOutput reference](https://www.mathworks.com/help/simulink/slref/simulink.simulationoutput.html)

| Visualizer data | Preferred active source | Export details |
| --- | --- | --- |
| Time and base-position channels | `out.x.Time`, `out.x.Data`, `out.y.Data`, `out.z.Data` | Use `north=x`, `east=y`, `up=-z` with each series aligned in time. Keep the sizer's base-reference datum. The active `Vehicle_Dynamics` block applies the upright CG-to-base correction before the workspace position taps. `src/sensors/sim_pos_offset.m:1` documents that convention. Some prose calls `z` altitude. The model taps and `src/monte_carlo/mc_main.m:115` and `tests/sim/NominalFlightTest.m:83` establish the down-positive sign. |
| Quaternion | `logsout.get('dyn_bus').Values.quat` | Four scalar-first components from 6DOF Quaternion output port 4. Spot-check with `dyn_bus.dcm_be` from port 5. The sizer uses an NED-to-body passive matrix. Godot's active basis for the same components maps body to NED. Apply no extra conjugation when that matrix check agrees. |
| NED velocity | `out.velocity` or `dyn_bus.vel_ned` | Export columns 1–3 as `vn,ve,vd`. Keep downward velocity positive. The harness describes this as CG velocity. |
| Legacy `control` | `out.u` for compatibility only | In the saved active model, the `u` tap is `Demux3` port 1, fed by the same NED velocity output as `vel_ned`. In the bundled fixture `control` equals `vn` on all 27,462 rows. Exclude this legacy alias from actuator indicators. |
| Thrust and propellant | `out.thrust`, `out.fuel_mass`, `out.ox_mass`, or `prop_bus.thrust/fu_mass/ox_mass` | Keep engine thrust in N and masses in kg. Use command and request channels separately when present. |
| Body CG and optional CP | `out.cg` or `prop_bus.cg`. `prop_bus.cg_slosh` for the explicitly selected slosh-adjusted quantity. Profile CP from `vehicleConfig(...).aero.cp_x` for the chosen vehicle. | Flatten CG to three body components in meters. Use the documented base datum. Record the CP model source in profile metadata. The Hopper config has a CP scalar and CTV marks its CP as an assumption. There is no time-varying CP in the published bus list. |
| Total mass and rates | `prop_bus.mass` and `dyn_bus.w_body` | Export total mass, and three body rates in rad/s. `mc_main.m:150` labels a propellant sum `tot_mass`. It supplies fuel plus oxidizer only and cannot be the TWR denominator. |
| TVC and thrust demand | `act_bus.tvc_pitch`, `act_bus.tvc_yaw`, `act_bus.thrust_cmd`, `act_bus.thrust_req` | Achieved TVC in radians and two demand stages in N. `gnc_bus.u_cmd` carries separate command components. `src/analysis/tvc/tvcLoopCampaign.m:141` reads achieved angles and commands separately. A normalized throttle percentage needs an explicitly identified signal or a documented variant-specific mapping. |
| Aggregate forces and moments | `act_bus.force`, `act_bus.moment`, `env_bus.wind_force`, `env_bus.wind_moment` | Export these as labeled body vectors. The actuation interface exposes aggregate force and moment. Current fan-related outputs do not provide a verified per-fan thrust channel in the main log. Reserve per-fan and RCS-specific fields until their source is defined. |
| Estimate and covariance | `nav_estimate` workspace output with the navigation variant enabled. `nav_bus.x_filt` and `nav_bus.p_cov` for the filter state and covariance. | Use `nav_estimate` for the mapped estimate after confirming the selected variant's output. `nav_bus.x_nav` can be truth, such as in shadow mode. The filter position error occupies entries 1–3. Export the six terms of `P(1:3,1:3)` only with a matching estimated position and known covariance datum. The workspace log `nav_P_diag` lacks correlations. |
| Slosh, volume fill, and battery | `dyn_bus.ox_slosh_pos`, `ox_slosh_mass`, `fu_slosh_pos`, `fu_slosh_mass` for modeled slosh state. Dedicated channels for volume fill and battery. | Treat the slug positions and masses as state, with their meaning documented per variant. Keep slosh-force visualization deferred until a separate force channel is confirmed. Keep mass fraction, volume fill, and battery state distinct. The current harness bus list supplies no verified battery voltage, battery percentage, or calibrated fill percentage. |

For a quaternion check, `quat2dcm([w,x,y,z])` and logged `dcm_be` should agree in the Aerospace passive convention. Use the transpose of that matrix for active body-to-NED vector rotation. Check that body +X maps upward at the pad. If reconstructing quaternion components from a valid logged `dcm_be`, Aerospace `dcm2quat(dcm_be)` uses the same passive convention. The sizer's `src/navigation/nav_quat_from_dcm.m:1` documents this pairing. [6DOF Quaternion block](https://www.mathworks.com/help/aeroblks/6dofquaternion.html) · [MathWorks quat2dcm reference](https://www.mathworks.com/help/aerotbx/ug/quat2dcm.html) · [MathWorks dcm2quat reference](https://www.mathworks.com/help/aerotbx/ug/dcm2quat.html)

For uncertainty, `src/navigation/nav_state_to_sim.m:1` describes how the filter's CG-frame estimate maps to the harness's adjusted position. Confirm the center and covariance use a common representation. A deterministic translation changes the mean and leaves covariance unchanged. A change of reference point that depends on uncertain attitude or other states needs an appropriate covariance transformation. For the fixed NED-to-Godot axis change, use `P_world = T P_ned Tᵀ` with the same basis `T` as velocity. Define the ellipsoid's confidence before treating it as an operator cue.

#### Export Workflow

1. **Start with the current simulation entry point.** Open `HopperSim.prj` and call `sim(buildSimInput(...))`. For a development export, select a unique `LOG` file and capture the named buses from the same run. A path under the temporary directory keeps the first test separate from existing results. The saved model lacks the `A`–`D` To Workspace variables used by the old script.

   ```matlab
   % Example acquisition from an open HopperSim project
   logPath = string(tempname) + ".mat";
   V = variantConfig('LOG', logPath);
   out = sim(buildSimInput('hopper_6dof', [], [], V));
   logged = load(logPath, 'logsout');
   dyn = logged.logsout.get('dyn_bus').Values;
   prop = logged.logsout.get('prop_bus').Values;
   ```

2. **Build one time vector per run.** Start from `out.x.Time` for the compatibility output. Each channel carries its own `.Time` and `.Data`. Check sample orientation, including quaternion and matrix dimensions, before flattening. Normalize values to one row per timestamp after matching times. Treat continuous quantities, attitude, and discrete commands with the policies in EXP-02. Use a shared time grid only when needed, and retain the actual final sample. MATLAB timetable synchronization can align the numeric groups with different interpolation rules. [MathWorks timeseries reference](https://www.mathworks.com/help/matlab/ref/timeseries.html) · [MathWorks synchronize reference](https://www.mathworks.com/help/matlab/ref/timetable.synchronize.html)

3. **Write explicit output profiles.** Create a MATLAB table with one scalar column per public field and write its header with `writetable`. Produce the exact 18 columns for current Godot, including the historical `control` field as a legacy scalar. Produce the optional fields in a separate v1 CSV after the named reader exists. If an 18-column input is unavailable, return a compatibility export error with the field name. A v1 file can omit the group. Rebase time where required for run boundaries and preserve the spatial datum, including negative altitude. [MathWorks writetable reference](https://www.mathworks.com/help/matlab/ref/writetable.html)

4. **Capture Monte Carlo data before post-processing drops it.** `runMonteCarlo.m:79` transforms the outputs through `postProcess` and `mc_main`. `R.summary` describes run-level results. `R.results(k).timeseries` has useful positions, velocities, thrust, masses, and Euler angles, with no quaternion or complete bus history. For lossless pose replay, run the exporter on each completed `SimulationOutput` and its available logs before reducing it to the summary, or re-run selected scenarios with logging. Give each logged run a unique file if parallelized. Keep broad bus logging for development or selected runs, since large campaigns already have a memory cost and the covariance log can dominate size. Concatenate replayable CSVs in campaign order with an exact zero at each new run. Keep a separate summary mapping each campaign index to the exported ordinal, with failed runs marked.

5. **Verify one end-to-end flight before adding more channels.** Inspect that the header has 18 numeric fields per data row, the clock reaches the source endpoint, and upward flight gives increasing `up` during ascent. At launch, compare the nose axis to the DCM and visualize it upright. Load and compare the CSV in Godot, then add optional total mass, body rates, and achieved TVC data to the named v1 output. A deliberately missing optional signal should disable its overlay while other values stay usable.

The older CSV fixture has a blank header, 27,462 data rows, a final time of 27.461 s, and an up-positive peak of 52.430 m at 14.486 s. It is a regression fixture for the current reader. A fresh active-harness export is the test of the new exporter. The current Godot smoke suite passes single-flight import, TCP loopback and archival, profile and palette handling, graph controls, PDF output, and synthetic terrain. Confirm the new exporter with a fresh run of the active sizer.

## Implementation Crosswalk

The code references describe checkout `9683ad0a` and the local visualizer changes present on December 4, 2026. Godot paths are relative to `6_DOF_Visualizer(godot)/`. MATLAB source paths are relative to `sims/hopper_6dof_sizer/`.

**Present** means the checkout has the stated behavior. **Partial** means part exists or a prototype is visible. **Pending** means implementation is still required.

| Directive IDs | Status and current behavior | Code and verification anchors |
| --- | --- | --- |
| DATA-01, DATA-03, DATA-04 | **Partial.** Parser is positional with canonical 18-field and legacy 17-field paths. It skips textual headers and invalid numeric rows. Header-to-column mapping and optional-field validity are pending. Extra columns can be ignored by the 18-field path, so a richer file needs a separate adapter. Validate the old Euler format with a known recording before relying on its ordering and mixed source units. | `Scripts/telemetry_schema.gd:5` `Column` · `Scripts/telemetry_database.gd:44` `read_csv_rows`, `:73` `_parse_csv_tokens`, `:98` `_convert_legacy_euler_row` · `Tests/smoke.gd:127` `_test_pages`. |
| DATA-02, VIS-01 | **Present for the canonical CSV.** Converts NEU position and NED velocity into native Godot coordinates. Uses scalar-first attitude and a fixed model-to-body mapping. The full path is drawn and the vehicle and ground marker advance. Model replacement preserves the flight pivot. | `Scripts/attitude_transform.gd:6` basis constants · `Scripts/flight_world.gd:89` `set_vehicle_model`, `:191` `set_trace`, `:225` `apply_sample` · `Tests/smoke.gd:127` `_test_pages`. |
| DATA-05, STORE-01, VIS-06 | **Pending for multi-run.** Store has one public sample array with index and value-range accessors. Several consumers read the array directly. Run boundaries, selected-run storage, the real cloud, and landing outcomes are pending. | `Scripts/telemetry_database.gd:25` `replace_rows`, `:31` `load_csv`, `:225` `sample_at` · `Scripts/flight_world.gd:138` `_build_uncertainty_visuals`. |
| STORE-02, LIVE-04 | **Partial.** Validated file replacement and failed-import retention work. Manual CSV export and a 1,000-sample TCP history archive exist. A valid import or the first live sample replaces prior data immediately. Archive location is under `user://`. | `Scripts/telemetry_database.gd:176` `_append_live_batch`, `:191` `_archive_and_trim`, `:208` `export_csv` · `Tests/smoke.gd:270` `_test_tcp`. |
| PLAY-01, PLAY-02 | **Present for replay.** Timestamp lookup, linear and quaternion interpolation, step, scrub, pause, speed, loop delay, Main Menu rewind, and export-page pause exist. The extended schema still needs a separate hold rule for discrete channels and gaps. | `Scripts/playback_controller.gd:21` `set_rows`, `:97` `_process` · `Scripts/telemetry_interpolator.gd:6` `interpolate` · `Scripts/main.gd:164` `_return_to_main_menu`, `:193` `_close_administration` · `Tests/smoke.gd:42` `_test_playback`. |
| LIVE-01, LIVE-02, LIVE-03 | **Pending for release.** TCP receive and stream framing have loopback coverage. The current path has provisional follow-on-arrival behavior. UDP JSON, a waiting session UI, stale-state display, and To Live are pending. | `Scripts/main.gd:121` `_start_tcp` · `Scripts/telemetry_database.gd:125` `start_tcp`, `:145` `_process` · `Scripts/visualizer_dashboard.gd:240` To Live placeholder · `Tests/smoke.gd:270` `_test_tcp`. |
| UI-01, UI-02, UI-03 | **Present for replay.** Startup Main Menu, shared starfield, isolated rotating model preview, fixed bands, graph drawer, compact HUD, one-to-three-camera mosaic, right drag, and rigid landing view exist. Live Session and detached camera controls are pending. | `Scripts/main.gd:33` `_ready` · `Scripts/main_menu.gd:41` `_build` · `Scripts/visualizer_dashboard.gd:562` `_layout_ui`, `:603` `_layout_camera_panes` · `Scripts/flight_world.gd:288` `_snap_landing_camera` · `Tests/smoke.gd:127` `_test_pages`. |
| UI-04, UI-05 | **Present for recognized fields.** Graphs use actual timestamps, hover values, collapse and restore order, and native graph windows. The body-frame tab is a legend. Export opens a dedicated page that writes a graph-only PDF. Alerting and animation export are pending. | `Scripts/telemetry_graph.gd:71` `_gui_input`, `:89` `_draw` · `Scripts/telemetry_plot.gd:32` `sample_indices` · `Scripts/visualizer_dashboard.gd:412` `_open_graph_window`, `:448` `_move_graph_for_expansion` · `Scripts/pdf_report_exporter.gd:14` `export_report`. |
| VIS-02 | **Pending.** Current position, trajectory, and reference line call a clamp. The ground stays opaque and negative altitude has no separate alert. Replace the display clamp with signed altitude and drive the alert and ground material from displayed pose, including scrubbing. | `Scripts/flight_world.gd:328` `telemetry_to_world`, `:331` `_at_flight_origin` · `Scripts/environment_terrain.gd:154` `_terrain_material`. Add an explicit regression test for the new behavior. |
| VIS-03 | **Partial.** CG comes from the row. CP is fixed geometry. Thrust is an engine-axis indicator and velocity uses the NED vector. Propellant fill uses mass relative to the first sample. RCS plumes are a demonstration driven by `control`. HUD shows measured propellant. TWR needs total mass. | `Scripts/rocket_visual.gd:34` `update_telemetry`, `:198` `_update_rcs`, `:300` `_set_fill` · `Scripts/visualizer_dashboard.gd:76` `update_readout`. |
| VIS-04, VIS-05 | **Partial.** Reference import supports 3D points or telemetry rows. The offline range, demo target and ellipse, and metric elevation-grid path exist. Uncertainty comes from fixed demonstration geometry. Actual covariance, estimated position, configured landing geometry, and tolerance alerts need data and wiring. | `Scripts/telemetry_database.gd:58` `read_reference_points` · `Scripts/flight_world.gd:138` `_build_uncertainty_visuals`, `:309` `_refresh_ground_references` · `Scripts/environment_terrain.gd:38` `request_live_terrain` · `Tests/smoke.gd:242` `_test_terrain`. |
| CFG-01, CFG-02, CFG-03, CFG-04 | **Present for appearance and GLBs.** Settings and model selection persist. The selector shows neighboring models and a centered form. The form contains the editable name. RCS/TVC offsets remain metadata. Location, display defaults, constants, and higher-level vehicle-specific limits are pending. | `Scripts/settings_page.gd:22` `_build` · `Scripts/presentation_settings.gd:49` `load_from_disk`, `:105` `_publish` · `Scripts/vehicle_selector.gd:57` `_build` · `Scripts/vehicle_profile_store.gd:90` `create_profile_from_glb`, `:134` `instantiate_model` · `Tests/smoke.gd:69` `_test_profiles_and_palette`. |
| EXP-01, EXP-02, EXP-03 | **Pending for the active harness.** A legacy exporter and an ingest fixture exist. The current simulator provides inputs for a new post-processor. | `simToCSV.m:2` · sizer `src/setup/buildSimInput.m:29` and `:60` · sizer `src/monte_carlo/runMonteCarlo.m:79` and `:134`. |
| TRACE-01, TRACE-02, TRACE-03 | **Partial.** The smoke test gives a baseline. Requirement IDs, release tests for UDP and reset-based multi-run import, and a fresh export integration check are the next additions. | `Tests/smoke.gd:24` `_run` · `README.md:64` verification instructions. |

## Verification and Version History

### For Agents

- All code should be readable by a human and commented where the intent is not obvious.
- Code should be broken into human-readable blocks that are clearly named for what they do.
- Whenever a code file is generated, quote the directive responsible for the implementation and include its ID. Ask clarifying questions and **do not guess** about behavior that the directives do not specify.
- All code should link back to the directives so we can trace a behavior to the directive that specifies it.
- Test newly implemented features thoroughly and make sure they do not break previously established features.
- If the directives are contradictory or need to be changed, raise the issue before implementing the behavior. Anything that is implemented needs to be specified directly in the directives.

**TRACE-01 — Link directives to code and tests.** Use the same directive ID in the directive, the corresponding code entry point, and the acceptance test name or assertion. Record the handling module and symbol in the crosswalk. Add a line reference for the revision reviewed, but keep the ID stable as code or sections move. A generated file or new public entry point names the directive IDs it implements in its header or adjacent documentation.

**TRACE-02 — Review behavior changes.** When code differs from these directives, first decide whether the directive or implementation should change. Record the decision and update the requirement and verification case together. Keep the approved directives and their code and test crosswalk in version control.

**TRACE-03 — Release verification.** Use a known upright flight and its CSV to check sign, pose, graph values, and elapsed time. Test truncated input, missing fields, invalid pose, negative altitude, and telemetry loss separately. Check replay and pop-outs at both target desktop sizes. Test a real avionics UDP sample before calling the live session complete. Verify MATLAB's compatibility export in the existing viewer before expanding the named schema.

### Remaining Release Decisions

- **Avionics sample.** Obtain one representative UDP JSON datagram and confirm timestamp origin, send rate, source identification, packet size, and local port. The revised directives use `schema_version: 1` as a proposed envelope field.
- **Operator thresholds and reference points.** Confirm which optional fields gate v1 sign-off, the confidence used for covariance, and the datums and mount axes for measured overlays. For the negative-altitude alert, the trigger is signed `up < 0` relative to launch. The ground opacity is a presentation setting to verify in layout review.
- **Landing outcome.** Choose the authoritative touchdown or outcome channel for Monte Carlo landing points. The profile can display an endpoint separately while that signal is pending.
