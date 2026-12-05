## TRACE-03: Verify protocol, review, storage, signed pose, and replay compatibility separately.
## Run: godot --headless --path . --script res://Tests/live_directives.gd
extends SceneTree

const Main = preload("res://Scenes/main.tscn")
const Database = preload("res://Scripts/telemetry_database.gd")
const Csv = preload("res://Scripts/telemetry_csv.gd")
const Schema = preload("res://Scripts/telemetry_schema.gd")
const Packet = preload("res://Scripts/live_packet.gd")
const Playback = preload("res://Scripts/playback_controller.gd")
const Interpolator = preload("res://Scripts/telemetry_interpolator.gd")
const Plot = preload("res://Scripts/telemetry_plot.gd")
const Settings = preload("res://Scripts/presentation_settings.gd")
const ADDRESS := "127.0.0.1"
const COL = Schema.Column

var _failures := 0
var _directory: String

func _initialize() -> void:
	_run.call_deferred()

func _run() -> void:
	var scratch := DirAccess.create_temp("hopper-live-directives")
	if not _check(scratch != null, "Create an isolated test directory"):
		quit(1)
		return
	_directory = scratch.get_current_dir()
	_test_codec_and_interpolation()
	_test_live_preferences()
	var campaign := _test_named_csv()
	_test_capture_storage()
	var args := OS.get_cmdline_user_args()
	var harness_arg := args.find("--harness-dir")
	if harness_arg >= 0 and harness_arg + 1 < args.size():
		_test_active_harness_files(args[harness_arg + 1])
	await _test_operator_flow(campaign)
	print("Hopper live directive tests: ", "passed" if _failures == 0 else "%d failure(s)" % _failures)
	quit(0 if _failures == 0 else 1)

func _test_codec_and_interpolation() -> void:
	_check(Schema.FIELD_NAMES.size() == Schema.COLUMN_COUNT and Schema.UNITS.size() == Schema.COLUMN_COUNT
		and Schema.DISPLAY_NAMES.size() == Schema.COLUMN_COUNT, "DATA-01: every field has stable name, label and units")
	var decoder := Packet.new()
	for bad: String in ["", "[1,2]", "{time:0}", '{"time":0,"up":2}', '{"time":0,"thrust":2,}',
		'{"time":0,"thrust":"2"}', '{"time":0,"thrust":true}', '{"time":0,"thrust":1e9999}',
		'{"time":0,"thrust":0,"time":1}', '{"time":0,"thrust":0,"schema_version":2}',
		'{"time":-1,"thrust":0}', '{"thrust":0}', '{"time":0,"q0":0,"q1":0,"q2":0,"q3":0}',
		'{"time":0,"thrust":1}{"time":1,"thrust":2}', " ".repeat(Packet.MAX_BYTES) + '{"time":1,"thrust":2}']:
		_check(decoder.decode(bad.to_utf8_buffer()).is_empty(), "LIVE-01: Reject invalid envelope: " + bad.left(48))
	var partial := decoder.decode('{"time":0,"thrust":-8,"fuel_mass":null,"north":2,"vd":0}'.to_utf8_buffer())
	if _check(not partial.is_empty(), "DATA-03: Accept a graph-only reading"):
		_check(partial[COL.THRUST] == -8 and is_nan(partial[COL.FUEL_MASS]) and not Schema.usable_field(partial, COL.NORTH),
			"DATA-03: Signed scalar, null, and incomplete vector stay distinct")
	var first := _reading(0.0, 1.0)
	var second := _reading(1.0, 3.0)
	first[COL.THRUST_CMD] = 100.0
	second[COL.THRUST_CMD] = 200.0
	second[COL.Q0] = NAN
	var between := Interpolator.interpolate(first, second, 0.5)
	_check(between[COL.UP] == 2.0 and between[COL.THRUST_CMD] == 100.0 and not Schema.has_attitude(between),
		"PLAY-01: interpolate position, hold commands, and never invent attitude across a gap")
	var samples: Array[PackedFloat64Array] = [first, second, _reading(2.0, 4.0)]
	_check(Plot.sample_indices(samples, COL.Q0, 200) == PackedInt32Array([0, -1, 2]),
		"UI-04: missing attitude produces a plot gap")
	var live_clock := Playback.new()
	live_clock.set_rows(samples, true)
	live_clock.scrub_to(0.0)
	var trimmed: Array[PackedFloat64Array] = [second, samples[2], _reading(3.0, 5.0)]
	_check(live_clock.set_rows(trimmed, true) and live_clock.index == 0 and not live_clock.is_following_live,
		"LIVE-04: expired review reports the clamp to the oldest remaining reading")
	live_clock.free()

func _test_named_csv() -> String:
	var campaign := _directory.path_join("campaign.csv")
	_write(campaign, "up,q2,q1,thrust,time,q0,north,east,q3,not_in_schema\n" +
		"0.2,0.7071,0,24,0,0.7071,0,0,0,4\n0,0.7071,0,22,0.5,0.7071,0,0,0,4\n-0.1,0.7071,0,18,1,0.7071,0,0,0,4\n" +
		"-0.2,0.7071,0,12,0,0.7071,0,0,0,4\n-0.1,0.7071,0,15,0.2,0.7071,0,0,0,4\n0,0.7071,0,20,0.8,0.7071,0,0,0,4\n")
	var result := Csv.read_flights(campaign)
	if _check(result.has("runs") and result["runs"].size() == 2, "DATA-05: exact zero splits two variable-length flight clocks"):
		_check(result["runs"][0][2][COL.UP] == -0.1 and result["runs"][1][2][COL.TIME] == 0.8 and is_nan(result["runs"][1][2][COL.FUEL_MASS]),
			"DATA-04: named fields reorder without fabricating missing fuel")
		_check("not_in_schema" in result["unrecognized"], "DATA-04: report unrecognized header")
	var bad := _directory.path_join("nonzero-reset.csv")
	_write(bad, "time,thrust\n0,1\n0.5,2\n0.2,3\n")
	_check(str(Csv.read_flights(bad).get("error", "")).contains("row 4"), "DATA-05: nonzero reversal names its row")
	_write(bad, "time,thrust,time\n0,1,0\n")
	_check(str(Csv.read_flights(bad).get("error", "")).contains("duplicate"), "DATA-04: reject duplicate recognized header")
	_write(bad, "time,thrust\n0,1\n0,2\n1,3\n")
	var duplicate := Csv.read_flights(bad)
	if _check(duplicate.has("runs") and duplicate["runs"].size() == 1, "DATA-05: repeated initial zero does not start another run"):
		var playback := Playback.new()
		playback.set_rows(duplicate["runs"][0])
		playback.restart_playing()
		_check(playback.index == 1, "PLAY-01: continuous playback uses last reading at a shared time")
		playback.free()
	_write(bad, "0,0,0,0,10,0,0,0,12,12,0,0,0,0,0,0,0\n")
	_check(Csv.read_flights(bad).has("runs"), "DATA-04: retain positional 17-column Euler compatibility")
	return campaign

func _test_capture_storage() -> void:
	var database := Database.new(_directory.path_join("storage"))
	var initial: Array[PackedFloat64Array] = [_reading(0.0, 0.0)]
	if not _check(database.begin_live("test", initial), "STORE-02: archive header has a unique destination"):
		database.free()
		return
	for start in range(1, Database.MAX_LIVE_READINGS, Database.MAX_APPEND_BATCH):
		var fill: Array[PackedFloat64Array] = []
		for index in range(start, mini(start + Database.MAX_APPEND_BATCH, Database.MAX_LIVE_READINGS)):
			fill.append(_reading(float(index), -1.0))
		_check(database.append_live_batch(fill), "LIVE-04: fill recent window in bounded batches")
	var batch: Array[PackedFloat64Array] = []
	for index in range(Database.MAX_LIVE_READINGS, Database.MAX_LIVE_READINGS + 6):
		batch.append(_reading(float(index), -1.0))
	var archive_path := database.archive_path()
	var archive_folder := archive_path.get_base_dir()
	var held_folder := archive_folder + "-held"
	_check(DirAccess.rename_absolute(archive_folder, held_folder) == OK, "Simulate an archive directory disappearing")
	_write(archive_folder, "test-only path conflict")
	_check(database.append_live_batch(batch) and not database.storage_error.is_empty() and database.samples().size() > Database.MAX_LIVE_READINGS,
		"LIVE-04: keep unarchived samples in memory when the archive write fails")
	_check(not database.can_append_live() and not database.finish_live() and database.is_live(),
		"STORE-02: failed finalization cannot discard the unsaved capture")
	_check(DirAccess.remove_absolute(archive_folder) == OK and DirAccess.rename_absolute(held_folder, archive_folder) == OK,
		"Restore the isolated test archive directory")
	_check(database.can_append_live() and database.samples().size() == Database.MAX_LIVE_READINGS, "LIVE-04: retry trims only after success")
	var prefix := Csv.read_flights(archive_path)
	_check(prefix.get("count", -1) == 6, "LIVE-04: one archive contains every trimmed row")
	var copy_path := _directory.path_join("capture-copy.csv")
	_check(database.export_csv(copy_path) and Csv.read_flights(copy_path).get("count", -1) == Database.MAX_LIVE_READINGS + 6,
		"STORE-02: export joins archived prefix and recent tail")
	_check(database.finish_live(), "LIVE-04: stop flushes the final window")
	var finalized := Csv.read_flights(archive_path)
	if _check(finalized.get("count", -1) == Database.MAX_LIVE_READINGS + 6, "LIVE-04: complete capture can be reopened as a flight"):
		for index in finalized["runs"][0].size():
			if not _check(finalized["runs"][0][index][COL.TIME] == float(index), "LIVE-04: all archived timestamps are in order"):
				break
	_check(database.export_csv(copy_path) and Csv.read_flights(copy_path).get("count", -1) == finalized.get("count", -2),
		"STORE-02: exporting a stopped capture does not duplicate its tail")
	database.free()

func _test_live_preferences() -> void:
	var settings := Settings.new(_directory)
	var directory := _directory.path_join("custom-archive")
	_check(settings.save_live_preferences(ADDRESS, 9001, 0.4, directory), "CFG-04: configure listener and capture defaults")
	settings.set_color("ui_base", Color("031415"))
	var restored := Settings.new(_directory)
	restored.load_from_disk()
	_check(restored.live_preferences["port"] == 9001 and restored.live_preferences["archive_directory"] == directory
		and is_equal_approx(restored.live_preferences["stale_seconds"], 0.4), "CFG-04: appearance edits preserve saved live preferences")
	settings.free()
	restored.free()

func _test_active_harness_files(directory: String) -> void:
	var compatible := Csv.read_flights(directory.path_join("harness_compat.csv"))
	var named := Csv.read_flights(directory.path_join("harness_v1.csv"))
	if not _check(compatible.has("runs") and named.has("runs") and compatible["count"] == named["count"],
		"TRACE-03: both actual harness export profiles load with the same sample count"):
		return
	var standard: Array[PackedFloat64Array] = compatible["runs"][0]
	var extended: Array[PackedFloat64Array] = named["runs"][0]
	var first := extended[0]
	var rotation := Schema.normalized_rotation(first)
	_check((rotation * Vector3.RIGHT).z < -0.99 and extended[-1][COL.TIME] == standard[-1][COL.TIME],
		"DATA-02 / EXP-03: actual model launches upright and replay reaches its recorded endpoint")
	_check(is_finite(first[COL.TOTAL_MASS]) and is_finite(first[COL.OMEGA_X]) and is_finite(first[COL.TVC_PITCH]) and is_nan(first[COL.CONTROL]),
		"EXP-03: actual named CSV adds mass, rates and TVC without mislabeling legacy control")

func _test_operator_flow(campaign: String) -> void:
	var main := Main.instantiate()
	main.data_root = _directory
	root.add_child(main)
	current_scene = main
	await process_frame
	if not _check(is_instance_valid(main.live_waiting_page) and is_instance_valid(main.playback), "Application and live session initialized"):
		main.queue_free()
		await process_frame
		return
	main.playback.set_process(false)
	main.main_menu.load_mission_requested.emit()
	main._load_telemetry(campaign)
	_check(main.database.is_demo and main._replacement_dialog.visible, "STORE-02: staged CSV hasn't replaced current flight")
	main._replacement_dialog.custom_action.emit(&"export")
	_check(main.database.is_demo, "STORE-02: Export CSV doesn't approve replacement")
	main._replacement_dialog.confirmed.emit()
	_check(main.database.run_count() == 2 and main.dashboard.monte_carlo_panel.visible, "VIS-06: Monte Carlo controls shown only for multi-run replay")
	_check(main.flight_world.monte_carlo_cloud.multimesh.instance_count == 2, "VIS-06: final samples display as unconfirmed endpoints")
	main.dashboard._focus_button.button_pressed = false
	_check(main.dashboard._active_view_modes == [1], "VIS-06: unfocused campaign only uses Mouse Camera")
	main.dashboard.run_step_requested.emit(1)
	_check(main.database.selected_run() == 1 and main.playback.index == 0, "VIS-06: run selection restarts the selected timeline")
	main.dashboard._focus_button.button_pressed = true
	_check(main.dashboard._active_view_modes.size() == 3, "VIS-06: Focus restores camera selection")
	# The selected replay starts negative. Check repeat samples don't fire a second alert.
	var alerts: Array[float] = []
	main.flight_world.negative_altitude_changed.connect(func(active: bool, up: float):
		if active: alerts.append(up))
	main.playback.scrub_to(2.0)
	main.playback.scrub_to(0.0)
	main.playback.scrub_to(1.0)
	_check(alerts.size() == 1 and main.flight_world.environment_terrain._ground_translucent and main.dashboard._altitude_warning.visible,
		"VIS-02: one entry alert plus translucent ground through continued negative altitude")
	main.playback.scrub_to(2.0)
	_check(not main.flight_world.environment_terrain._ground_translucent and not main.dashboard._altitude_warning.visible,
		"VIS-02: scrub to zero restores the surface")
	main._return_to_main_menu()
	var probe := PacketPeerUDP.new()
	if not _check(probe.bind(0, ADDRESS) == OK, "Reserve a loopback port for testing the saved setting"):
		main.queue_free()
		await process_frame
		return
	var configured_port := probe.get_local_port()
	probe.close()
	var archive_directory := _directory.path_join("live-connection-captures")
	if not _configure_live_from_settings(main, configured_port, archive_directory):
		main.queue_free()
		await process_frame
		return
	# Invalid preferences simulate a configuration error without using a nonloopback socket.
	main.presentation_settings.live_preferences["address"] = "not-an-interface"
	main.main_menu.live_session_requested.emit()
	var waiting: Control = main.live_waiting_page
	_check(waiting.visible and waiting._status.text.contains("Could not listen") and not waiting._approve.visible,
		"LIVE-02: bind validation is inline and can't approve an unbound session")
	_check(not main.live_session.is_listening() and main.database.run_count() == 2, "LIVE-02: bind validation preserves the loaded replay")
	main.presentation_settings.load_from_disk()
	waiting.retry_requested.emit()
	if not _check(main.live_session.local_port() == configured_port, "LIVE-02: binds using the UDP port saved in Settings"):
		main.queue_free()
		await process_frame
		return
	_check(waiting.find_children("*", "LineEdit", true, false).is_empty() and not main.main_menu.visible,
		"LIVE-02: listener status is a normal page with no duplicate settings editors")
	_check(is_equal_approx(main.live_session.stale_seconds, 0.15), "LIVE-03: listener uses the saved stale threshold")
	var peer := _sender(main.live_session.local_port())
	peer.put_packet("{partial".to_utf8_buffer())
	await _until(func(): return main.live_session.malformed == 1)
	_check(main.live_session.malformed == 1 and waiting.visible and main.database.run_count() == 2,
		"LIVE-01/02: malformed data leaves the application waiting")
	peer.put_packet(_pose_packet(0.0, 2.0))
	await _until(func(): return not main.live_session._pending.is_empty())
	_check(not main.database.is_live() and main.database.run_count() == 2, "LIVE-02: valid data alone can't replace the replay")
	waiting.canceled.emit()
	_check(not main.live_session.is_listening() and main.main_menu.visible and main.database.run_count() == 2,
		"LIVE-02: cancel returns to the origin, closes the listener, and retains the replay")
	peer.close()
	main.main_menu.load_mission_requested.emit()
	main.playback.scrub_to(1.0)
	main.dashboard.live_session_requested.emit()
	_check(waiting.visible and not main.playback.is_playing, "LIVE-02: opening Live Session in the dashboard pauses the replay in place")
	waiting.settings_requested.emit()
	var connection_settings: Control = main._active_page
	_check(connection_settings.name == "SettingsPage" and connection_settings._sections[&"live"].is_visible_in_tree()
		and not main.live_session.is_listening(), "CFG-04: Connection Settings opens the Live Connection section and stops waiting")
	connection_settings.back_requested.emit()
	_check(main.dashboard.visible and main.playback.is_playing and main.playback.index == 1,
		"LIVE-02: returning from Settings restores dashboard playback without replacing the flight")
	main._return_to_main_menu()
	main.main_menu.live_session_requested.emit()
	peer = _sender(main.live_session.local_port())
	var other := _sender(main.live_session.local_port())
	waiting._approve.pressed.emit()
	_check(not main.database.is_live(), "LIVE-02: approval alone doesn't replace the replay")
	peer.put_packet(_pose_packet(0.0, -0.5))
	await _until(func(): return main.database.is_live())
	_check(main.database.is_live() and main.dashboard.visible and main.playback.is_following_live and not main.dashboard.monte_carlo_panel.visible,
		"LIVE-02/03: valid approved datagram opens Dashboard in following mode")
	_check(alerts.back() == -0.5 and main.dashboard._altitude_warning.text.contains("ALERT"),
		"VIS-02: a new live session alerts on its first negative reading even after a negative replay")
	peer.put_packet(_pose_packet(0.5, 3.0))
	await _until(func(): return main.live_session.accepted == 2)
	_check(main.playback.index == 1 and not main.dashboard._to_live_button.disabled, "LIVE-03: arrival moves the playhead while following")
	main.playback.scrub_to(0.0)
	main.playback.set_speed(4.0)
	peer.put_packet(_pose_packet(0.5, 50.0))
	peer.put_packet(_pose_packet(0.0, 50.0))
	other.put_packet(_pose_packet(4.0, 50.0))
	peer.put_packet('{"time":1.5,"thrust":-10,"fuel_mass":null}'.to_utf8_buffer())
	await _until(func(): return main.live_session.accepted == 3 and main.live_session.rejected_count() >= 3)
	_check(main.live_session.out_of_order == 2 and main.live_session.other_sender == 1, "LIVE-02: count duplicate, backward, and other-source packets")
	_check(main.playback.index == 0 and not main.playback.is_playing and main.database.samples().size() == 3,
		"LIVE-03: scrubbing pauses display, not receipt")
	main.dashboard.to_live_requested.emit()
	_check(main.playback.index == 2 and main.playback.is_following_live and main.playback.speed == 1.0 and main.dashboard._speed_select.selected == 2,
		"LIVE-03: To Live seeks to newest and restores 1x in UI and clock")
	_check(not main.flight_world.rocket.visible and main.dashboard.hud.text.contains("POSE UNAVAILABLE"),
		"DATA-03: a graph-only packet hides rather than fabricates the pose")
	await create_timer(0.30).timeout
	main._update_live_status()
	_check(main.live_session.is_stale() and main.dashboard._live_status.text.begins_with("STALE"), "LIVE-03: paused sender is explicitly stale")
	var capture: String = main.database.archive_path()
	_check(capture.get_base_dir() == archive_directory, "CFG-04: live capture uses the archive directory saved in Settings")
	main._return_to_main_menu()
	_check(not main.live_session.is_listening() and not main.playback.is_playing and main.main_menu.visible,
		"PLAY-02: Menu finalizes capture, closes UDP, and parks playback")
	_check(Csv.read_flights(capture).get("count", 0) == 3, "LIVE-04: short capture is archived on leaving")
	peer.close()
	other.close()
	main.queue_free()
	await process_frame

func _configure_live_from_settings(main: Node, port: int, archive_directory: String) -> bool:
	main.main_menu.settings_requested.emit()
	var settings_page: Control = main._active_page
	settings_page._category_buttons[&"live"].pressed.emit()
	var form := settings_page.find_child("LiveConnectionForm", true, false) as Control
	if not _check(is_instance_valid(form) and form.is_visible_in_tree() and not main.live_session.is_listening(),
		"CFG-04: Live Connection is an editable Settings section and does not bind a socket"):
		return false
	var address := form.find_child("LocalInterface", true, false) as LineEdit
	var port_field := form.find_child("UdpPort", true, false) as LineEdit
	var stale := form.find_child("StaleSeconds", true, false) as LineEdit
	var archive := form.find_child("ArchiveDirectory", true, false) as LineEdit
	var save := form.find_child("SaveLiveSettings", true, false) as Button
	var status := form.find_child("LiveSettingsStatus", true, false) as Label
	var saved_port: int = main.presentation_settings.live_preferences["port"]
	port_field.text = "not a number"
	save.pressed.emit()
	_check(status.text.contains("whole number") and main.presentation_settings.live_preferences["port"] == saved_port,
		"CFG-04: invalid port is reported inline and leaves saved preferences unchanged")
	address.text = ADDRESS
	port_field.text = str(port)
	stale.text = "0.15"
	archive.text = archive_directory
	save.pressed.emit()
	var restored := Settings.new(_directory)
	restored.load_from_disk()
	var saved_address: String = restored.live_preferences["address"]
	var persisted := _check(saved_address == ADDRESS and restored.live_preferences["port"] == port
		and is_equal_approx(restored.live_preferences["stale_seconds"], 0.15)
		and restored.live_preferences["archive_directory"] == archive_directory,
		"CFG-04: Settings saves all four connection preferences without starting Live Session")
	restored.free()
	settings_page.back_requested.emit()
	return persisted and not main.live_session.is_listening()

func _sender(port: int) -> PacketPeerUDP:
	var peer := PacketPeerUDP.new()
	_check(peer.bind(0, ADDRESS) == OK and peer.set_dest_address(ADDRESS, port) == OK, "Prepare a loopback-only sender")
	return peer

func _until(condition: Callable) -> void:
	for tick in 50:
		if condition.call():
			return
		await create_timer(0.01).timeout

func _pose_packet(time: float, up: float) -> PackedByteArray:
	return JSON.stringify({"schema_version": 1, "time": time, "north": 0.0, "east": 0.0, "up": up,
		"q0": sqrt(0.5), "q1": 0.0, "q2": sqrt(0.5), "q3": 0.0, "thrust": 4.0}).to_utf8_buffer()

func _reading(time: float, up: float) -> PackedFloat64Array:
	var row := Schema.empty_row()
	row[COL.TIME] = time
	row[COL.NORTH] = 0.0
	row[COL.EAST] = 0.0
	row[COL.UP] = up
	row[COL.Q0] = 1.0
	row[COL.Q1] = 0.0
	row[COL.Q2] = 0.0
	row[COL.Q3] = 0.0
	return row

func _write(path: String, contents: String) -> void:
	var file := FileAccess.open(path, FileAccess.WRITE)
	if _check(file != null, "Create isolated fixture: " + path.get_file()):
		file.store_string(contents)

func _check(condition: bool, description: String) -> bool:
	if not condition:
		_failures += 1
		printerr("FAIL: ", description)
	return condition
