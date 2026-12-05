## TRACE-03: Run the actual CSV sender against the live receiver over loopback.
extends SceneTree

const Database = preload("res://Scripts/telemetry_database.gd")
const Live = preload("res://Scripts/live_session.gd")
const Schema = preload("res://Scripts/telemetry_schema.gd")
const COL = Schema.Column
const SENDER := "res://Tools/csv_udp_sender.gd"

var _failures := 0

func _initialize() -> void:
	_run.call_deferred()

func _run() -> void:
	var scratch := DirAccess.create_temp("hopper-csv-udp-sender")
	if not _check(scratch != null, "Prepare an isolated capture directory"):
		quit(1)
		return
	var folder := scratch.get_current_dir()
	var named_path := folder.path_join("two flights.csv")
	var fixture := FileAccess.open(named_path, FileAccess.WRITE)
	if not _check(fixture != null, "Create a named CSV fixture"):
		quit(1)
		return
	fixture.store_string("thrust,up,time,north,east,fuel_mass,tvc_pitch,tvc_yaw\n" +
		"99,0,0,0,0,9,0,0\n100,0,1,0,0,8,0,0\n" +
		"99,0,0,0,0,9,0,0\n-7.5,-0.25,0,10,-5,,0.125,0\n" +
		"11,1,0.05,10,-5,0,0,0\n12,2,0.21,10,-5,0,0,0\n13,3,0.38,10,-5,0,0,0\n" +
		"14,4,0.52,10,-5,0,0,0\n15,5,0.82,10,-5,0,0,0\n")
	fixture.close()
	var result := await _capture_replay(named_path, folder.path_join("named"), ["--run", "2", "--speed", "2", "--max-hz", "10"])
	var rows: Array = result.get("rows", [])
	if _check(rows.size() == 4, "Cap dense sections while keeping both endpoints of the selected flight"):
		var expected_times := [0.0, 0.21, 0.52, 0.82]
		for index in rows.size():
			_check(is_equal_approx(rows[index][COL.TIME], expected_times[index]), "Keep the source timestamp of sample %d" % index)
		_check(rows[0][COL.THRUST] == -7.5 and rows[0][COL.UP] == -0.25 and rows[0][COL.NORTH] == 10 and rows[0][COL.EAST] == -5,
			"Map named fields and keep the last sample at a duplicate timestamp")
		_check(is_nan(rows[0][COL.FUEL_MASS]) and rows[1][COL.FUEL_MASS] == 0.0 and rows[0][COL.TVC_PITCH] == 0.125,
			"Deliver optional telemetry and distinguish an absent value from zero")
		_check(result["observed_seconds"] >= 0.27 and result["observed_seconds"] <= 0.75, "2x replay paces packets over about 0.41 seconds")

	# The default pace is 1x, including when the source clock starts above zero.
	var time_path := folder.path_join("offset clock.csv")
	fixture = FileAccess.open(time_path, FileAccess.WRITE)
	if _check(fixture != null, "Create a CSV with a nonzero start"):
		fixture.store_string("time,thrust\n25.25,0\n25.5,10\n25.85,20\n")
		fixture.close()
		result = await _capture_replay(time_path, folder.path_join("clock"), [])
		rows = result.get("rows", [])
		if _check(rows.size() == 3, "The default replay does not thin the recorded rows"):
			_check(rows[0][COL.TIME] == 25.25 and is_equal_approx(rows[-1][COL.TIME], 25.85), "Do not rebase wire timestamps")
			_check(result["observed_seconds"] >= 0.45 and result["observed_seconds"] <= 0.95, "Default replay runs for the recorded 0.60-second interval")

	if "--bundled" in OS.get_cmdline_user_args():
		result = await _capture_replay("Test_Data/godotData.csv", folder.path_join("bundled"), ["--speed", "8", "--max-hz", "60"])
		rows = result.get("rows", [])
		if _check(rows.size() > 100, "Replay the bundled legacy MATLAB recording through the actual UDP receiver"):
			_check(rows[0][COL.TIME] == 0.0 and is_equal_approx(rows[-1][COL.TIME], 27.461), "Bundled playback retains both endpoints")
			_check(Schema.has_attitude(rows[0]) and Schema.has_group(rows[0], COL.NORTH, 3), "Bundled playback supplies a usable 3D pose")
	print("CSV UDP sender test: ", "passed" if _failures == 0 else "%d failure(s)" % _failures)
	quit(0 if _failures == 0 else 1)

func _capture_replay(path: String, folder: String, options: PackedStringArray) -> Dictionary:
	DirAccess.make_dir_recursive_absolute(folder)
	var database := Database.new(folder)
	var receiver := Live.new(database)
	root.add_child(database)
	root.add_child(receiver)
	if not _check(receiver.listen(Live.DEFAULT_ADDRESS, 0, 2.0) == OK, "Start a loopback UDP receiver"):
		receiver.free()
		database.free()
		return {}
	receiver.approve_replacement()

	# Record receipt times when the actual live store publishes a new sample.
	var times := {"first": -1, "latest": -1}
	database.data_changed.connect(func():
		if database.is_live() and not database.samples().is_empty():
			times["latest"] = Time.get_ticks_msec()
			if times["first"] < 0:
				times["first"] = times["latest"])
	var log := folder.path_join("sender.log")
	var args := PackedStringArray(["--headless", "--path", ProjectSettings.globalize_path("res://").trim_suffix("/"),
		"--log-file", log, "--script", SENDER, "--", path, "--port", str(receiver.local_port())])
	args.append_array(options)
	var pid := OS.create_instance(args)
	if not _check(pid > 0, "Run the sender as a separate process"):
		receiver.free()
		database.free()
		return {}
	var deadline := Time.get_ticks_msec() + 12000
	while OS.is_process_running(pid) and Time.get_ticks_msec() < deadline:
		await create_timer(0.01).timeout
	if _check(not OS.is_process_running(pid), "Sender finishes and exits on its own"):
		var output := FileAccess.get_file_as_string(log) if FileAccess.file_exists(log) else "No sender log."
		_check(OS.get_process_exit_code(pid) == 0 and output.contains("Stop Live in the visualizer"), "Sender reported success: " + output)
	else:
		OS.kill(pid) # Only the sender process created by this test.
	await process_frame
	await process_frame
	_check(receiver.accepted > 0 and receiver.rejected_count() == 0, "Live receiver accepts the sender's JSON datagrams")
	var result := {"rows": database.samples().duplicate(), "observed_seconds": (times["latest"] - times["first"]) / 1000.0}
	_check(receiver.stop(), "Flush the received test capture")
	receiver.free()
	database.free()
	return result

func _check(condition: bool, description: String) -> bool:
	if not condition:
		_failures += 1
		printerr("FAIL: ", description)
	return condition
