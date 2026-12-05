## Run with Godot --headless --path . --script res://Tests/smoke.gd
extends SceneTree

const App = preload("res://Scenes/main.tscn")
const Playback = preload("res://Scripts/playback_controller.gd")
const Interpolator = preload("res://Scripts/telemetry_interpolator.gd")
const Schema = preload("res://Scripts/telemetry_schema.gd")
const Plot = preload("res://Scripts/telemetry_plot.gd")
const Settings = preload("res://Scripts/presentation_settings.gd")
const Profiles = preload("res://Scripts/vehicle_profile_store.gd")
const Geometry = preload("res://Scripts/vehicle_geometry.gd")
const TerrainGrid = preload("res://Scripts/terrain_grid.gd")
const FLIGHT_CSV := "res://Test_Data/godotData.csv"
const DEM := "ncols 3\nnrows 3\nxllcenter -0.001\nyllcenter -0.001\ncellsize 0.001\n100 145 220\n160 150 130\n205 118 250\n"

var _failures := 0
var _output: String
var _capture_images := false

func _initialize() -> void:
	_run.call_deferred()

func _run() -> void:
	var keep_output := "--keep-output" in OS.get_cmdline_user_args()
	_capture_images = keep_output and DisplayServer.get_name() != "headless"
	var scratch := DirAccess.create_temp("hopper-smoke", keep_output)
	if scratch == null:
		_check(false, "Create isolated test storage")
		quit(1)
		return
	_output = scratch.get_current_dir()
	print("Smoke test storage: ", _output)
	_test_playback()
	var fixture := _test_profiles_and_palette()
	if not fixture.is_empty():
		await _test_pages(fixture)
	print("Hopper smoke tests: ", "passed" if _failures == 0 else "%d failure(s)" % _failures)
	quit(0 if _failures == 0 else 1)

func _test_playback() -> void:
	var playback := Playback.new()
	var samples := _sample_rows()
	playback.set_rows(samples)
	playback.set_loop_enabled(true)
	playback.restart_playing()
	playback._process(2.0)
	_check(playback.index == 2, "Real-time playback follows nonuniform timestamps")
	playback._process(5.5)
	_check(playback.index == 3, "Playback stops at the final timestamp")
	playback._process(4.9)
	_check(playback.index == 3, "Loop holds the landing frame")
	playback._process(0.101)
	_check(playback.index == 0 and playback.is_playing, "Loop restarts after five seconds")
	playback.rewind_and_pause()
	playback._process(10.0)
	_check(playback.index == 0 and not playback.is_playing, "Hidden flight remains parked")
	playback.free()
	var equivalent_attitude := samples[1].duplicate()
	equivalent_attitude[Schema.Column.Q0] = -1.0
	var midpoint := Interpolator.interpolate(samples[0], equivalent_attitude, 0.5)
	_check(is_equal_approx(absf(midpoint[Schema.Column.Q0]), 1.0), "Quaternion interpolation takes the short path")
	_check(Plot.closest_sample(samples, 4.0) == 2, "Hover picks the nearest timestamp")
	_check(Plot.sample_indices(samples, Schema.Column.THRUST, 1.0) == PackedInt32Array([0, 1, 2, 3]), "Plot keeps peaks and both endpoints")
	_check(is_equal_approx(Plot.time_fraction(2.0, 0.0, 7.5), 2.0 / 7.5), "Plot placement uses elapsed time")
	_check(Plot.format_value(-0.0031024) == "-3.10e-3", "Small PDF and hover labels fit the plot margin")

func _test_profiles_and_palette() -> Dictionary:
	var settings := Settings.new(_output)
	for key in Settings.DEFAULT_COLORS:
		settings.set_color(key, Color("ab7890"))
	var restored := Settings.new(_output)
	restored.load_from_disk()
	_check(restored.snapshot() == settings.snapshot(), "Every appearance control persists")
	settings.apply_overlay_preset("high_contrast")
	_check(settings.colors["ui_base"] == Color("ab7890"), "Overlay presets keep the interface palette")
	_check(settings.colors["oxidizer"] == Color("65ff7a"), "Presets include all vehicle overlays")
	settings.set_color("ui_base", Settings.DEFAULT_COLORS["ui_base"])
	settings.set_color("ui_highlight", Settings.DEFAULT_COLORS["ui_highlight"])
	settings.apply_overlay_preset("default")
	settings.free()
	restored.free()

	var profiles := Profiles.new(_output)
	profiles.load_from_disk()
	_check(profiles.selected_id == Profiles.DEFAULT_ID, "Fresh install starts with Hopper")
	var source := _output.path_join("Offset model.glb")
	_generate_glb(source)
	var first := profiles.create_profile_from_glb(source)
	var second := profiles.create_profile_from_glb(source)
	_check(not first.is_empty() and not second.is_empty(), "Import GLB twice without overwriting")
	if first.is_empty() or second.is_empty():
		profiles.free()
		return {}
	_check(first["id"] != second["id"] and profiles.profiles.size() == 3, "Unique profiles and carousel entries")
	_check(is_equal_approx(second["dimensions"]["length"], 8.0), "Bounds include the nested CAD transforms")
	second["model_rotation"]["x"] = 90.0
	second["model_scale"] = 1.25
	_check(profiles.save_profile(second), "Save model transforms")
	var model := profiles.instantiate_model(second)
	var bounds := Geometry.bounds(model)
	_check(absf(bounds.get_center().x) < 0.001 and absf(bounds.get_center().z) < 0.001, "Recenter in the corrected body frame")
	_check(is_equal_approx(bounds.size.y, 10.0), "Preview centering preserves physical model scale")
	model.free()
	var invalid := _output.path_join("bad.glb")
	_write(invalid, "Not a GLB")
	_check(profiles.create_profile_from_glb(invalid).is_empty() and profiles.selected_id == second["id"], "Failed import retains selection")
	var blocked_path := _output.path_join("blocked").path_join("vehicles")
	DirAccess.make_dir_recursive_absolute(blocked_path.path_join("selection.cfg"))
	var blocked := Profiles.new(_output.path_join("blocked"))
	_check(blocked.create_profile_from_glb(source).is_empty() and blocked.profiles.size() == 1, "Failed selection write rolls back the import")
	blocked.free()
	var reloaded := Profiles.new(_output)
	reloaded.load_from_disk()
	_check(reloaded.get_selected_profile() == second, "Reload the selected profile and metadata")
	var malformed_path := str(first["model_path"]).get_base_dir().path_join("profile.json")
	_write(malformed_path, "{")
	reloaded.load_from_disk()
	_check(reloaded.profiles.size() == 2 and reloaded.selected_id == second["id"], "Skip malformed profile metadata")
	# Repair the fixture so both neighbors are present for layout checks.
	_write(malformed_path, JSON.stringify(first))
	profiles.free()
	reloaded.free()
	return second

func _test_pages(profile: Dictionary) -> void:
	var main := App.instantiate()
	main.data_root = _output
	root.add_child(main)
	current_scene = main
	await process_frame
	if not _check(is_instance_valid(main.main_menu) and is_instance_valid(main.dashboard), "Application initialized both pages"):
		main.queue_free()
		await process_frame
		return
	_check(main.main_menu.visible and not main.dashboard.visible and not main.playback.is_playing, "Main Menu starts without running a flight")
	_check(main.vehicle_profiles.selected_id == profile["id"], "App opens on the persisted vehicle")
	main.main_menu.settings_requested.emit()
	_check(main._active_page.name == "SettingsPage", "Settings opens as a page")
	var pickers := main._active_page.find_children("*", "ColorPickerButton", true, false) as Array[Node]
	_check(pickers.size() == Settings.DEFAULT_COLORS.size(), "Appearance exposes each palette color")
	if not pickers.is_empty():
		var base_picker := pickers[0] as ColorPickerButton
		base_picker.color_changed.emit(Color("19354e"))
		_check(main.presentation_settings.colors["ui_base"] == Color("19354e"), "Appearance pickers update the shared palette")
		base_picker.color_changed.emit(Settings.DEFAULT_COLORS["ui_base"])
	var settings_page: Control = main._active_page
	settings_page._category_buttons[&"live"].pressed.emit()
	var archive_field := settings_page.find_child("ArchiveDirectory", true, false) as LineEdit
	var save_live := settings_page.find_child("SaveLiveSettings", true, false) as Button
	if _check(archive_field != null and save_live != null, "Live Connection owns the archive control and save action"):
		for resolution in [Vector2i(1280, 720), Vector2i(1920, 1080)]:
			root.size = resolution
			await _settle()
			var bounds := Rect2(Vector2.ZERO, Vector2(resolution))
			_check(save_live.is_visible_in_tree() and bounds.encloses(save_live.get_global_rect()) and bounds.encloses(archive_field.get_global_rect()),
				"Live Connection settings fit at %s" % resolution)
			await _capture("settings-live-%d" % resolution.x)
	main._active_page.back_requested.emit()
	main.main_menu.vehicle_selector_requested.emit()
	var selector: Control = main._active_page
	_check(selector.name == "VehicleSelector" and selector._preview_side_models.size() == 2, "Selector has neighboring models")

	for resolution in [Vector2i(1280, 720), Vector2i(1920, 1080)]:
		root.size = resolution
		await _settle()
		_check(selector._preview_container.get_global_rect().end.y < selector._form_margin.get_global_rect().position.y, "The profile editor sits below the carousel at %s" % resolution)
		await _capture("selector-%d" % resolution.x)
	selector.back_requested.emit()
	await _capture("menu")
	main.main_menu.load_mission_requested.emit()
	main.playback.set_process(false)
	main._load_telemetry(FLIGHT_CSV)
	_check(main._replacement_dialog.visible and main.database.is_demo, "CSV import asks before replacing the demo")
	main._replacement_dialog.confirmed.emit()
	_check(main.database.samples().size() == 27462, "Read all bundled MATLAB samples")
	var high: Vector2 = main.database.value_range(Schema.Column.UP)
	_check(absf(high.y - 52.43) < 0.02, "Bundled flight reaches the recorded 52.43 m apogee")
	_check(main.flight_world.rocket.basis.y.dot(Vector3.UP) > 0.999, "MATLAB launch quaternion points the nose up")
	_check(main.flight_world.trace_mesh.get_surface_count() == 1, "Flight trace was built")
	var rocket: Node3D = main.flight_world.rocket
	var model: Node3D = main.flight_world.vehicle_model
	var bounds := Geometry.bounds(model)
	var recorded_up: float = main.database.sample_at(0)[Schema.Column.UP]
	_check(absf(rocket.position.y + bounds.position.y - recorded_up) < 0.001, "VIS-02: Imported model retains signed altitude at launch")
	var saved_overlays: Node3D = main.flight_world.rocket_visual
	main.flight_world.set_vector_enabled("thrust", false)
	main.vehicle_profiles.select_profile(Profiles.DEFAULT_ID)
	_check(main.flight_world.rocket_visual == saved_overlays and not saved_overlays.vector_enabled["thrust"], "Vehicle replacement keeps overlay settings")
	var engine: Camera3D = main.dashboard.get_view_cameras()[2]
	var before := engine.global_transform
	main.playback.scrub_to(14000.0)
	main.flight_world.update_view_cameras(0.0, main.dashboard.get_view_cameras())
	_check(engine.global_position.distance_to(before.origin) > 1.0 and engine.global_basis.z.dot(rocket.global_basis.y) > 0.999, "Landing camera moves and rotates with the vehicle")
	_check(not engine.get_cull_mask_value(main.flight_world.VEHICLE_LAYER), "Landing camera does not clip into its own vehicle")
	_test_terrain(main.flight_world.environment_terrain)
	main.dashboard.landing_setup_requested.emit(Vector2(30.0, 15.0), Vector2(12.0, 5.0), 0.0)
	var landing_center: Vector3 = main.flight_world.landing_target.position
	var ellipse_vertices: PackedVector3Array = main.flight_world.landing_ellipse_mesh.surface_get_arrays(0)[Mesh.ARRAY_VERTEX]
	_check(landing_center.is_equal_approx(Vector3(15.0, 0.05, -30.0)) and absf(ellipse_vertices[0].z + 42.0) < 0.001,
		"VIS-05: configured landing center and north bearing use the meter-scale terrain frame")
	var reference_csv := _output.path_join("reference.csv")
	_write(reference_csv, "north,east,up\n0,0,0\n4,5,10\n10,12,30\n")
	main._load_reference(reference_csv)
	_check(main.flight_world._reference_points.size() == 3, "Three-column reference trajectories load")
	main._load_reference(_output.path_join("does-not-exist.csv"))
	_check(main.flight_world._reference_points.size() == 3, "A failed reference import retains the old trace")

	main.dashboard._toggle_graph_drawer()
	for resolution in [Vector2i(1280, 720), Vector2i(1920, 1080)]:
		root.size = resolution
		await _settle()
		var view: Rect2 = main.dashboard.workspace.get_global_rect()
		_check(view.end.y <= main.dashboard.bottom_band.position.y and view.position.y >= main.dashboard.top_bar.size.y, "Camera panes stay between control bars at %s" % resolution)
		_check(view.end.x < main.dashboard.graphs_panel.position.x, "Graph drawer resizes the camera area at %s" % resolution)
		_check(main.dashboard.telemetry_panel.size.y <= 150.0, "Flight status stays compact at %s" % resolution)
		_check(main.dashboard.timeline.get_global_rect().end.y < main.dashboard.bottom_band.get_global_rect().end.y, "Timeline fits in the bottom band at %s" % resolution)
		await _capture("dashboard-%d" % resolution.x)
	var graph: Control = main.dashboard.graph_widgets[0]
	graph._expand_toggle.button_pressed = false
	_check(graph.get_parent() == main.dashboard.collapsed_graph_list, "Collapsed graph moves to its tab")
	graph._expand_toggle.button_pressed = true
	_check(graph.get_index() == 0, "Expanded graph returns to its original order")
	main.dashboard._open_graph_window(graph)
	_check(main.dashboard._graph_windows.size() == 1 and main.dashboard._popup_graphs[graph.column]._expand_toggle == null, "Graph opens without a collapse toggle")
	main.dashboard._close_graph_window(graph.column)
	main.dashboard._toggle_camera(1)
	main.dashboard._toggle_camera(2)
	main.dashboard._toggle_camera(0)
	_check(main.dashboard._active_view_modes == [0], "The final camera cannot be deselected")
	main.dashboard._toggle_camera(2)
	_check(main.dashboard._active_view_modes.size() == 2 and main.dashboard._primary_view_mode == 2, "Two cameras can share the workspace")
	main.dashboard._toggle_camera(1)
	var drag := InputEventMouseMotion.new()
	drag.button_mask = MOUSE_BUTTON_MASK_RIGHT
	drag.relative = Vector2(20.0, 10.0)
	var azimuth: float = main.flight_world.camera_azimuth
	main.dashboard._viewport_gui_input(1, drag)
	_check(main.flight_world.camera_azimuth != azimuth, "Right drag adjusts the mouse camera")
	main._open_administration()
	main._active_page.palette_requested.emit("monochrome")
	_check(main.flight_world.trace_line.material_override.albedo_color == Color("d7e4ec"), "Export page presets recolor the scene")
	var pdf_path := _output.path_join("flight-graphs.pdf")
	main._active_page.pdf_export_requested.emit(pdf_path)
	_check(FileAccess.file_exists(pdf_path) and FileAccess.get_file_as_bytes(pdf_path).slice(0, 8).get_string_from_ascii() == "%PDF-1.4", "Export page writes a graph PDF")
	main._active_page.back_requested.emit()
	main.dashboard.main_menu_requested.emit()
	_check(main.main_menu.visible and main.playback.index == 0 and not main.playback.is_playing, "Return to Main Menu parks playback")

	var malformed := _output.path_join("malformed.csv")
	_write(malformed, "0,,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0\n")
	var row_count: int = main.database.samples().size()
	main._load_telemetry(malformed)
	_check(main.database.samples().size() == row_count, "Missing positional CSV values do not shift data columns")
	var lost_model := _output.path_join("vehicles").path_join(profile["id"]).path_join("model.glb")
	main.vehicle_profiles.select_profile(profile["id"])
	DirAccess.remove_absolute(lost_model)
	var store := Profiles.new(_output)
	store.load_from_disk()
	_check(store.selected_id == Profiles.DEFAULT_ID, "Missing selected GLB restores the fallback")
	store.free()
	main.queue_free()
	await process_frame

func _test_terrain(terrain: Node) -> void:
	var raster := TerrainGrid.parse_ascii(DEM, Vector2.ZERO)
	_check(not raster.is_empty(), "Parse ASCII terrain without an optional NODATA header")
	if raster.is_empty():
		return
	_check(TerrainGrid.parse_ascii(DEM.replace("145", "-9999"), Vector2.ZERO).is_empty(), "Reject incomplete DEM elevations")
	_check(TerrainGrid.parse_ascii(DEM.replace("nrows 3", "nrows 4"), Vector2(0.0, 0.0005)).size() > 0, "Accommodate a one-row DEM header discrepancy")
	terrain._request_in_flight = true
	terrain._on_terrain_request_completed(HTTPRequest.RESULT_SUCCESS, 200, [], DEM.to_utf8_buffer())
	_check(absf(terrain.get_surface_height_at(0.0, 0.0)) < 0.001, "Launch origin is on the DEM surface")
	var bounds: Rect2 = raster["bounds"]
	_check(absf(bounds.size.x - 222.64) < 0.1 and bounds.size.y > 221.0, "DEM spacing is in meters")
	_check(absf(terrain.get_surface_height_at(bounds.end.x, bounds.end.y) - 100.0) < 0.01, "DEM elevation is one-to-one in meters")
	var grid: MeshInstance3D = terrain._environment_root.get_node("RangeGrid")
	var vertices: PackedVector3Array = grid.mesh.surface_get_arrays(0)[Mesh.ARRAY_VERTEX]
	var on_surface := not vertices.is_empty()
	for index in range(0, vertices.size(), 2):
		var point := (vertices[index] + vertices[index + 1]) * 0.5
		if absf(point.y - terrain.get_surface_height_at(point.x, point.z) - 0.12) > 0.001:
			on_surface = false
			break
	_check(on_surface, "Grid segments stay on the rendered terrain between endpoints")
	for child in terrain._environment_root.get_children():
		if child is Label3D and child.text.begins_with("N"):
			_check(child.position.z < 0.0, "North marker uses Godot -Z")
	terrain.restore_default()
	_check(terrain.get_surface_height_at(50.0, -50.0) == 0.0, "Restoring terrain returns the flat test range")

func _generate_glb(path: String) -> void:
	var model := Node3D.new()
	var nested := Node3D.new()
	nested.position = Vector3(25.0, -13.0, 8.0)
	model.add_child(nested)
	nested.owner = model
	var mesh := MeshInstance3D.new()
	var box := BoxMesh.new()
	box.size = Vector3(2.0, 1.0, 8.0)
	mesh.mesh = box
	nested.add_child(mesh)
	mesh.owner = model
	var gltf := GLTFDocument.new()
	var state := GLTFState.new()
	_check(gltf.append_from_scene(model, state) == OK and gltf.write_to_filesystem(state, path) == OK, "Create a nested, offset GLB fixture")
	model.free()

func _sample_rows() -> Array[PackedFloat64Array]:
	var result: Array[PackedFloat64Array] = []
	var times := [0.0, 0.1, 2.0, 7.5]
	var thrusts := [0.0, 10.0, -3.0, 0.0]
	for index in times.size():
		var row := PackedFloat64Array()
		row.resize(Schema.COLUMN_COUNT)
		row[Schema.Column.TIME] = times[index]
		row[Schema.Column.THRUST] = thrusts[index]
		row[Schema.Column.Q0] = 1.0
		result.append(row)
	return result

func _settle() -> void:
	await process_frame
	await process_frame
	await process_frame

func _capture(filename: String) -> void:
	if not _capture_images:
		return
	await _settle()
	await RenderingServer.frame_post_draw
	root.get_texture().get_image().save_png(_output.path_join(filename + ".png"))

func _write(path: String, text: String) -> void:
	var file := FileAccess.open(path, FileAccess.WRITE)
	if _check(file != null, "Open test fixture " + path.get_file()):
		file.store_string(text)

func _check(condition: bool, description: String) -> bool:
	if not condition:
		_failures += 1
		printerr("FAIL: ", description)
	return condition
