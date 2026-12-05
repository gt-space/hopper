## Composition root: connects independent data, playback, world, and UI modules.
extends Node

const TelemetryDatabaseScript = preload("res://Scripts/telemetry_database.gd")
const PlaybackControllerScript = preload("res://Scripts/playback_controller.gd")
const FlightWorldScript = preload("res://Scripts/flight_world.gd")
const DashboardScript = preload("res://Scripts/visualizer_dashboard.gd")
const DemoTelemetry = preload("res://Scripts/demo_telemetry.gd")
const TelemetryInterpolator = preload("res://Scripts/telemetry_interpolator.gd")
const AdministrationPanelScene = preload("res://Scenes/administration_panel.tscn")
const PdfReportExporter = preload("res://Scripts/pdf_report_exporter.gd")
const MainMenuScript = preload("res://Scripts/main_menu.gd")
const PresentationSettingsScript = preload("res://Scripts/presentation_settings.gd")
const VehicleProfileStoreScript = preload("res://Scripts/vehicle_profile_store.gd")
const SettingsPageScene = preload("res://Scenes/settings_page.tscn")
const VehicleSelectorScene = preload("res://Scenes/vehicle_selector.tscn")
const LiveSessionScript = preload("res://Scripts/live_session.gd")
const LiveWaitingPageScript = preload("res://Scripts/live_waiting_page.gd")

var database: TelemetryDatabaseScript
var playback: PlaybackControllerScript
var flight_world: FlightWorldScript
var dashboard: DashboardScript
var interface_layer: CanvasLayer
var main_menu: MainMenuScript
var live_session: LiveSessionScript
var live_waiting_page: LiveWaitingPageScript
var presentation_settings: PresentationSettingsScript
var vehicle_profiles: VehicleProfileStoreScript
var data_root := "user://"
var _active_page: Control
var _live_return_page: Control
var _resume_after_live_wait := false
var _resume_after_export := false
var _follow_after_export := false
var _replacement_dialog: ConfirmationDialog
var _pending_import: Dictionary = {}
var _trace_dirty := false
var _next_trace_refresh := 0
var _next_live_status_refresh := 0
var _reference_loads := PackedFloat64Array([NAN, NAN])
var _visible_selection_revision := -1

func _ready() -> void:
	get_tree().auto_accept_quit = false
	database = TelemetryDatabaseScript.new(data_root)
	live_session = LiveSessionScript.new(database)
	playback = PlaybackControllerScript.new()
	flight_world = FlightWorldScript.new()
	dashboard = DashboardScript.new()
	presentation_settings = PresentationSettingsScript.new(data_root)
	vehicle_profiles = VehicleProfileStoreScript.new(data_root)
	add_child(database)
	add_child(live_session)
	add_child(playback)
	add_child(flight_world)
	add_child(presentation_settings)
	add_child(vehicle_profiles)
	presentation_settings.load_from_disk()
	vehicle_profiles.load_from_disk()
	interface_layer = CanvasLayer.new()
	add_child(interface_layer)
	dashboard.configure(database, flight_world)
	dashboard.hide()
	interface_layer.add_child(dashboard)
	main_menu = MainMenuScript.new()
	main_menu.configure(vehicle_profiles, presentation_settings)
	main_menu.load_mission_requested.connect(_open_visualizer)
	main_menu.live_session_requested.connect(_open_live_session)
	main_menu.quit_requested.connect(_quit)
	main_menu.settings_requested.connect(_open_settings)
	main_menu.vehicle_selector_requested.connect(_open_vehicle_selector)
	interface_layer.add_child(main_menu)
	_active_page = main_menu
	_build_session_ui()
	_connect_modules()
	_apply_vehicle_profile(vehicle_profiles.get_selected_profile())
	_apply_presentation(presentation_settings.snapshot())
	database.replace_rows(DemoTelemetry.create_rows(), "Demo trajectory", true)

func _connect_modules() -> void:
	database.data_changed.connect(_refresh_data)
	playback.frame_changed.connect(_display_frame)
	dashboard.telemetry_file_selected.connect(_load_telemetry)
	dashboard.reference_file_selected.connect(_load_reference)
	dashboard.live_session_requested.connect(_live_control)
	dashboard.to_live_requested.connect(_to_live)
	dashboard.run_step_requested.connect(_select_run)
	dashboard.run_focus_requested.connect(flight_world.set_monte_carlo_focus)
	dashboard.export_requested.connect(_export_csv)
	dashboard.administration_requested.connect(_open_administration)
	dashboard.main_menu_requested.connect(_return_to_main_menu)
	dashboard.playback_step_requested.connect(playback.step)
	dashboard.playback_toggle_requested.connect(playback.toggle_playing)
	dashboard.speed_requested.connect(playback.set_speed)
	dashboard.loop_enabled_requested.connect(playback.set_loop_enabled)
	dashboard.scrub_requested.connect(playback.scrub_to)
	dashboard.terrain_load_requested.connect(flight_world.load_terrain)
	dashboard.terrain_reset_requested.connect(flight_world.restore_default_terrain)
	dashboard.vector_toggle_requested.connect(flight_world.set_vector_enabled)
	dashboard.orbit_requested.connect(flight_world.orbit)
	dashboard.landing_setup_requested.connect(flight_world.configure_landing_area)
	flight_world.environment_status_changed.connect(dashboard.show_status)
	flight_world.negative_altitude_changed.connect(dashboard.show_altitude_condition)
	presentation_settings.changed.connect(_apply_presentation)
	vehicle_profiles.selected_profile_changed.connect(_apply_vehicle_profile)

func _refresh_data() -> void:
	var rows := database.samples()
	var is_live := database.is_live()
	var selection_changed := _visible_selection_revision != database.selection_revision
	if selection_changed:
		_visible_selection_revision = database.selection_revision
		flight_world.reset_pose_condition()
	if playback.set_rows(rows, is_live):
		dashboard.show_status("That sample has aged out of the live window. Showing the oldest available sample. The archive retains older data.")
	flight_world.set_live_presentation(is_live)
	flight_world.set_demo_presentation(database.is_demo)
	if is_live:
		_trace_dirty = true
	else:
		flight_world.set_trace(rows)
		_trace_dirty = false
	dashboard.set_sample_count(rows.size())
	_reference_loads = database.reference_loads()
	if selection_changed and not is_live:
		playback.rewind_and_pause()
	else:
		playback.emit_current_frame()

func _display_frame(start_index: int, end_index: int, interpolation: float) -> void:
	var row: PackedFloat64Array = database.sample_at(start_index)
	if end_index != start_index:
		row = TelemetryInterpolator.interpolate(row, database.sample_at(end_index), interpolation)
	if not row.is_empty():
		flight_world.apply_sample(row, _reference_loads[0], _reference_loads[1])
		dashboard.update_readout(row, start_index)

## STORE-02: Validate before asking the operator to replace a loaded flight.
func _load_telemetry(path: String) -> void:
	var result := database.read_csv(path)
	if result.has("error"):
		dashboard.show_status(result["error"])
		return
	_pending_import = result
	_replacement_dialog.dialog_text = "Replace the current flight with %s?\n%d usable samples across %d flight(s). %d rows rejected." % [
		result["label"], result["count"], result["runs"].size(), result["rejected"],
	]
	_replacement_dialog.popup_centered()

func _replace_with_import() -> void:
	if _pending_import.is_empty() or not _stop_live():
		if not database.storage_error.is_empty():
			_replacement_dialog.dialog_text = database.storage_error
		return
	var result := _pending_import
	_pending_import = {}
	_replacement_dialog.hide()
	if database.commit_csv(result):
		_configure_replay_views()
		_restart_run()
		var summary := "Loaded %s · %d readings · %d rejected" % [result["label"], result["count"], result["rejected"]]
		var details := summary + "\nUnavailable: " + ", ".join(result["unavailable"]) if not result["unavailable"].is_empty() else summary
		if not result["unrecognized"].is_empty():
			details += "\nUnrecognized fields: " + ", ".join(result["unrecognized"])
		dashboard.show_status(summary, details)

func _load_reference(path: String) -> void:
	var points: PackedVector3Array = database.read_reference_points(path)
	if points.size() < 2:
		dashboard.show_status("The reference CSV must contain at least two valid points.")
		return
	flight_world.set_reference_trace(points)
	dashboard.show_status("Reference trajectory loaded (%d points)" % points.size())

func _build_session_ui() -> void:
	live_waiting_page = LiveWaitingPageScript.new()
	live_waiting_page.name = "LiveSessionPage"
	live_waiting_page.hide()
	interface_layer.add_child(live_waiting_page)
	live_waiting_page.replacement_approved.connect(live_session.approve_replacement)
	live_waiting_page.export_requested.connect(func(): live_waiting_page.show_notice(_export_message()))
	live_waiting_page.canceled.connect(_leave_live_waiting.bind(false))
	live_waiting_page.settings_requested.connect(_leave_live_waiting.bind(true))
	live_waiting_page.retry_requested.connect(_listen_with_saved_settings)
	live_session.started.connect(_on_live_started)
	live_session.startup_failed.connect(live_waiting_page.show_failure)
	_replacement_dialog = ConfirmationDialog.new()
	_replacement_dialog.title = "Replace recorded data?"
	_replacement_dialog.ok_button_text = "Replace"
	_replacement_dialog.dialog_hide_on_ok = false
	_replacement_dialog.dialog_autowrap = true
	interface_layer.add_child(_replacement_dialog)
	_replacement_dialog.add_button("Export CSV", true, "export")
	_replacement_dialog.custom_action.connect(func(_action: StringName):
		_replacement_dialog.get_label().text = _export_message() + "\nChoose Replace to continue or Cancel to keep the current flight.")
	_replacement_dialog.canceled.connect(func(): _pending_import = {})
	_replacement_dialog.confirmed.connect(_replace_with_import)

func _open_live_session() -> void:
	if live_session.is_listening() or _active_page == live_waiting_page:
		return
	_live_return_page = _active_page
	_resume_after_live_wait = _active_page == dashboard and playback.is_playing
	playback.pause()
	_show_page(live_waiting_page)
	_listen_with_saved_settings()

func _listen_with_saved_settings() -> void:
	if _active_page != live_waiting_page or live_session.is_listening():
		return
	var preferences := presentation_settings.live_preferences
	var address: String = preferences["address"]
	var port: int = preferences["port"]
	var error := live_session.listen(address, port, preferences["stale_seconds"], preferences["archive_directory"])
	if error == OK:
		live_waiting_page.show_waiting(live_session.waiting_message())
	else:
		live_waiting_page.show_notice("")
		live_waiting_page.show_failure("Could not listen on %s, UDP port %d: %s." % [address, port, error_string(error)])

func _leave_live_waiting(open_settings: bool) -> void:
	if _active_page != live_waiting_page or not live_session.stop():
		return
	var return_page := _live_return_page
	var resume := _resume_after_live_wait
	_live_return_page = null
	_resume_after_live_wait = false
	if open_settings:
		_open_settings_page(return_page, &"live", resume)
	else:
		_restore_page(return_page, resume)

func _on_live_started() -> void:
	_live_return_page = null
	_resume_after_live_wait = false
	_show_page(dashboard)
	flight_world.set_campaign([])
	flight_world.set_monte_carlo_focus(true)
	flight_world.reset_camera_smoothing()
	dashboard.set_run_ui(0, 0)
	dashboard.set_live_mode(true)
	dashboard.set_playback_speed(1.0)
	dashboard.show_status("UDP capture started. Use To Live to resume following after a review.")
	_next_live_status_refresh = 0
	_next_trace_refresh = 0
	_update_live_status()

func _live_control() -> void:
	if database.is_live():
		if _stop_live():
			playback.pause()
			_configure_replay_views()
			dashboard.show_status("Capture saved to %s. The recent window is available for replay." % database.archive_path())
	else:
		_open_live_session()

func _stop_live() -> bool:
	if not live_session.stop():
		dashboard.show_status(database.storage_error)
		if _active_page != dashboard and _active_page.has_method("show_status"):
			_active_page.show_status(database.storage_error)
		return false
	dashboard.set_live_mode(false)
	return true

func _to_live() -> void:
	playback.to_live()
	if playback.is_following_live:
		dashboard.set_playback_speed(1.0)
		_update_live_status()

func _update_live_status() -> void:
	if _active_page == live_waiting_page and live_session.is_listening():
		live_waiting_page.update_waiting(live_session.waiting_message())
	if database.is_live():
		dashboard.update_live_status(live_session.sender_label(), live_session.age_seconds(), live_session.is_stale(),
			playback.is_following_live, live_session.rejected_count(), database.storage_error)

func _select_run(amount: int) -> void:
	if database.is_live() or database.run_count() < 2:
		return
	database.select_run(posmod(database.selected_run() + amount, database.run_count()))
	dashboard.set_run_ui(database.run_count(), database.selected_run())
	_restart_run()

func _configure_replay_views() -> void:
	dashboard.set_run_ui(database.run_count(), database.selected_run(), true)
	flight_world.set_campaign(database.all_runs())
	flight_world.set_monte_carlo_focus(true)

func _restart_run() -> void:
	flight_world.reset_camera_smoothing()
	playback.restart_playing()

func _export_csv() -> void:
	dashboard.show_status(_export_message())

func _export_message() -> String:
	var stamp := Time.get_datetime_string_from_system().replace(":", "-")
	var path := data_root.path_join("visualizer_export_%s_%d.csv" % [stamp, Time.get_ticks_usec()])
	if database.export_csv(path):
		return "Exported telemetry to %s" % path
	return "Could not export telemetry. The loaded flight hasn't changed."

func _open_administration() -> void:
	var administration_panel := AdministrationPanelScene.instantiate() as Control
	administration_panel.configure(database, presentation_settings, flight_world.landing_ellipse.visible, flight_world.is_monte_carlo_visible())
	administration_panel.back_requested.connect(_close_administration)
	administration_panel.pdf_export_requested.connect(_export_pdf_report)
	administration_panel.palette_requested.connect(presentation_settings.apply_overlay_preset)
	administration_panel.landing_ellipse_toggled.connect(flight_world.set_landing_ellipse_visible)
	administration_panel.monte_carlo_toggled.connect(flight_world.set_monte_carlo_visible)
	_resume_after_export = playback.is_playing
	_follow_after_export = playback.is_following_live
	playback.pause()
	_show_page(administration_panel)

func _open_visualizer() -> void:
	_show_page(dashboard)
	_configure_replay_views()
	flight_world.reset_pose_condition()
	_restart_run()
	dashboard.show_status("Bundled demo · RCS is illustrative" if database.is_demo else "%s ready." % database.source_label)

func _open_settings() -> void:
	_open_settings_page(main_menu)

func _open_settings_page(return_page: Control, category: StringName = &"appearance", resume: bool = false) -> void:
	var settings_page := SettingsPageScene.instantiate() as Control
	settings_page.configure(presentation_settings, category, "‹  VISUALIZER" if return_page == dashboard else "‹  MAIN MENU")
	settings_page.back_requested.connect(_restore_page.bind(return_page, resume))
	_show_page(settings_page)

func _restore_page(page: Control, resume: bool) -> void:
	_show_page(page)
	playback.is_playing = resume

func _open_vehicle_selector() -> void:
	var vehicle_selector := VehicleSelectorScene.instantiate() as Control
	vehicle_selector.configure(vehicle_profiles, presentation_settings)
	vehicle_selector.back_requested.connect(_show_page.bind(main_menu))
	_show_page(vehicle_selector)

func _return_to_main_menu() -> void:
	if not _stop_live():
		return
	playback.rewind_and_pause()
	dashboard.close_session_ui()
	_show_page(main_menu)

func _show_page(page: Control) -> void:
	if page == _active_page:
		return
	_active_page.hide()
	if _active_page != main_menu and _active_page != dashboard and _active_page != live_waiting_page:
		_active_page.queue_free()
	_active_page = page
	if page.get_parent() == null:
		interface_layer.add_child(page)
	page.show()

func _apply_presentation(colors: Dictionary) -> void:
	flight_world.set_visual_colors(colors)
	dashboard.apply_presentation(colors)
	if is_instance_valid(live_waiting_page):
		live_waiting_page.apply_presentation(colors["ui_base"])
		presentation_settings.apply_controls(live_waiting_page)

func _apply_vehicle_profile(profile: Dictionary) -> void:
	var model: Node3D = vehicle_profiles.instantiate_model(profile)
	if model == null and not is_instance_valid(flight_world.vehicle_model):
		model = vehicle_profiles.instantiate_model(VehicleProfileStoreScript.DEFAULT_PROFILE)
	if model != null:
		flight_world.set_vehicle_model(model)

func _close_administration() -> void:
	_show_page(dashboard)
	if _follow_after_export:
		_to_live()
	else:
		playback.is_playing = _resume_after_export

func _export_pdf_report(path: String) -> void:
	var saved := PdfReportExporter.export_report(path, database)
	var message := ("Exported graph report to %s" if saved else "Could not export graph report to %s") % path
	dashboard.show_status(message)
	_active_page.show_status(message)

func _process(delta: float) -> void:
	if not is_instance_valid(dashboard) or not is_instance_valid(live_waiting_page):
		return
	var now := Time.get_ticks_msec()
	if now >= _next_live_status_refresh:
		_next_live_status_refresh = now + 200
		_update_live_status()
	if _active_page == dashboard:
		if _trace_dirty and now >= _next_trace_refresh:
			_next_trace_refresh = now + 100
			_trace_dirty = false
			flight_world.set_trace(database.samples())
		flight_world.update_view_cameras(delta, dashboard.get_view_cameras())

func _notification(what: int) -> void:
	if what == NOTIFICATION_WM_CLOSE_REQUEST:
		_quit()

func _quit() -> void:
	if is_instance_valid(live_session) and not _stop_live():
		return
	get_tree().quit()
