## Startup navigation and isolated preview of the selected vehicle.
extends Control

signal load_mission_requested
signal live_session_requested
signal quit_requested
signal settings_requested
signal vehicle_selector_requested

const VehicleGeometry = preload("res://Scripts/vehicle_geometry.gd")
const VehicleProfiles = preload("res://Scripts/vehicle_profile_store.gd")
const Starfield = preload("res://Scripts/starfield.gd")

var _preview_viewport: SubViewport
var _preview_container: SubViewportContainer
var _preview_rocket: Node3D
var _vehicle_card: PanelContainer
var _menu_stack: VBoxContainer
var _heading: Label
var _subtitle: Label
var _vehicle_name: Label
var vehicle_store: Node
var presentation: Node

func configure(store: Node, presentation_settings: Node) -> void:
	vehicle_store = store
	presentation = presentation_settings
	if vehicle_store != null:
		vehicle_store.selected_profile_changed.connect(_refresh_selected_vehicle)

func _ready() -> void:
	set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	_build()
	resized.connect(_layout)
	call_deferred("_layout")

func _process(delta: float) -> void:
	if not is_visible_in_tree():
		return
	if is_instance_valid(_preview_rocket):
		_preview_rocket.rotate_y(delta * 0.55)

func _build() -> void:
	var starfield := Starfield.new()
	starfield.animated = true
	starfield.set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
	add_child(starfield)
	_heading = Label.new()
	_heading.text = "HOPPER"
	_heading.horizontal_alignment = HORIZONTAL_ALIGNMENT_CENTER
	_heading.add_theme_font_size_override("font_size", 46)
	_heading.add_theme_color_override("font_color", Color("d8f4ff"))
	add_child(_heading)
	_subtitle = Label.new()
	_subtitle.text = "6-DOF TELEMETRY VISUALIZER"
	_subtitle.horizontal_alignment = HORIZONTAL_ALIGNMENT_CENTER
	_subtitle.add_theme_font_size_override("font_size", 16)
	_subtitle.add_theme_color_override("font_color", Color("75bedf"))
	add_child(_subtitle)
	_menu_stack = VBoxContainer.new()
	_menu_stack.alignment = BoxContainer.ALIGNMENT_CENTER
	_menu_stack.add_theme_constant_override("separation", 16)
	add_child(_menu_stack)
	_menu_stack.add_child(_menu_button("QUIT", func(): quit_requested.emit()))
	_menu_stack.add_child(_menu_button("SETTINGS", func(): settings_requested.emit()))
	var mission_row := HBoxContainer.new()
	mission_row.alignment = BoxContainer.ALIGNMENT_CENTER
	mission_row.add_theme_constant_override("separation", 18)
	mission_row.add_child(_menu_button("LOAD MISSION", func(): load_mission_requested.emit()))
	mission_row.add_child(_menu_button("LIVE SESSION", func(): live_session_requested.emit()))
	_menu_stack.add_child(mission_row)
	_vehicle_card = PanelContainer.new()
	_vehicle_card.add_theme_stylebox_override("panel", _panel_style())
	add_child(_vehicle_card)
	var vehicle_stack := VBoxContainer.new()
	vehicle_stack.add_theme_constant_override("separation", 6)
	_vehicle_card.add_child(vehicle_stack)
	var label := Label.new()
	label.text = "SELECTED VEHICLE"
	label.horizontal_alignment = HORIZONTAL_ALIGNMENT_CENTER
	label.add_theme_font_size_override("font_size", 12)
	label.add_theme_color_override("font_color", Color("87cce8"))
	vehicle_stack.add_child(label)
	_preview_container = SubViewportContainer.new()
	_preview_container.stretch = true
	_preview_container.custom_minimum_size = Vector2(276, 172)
	vehicle_stack.add_child(_preview_container)
	_vehicle_name = Label.new()
	_vehicle_name.horizontal_alignment = HORIZONTAL_ALIGNMENT_CENTER
	_vehicle_name.add_theme_font_size_override("font_size", 15)
	_vehicle_name.text_overrun_behavior = TextServer.OVERRUN_TRIM_ELLIPSIS
	vehicle_stack.add_child(_vehicle_name)
	vehicle_stack.add_child(_menu_button("CHOOSE VEHICLE", func(): vehicle_selector_requested.emit()))
	_build_vehicle_preview()
	if presentation != null:
		presentation.changed.connect(apply_presentation)
		apply_presentation(presentation.snapshot())

func _build_vehicle_preview() -> void:
	_preview_viewport = SubViewport.new()
	# The preview must not inherit the flight world's 3D scene; otherwise it becomes a second rocket at the origin.
	_preview_viewport.own_world_3d = true
	_preview_viewport.transparent_bg = false
	_preview_viewport.render_target_update_mode = SubViewport.UPDATE_WHEN_VISIBLE
	_preview_container.add_child(_preview_viewport)
	var environment := WorldEnvironment.new()
	var settings := Environment.new()
	settings.background_mode = Environment.BG_COLOR
	settings.background_color = Color("06111e")
	settings.ambient_light_source = Environment.AMBIENT_SOURCE_COLOR
	settings.ambient_light_color = Color("8cb9d0")
	settings.ambient_light_energy = 0.55
	environment.environment = settings
	_preview_viewport.add_child(environment)
	var light := DirectionalLight3D.new()
	light.rotation_degrees = Vector3(-38.0, -25.0, 0.0)
	light.light_energy = 2.1
	_preview_viewport.add_child(light)
	var camera := Camera3D.new()
	camera.projection = Camera3D.PROJECTION_ORTHOGONAL
	camera.size = 6.0
	camera.look_at_from_position(Vector3(3.25, 1.4, 6.5), Vector3.ZERO)
	camera.current = true
	_preview_viewport.add_child(camera)
	_refresh_selected_vehicle(vehicle_store.get_selected_profile())

func _refresh_selected_vehicle(profile: Dictionary) -> void:
	var model: Node3D = vehicle_store.instantiate_model(profile)
	if model == null:
		profile = VehicleProfiles.DEFAULT_PROFILE
		model = vehicle_store.instantiate_model(profile)
	if model == null:
		return
	if is_instance_valid(_preview_rocket):
		_preview_viewport.remove_child(_preview_rocket)
		_preview_rocket.queue_free()
	_preview_rocket = VehicleGeometry.turntable(model, 4.85)
	_preview_rocket.rotation_degrees.y = -24.0
	_preview_viewport.add_child(_preview_rocket)
	_vehicle_name.text = profile["display_name"]
	_vehicle_name.tooltip_text = _vehicle_name.text

func apply_presentation(_colors: Dictionary) -> void:
	if presentation == null:
		return
	presentation.apply_controls(self)
	if is_instance_valid(_vehicle_card):
		_vehicle_card.add_theme_stylebox_override("panel", _panel_style())

func _layout() -> void:
	if size.x < 2.0 or size.y < 2.0:
		return
	var compact := size.x < 900.0 or size.y < 650.0
	var menu_width := 472.0 if not compact else 428.0
	var menu_height := 252.0
	_menu_stack.position = Vector2((size.x - menu_width) * 0.5, (size.y - menu_height) * 0.5 - 4.0)
	_menu_stack.size = Vector2(menu_width, menu_height)
	_heading.position = Vector2(0.0, maxf(28.0, size.y * 0.13))
	_heading.size = Vector2(size.x, 58.0)
	_subtitle.position = Vector2(0.0, _heading.position.y + 54.0)
	_subtitle.size = Vector2(size.x, 28.0)
	var card_size := Vector2(345.0, 356.0) if not compact else Vector2(288.0, 322.0)
	_vehicle_card.size = card_size
	_vehicle_card.position = Vector2(size.x - card_size.x - 30.0, size.y - card_size.y - 28.0)
	_menu_stack.position.x = maxf(12.0, minf(_menu_stack.position.x, _vehicle_card.position.x - menu_width - 12.0))

func _menu_button(text: String, action: Callable = Callable(), tooltip: String = "") -> Button:
	var button := Button.new()
	button.text = text
	button.custom_minimum_size = Vector2(205.0, 51.0)
	if action.is_valid():
		button.pressed.connect(action)
	else:
		button.disabled = true
		button.tooltip_text = tooltip
	return button

func _panel_style() -> StyleBoxFlat:
	var style := StyleBoxFlat.new()
	var base := Color("0b1c2b")
	var highlight := Color("4caed2")
	if presentation != null:
		base = presentation.colors["ui_base"]
		highlight = presentation.colors["ui_highlight"]
	style.bg_color = Color(base.darkened(0.30), 0.91)
	style.border_color = highlight
	style.set_border_width_all(1)
	style.corner_radius_top_left = 10
	style.corner_radius_top_right = 10
	style.corner_radius_bottom_left = 10
	style.corner_radius_bottom_right = 10
	style.content_margin_left = 12
	style.content_margin_right = 12
	style.content_margin_top = 10
	style.content_margin_bottom = 10
	return style
