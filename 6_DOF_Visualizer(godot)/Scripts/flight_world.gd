## Builds and updates every 3D visual element in the flight view.
extends Node

const TelemetrySchema = preload("res://Scripts/telemetry_schema.gd")
const RocketVisualScript = preload("res://Scripts/rocket_visual.gd")
const EnvironmentTerrainScript = preload("res://Scripts/environment_terrain.gd")
const AttitudeTransform = preload("res://Scripts/attitude_transform.gd")
const VehicleGeometry = preload("res://Scripts/vehicle_geometry.gd")
const ROCKET_GROUND_OFFSET := 2.14
const VEHICLE_LAYER := 2
# Keep the lens above the launch plane at touchdown and mask its own vehicle.
const LANDING_CAMERA_LOCAL_OFFSET := Vector3(0.0, -ROCKET_GROUND_OFFSET + 0.25, 0.0)
const LANDING_CAMERA_LOCAL_BASIS := Basis(Vector3.RIGHT, Vector3.FORWARD, Vector3.UP)

signal environment_status_changed(message: String)
signal negative_altitude_changed(active: bool, altitude: float)

var rocket: Node3D
var rocket_visual: Node3D
var vehicle_model: Node3D
var trace_mesh := ArrayMesh.new()
var reference_mesh := ImmediateMesh.new()
var projection_mesh := ImmediateMesh.new()
var trace_line: MeshInstance3D
var reference_line: MeshInstance3D
var projection_line: MeshInstance3D
var ground_position_marker: MeshInstance3D
var landing_ellipse: MeshInstance3D
var landing_target: MeshInstance3D
var landing_label: Label3D
var monte_carlo_cloud: MultiMeshInstance3D
var campaign_line: MeshInstance3D
var estimate_marker: MeshInstance3D
var environment_terrain: Node
var landing_ellipse_mesh := ImmediateMesh.new()
var camera_azimuth := 35.0
var camera_elevation := 18.0
var _camera_states: Dictionary = {}
var _ground_origin_y := 0.0
var _trace_rows: Array[PackedFloat64Array] = []
var _reference_points := PackedVector3Array()
var _current_row := PackedFloat64Array()
var _campaign_runs: Array[Array] = []
var _campaign_visible := true
var _focus_run := true
var _under_ground := false
var _estimate_available := false
var _is_live := false
var _landing_center_ne := Vector2.ZERO
var _landing_axes := Vector2(14.0, 8.0)
var _landing_bearing := 90.0
var _landing_configured := false
const MAX_CAMPAIGN_SEGMENTS := 24000

func _ready() -> void:
	_build_environment()
	_build_vehicle()
	_build_trajectory_guides()
	environment_terrain = EnvironmentTerrainScript.new()
	environment_terrain.status_changed.connect(func(message: String): environment_status_changed.emit(message))
	environment_terrain.ground_origin_changed.connect(_on_ground_origin_changed)
	add_child(environment_terrain)

func _build_environment() -> void:
	var environment := WorldEnvironment.new()
	var settings := Environment.new()
	settings.background_mode = Environment.BG_SKY
	var sky := Sky.new()
	var sky_material := ProceduralSkyMaterial.new()
	sky_material.sky_top_color = Color("287fb7")
	sky_material.sky_horizon_color = Color("8fc8ce")
	sky_material.ground_bottom_color = Color("1a322a")
	sky_material.ground_horizon_color = Color("5f9878")
	sky_material.sun_angle_max = 9.0
	sky_material.sun_curve = 0.05
	sky.sky_material = sky_material
	settings.sky = sky
	settings.ambient_light_source = Environment.AMBIENT_SOURCE_SKY
	settings.ambient_light_energy = 0.54
	settings.fog_enabled = true
	settings.fog_light_color = Color("9fc0ae")
	settings.fog_density = 0.00085
	settings.fog_sky_affect = 0.32
	settings.tonemap_mode = Environment.TONE_MAPPER_FILMIC
	environment.environment = settings
	add_child(environment)
	var sun := DirectionalLight3D.new()
	sun.rotation_degrees = Vector3(-52, -28, 0)
	sun.light_energy = 2.15
	sun.shadow_enabled = true
	add_child(sun)

func _build_vehicle() -> void:
	rocket = Node3D.new()
	rocket.name = "VehiclePivot"
	rocket.position.y = ROCKET_GROUND_OFFSET
	add_child(rocket)
	rocket_visual = RocketVisualScript.new()
	rocket_visual.name = "TelemetryOverlays"
	rocket.add_child(rocket_visual)
	_set_vehicle_layer(rocket_visual)

func set_vehicle_model(model: Node3D) -> void:
	if model == null:
		return
	if is_instance_valid(vehicle_model):
		rocket.remove_child(vehicle_model)
		vehicle_model.queue_free()
	vehicle_model = model
	# Put the corrected model's base at the shared flight/ground datum. The
	# replacement is purely visual and keeps the path and overlay frame fixed.
	var bounds := VehicleGeometry.bounds(model)
	vehicle_model.position.y -= bounds.position.y + ROCKET_GROUND_OFFSET
	_set_vehicle_layer(vehicle_model)
	rocket.add_child(vehicle_model)

func _set_vehicle_layer(node: Node) -> void:
	if node is GeometryInstance3D:
		node.layers = 1 << (VEHICLE_LAYER - 1)
	for child in node.get_children():
		_set_vehicle_layer(child)

func _build_trajectory_guides() -> void:
	trace_line = _add_line_mesh(trace_mesh, Color("58d6ff"))
	reference_line = _add_line_mesh(reference_mesh, Color("ffcf5c"))
	projection_line = _add_line_mesh(projection_mesh, Color("ff334f"))
	landing_ellipse = _add_line_mesh(landing_ellipse_mesh, Color("f2b84b"))
	landing_target = MeshInstance3D.new()
	var target_mesh := CylinderMesh.new()
	target_mesh.top_radius = 0.45
	target_mesh.bottom_radius = 0.45
	target_mesh.height = 0.08
	landing_target.mesh = target_mesh
	landing_target.position = Vector3(0, 0.05, 0)
	landing_target.material_override = _material(Color("ff4f64"), true)
	add_child(landing_target)
	landing_label = Label3D.new()
	landing_label.text = "LAUNCH TARGET (DEFAULT)\nEXAMPLE ELLIPSE"
	landing_label.billboard = BaseMaterial3D.BILLBOARD_ENABLED
	landing_label.font_size = 24
	landing_label.outline_size = 3
	landing_label.pixel_size = 0.010
	landing_label.modulate = Color("fff0d2")
	add_child(landing_label)
	ground_position_marker = MeshInstance3D.new()
	var marker_mesh := SphereMesh.new()
	marker_mesh.radius = 0.13
	marker_mesh.height = 0.26
	ground_position_marker.mesh = marker_mesh
	ground_position_marker.position.y = 0.14
	ground_position_marker.material_override = _material(Color("ff334f"), true)
	var marker_material := ground_position_marker.material_override as StandardMaterial3D
	marker_material.emission_enabled = true
	marker_material.emission = Color("ff334f")
	marker_material.emission_energy_multiplier = 2.5
	add_child(ground_position_marker)
	_build_comparison_visuals()
	_refresh_ground_references()

func _build_comparison_visuals() -> void:
	campaign_line = _add_line_mesh(ImmediateMesh.new(), Color("bd8cff"))
	campaign_line.hide()
	monte_carlo_cloud = MultiMeshInstance3D.new()
	var multi_mesh := MultiMesh.new()
	multi_mesh.transform_format = MultiMesh.TRANSFORM_3D
	var dot := SphereMesh.new()
	dot.radius = 0.13
	dot.height = 0.26
	multi_mesh.mesh = dot
	monte_carlo_cloud.multimesh = multi_mesh
	monte_carlo_cloud.name = "UnconfirmedRunEndpoints"
	monte_carlo_cloud.material_override = _material(Color("bd8cff"), true)
	monte_carlo_cloud.hide()
	add_child(monte_carlo_cloud)
	estimate_marker = MeshInstance3D.new()
	estimate_marker.name = "ReportedPositionEstimate"
	estimate_marker.mesh = dot
	estimate_marker.material_override = _material(Color("bd8cff"), true)
	estimate_marker.hide()
	add_child(estimate_marker)

## VIS-06: “Distinguish a run endpoint from a confirmed landing.”
func set_campaign(runs: Array[Array]) -> void:
	_campaign_runs = runs
	var mesh := campaign_line.mesh as ImmediateMesh
	mesh.clear_surfaces()
	var endpoints := PackedVector3Array()
	var segments := PackedVector3Array()
	if runs.size() > 1:
		var count := 0
		for run in runs:
			count += run.size()
		var stride := maxi(1, ceili(float(count) / MAX_CAMPAIGN_SEGMENTS))
		for run: Array[PackedFloat64Array] in runs:
			var previous := Vector3.INF
			for index in run.size():
				var point := _position_point(run[index])
				if not point.is_finite():
					previous = Vector3.INF
					continue
				if index == run.size() - 1:
					endpoints.append(point)
				elif index % stride != 0 and previous.is_finite():
					continue
				if previous.is_finite() and point != previous and segments.size() < 2 * MAX_CAMPAIGN_SEGMENTS:
					segments.append(previous)
					segments.append(point)
				previous = point
	if not segments.is_empty():
		mesh.surface_begin(Mesh.PRIMITIVE_LINES)
		for vertex in segments:
			mesh.surface_add_vertex(vertex)
		mesh.surface_end()
	monte_carlo_cloud.multimesh.instance_count = endpoints.size()
	for index in endpoints.size():
		monte_carlo_cloud.multimesh.set_instance_transform(index, Transform3D(Basis.IDENTITY, endpoints[index]))
	_update_campaign_visibility()

func set_monte_carlo_focus(focused: bool) -> void:
	if focused != _focus_run:
		_focus_run = focused
		reset_camera_smoothing()

func set_live_presentation(active: bool) -> void:
	_is_live = active
	_update_campaign_visibility()

func _update_campaign_visibility() -> void:
	var enabled := not _is_live and _campaign_visible and _campaign_runs.size() > 1
	campaign_line.visible = enabled and campaign_line.mesh.get_surface_count() > 0
	monte_carlo_cloud.visible = enabled and monte_carlo_cloud.multimesh.instance_count > 0

func set_landing_ellipse_visible(visible: bool) -> void:
	landing_ellipse.visible = visible
	landing_target.visible = visible
	landing_label.visible = visible

func configure_landing_area(center_ne: Vector2, axes: Vector2, bearing: float) -> void:
	if not center_ne.is_finite() or not axes.is_finite() or axes.y <= 0.0 or axes.x < axes.y or not is_finite(bearing):
		return
	_landing_center_ne = center_ne
	_landing_axes = axes
	_landing_bearing = fposmod(bearing, 360.0)
	_landing_configured = true
	_refresh_ground_references()
	set_landing_ellipse_visible(true)

func set_monte_carlo_visible(visible: bool) -> void:
	_campaign_visible = visible
	_update_campaign_visibility()

func is_monte_carlo_visible() -> bool:
	return _campaign_visible

func set_visual_colors(colors: Dictionary) -> void:
	_set_overlay_color(trace_line, colors["trace"])
	_set_overlay_color(reference_line, colors["reference"])
	_set_overlay_color(projection_line, colors["projection"])
	_set_overlay_color(landing_ellipse, colors["landing"])
	_set_overlay_color(landing_target, colors["landing"])
	_set_overlay_color(ground_position_marker, colors["projection"])
	_set_overlay_color(campaign_line, colors["uncertainty"])
	_set_overlay_color(monte_carlo_cloud, colors["uncertainty"])
	_set_overlay_color(estimate_marker, colors["uncertainty"])
	rocket_visual.set_overlay_colors(colors)

func _set_overlay_color(node: GeometryInstance3D, color: Color) -> void:
	var material := node.material_override as StandardMaterial3D
	if material == null:
		return
	material.albedo_color = Color(color.r, color.g, color.b, material.albedo_color.a)
	if material.emission_enabled:
		material.emission = color

func set_trace(rows: Array[PackedFloat64Array]) -> void:
	_trace_rows = rows
	trace_mesh.clear_surfaces()
	projection_mesh.clear_surfaces()
	if rows.size() < 2:
		return
	var vertices := PackedVector3Array()
	var ground := PackedVector3Array()
	var previous := Vector3.INF
	for row in rows:
		var current := _position_point(row)
		if previous.is_finite() and current.is_finite():
			_append_trace_segment(vertices, previous, current)
			ground.append(_projection_point(previous))
			ground.append(_projection_point(current))
		previous = current
	if not vertices.is_empty():
		var arrays := []
		arrays.resize(Mesh.ARRAY_MAX)
		arrays[Mesh.ARRAY_VERTEX] = vertices
		trace_mesh.add_surface_from_arrays(Mesh.PRIMITIVE_TRIANGLES, arrays)
	if not ground.is_empty():
		projection_mesh.surface_begin(Mesh.PRIMITIVE_LINES)
		for point in ground:
			projection_mesh.surface_add_vertex(point)
		projection_mesh.surface_end()

func set_reference_trace(points: PackedVector3Array) -> void:
	_reference_points = points
	reference_mesh.clear_surfaces()
	if points.size() < 2:
		return
	reference_mesh.surface_begin(Mesh.PRIMITIVE_LINE_STRIP)
	for point in points:
		reference_mesh.surface_add_vertex(_at_flight_origin(point))
	reference_mesh.surface_end()

func apply_sample(row: PackedFloat64Array, initial_fuel: float, initial_ox: float) -> void:
	_current_row = row
	var point := _position_point(row)
	var pose_available := point.is_finite() and TelemetrySchema.has_attitude(row)
	rocket.visible = pose_available
	ground_position_marker.visible = pose_available
	var up := row[TelemetrySchema.Column.UP]
	_set_negative_altitude(pose_available and up < 0.0, up)
	_update_estimate(row)
	if not pose_available:
		return
	rocket.position = point + Vector3.UP * ROCKET_GROUND_OFFSET
	var rotation := TelemetrySchema.normalized_rotation(row)
	rocket.basis = AttitudeTransform.matlab_body_to_ned(rotation.w, rotation.x, rotation.y, rotation.z)
	ground_position_marker.position = Vector3(rocket.position.x, _surface_height_at(rocket.position.x, rocket.position.z) + 0.14, rocket.position.z)
	rocket_visual.update_telemetry(row, initial_fuel, initial_ox)

func _update_estimate(row: PackedFloat64Array) -> void:
	const EST := TelemetrySchema.Column.EST_NORTH
	var point := _position_point(row, EST)
	_estimate_available = point.is_finite() and _position_point(row).is_finite()
	estimate_marker.visible = _estimate_available
	if _estimate_available:
		estimate_marker.position = point

## VIS-02: “Make the ground surface translucent while the condition is active.”
func _set_negative_altitude(active: bool, altitude: float) -> void:
	if active != _under_ground:
		_under_ground = active
		environment_terrain.set_ground_translucent(active)
		negative_altitude_changed.emit(active, altitude)

func reset_pose_condition() -> void:
	_set_negative_altitude(false, 0.0)

func set_demo_presentation(enabled: bool) -> void:
	rocket_visual.set_demo_enabled(enabled)

func set_vector_enabled(kind: String, enabled: bool) -> void:
	rocket_visual.set_vector_enabled(kind, enabled)

func load_terrain(latitude: float, longitude: float, api_key: String, area_size_km: float) -> void:
	if is_instance_valid(environment_terrain):
		environment_terrain.request_live_terrain(latitude, longitude, api_key, area_size_km)

func restore_default_terrain() -> void:
	if is_instance_valid(environment_terrain):
		environment_terrain.restore_default()

func orbit(relative_motion: Vector2) -> void:
	camera_azimuth -= relative_motion.x * 0.25
	camera_elevation = clampf(camera_elevation - relative_motion.y * 0.25, 5.0, 85.0)

func update_view_cameras(delta: float, cameras: Dictionary) -> void:
	for mode in cameras:
		var view_camera := cameras[mode] as Camera3D
		if is_instance_valid(view_camera):
			_update_view_camera(int(mode), view_camera, delta)

func reset_camera_smoothing() -> void:
	_camera_states.clear()

func _update_view_camera(mode: int, view_camera: Camera3D, delta: float) -> void:
	if mode == 2:
		_snap_landing_camera(view_camera)
		return
	var target := rocket.global_position
	var desired := target + Vector3(8, 4, 10)
	var look_target := target
	var camera_up := Vector3.UP
	if mode == 1:
		if not _focus_run:
			target = Vector3(0.0, _ground_origin_y, 0.0)
			look_target = target
		var azimuth := deg_to_rad(camera_azimuth)
		var elevation := deg_to_rad(camera_elevation)
		desired = target + Vector3(cos(azimuth) * cos(elevation), sin(elevation), sin(azimuth) * cos(elevation)) * 15.0
	var smoothing := 1.0 - exp(-4.5 * delta)
	var state: Dictionary = _camera_states.get(mode, {})
	if state.is_empty():
		view_camera.global_position = desired
		state = {"look_target": look_target, "camera_up": camera_up}
	else:
		view_camera.global_position = view_camera.global_position.lerp(desired, smoothing)
		state["look_target"] = (state["look_target"] as Vector3).lerp(look_target, smoothing)
		state["camera_up"] = (state["camera_up"] as Vector3).lerp(camera_up, smoothing).normalized()
	var smoothed_target := state["look_target"] as Vector3
	var smoothed_up := state["camera_up"] as Vector3
	var direction := (smoothed_target - view_camera.global_position).normalized()
	if absf(smoothed_up.dot(direction)) > 0.95:
		smoothed_up = Vector3.FORWARD
		state["camera_up"] = smoothed_up
	view_camera.look_at(smoothed_target, smoothed_up)
	_camera_states[mode] = state

func _snap_landing_camera(view_camera: Camera3D) -> void:
	# This view is rigidly mounted near the engine: no world-space clamp or smoothing.
	view_camera.set_cull_mask_value(VEHICLE_LAYER, false)
	view_camera.near = 0.03
	var mounted_transform := rocket.global_transform * Transform3D(LANDING_CAMERA_LOCAL_BASIS, LANDING_CAMERA_LOCAL_OFFSET)
	view_camera.global_transform = mounted_transform.orthonormalized()

func _on_ground_origin_changed(height: float) -> void:
	_ground_origin_y = height
	_refresh_ground_references()
	if not _trace_rows.is_empty():
		set_trace(_trace_rows)
	if not _reference_points.is_empty():
		set_reference_trace(_reference_points)
	if _campaign_runs.size() > 1:
		set_campaign(_campaign_runs)
	if _current_row.is_empty():
		rocket.position.y = _ground_origin_y + ROCKET_GROUND_OFFSET
	elif _position_point(_current_row).is_finite():
		rocket.position = telemetry_to_world(_current_row)
		ground_position_marker.position = Vector3(rocket.position.x, _surface_height_at(rocket.position.x, rocket.position.z) + 0.14, rocket.position.z)
	if not _current_row.is_empty():
		_update_estimate(_current_row)
	reset_camera_smoothing()

func _refresh_ground_references() -> void:
	landing_ellipse_mesh.clear_surfaces()
	landing_ellipse_mesh.surface_begin(Mesh.PRIMITIVE_LINE_STRIP)
	var major := Vector2.from_angle(deg_to_rad(_landing_bearing))
	var minor := major.orthogonal()
	for i in 65:
		var angle := TAU * float(i) / 64.0
		var ne := _landing_center_ne + major * (cos(angle) * _landing_axes.x) + minor * (sin(angle) * _landing_axes.y)
		landing_ellipse_mesh.surface_add_vertex(Vector3(ne.y, _surface_height_at(ne.y, -ne.x) + 0.03, -ne.x))
	landing_ellipse_mesh.surface_end()
	var target_x := _landing_center_ne.y
	var target_z := -_landing_center_ne.x
	landing_target.position = Vector3(target_x, _surface_height_at(target_x, target_z) + 0.05, target_z)
	landing_label.position = landing_target.position + Vector3.UP * 0.95
	landing_label.text = "CONFIGURED LANDING TARGET" if _landing_configured else "LAUNCH TARGET (DEFAULT)\nEXAMPLE ELLIPSE"
	ground_position_marker.position = Vector3(rocket.position.x, _surface_height_at(rocket.position.x, rocket.position.z) + 0.14, rocket.position.z)

func _surface_height_at(x: float, z: float) -> float:
	if is_instance_valid(environment_terrain):
		return environment_terrain.get_surface_height_at(x, z)
	return _ground_origin_y

func telemetry_to_world(row: PackedFloat64Array) -> Vector3:
	return _position_point(row) + Vector3.UP * ROCKET_GROUND_OFFSET

func _position_point(row: PackedFloat64Array, north: int = TelemetrySchema.Column.NORTH) -> Vector3:
	if not TelemetrySchema.has_group(row, north, 3):
		return Vector3.INF
	return _at_flight_origin(AttitudeTransform.position_from_neu(row[north], row[north + 1], row[north + 2]))

func _projection_point(point: Vector3) -> Vector3:
	return Vector3(point.x, _surface_height_at(point.x, point.z) + 0.035, point.z)

func _at_flight_origin(point: Vector3) -> Vector3:
	point.y += _ground_origin_y
	return point

func _append_trace_segment(vertices: PackedVector3Array, start: Vector3, finish: Vector3) -> void:
	if start == finish:
		return
	var direction := finish - start
	var side := direction.cross(Vector3.UP)
	if absf(direction.normalized().dot(Vector3.UP)) > 0.95:
		side = direction.cross(Vector3.RIGHT)
	# Crossed ribbons keep the line visible edge-on, even near a slow apogee.
	_append_ribbon(vertices, start, finish, side.normalized() * 0.018)
	_append_ribbon(vertices, start, finish, direction.cross(side).normalized() * 0.018)

func _append_ribbon(vertices: PackedVector3Array, start: Vector3, finish: Vector3, side: Vector3) -> void:
	vertices.append(start - side)
	vertices.append(start + side)
	vertices.append(finish + side)
	vertices.append(start - side)
	vertices.append(finish + side)
	vertices.append(finish - side)

func _add_line_mesh(mesh: Mesh, color: Color) -> MeshInstance3D:
	var line := MeshInstance3D.new()
	line.mesh = mesh
	var material := _material(color, true)
	material.emission_enabled = true
	material.emission = color
	material.emission_energy_multiplier = 1.2
	material.cull_mode = BaseMaterial3D.CULL_DISABLED
	line.material_override = material
	add_child(line)
	return line

func _material(color: Color, unshaded: bool = false, alpha: float = 1.0) -> StandardMaterial3D:
	var material := StandardMaterial3D.new()
	material.albedo_color = Color(color, alpha)
	material.shading_mode = BaseMaterial3D.SHADING_MODE_UNSHADED if unshaded else BaseMaterial3D.SHADING_MODE_PER_PIXEL
	material.transparency = BaseMaterial3D.TRANSPARENCY_ALPHA if alpha < 1.0 else BaseMaterial3D.TRANSPARENCY_DISABLED
	return material
