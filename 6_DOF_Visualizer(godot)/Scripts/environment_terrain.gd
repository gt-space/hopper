## Owns the decorative terrain layer. It never changes flight telemetry coordinates.
extends Node3D

signal status_changed(message: String)
signal ground_origin_changed(height: float)

const GRASS_TEXTURE = preload("res://Assets/Environment/stylized_grassland_tile.png")
const TerrainGrid = preload("res://Scripts/terrain_grid.gd")
const DEFAULT_RANGE_SIZE := 300.0
const MIN_LIVE_RANGE_KM := 1.0
const MAX_LIVE_RANGE_KM := 5.0

var _environment_root: Node3D
var _http_request: HTTPRequest
var _request_in_flight := false
var _pending_range_size := DEFAULT_RANGE_SIZE
var _pending_launch := Vector2.ZERO
var _active_columns := 0
var _active_rows := 0
var _active_heights := PackedFloat32Array()
var _active_bounds := Rect2()
var _ground_translucent := false
var _ground_surfaces: Array[StandardMaterial3D] = []

func _ready() -> void:
	_http_request = HTTPRequest.new()
	_http_request.timeout = 25.0
	_http_request.use_threads = true
	_http_request.body_size_limit = 8 * 1024 * 1024
	add_child(_http_request)
	_http_request.request_completed.connect(_on_terrain_request_completed)
	build_test_range()

func build_test_range(announce_ready: bool = true) -> void:
	var bounds := Rect2(-DEFAULT_RANGE_SIZE * 0.5, -DEFAULT_RANGE_SIZE * 0.5, DEFAULT_RANGE_SIZE, DEFAULT_RANGE_SIZE)
	_install_terrain(2, 2, PackedFloat32Array([0.0, 0.0, 0.0, 0.0]), bounds, false)
	if announce_ready:
		status_changed.emit("Stylized test range ready.")

func request_live_terrain(latitude: float, longitude: float, api_key: String, area_size_km: float) -> void:
	if _request_in_flight:
		status_changed.emit("Terrain request already in progress.")
		return
	if api_key.strip_edges().is_empty():
		status_changed.emit("Enter an OpenTopography API key to load terrain.")
		return
	if not is_finite(latitude) or not is_finite(longitude) or not is_finite(area_size_km) or absf(latitude) >= 90.0 or absf(longitude) > 180.0:
		status_changed.emit("Terrain coordinates are outside the valid latitude/longitude range.")
		return
	var range_size := clampf(area_size_km, MIN_LIVE_RANGE_KM, MAX_LIVE_RANGE_KM) * 1000.0
	var half_span := Vector2.ONE * (range_size * 0.5) / TerrainGrid.meters_per_degree(latitude)
	if absf(latitude) + half_span.y > 90.0 or absf(longitude) + half_span.x > 180.0:
		status_changed.emit("Choose a terrain area that stays inside the poles and the 180° meridian.")
		return
	var url := "https://portal.opentopography.org/API/globaldem?demtype=COP30&south=%.8f&north=%.8f&west=%.8f&east=%.8f&outputFormat=AAIGrid&API_Key=%s" % [latitude - half_span.y, latitude + half_span.y, longitude - half_span.x, longitude + half_span.x, api_key.strip_edges().uri_encode()]
	_pending_launch = Vector2(longitude, latitude)
	_pending_range_size = range_size
	_request_in_flight = true
	var request_error := _http_request.request(url)
	if request_error != OK:
		_request_in_flight = false
		build_test_range(false)
		status_changed.emit("Could not start terrain download (%s); restored the test range." % error_string(request_error))
		return
	status_changed.emit("Downloading %.0f × %.0f km terrain data…" % [range_size / 1000.0, range_size / 1000.0])

func restore_default() -> void:
	if _request_in_flight:
		_http_request.cancel_request()
		_request_in_flight = false
	build_test_range()

func _on_terrain_request_completed(result: int, response_code: int, _headers: PackedStringArray, body: PackedByteArray) -> void:
	if not _request_in_flight:
		return
	_request_in_flight = false
	if result != HTTPRequest.RESULT_SUCCESS or response_code != 200:
		build_test_range(false)
		var reason := "HTTP %d" % response_code if response_code > 0 else "network result %d" % result
		status_changed.emit("Terrain download was unavailable (%s); restored the test range." % reason)
		return
	var parsed := TerrainGrid.parse_ascii(body.get_string_from_utf8(), _pending_launch)
	if parsed.is_empty():
		build_test_range(false)
		status_changed.emit("Terrain grid is incomplete or unreadable. Restored the test range.")
		return
	_install_terrain(parsed["columns"], parsed["rows"], parsed["heights"], parsed["bounds"], true)
	status_changed.emit("Loaded %.0f × %.0f km OpenTopography terrain." % [_pending_range_size / 1000.0, _pending_range_size / 1000.0])

func _install_terrain(columns: int, rows: int, heights: PackedFloat32Array, bounds: Rect2, live: bool) -> void:
	_reset_environment_root()
	_active_columns = columns
	_active_rows = rows
	_active_heights = heights
	_active_bounds = bounds
	_build_terrain_mesh("LiveTerrain" if live else "TestRangeTerrain")
	_build_launch_pad()
	_build_range_grid(50 if live else 25)
	_build_range_markers()
	if not live:
		_build_perimeter_props()
	_build_cloud_layer()
	set_ground_translucent(_ground_translucent)
	ground_origin_changed.emit(_terrain_height_at(0.0, 0.0))

func _reset_environment_root() -> void:
	_ground_surfaces.clear()
	if is_instance_valid(_environment_root):
		_environment_root.free()
	_environment_root = Node3D.new()
	_environment_root.name = "EnvironmentTerrain"
	add_child(_environment_root)

func _build_terrain_mesh(node_name: String) -> void:
	var columns := _active_columns
	var rows := _active_rows
	var heights := _active_heights
	var vertices := PackedVector3Array()
	var normals := PackedVector3Array()
	var uvs := PackedVector2Array()
	var indices := PackedInt32Array()
	var step_x := _active_bounds.size.x / float(columns - 1)
	var step_z := _active_bounds.size.y / float(rows - 1)
	for row in rows:
		for column in columns:
			var index := row * columns + column
			var x := _active_bounds.position.x + column * step_x
			var z := _active_bounds.position.y + row * step_z
			vertices.append(Vector3(x, heights[index], z))
			uvs.append(Vector2(x, z) / 18.0)
			var left := heights[row * columns + maxi(column - 1, 0)]
			var right := heights[row * columns + mini(column + 1, columns - 1)]
			var north := heights[maxi(row - 1, 0) * columns + column]
			var south := heights[mini(row + 1, rows - 1) * columns + column]
			normals.append(Vector3(-(right - left) / maxf(step_x * 2.0, 0.001), 1.0, -(south - north) / maxf(step_z * 2.0, 0.001)).normalized())
	for row in range(rows - 1):
		for column in range(columns - 1):
			var top_left := row * columns + column
			var top_right := top_left + 1
			var bottom_left := (row + 1) * columns + column
			var bottom_right := bottom_left + 1
			# Godot uses clockwise front faces. The surface must face upward.
			indices.append_array(PackedInt32Array([top_left, top_right, bottom_left, top_right, bottom_right, bottom_left]))
	var arrays := []
	arrays.resize(ArrayMesh.ARRAY_MAX)
	arrays[ArrayMesh.ARRAY_VERTEX] = vertices
	arrays[ArrayMesh.ARRAY_NORMAL] = normals
	arrays[ArrayMesh.ARRAY_TEX_UV] = uvs
	arrays[ArrayMesh.ARRAY_INDEX] = indices
	var mesh := ArrayMesh.new()
	mesh.add_surface_from_arrays(Mesh.PRIMITIVE_TRIANGLES, arrays)
	var terrain := MeshInstance3D.new()
	terrain.name = node_name
	terrain.mesh = mesh
	terrain.material_override = _terrain_material()
	_ground_surfaces.append(terrain.material_override)
	_environment_root.add_child(terrain)

func _terrain_material() -> StandardMaterial3D:
	var material := StandardMaterial3D.new()
	material.albedo_texture = GRASS_TEXTURE
	material.roughness = 0.82
	material.albedo_color = Color("b7cba3")
	return material

func _build_launch_pad() -> void:
	var pad := MeshInstance3D.new()
	pad.name = "LaunchPad"
	var mesh := CylinderMesh.new()
	mesh.top_radius = 3.5
	mesh.bottom_radius = 3.5
	mesh.height = 0.14
	pad.mesh = mesh
	pad.position.y = _terrain_height_at(0.0, 0.0) + 0.07
	pad.material_override = _solid_material(Color("728479"))
	_ground_surfaces.append(pad.material_override)
	_environment_root.add_child(pad)
	var ring := MeshInstance3D.new()
	var ring_mesh := TorusMesh.new()
	ring_mesh.inner_radius = 3.55
	ring_mesh.outer_radius = 3.72
	ring.mesh = ring_mesh
	ring.position.y = _terrain_height_at(0.0, 0.0) + 0.10
	ring.material_override = _solid_material(Color("f0c35b"), true)
	_environment_root.add_child(ring)

## VIS-02: Fade only the surface and pad; keep the grid, markers, and props legible.
func set_ground_translucent(active: bool) -> void:
	_ground_translucent = active
	for material in _ground_surfaces:
		material.transparency = BaseMaterial3D.TRANSPARENCY_ALPHA if active else BaseMaterial3D.TRANSPARENCY_DISABLED
		var color := material.albedo_color
		color.a = 0.36 if active else 1.0
		material.albedo_color = color

func _build_range_grid(spacing: int) -> void:
	var grid := ImmediateMesh.new()
	grid.surface_begin(Mesh.PRIMITIVE_LINES)
	for x in range(ceili(_active_bounds.position.x / spacing) * spacing, floori(_active_bounds.end.x) + 1, spacing):
		_append_grid_line(grid, x, false)
	for z in range(ceili(_active_bounds.position.y / spacing) * spacing, floori(_active_bounds.end.y) + 1, spacing):
		_append_grid_line(grid, z, true)
	grid.surface_end()
	var grid_instance := MeshInstance3D.new()
	grid_instance.name = "RangeGrid"
	grid_instance.mesh = grid
	grid_instance.material_override = _solid_material(Color("dae5c5"), true, 0.34)
	_environment_root.add_child(grid_instance)

func _append_grid_line(grid: ImmediateMesh, coordinate: float, along_x: bool) -> void:
	var start := _active_bounds.position.x if along_x else _active_bounds.position.y
	var length := _active_bounds.size.x if along_x else _active_bounds.size.y
	var cells := (_active_columns if along_x else _active_rows) - 1
	var step := length / cells
	var fixed_start := _active_bounds.position.y if along_x else _active_bounds.position.x
	var fixed_size := _active_bounds.size.y if along_x else _active_bounds.size.x
	var fixed_cells := (_active_rows if along_x else _active_columns) - 1
	var offset := fposmod((coordinate - fixed_start) / fixed_size * fixed_cells, 1.0)
	var previous := _grid_point(coordinate, start, along_x)
	for cell in cells:
		# Split each line at every tile edge and at the diagonal inside the tile.
		# The resulting segments lie on one triangle each, even on steep slopes.
		if offset > 0.00001 and offset < 0.99999:
			var diagonal := _grid_point(coordinate, start + (cell + 1.0 - offset) * step, along_x)
			grid.surface_add_vertex(previous)
			grid.surface_add_vertex(diagonal)
			previous = diagonal
		var finish := _grid_point(coordinate, start + (cell + 1.0) * step, along_x)
		grid.surface_add_vertex(previous)
		grid.surface_add_vertex(finish)
		previous = finish

func _grid_point(coordinate: float, position: float, along_x: bool) -> Vector3:
	var x := position if along_x else coordinate
	var z := coordinate if along_x else position
	return Vector3(x, _terrain_height_at(x, z) + 0.12, z)

func _build_range_markers() -> void:
	var marker_material := _solid_material(Color("f5bf3f"), true)
	marker_material.emission_enabled = true
	marker_material.emission = Color("b86b12")
	marker_material.emission_energy_multiplier = 0.25
	var base_material := _solid_material(Color("16344b"), true)
	var marker_directions := [
		{"direction": Vector3.RIGHT, "cardinal": "E"},
		{"direction": Vector3.LEFT, "cardinal": "W"},
		{"direction": Vector3.FORWARD, "cardinal": "N"},
		{"direction": Vector3.BACK, "cardinal": "S"},
	]
	for distance in [50.0, 100.0]:
		for marker_info in marker_directions:
			var direction: Vector3 = marker_info.direction
			var ground_position: Vector3 = direction * distance
			var ground_height := _terrain_height_at(ground_position.x, ground_position.z)

			var base := MeshInstance3D.new()
			var base_mesh := CylinderMesh.new()
			base_mesh.top_radius = 0.72
			base_mesh.bottom_radius = 0.86
			base_mesh.height = 0.12
			base.mesh = base_mesh
			base.position = ground_position + Vector3.UP * (ground_height + 0.06)
			base.material_override = base_material
			_environment_root.add_child(base)

			var marker := MeshInstance3D.new()
			var pole := CylinderMesh.new()
			pole.top_radius = 0.15
			pole.bottom_radius = 0.19
			pole.height = 3.6
			marker.mesh = pole
			marker.position = ground_position + Vector3.UP * (ground_height + pole.height * 0.5)
			marker.material_override = marker_material
			_environment_root.add_child(marker)
			var label := Label3D.new()
			label.text = "%s  %d m" % [marker_info.cardinal, int(distance)]
			label.position = marker.position + Vector3.UP * 2.15
			label.billboard = BaseMaterial3D.BILLBOARD_ENABLED
			# Use a world-sized label rather than a screen-fixed one.  It grows
			# naturally as the camera approaches, while its roughly 2 m maximum
			# physical height stays comparable to the small perimeter trees.
			label.fixed_size = false
			label.font_size = 52
			label.pixel_size = 0.04
			label.outline_size = 7
			label.outline_modulate = Color("102337")
			label.modulate = Color("fff5ca")
			_environment_root.add_child(label)

func _build_perimeter_props() -> void:
	var rng := RandomNumberGenerator.new()
	rng.seed = 6012026
	var trunk_mesh := CylinderMesh.new()
	trunk_mesh.top_radius = 0.12
	trunk_mesh.bottom_radius = 0.18
	trunk_mesh.height = 1.6
	var canopy_mesh := CylinderMesh.new()
	canopy_mesh.top_radius = 0.0
	canopy_mesh.bottom_radius = 1.25
	canopy_mesh.height = 3.8
	for index in 34:
		var angle := rng.randf_range(0.0, TAU)
		var radius := rng.randf_range(104.0, 142.0)
		var position := Vector3(cos(angle) * radius, 0.0, sin(angle) * radius)
		var scale := rng.randf_range(0.65, 1.35)
		var trunk := MeshInstance3D.new()
		trunk.mesh = trunk_mesh
		trunk.position = position + Vector3.UP * 0.8 * scale
		trunk.scale = Vector3(scale, scale, scale)
		trunk.material_override = _solid_material(Color("74513b"))
		_environment_root.add_child(trunk)
		var canopy := MeshInstance3D.new()
		canopy.mesh = canopy_mesh
		canopy.position = position + Vector3.UP * 3.0 * scale
		canopy.scale = Vector3(scale, scale, scale)
		canopy.material_override = _solid_material(Color("2e704d"))
		_environment_root.add_child(canopy)

func _build_cloud_layer() -> void:
	var clouds := Node3D.new()
	clouds.name = "CloudLayer100m"
	clouds.position.y = _terrain_height_at(0.0, 0.0) + 100.0
	_environment_root.add_child(clouds)
	var puff_mesh := SphereMesh.new()
	puff_mesh.radius = 1.0
	puff_mesh.height = 2.0
	var material := _solid_material(Color("eaf5ff"), true, 0.72)
	material.cull_mode = BaseMaterial3D.CULL_DISABLED
	material.emission_enabled = true
	material.emission = Color("b8dcf2")
	material.emission_energy_multiplier = 0.08
	for index in 36:
		var puff := MeshInstance3D.new()
		puff.mesh = puff_mesh
		puff.material_override = material
		var angle := float(index) * 2.39996
		var radius := 46.0 + sqrt(float(index)) * 18.0
		puff.position = Vector3(cos(angle) * radius, sin(float(index) * 1.7) * 0.65, sin(angle) * radius)
		var stretch := 4.2 + fmod(float(index) * 1.73, 3.0)
		puff.scale = Vector3(stretch, 0.30 + fmod(float(index), 3.0) * 0.04, stretch * 0.74)
		clouds.add_child(puff)

func _terrain_height_at(x: float, z: float) -> float:
	if _active_columns < 2 or _active_rows < 2 or _active_heights.is_empty():
		return 0.0
	var cell := (Vector2(x, z) - _active_bounds.position) / _active_bounds.size * Vector2(_active_columns - 1, _active_rows - 1)
	return TerrainGrid.height_at(_active_heights, _active_columns, _active_rows, cell)

func get_surface_height_at(x: float, z: float) -> float:
	return _terrain_height_at(x, z)

func _solid_material(color: Color, unshaded: bool = false, alpha: float = 1.0) -> StandardMaterial3D:
	var material := StandardMaterial3D.new()
	material.albedo_color = Color(color.r, color.g, color.b, alpha)
	material.roughness = 0.88
	material.shading_mode = BaseMaterial3D.SHADING_MODE_UNSHADED if unshaded else BaseMaterial3D.SHADING_MODE_PER_PIXEL
	material.transparency = BaseMaterial3D.TRANSPARENCY_ALPHA if alpha < 1.0 else BaseMaterial3D.TRANSPARENCY_DISABLED
	return material
