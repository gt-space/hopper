## Arc ASCII Grid decoding and metric sampling for the decorative terrain mesh.
extends RefCounted

const MAX_SAMPLES_PER_AXIS := 96

static func meters_per_degree(latitude: float) -> Vector2:
	var latitude_radians := deg_to_rad(latitude)
	var sin_latitude := sin(latitude_radians)
	var flattening_factor := 1.0 - 0.00669437999014 * sin_latitude * sin_latitude
	var latitude_radius := 6378137.0 * (1.0 - 0.00669437999014) / pow(flattening_factor, 1.5)
	var longitude_radius := 6378137.0 * cos(latitude_radians) / sqrt(flattening_factor)
	return Vector2(longitude_radius, latitude_radius) * deg_to_rad(1.0)

static func parse_ascii(text: String, launch: Vector2) -> Dictionary:
	var header := {}
	var elevations := PackedFloat32Array()
	for line in text.split("\n", false):
		var tokens := line.strip_edges().replace("\t", " ").split(" ", false)
		if tokens.is_empty():
			continue
		if elevations.is_empty() and not tokens[0].is_valid_float():
			if tokens.size() != 2 or not tokens[1].is_valid_float() or not is_finite(tokens[1].to_float()):
				return {}
			header[tokens[0].to_lower()] = tokens[1].to_float()
			continue
		var no_data: float = header.get("nodata_value", -9999.0)
		for token in tokens:
			if not token.is_valid_float():
				return {}
			var elevation := token.to_float()
			if not is_finite(elevation) or is_equal_approx(elevation, no_data):
				return {}
			elevations.append(elevation)

	var source_columns := int(header.get("ncols", 0))
	var declared_rows := int(header.get("nrows", 0))
	if source_columns < 2 or declared_rows < 2 or elevations.size() % source_columns != 0:
		return {}
	# Some responses have one fewer complete row than advertised. Because the
	# rows run north to south, retain the advertised location of the north edge.
	@warning_ignore("integer_division")
	var source_rows := elevations.size() / source_columns
	if source_rows < 2 or source_rows > declared_rows or declared_rows - source_rows > 1:
		return {}

	var dx: float = header.get("dx", header.get("cellsize", 0.0))
	var dz: float = header.get("dy", header.get("cellsize", 0.0))
	var west: float = header.get("xllcenter", header.get("xllcorner", INF) + dx * 0.5)
	var south: float = header.get("yllcenter", header.get("yllcorner", INF) + dz * 0.5)
	if dx <= 0.0 or dz <= 0.0 or not is_finite(west) or not is_finite(south):
		return {}
	var north := south + dz * (declared_rows - 1)
	var meters := meters_per_degree(launch.y)
	var extent := Vector2(dx * meters.x * (source_columns - 1), dz * meters.y * (source_rows - 1))
	var bounds := Rect2(Vector2((west - launch.x) * meters.x, (launch.y - north) * meters.y), extent)
	if not bounds.grow(0.0001).has_point(Vector2.ZERO):
		return {}

	# Redistribute samples evenly, including both endpoints, so a short last
	# source interval cannot stretch into an entire rendered cell.
	var columns := mini(source_columns, MAX_SAMPLES_PER_AXIS)
	var rows := mini(source_rows, MAX_SAMPLES_PER_AXIS)
	var heights := PackedFloat32Array()
	var datum := elevations[0]
	for row in rows:
		var z := float(row) * (source_rows - 1) / (rows - 1)
		for column in columns:
			var x := float(column) * (source_columns - 1) / (columns - 1)
			heights.append(height_at(elevations, source_columns, source_rows, Vector2(x, z)) - datum)
	var launch_cell := (Vector2.ZERO - bounds.position) / bounds.size * Vector2(columns - 1, rows - 1)
	var launch_height := height_at(heights, columns, rows, launch_cell)
	for index in heights.size():
		heights[index] -= launch_height
	return {"columns": columns, "rows": rows, "bounds": bounds, "heights": heights}

static func height_at(heights: PackedFloat32Array, columns: int, rows: int, cell: Vector2) -> float:
	var x := clampf(cell.x, 0.0, columns - 1.0)
	var z := clampf(cell.y, 0.0, rows - 1.0)
	var left := floori(x)
	var top := floori(z)
	var right := mini(left + 1, columns - 1)
	var bottom := mini(top + 1, rows - 1)
	var blend_x := x - left
	var blend_z := z - top
	var top_left := heights[top * columns + left]
	var top_right := heights[top * columns + right]
	var bottom_left := heights[bottom * columns + left]
	var bottom_right := heights[bottom * columns + right]
	# Interpolate the same two triangles used to render each mesh cell.
	if blend_x + blend_z <= 1.0:
		return top_left + blend_x * (top_right - top_left) + blend_z * (bottom_left - top_left)
	return bottom_right + (1.0 - blend_z) * (top_right - bottom_right) + (1.0 - blend_x) * (bottom_left - bottom_right)
