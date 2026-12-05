## DATA-04: “The named v1 reader resolves fields by header name regardless of column order.”
## DATA-05: “In a CSV, a time of exactly zero after a positive timestamp starts the next flight.”
extends RefCounted

const Schema = preload("res://Scripts/telemetry_schema.gd")
const Attitude = preload("res://Scripts/attitude_transform.gd")

static func read_flights(path: String) -> Dictionary:
	var file := FileAccess.open(path, FileAccess.READ)
	if file == null:
		return {"error": "Could not open %s." % path.get_file()}
	var header := _read_header(file)
	if header.has("error"):
		return header
	var columns: PackedInt32Array = header["columns"]
	var runs: Array[Array] = []
	var run: Array[PackedFloat64Array] = []
	var rejected := 0
	var count := 0
	var row_number: int = header["lines"]
	var unavailable := PackedByteArray()
	unavailable.resize(Schema.COLUMN_COUNT)
	unavailable.fill(1)
	var previous := -1.0
	while not file.eof_reached():
		var tokens := file.get_csv_line()
		row_number += 1
		if _blank(tokens):
			continue
		var row := _parse_row(tokens, columns)
		if not Schema.usable_sample(row):
			rejected += 1
			continue
		var time := row[Schema.Column.TIME]
		if time < previous:
			if time != 0.0:
				return {"error": "CSV row %d: time goes backward without resetting to zero." % row_number}
			runs.append(run)
			run = []
		previous = time
		for field in range(1, Schema.COLUMN_COUNT):
			if unavailable[field] and Schema.usable_field(row, field):
				unavailable[field] = 0
		run.append(row)
		count += 1
	if run.is_empty():
		return {"error": "No usable telemetry rows in %s (%d rejected)." % [path.get_file(), rejected]}
	runs.append(run)
	var missing := PackedStringArray()
	for field in range(1, Schema.COLUMN_COUNT):
		if unavailable[field]:
			missing.append(Schema.FIELD_NAMES[field])
	return {"runs": runs, "count": count, "label": path.get_file(), "rejected": rejected,
		"unrecognized": header["unrecognized"], "unavailable": missing}

static func read_reference(path: String) -> PackedVector3Array:
	var points := PackedVector3Array()
	var file := FileAccess.open(path, FileAccess.READ)
	if file == null:
		return points
	var header := _read_header(file, true)
	if header.has("error"):
		return points
	var columns: PackedInt32Array = header["columns"]
	while not file.eof_reached():
		var tokens := file.get_csv_line()
		var point := Vector3(INF, INF, INF)
		if tokens.size() == 3 and columns.is_empty():
			point = Attitude.position_from_neu(_number(tokens[0]), _number(tokens[1]), _number(tokens[2]))
		else:
			var row := _parse_row(tokens, columns)
			if Schema.has_group(row, Schema.Column.NORTH, 3):
				point = Attitude.position_from_neu(row[Schema.Column.NORTH], row[Schema.Column.EAST], row[Schema.Column.UP])
		if point.is_finite():
			points.append(point)
	return points

static func _read_header(file: FileAccess, reference: bool = false) -> Dictionary:
	var columns := PackedInt32Array()
	var unrecognized := PackedStringArray()
	var lines := 0
	while not file.eof_reached():
		var offset := file.get_position()
		var tokens := file.get_csv_line()
		if not tokens.is_empty():
			tokens[0] = tokens[0].trim_prefix("\ufeff")
		if _blank(tokens):
			lines += 1
			continue
		# A numeric first value is a positional data row, not a header.
		if tokens[0].strip_edges().is_valid_float():
			file.seek(offset)
			break
		if tokens.size() == Schema.LEGACY_EULER_COLUMN_COUNT and tokens[5].to_lower().strip_edges() == "roll" \
			and tokens[6].to_lower().strip_edges() == "pitch" and tokens[7].to_lower().strip_edges() == "yaw":
			lines += 1
			break
		for token in tokens:
			var field_name := token.strip_edges().to_lower()
			var field := Schema.FIELD_NAMES.find(field_name)
			if field >= 0 and columns.has(field):
				return {"error": "CSV row %d: duplicate field %s." % [lines + 1, field_name]}
			if field < 0 and not field_name.is_empty():
				unrecognized.append(field_name)
			columns.append(field)
		if not reference and not columns.has(Schema.Column.TIME):
			return {"error": "CSV row %d: a named header must include time." % (lines + 1)}
		lines += 1
		break
	return {"columns": columns, "unrecognized": unrecognized, "lines": lines}

static func _parse_row(tokens: PackedStringArray, columns: PackedInt32Array) -> PackedFloat64Array:
	var row := Schema.empty_row()
	if not columns.is_empty():
		if tokens.size() != columns.size():
			return PackedFloat64Array()
		for index in tokens.size():
			if columns[index] >= 0:
				row[columns[index]] = _number(tokens[index])
		return row
	if tokens.size() != Schema.COMPAT_COLUMN_COUNT and tokens.size() != Schema.LEGACY_EULER_COLUMN_COUNT:
		return PackedFloat64Array()
	# A headerless recording has no way to declare optional fields. Keep the
	# historical fixed width and reject malformed records instead of shifting data.
	var values := PackedFloat64Array()
	for token in tokens:
		var value := _number(token)
		if not is_finite(value):
			return PackedFloat64Array()
		values.append(value)
	if values.size() == Schema.COMPAT_COLUMN_COUNT:
		return Schema.from_compatibility(values)
	var rotation := Quaternion.from_euler(Vector3(values[7], values[5], values[6]))
	for index in range(5):
		row[index] = values[index]
	row[Schema.Column.Q0] = rotation.w
	row[Schema.Column.Q1] = rotation.x
	row[Schema.Column.Q2] = rotation.y
	row[Schema.Column.Q3] = rotation.z
	for index in range(9, Schema.COMPAT_COLUMN_COUNT):
		row[index] = values[index - 1]
	return row

static func _number(token: String) -> float:
	var text := token.trim_prefix("\ufeff").strip_edges()
	if not text.is_valid_float():
		return NAN
	var value := text.to_float()
	return value if is_finite(value) else NAN

static func _blank(tokens: PackedStringArray) -> bool:
	for token in tokens:
		if not token.strip_edges().is_empty():
			return false
	return true

static func header_text() -> String:
	return ",".join(Schema.FIELD_NAMES)

static func row_text(row: PackedFloat64Array) -> String:
	var fields := PackedStringArray()
	for index in Schema.COLUMN_COUNT:
		fields.append(JSON.stringify(row[index], "", false, true) if Schema.has_value(row, index) else "")
	return ",".join(fields)
