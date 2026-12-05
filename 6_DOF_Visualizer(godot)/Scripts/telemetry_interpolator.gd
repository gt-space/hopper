## PLAY-01: Interpolate available measurements and take the quaternion short path.
extends RefCounted

const TelemetrySchema = preload("res://Scripts/telemetry_schema.gd")

static func interpolate(start: PackedFloat64Array, finish: PackedFloat64Array, weight: float) -> PackedFloat64Array:
	var t := clampf(weight, 0.0, 1.0)
	if t <= 0.0:
		return start
	if t >= 1.0:
		return finish
	var result := TelemetrySchema.empty_row()
	for column in TelemetrySchema.COLUMN_COUNT:
		if column >= TelemetrySchema.Column.Q0 and column <= TelemetrySchema.Column.Q3:
			continue
		if not TelemetrySchema.has_value(start, column):
			continue
		if column in TelemetrySchema.HOLD_FIELDS:
			result[column] = start[column]
		elif TelemetrySchema.has_value(finish, column):
			result[column] = (1.0 - t) * start[column] + t * finish[column]
	if not TelemetrySchema.has_attitude(start) or not TelemetrySchema.has_attitude(finish):
		return result
	var start_rotation := TelemetrySchema.normalized_rotation(start)
	var finish_rotation := TelemetrySchema.normalized_rotation(finish)
	var rotation := start_rotation.slerp(finish_rotation, t).normalized()
	result[TelemetrySchema.Column.Q0] = rotation.w
	result[TelemetrySchema.Column.Q1] = rotation.x
	result[TelemetrySchema.Column.Q2] = rotation.y
	result[TelemetrySchema.Column.Q3] = rotation.z
	return result
